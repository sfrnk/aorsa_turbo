! Quasilinear coefficients and absorbed power at one grid point, for one species.
!
! The sums are those of the former QLSUM_MAXWELLIAN, QLSUM_NON_MAXWELLIAN and
! wdot_new_maxwellian_sum (Jaeger et al.), rearranged so that nothing is computed
! again for each u_perp:
!
!  - A Fourier mode k enters through J_l(k_perp u_perp), which is interpolated in
!    k_perp between a few nodes. The cell and the weights of a mode do not depend
!    on u_perp. So sums over all modes are first collected on the nodes ("collect")
!    and then multiplied by the table J_l(node, u_perp) for all u_perp ("expand").
!    The modes are sorted by node once per point: then the collected sums are dot
!    products, and the resonant modes find their Bessel functions in the L1 cache. The
!    modes are done in blocks, so that everything between the fields and the collected
!    sums stays in this cache.
!  - The two resonant sums differ only by a factor: S31 = S11 * sqrt(2) u_par/u_perp,
!    and only the real part of the products is needed.
!  - The resonant sums that go to the velocity bins cannot be collected first: there
!    are fewer modes per bin than nodes. They are the loop over u_perp in ql_point,
!    which takes most of the time.
!  - dfduper of a Maxwellian is a product D(u_perp) G(u_par), so the sums with it can
!    be collected as well.
!
! Compiled with -ffast-math and without SAVEd locals: called by many threads.

module ql_kernel

  use, intrinsic :: iso_fortran_env, only: r8 => real64
  use zfun_vec, only: z_approx_vec
  use gradient_z, only: gradz_t, gradz

  implicit none
  private
  public :: modes_t, species_t, point_t, work_t
  public :: set_modes, new_work, bessel_table, nodes_needed, set_point, ql_point
  public :: mode_sums, all_terms, expand, start_harmonics, bessel_sign                ! for ql_gradient.f90

  real(r8), parameter :: pi = 3.141592653597932384_r8        ! (sic) as in the rest of the code
  real(r8), parameter :: sq2 = sqrt(2._r8)

  ! Fourier modes in one index, the wave field in rotating components
  type modes_t
     integer :: nk = 0, nkx = 0, nky = 0
     real(r8), allocatable :: kx(:), ky(:)
     real(r8), allocatable :: er(:, :), ei(:, :)             ! (mode, 1:3): E+, E-, E parallel
  end type modes_t

  ! what does not change from point to point
  type species_t
     integer :: lmax, nuper, nupar, nzeta, upshift
     logical :: electron, maxwellian
     real(r8) :: omega, zspec, aspec, akprl_min, xk_cutoff
     real(r8), allocatable :: up(:), upar(:), weight(:)      ! weight: trapezoidal rule in u_perp
     integer :: ncell = 0                                    ! table of J_l, see bessel_table
     real(r8), allocatable :: jtab(:, :, :)
  end type species_t

  type point_t
     real(r8) :: uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz, kphi
     real(r8) :: omgc, gradb, alpha, enorm, bmag, vc
     complex(r8) :: omgrfc                                   ! frequency with collisions
     ! set by set_point
     real(r8) :: sqmut0, wcw, zfac
     integer :: nnode, npt                                   ! nodes, interpolation points per mode
     real(r8) :: sgnz
  end type point_t

  ! modes in the order of their nodes
  type work_t
     real(r8), allocatable :: kx(:), ky(:)
     real(r8), allocatable :: xr(:), xi(:), yr(:), yi(:), zr(:), zi(:)   ! fields with phases
     real(r8), allocatable :: br(:), bi(:), ir(:), ii(:)                 ! exp(i beta), its inverse
     real(r8), allocatable :: kpar(:), kperp(:), npara(:), t(:)
     real(r8), allocatable :: a(:, :)                                    ! interpolation weights (mode, i)
     integer, allocatable :: node(:), last(:)                            ! first node; last mode of a node
     integer, allocatable :: res(:), order(:)                            ! resonant modes; order of the modes
     real(r8), allocatable :: tmp(:, :)                                  ! modes in the original order
     real(r8), allocatable :: jt(:, :, :)                                ! J_l(u_perp, node), l >= 0
     real(r8), allocatable :: c(:, :), ck(:, :), cw(:, :)                ! collected sums (i, node)
     real(r8), allocatable :: q(:, :, :)                                 ! b, c, e, f (u_perp, 4, u_par),
     logical, allocatable :: used(:)                                     ! only set where used(u_par)
     logical :: gradient = .false.                                       ! Z functions from gz
     type(gradz_t) :: gz
  end type work_t

  real(r8), parameter :: cells_per_unit = 8
  integer, parameter :: ndeg = 8, maxpt = 8
  integer, parameter :: nb = 128                             ! modes per block

contains

  subroutine set_modes(md, nkx, nky, kx, ky, ex, ey, ez)
    type(modes_t), intent(out) :: md
    integer, intent(in) :: nkx, nky
    real(r8), intent(in) :: kx(nkx), ky(nky)
    complex(r8), intent(in) :: ex(nkx, nky), ey(nkx, nky), ez(nkx, nky)
    complex(r8), parameter :: im = (0._r8, 1._r8)
    complex(r8) :: e(3)
    integer :: n, m, k
    md%nkx = nkx; md%nky = nky; md%nk = nkx*nky
    allocate(md%kx(md%nk), md%ky(md%nk), md%er(md%nk + 24, 3), md%ei(md%nk + 24, 3))      ! see new_work
    do n = 1, nkx
       do m = 1, nky
          k = m + (n - 1)*nky
          md%kx(k) = kx(n); md%ky(k) = ky(m)
          e = [sqrt(0.5_r8)*(ex(n, m) - im*ey(n, m)), sqrt(0.5_r8)*(ex(n, m) + im*ey(n, m)), ez(n, m)]
          md%er(k, :) = real(e); md%ei(k, :) = aimag(e)
       end do
    end do
  end subroutine set_modes

  subroutine new_work(w, nk, sp, nnode)
    type(work_t), intent(out) :: w
    integer, intent(in) :: nk, nnode
    type(species_t), intent(in) :: sp
    integer :: ld
    ! A few more elements than modes: with a power of 2 (32 x 32 modes) the same mode in all
    ! arrays would be at the same address modulo 4 KB, and only 12 of them fit in the L1 cache.
    ld = nk + 24
    allocate(w%xr(ld), w%xi(ld), w%yr(ld), w%yi(ld), w%zr(ld), w%zi(ld))
    allocate(w%br(ld), w%bi(ld), w%ir(ld), w%ii(ld), w%kpar(ld), w%kperp(ld), w%npara(ld), w%t(ld))
    allocate(w%kx(ld), w%ky(ld), w%a(ld, maxpt), w%tmp(ld, 6))
    allocate(w%node(ld), w%res(ld), w%order(ld), w%last(0:nnode))
    allocate(w%jt(sp%nuper, nnode, 0:sp%lmax+1), w%c(8, nnode), w%ck(12, nnode), w%cw(12, nnode))
    allocate(w%q(sp%nuper, 4, sp%nupar), w%used(sp%nupar))
  end subroutine new_work

  ! --- Bessel functions ---

  ! Taylor coefficients of J_0 ... J_lmax+1 about the centers of cells of width 1/8,
  ! up to |x| = xmax. The error is below 1e-16.
  subroutine bessel_table(sp, xmax)
    type(species_t), intent(inout) :: sp
    real(r8), intent(in) :: xmax
    real(r8), allocatable :: j(:)
    real(r8) :: x, s, fact
    integer :: ic, l, n, i, nl
    nl = 4*((sp%lmax + 2 + 3)/4)                             ! full vectors
    sp%ncell = int(xmax*cells_per_unit) + 2
    if (allocated(sp%jtab)) deallocate(sp%jtab)
    allocate(sp%jtab(0:nl-1, 0:ndeg, sp%ncell), j(-ndeg:nl+ndeg))
    do ic = 1, sp%ncell
       x = (ic - 0.5_r8)/cells_per_unit
       call bessel_j(x, nl + ndeg, j(0:))
       do i = 1, ndeg
          j(-i) = (-1)**i*j(i)
       end do
       fact = 1
       do n = 0, ndeg                                        ! n-th derivative / n!
          if (n > 0) fact = fact*n
          do l = 0, nl - 1
             s = 0
             do i = 0, n
                s = s + (-1)**i*binomial(n, i)*j(l - n + 2*i)
             end do
             sp%jtab(l, n, ic) = s/2._r8**n/fact
          end do
       end do
    end do
  end subroutine bessel_table

  pure real(r8) function binomial(n, i)
    integer, intent(in) :: n, i
    integer :: k
    binomial = 1
    do k = 1, i
       binomial = binomial*(n - i + k)/k
    end do
    binomial = anint(binomial)
  end function binomial

  ! J_0 ... J_n by downward recurrence
  pure subroutine bessel_j(x, n, j)
    real(r8), intent(in) :: x
    integer, intent(in) :: n
    real(r8), intent(out) :: j(0:n)
    real(r8) :: a, b, c, s
    integer :: m, mstart
    mstart = 2*((max(n, int(x)) + 30 + int(4*x**(1._r8/3)))/2)
    a = 0; b = 1e-280_r8; s = 0
    do m = mstart, 0, -1                                     ! b = J_m
       if (m <= n) j(m) = b
       if (mod(m, 2) == 0) s = s + merge(1, 2, m == 0)*b
       c = 2*m/x*b - a
       a = b; b = c
       if (abs(b) > 1e200_r8) then
          a = a*1e-200_r8; b = b*1e-200_r8; s = s*1e-200_r8
          if (m <= n) j(m:n) = j(m:n)*1e-200_r8
       end if
    end do
    j = j/s
  end subroutine bessel_j

  ! J_l(up(i)*x(k)) for l = 0 ... lmax+1
  subroutine bessel_nodes(sp, nnode, ldj, x, jt)
    type(species_t), intent(in) :: sp
    integer, intent(in) :: nnode, ldj
    real(r8), intent(in) :: x(nnode)
    real(r8), intent(inout) :: jt(sp%nuper, ldj, 0:sp%lmax+1)
    real(r8) :: v(4), y, d
    integer :: i, k, n, ic, l, g
    do g = 0, sp%lmax + 1, 4                                 ! 4 functions stay in one register
       do k = 1, nnode
          do i = 1, sp%nuper
             y = x(k)*sp%up(i)*cells_per_unit
             ic = int(y) + 1
             d = (y - (ic - 0.5_r8))/cells_per_unit
             v = sp%jtab(g:g+3, ndeg, ic)
             !GCC$ unroll 8
             do n = ndeg - 1, 0, -1
                v = v*d + sp%jtab(g:g+3, n, ic)
             end do
             do l = g, min(g + 3, sp%lmax + 1)
                jt(i, k, l) = v(l-g+1)
             end do
          end do
       end do
    end do
  end subroutine bessel_nodes

  ! --- geometry of the modes at a point ---

  ! Nodes for the interpolation of J_l between 0 and x. nzeta > 1: the quadratic
  ! interpolation on nzeta nodes chosen by the user. nzeta = 1 stands for exact Bessel
  ! functions: enough nodes and points for an error below 1e-16.
  pure subroutine nodes_needed(nzeta, x, nnode, npt)
    integer, intent(in) :: nzeta
    real(r8), intent(in) :: x
    integer, intent(out) :: nnode, npt
    if (nzeta /= 1) then
       npt = 3; nnode = nzeta
    else if (x < 0.5_r8) then
       npt = 5; nnode = int(x/1.6e-3_r8) + 6
    else
       npt = 8; nnode = int(x/0.025_r8) + 9
    end if
  end subroutine nodes_needed

  ! Fields with their phases, k_perp, direction of k_perp, interpolation cell and
  ! weights of all modes, and the Bessel functions on the nodes. (cx, cy) are the
  ! factors exp(i kx x), exp(i ky y) at this point.
  subroutine set_point(md, sp, pt, cx, cy, w)
    type(modes_t), intent(in) :: md
    type(species_t), intent(in) :: sp
    type(point_t), intent(inout) :: pt
    complex(r8), intent(in) :: cx(md%nkx), cy(md%nky)
    type(work_t), intent(inout) :: w
    real(r8), parameter :: eoverm = 9.58084e+07_r8, mpc2 = 938271998.38_r8, c = 2.99792458e8_r8
    real(r8) :: kr, ke, r2, kmax, scale, x(size(w%jt, 2)), x0, eps, s
    integer :: k, n, m, i, j

    pt%wcw = pt%bmag*sp%zspec*eoverm/sp%aspec/sp%omega
    pt%sqmut0 = sqrt(0.5_r8*mpc2*sp%aspec/pt%enorm)
    pt%zfac = c/pt%sqmut0/(pt%wcw*sp%omega)
    pt%sgnz = sign(1._r8, pt%zfac)

    ! As before: 1e-8 is added to k_perp if the Bessel functions are interpolated,
    ! and otherwise only replaces k_perp = 0.
    eps = merge(0._r8, 1e-8_r8, sp%nzeta == 1)
    kmax = 0
    !$omp simd private(kr, ke, r2) reduction(max: kmax)
    do k = 1, md%nk
       kr = pt%uxx*md%kx(k) + pt%uxy*md%ky(k) + pt%uxz*pt%kphi
       ke = pt%uyx*md%kx(k) + pt%uyy*md%ky(k) + pt%uyz*pt%kphi
       r2 = max(sqrt(kr**2 + ke**2) + eps, 1e-8_r8)
       w%tmp(k, 1) = kr
       w%tmp(k, 2) = ke
       w%tmp(k, 3) = pt%uzx*md%kx(k) + pt%uzy*md%ky(k) + pt%uzz*pt%kphi
       w%tmp(k, 4) = r2
       kmax = max(kmax, r2)
    end do
    do n = 1, md%nkx
       !$omp simd private(k)
       do m = 1, md%nky
          k = m + (n - 1)*md%nky
          w%tmp(k, 5) = real(cx(n))*real(cy(m)) - aimag(cx(n))*aimag(cy(m))
          w%tmp(k, 6) = real(cx(n))*aimag(cy(m)) + aimag(cx(n))*real(cy(m))
       end do
    end do

    ! Nodes at |z| = 0 ... kmax*|zfac| for u_perp = 1. With zfac < 0 (electrons) the
    ! nodes used to start at the largest |z|. That matters because the interpolation
    ! is linear, not quadratic, in the first cell.
    call nodes_needed(sp%nzeta, kmax*abs(pt%zfac), pt%nnode, pt%npt)
    if (pt%nnode > size(w%jt, 2)) error stop 'ql_kernel: too many nodes'
    scale = (pt%nnode - 1)/kmax
    do i = 1, pt%nnode
       x(i) = kmax*abs(pt%zfac)*real(i - 1, r8)/(pt%nnode - 1)
    end do
    x0 = 0
    if (pt%npt == 3 .and. pt%sgnz < 0) then
       x(1:pt%nnode) = x(pt%nnode:1:-1)
       x0 = pt%nnode - 1
       scale = -scale
    end if

    ! sort by node
    if (pt%npt == 3) then
       !$omp simd
       do k = 1, md%nk
          w%res(k) = max(1, min(int(max(x0 + w%tmp(k, 4)*scale, 0._r8)), pt%nnode - 2))
       end do
    else
       !$omp simd
       do k = 1, md%nk
          w%res(k) = 1 + max(0, min(nint(w%tmp(k, 4)*scale) - pt%npt/2, pt%nnode - pt%npt))
       end do
    end if
    call sort_by_node(md%nk, pt%nnode, w%res, w%last, w%order, w%node)
    call reorder(md%nk, size(w%tmp, 1), size(md%er, 1), w%order, md%kx, md%ky, md%er, md%ei, w%tmp, &
         w%kx, w%ky, w%kpar, w%kperp, w%br, w%bi, w%ir, w%ii, w%xr, w%xi, w%yr, w%yi, w%zr, w%zi)
    call without_upshift(sp, pt, md%nk, eps, w%kperp, w%kpar)

    if (pt%npt == 3) then
       !$omp simd private(s, i)
       do k = 1, md%nk
          s = max(x0 + w%kperp(k)*scale, 0._r8)
          i = min(int(s), pt%nnode - 2)
          s = s - i
          ! quadratic with nodes i, i+1, i+2 (counted from 1); in the first cell linear
          w%a(k, 1) = merge(0.5_r8*s*(s - 1), 1 - s, i > 0)
          w%a(k, 2) = merge(1 - s*s, s, i > 0)
          w%a(k, 3) = merge(0.5_r8*s*(s + 1), 0._r8, i > 0)
       end do
    else
       !$omp simd
       do k = 1, md%nk
          w%t(k) = w%kperp(k)*scale - (w%node(k) - 1)
       end do
       do j = 0, pt%npt - 1                                  ! Lagrange polynomials
          x0 = 1
          do m = 0, pt%npt - 1
             if (m /= j) x0 = x0/(j - m)
          end do
          w%a(1:md%nk, j+1) = x0
          do m = 0, pt%npt - 1
             if (m /= j) w%a(1:md%nk, j+1) = w%a(1:md%nk, j+1)*(w%t(1:md%nk) - m)
          end do
       end do
    end if

    call bessel_nodes(sp, pt%nnode, size(w%jt, 2), x, w%jt)
  end subroutine set_point

  ! Order of the modes: by node. last(n): last mode of node n
  subroutine sort_by_node(nk, nnode, unsorted, last, order, node)
    integer, intent(in) :: nk, nnode, unsorted(nk)
    integer, intent(out) :: last(0:nnode), order(nk), node(nk)
    integer :: k, n
    last = 0
    do k = 1, nk
       last(unsorted(k)) = last(unsorted(k)) + 1
    end do
    do n = 1, nnode
       last(n) = last(n) + last(n-1)
    end do
    do k = nk, 1, -1
       n = unsorted(k)
       order(last(n)) = k
       node(last(n)) = n
       last(n) = last(n) - 1                                 ! at the end: last mode before node n
    end do
    last(0:nnode-1) = last(1:nnode)
    last(nnode) = nk
  end subroutine sort_by_node

  ! The modes in this order: wave vector, its direction and the fields times (tmp(5) + i tmp(6))
  subroutine reorder(nk, ldt, lde, order, kx0, ky0, er, ei, tmp, kx, ky, kpar, kperp, br, bi, ir, ii, &
       xr, xi, yr, yi, zr, zi)
    integer, intent(in) :: nk, ldt, lde, order(nk)
    real(r8), intent(in) :: kx0(nk), ky0(nk), er(lde, 3), ei(lde, 3), tmp(ldt, 6)
    real(r8), intent(out), dimension(nk) :: kx, ky, kpar, kperp, br, bi, ir, ii, xr, xi, yr, yi, zr, zi
    real(r8) :: r2, cr, ci, a, b
    integer :: k, j
    !$omp simd private(j, r2)
    do k = 1, nk
       j = order(k)
       kx(k) = kx0(j)
       ky(k) = ky0(j)
       kpar(k) = tmp(j, 3)
       kperp(k) = tmp(j, 4)
       br(k) = tmp(j, 1)/tmp(j, 4)
       bi(k) = tmp(j, 2)/tmp(j, 4)
       r2 = max(br(k)**2 + bi(k)**2, 1e-200_r8)
       ir(k) = br(k)/r2
       ii(k) = -bi(k)/r2
    end do
    !$omp simd private(j, cr, ci, a, b)
    do k = 1, nk
       j = order(k)
       cr = tmp(j, 5); ci = tmp(j, 6)
       a = er(j, 1); b = ei(j, 1)
       xr(k) = a*cr - b*ci
       xi(k) = a*ci + b*cr
       a = er(j, 2); b = ei(j, 2)
       yr(k) = a*cr - b*ci
       yi(k) = a*ci + b*cr
       a = er(j, 3); b = ei(j, 3)
       zr(k) = a*cr - b*ci
       zi(k) = a*ci + b*cr
    end do
  end subroutine reorder

  ! k_par as in the matrix (mode_geometry in sigma_kernel.f90): without its dependence on the poloidal
  ! mode numbers, if upshift says so
  subroutine without_upshift(sp, pt, nk, eps, kperp, kpar)
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    integer, intent(in) :: nk
    real(r8), intent(in) :: eps, kperp(nk)
    real(r8), intent(inout) :: kpar(nk)
    real(r8) :: k0
    k0 = pt%uzz*pt%kphi
    if (sp%upshift == 0) kpar = k0
    if (sp%upshift == -1) kpar = merge(k0, kpar, kperp - eps > sp%xk_cutoff)
    if (sp%upshift == -2) kpar = merge(sign(sp%akprl_min, kpar), kpar, abs(kpar) < sp%akprl_min)
  end subroutine without_upshift

  ! Parallel refractive index with the broadening of harmonic l by the gradient of B
  subroutine parallel_index(md, sp, pt, w, l)
    type(modes_t), intent(in) :: md
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(inout) :: w
    integer, intent(in) :: l
    real(r8), parameter :: c = 2.99792458e8_r8, y0 = 1.5_r8
    real(r8) :: kpar, g, g0, d, sgn
    integer :: k
    g0 = broadening_gradient(sp, pt, l)
    if (sp%upshift == 0 .or. g0 == 0) then
       w%npara(1:md%nk) = merge(1e-6_r8, w%kpar(1:md%nk), w%kpar(1:md%nk) == 0)*c/sp%omega
       return
    end if
    ! effective k_par, see broadening in zfun_vec.f90
    !$omp simd private(kpar, g, sgn, d)
    do k = 1, md%nk
       kpar = merge(1e-6_r8, w%kpar(k), w%kpar(k) == 0)
       g = g0/kpar**2
       d = 4*y0*sign(1._r8, kpar)*merge(g, 0._r8, abs(g) > 1e-5_r8)
       sgn = merge(1._r8, -1._r8, d >= -1)
       w%npara(k) = kpar*sgn*(0.5_r8 + 0.5_r8*sqrt(1 + sgn*d))*c/sp%omega
    end do
  end subroutine parallel_index

  ! gam*k_par**2 of harmonic l, with gam as in broadening in zfun_vec.f90
  pure real(r8) function broadening_gradient(sp, pt, l)
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    integer, intent(in) :: l
    broadening_gradient = 0
    if (.not. sp%electron) broadening_gradient = -l*pt%omgc/(2*pt%alpha)*pt%gradb
  end function broadening_gradient

  ! --- sums ---

  ! c(1:4, node) = c(1:4, node) + sum over n modes of the same node of weight * (v1 ... v4), for
  ! their npt interpolation nodes
  subroutine collect(n, npt, lda, ldc, a, v1, v2, v3, v4, c)
    integer, intent(in) :: n, npt, lda, ldc
    real(r8), intent(in) :: a(lda, npt), v1(n), v2(n), v3(n), v4(n)
    real(r8), intent(inout) :: c(ldc, npt)
    real(r8) :: s11, s21, s31, s41, s12, s22, s32, s42, s13, s23, s33, s43
    integer :: j, k
    do j = 1, npt - 2, 3                                     ! 12 sums, 3 weights: all registers
       s11 = 0; s21 = 0; s31 = 0; s41 = 0
       s12 = 0; s22 = 0; s32 = 0; s42 = 0
       s13 = 0; s23 = 0; s33 = 0; s43 = 0
       !$omp simd reduction(+: s11, s21, s31, s41, s12, s22, s32, s42, s13, s23, s33, s43)
       do k = 1, n
          s11 = s11 + a(k, j)*v1(k); s12 = s12 + a(k, j+1)*v1(k); s13 = s13 + a(k, j+2)*v1(k)
          s21 = s21 + a(k, j)*v2(k); s22 = s22 + a(k, j+1)*v2(k); s23 = s23 + a(k, j+2)*v2(k)
          s31 = s31 + a(k, j)*v3(k); s32 = s32 + a(k, j+1)*v3(k); s33 = s33 + a(k, j+2)*v3(k)
          s41 = s41 + a(k, j)*v4(k); s42 = s42 + a(k, j+1)*v4(k); s43 = s43 + a(k, j+2)*v4(k)
       end do
       c(1:4, j) = c(1:4, j) + [s11, s21, s31, s41]
       c(1:4, j+1) = c(1:4, j+1) + [s12, s22, s32, s42]
       c(1:4, j+2) = c(1:4, j+2) + [s13, s23, s33, s43]
    end do
    do j = npt - mod(npt, 3) + 1, npt
       s11 = 0; s21 = 0; s31 = 0; s41 = 0
       !$omp simd reduction(+: s11, s21, s31, s41)
       do k = 1, n
          s11 = s11 + a(k, j)*v1(k); s21 = s21 + a(k, j)*v2(k)
          s31 = s31 + a(k, j)*v3(k); s41 = s41 + a(k, j)*v4(k)
       end do
       c(1:4, j) = c(1:4, j) + [s11, s21, s31, s41]
    end do
  end subroutine collect

  ! the same for one mode with 12 values
  subroutine collect12(npt, a, v, c)
    integer, intent(in) :: npt
    real(r8), intent(in) :: a(npt), v(12)
    real(r8), intent(inout) :: c(12, npt)
    integer :: i, j
    do j = 1, npt
       !$omp simd
       do i = 1, 12
          c(i, j) = c(i, j) + a(j)*v(i)
       end do
    end do
  end subroutine collect12

  ! sr(:) = sr(:) + sgn * sum over nodes of c(1, node) * J(:, node), and si with c(2, node)
  subroutine expand(nu, nnode, ldc, c, sgn, jt, sr, si)
    integer, intent(in) :: nu, nnode, ldc
    real(r8), intent(in) :: c(ldc, nnode), sgn, jt(nu, nnode)
    real(r8), intent(inout) :: sr(nu), si(nu)
    real(r8) :: f1, f2, f3, f4, g1, g2, g3, g4
    integer :: i, j
    do j = 1, nnode - 3, 4
       f1 = sgn*c(1, j); f2 = sgn*c(1, j+1); f3 = sgn*c(1, j+2); f4 = sgn*c(1, j+3)
       g1 = sgn*c(2, j); g2 = sgn*c(2, j+1); g3 = sgn*c(2, j+2); g4 = sgn*c(2, j+3)
       !$omp simd
       do i = 1, nu
          sr(i) = sr(i) + f1*jt(i, j) + f2*jt(i, j+1) + f3*jt(i, j+2) + f4*jt(i, j+3)
          si(i) = si(i) + g1*jt(i, j) + g2*jt(i, j+1) + g3*jt(i, j+2) + g4*jt(i, j+3)
       end do
    end do
    do j = nnode - mod(nnode, 4) + 1, nnode
       f1 = sgn*c(1, j); g1 = sgn*c(2, j)
       !$omp simd
       do i = 1, nu
          sr(i) = sr(i) + f1*jt(i, j)
          si(i) = si(i) + g1*jt(i, j)
       end do
    end do
  end subroutine expand

  ! Transposed: x = x + sgn * sum over nodes and u_perp of J (c(1, node) tr - c(2, node) ti),
  ! and y the same with c(7, node) and c(8, node)
  subroutine project(nu, nnode, c, sgn, jt, tr, ti, x, y)
    integer, intent(in) :: nu, nnode
    real(r8), intent(in) :: c(12, nnode), sgn, jt(nu, nnode), tr(nu), ti(nu)
    real(r8), intent(inout) :: x, y
    real(r8) :: a, b
    integer :: i, j
    do j = 1, nnode
       if (c(1, j) == 0 .and. c(2, j) == 0 .and. c(7, j) == 0 .and. c(8, j) == 0) cycle
       a = 0; b = 0
       !$omp simd reduction(+: a, b)
       do i = 1, nu
          a = a + jt(i, j)*tr(i)
          b = b + jt(i, j)*ti(i)
       end do
       x = x + sgn*(c(1, j)*a - c(2, j)*b)
       y = y + sgn*(c(7, j)*a - c(8, j)*b)
    end do
  end subroutine project

  ! sign of J_l(z) relative to J_|l|(|z|)
  pure real(r8) function bessel_sign(l, sgnz)
    integer, intent(in) :: l
    real(r8), intent(in) :: sgnz
    bessel_sign = 1
    if (mod(l, 2) /= 0 .and. ((l < 0) .neqv. (sgnz < 0))) bessel_sign = -1
  end function bessel_sign

  ! Fields times exp(i l beta): (x, y, z) belong to J_l+1, J_l-1 and J_l
  subroutine start_harmonics(nk, l, w)
    integer, intent(in) :: nk, l                             ! l <= 0
    type(work_t), intent(inout) :: w
    integer :: i
    do i = 1, -l + 1
       if (i < -l) call times(w%xr, w%xi)                    ! exp(i (l+1) beta); l = 0: below
       if (i <= -l) call times(w%zr, w%zi)                   ! exp(i l beta)
       call times(w%yr, w%yi)                                ! exp(i (l-1) beta)
    end do
    if (l == 0) call multiply(nk, w%br, w%bi, w%xr, w%xi)
  contains
    subroutine times(xr, xi)
      real(r8), intent(inout) :: xr(nk), xi(nk)
      call multiply(nk, w%ir, w%ii, xr, xi)
    end subroutine times
  end subroutine start_harmonics

  ! x = x * b, complex
  pure subroutine multiply(n, br, bi, xr, xi)
    integer, intent(in) :: n
    real(r8), intent(in) :: br(n), bi(n)
    real(r8), intent(inout) :: xr(n), xi(n)
    real(r8) :: t
    integer :: i
    !$omp simd private(t)
    do i = 1, n
       t = xr(i)*br(i) - xi(i)*bi(i)
       xi(i) = xr(i)*bi(i) + xi(i)*br(i)
       xr(i) = t
    end do
  end subroutine multiply

  ! The sums over all modes for harmonic l, collected on the nodes: w%c for S (1:2 J_l+1,
  ! 3:4 J_l-1, 5:6 J_l; conjugated fields) and, if
  ! want_all, w%cw for T with the Z functions. Unless it is the first harmonic, the fields
  ! are first multiplied by exp(i beta). In w%cw: 1:4 X Z0 (J_l+1) and Y Z0 (J_l-1),
  ! 5:8 Z Z1 and Z Z2 (J_l), 9:12 X Z1 and Y Z1.
  subroutine mode_sums(md, sp, pt, w, l, first, want_s, want_all)
    type(modes_t), intent(in) :: md
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(inout) :: w
    integer, intent(in) :: l
    logical, intent(in) :: first, want_s, want_all
    real(r8), parameter :: c = 2.99792458e8_r8
    real(r8) :: s(nb, 12), kp(nb), zr(nb), zi(nb), g(nb), z(nb, 6), g0, wr, wi, u
    integer :: k0, m, i, lda, k1, k2, n, j
    lda = size(w%a, 1)
    if (want_s) w%c(:, 1:pt%nnode) = 0
    if (want_all) w%cw(:, 1:pt%nnode) = 0
    g0 = broadening_gradient(sp, pt, l)
    wr = (real(pt%omgrfc) - l*pt%omgc)/pt%alpha
    wi = aimag(pt%omgrfc)/pt%alpha
    do k0 = 0, md%nk - 1, nb
       m = min(nb, md%nk - k0)
       if (.not. first) then
          call multiply(m, w%br(k0+1), w%bi(k0+1), w%xr(k0+1), w%xi(k0+1))
          call multiply(m, w%br(k0+1), w%bi(k0+1), w%yr(k0+1), w%yi(k0+1))
          call multiply(m, w%br(k0+1), w%bi(k0+1), w%zr(k0+1), w%zi(k0+1))
       end if
       if (want_all) then
          !$omp simd private(u)
          do i = 1, m
             u = merge(1e-6_r8, w%kpar(k0+i), w%kpar(k0+i) == 0)
             kp(i) = u
             u = 1/u
             zr(i) = wr*u
             zi(i) = wi*u
             g(i) = g0*u*u
          end do
          if (w%gradient .and. l /= 0) then
             call both_halves
          else
             call z_approx_vec(m, wi /= 0, kp, zr, zi, g, z(1, 1), z(1, 2), z(1, 3), z(1, 4), z(1, 5), z(1, 6))
             if (w%gradient) z(:, 1:5:2) = 0                 ! the same for the symmetric operator
          end if
          u = sp%omega/c
          kp(1:m) = u/kp(1:m)                                ! 1/n_par
          call products(w%xr(k0+1), w%xi(k0+1), z(1, 1), w%yr(k0+1), w%yi(k0+1), z(1, 1), kp, s(1, 1))
          call products(w%zr(k0+1), w%zi(k0+1), z(1, 3), w%zr(k0+1), w%zi(k0+1), z(1, 5), kp, s(1, 5))
          call products(w%xr(k0+1), w%xi(k0+1), z(1, 3), w%yr(k0+1), w%yi(k0+1), z(1, 3), kp, s(1, 9))
       end if
       k1 = k0 + 1
       do while (k1 <= k0 + m)                               ! modes k1 ... k2 have the same node
          n = w%node(k1)
          k2 = min(w%last(n), k0 + m)
          if (want_s) then
             call collect(k2 - k1 + 1, pt%npt, lda, 8, w%a(k1, 1), w%xr(k1), w%xi(k1), w%yr(k1), w%yi(k1), &
                  w%c(1, n))
             call collect(k2 - k1 + 1, pt%npt, lda, 8, w%a(k1, 1), w%zr(k1), w%zi(k1), w%zr(k1), w%zi(k1), &
                  w%c(5, n))
          end if
          if (want_all) then
             do j = 1, 9, 4
                call collect(k2 - k1 + 1, pt%npt, lda, 12, w%a(k1, 1), s(k1-k0, j), s(k1-k0, j+1), &
                     s(k1-k0, j+2), s(k1-k0, j+3), w%cw(j, n))
             end do
          end if
          k1 = k2 + 1
       end do
    end do
    if (want_s) w%c(2:6:2, 1:pt%nnode) = -w%c(2:6:2, 1:pt%nnode)     ! conjugated

  contains

    ! (z_J - conjg(z_E))/2 with z of the point of the current and of the field: what is left of the
    ! symmetric operator in the power, as a function of one mode (doc/symmetric_operator.md)
    subroutine both_halves
      real(r8) :: ze(nb, 6)
      integer :: i
      call gradz(w%gz, m, nb, kp, l, 1, z)
      call gradz(w%gz, m, nb, kp, l, -1, ze)
      do i = 1, 5, 2
         z(1:m, i) = 0.5_r8*(z(1:m, i) - ze(1:m, i))
         z(1:m, i+1) = 0.5_r8*(z(1:m, i+1) + ze(1:m, i+1))
      end do
    end subroutine both_halves

    ! s(:, 1:2) = x a b, s(:, 3:4) = y a c with complex b and c
    subroutine products(xr, xi, b, yr, yi, c, a, s)
      real(r8), intent(in), dimension(m) :: xr, xi, yr, yi, a
      real(r8), intent(in), dimension(nb, 2) :: b, c
      real(r8), intent(inout) :: s(nb, 4)
      real(r8) :: br, bi, cr, ci
      integer :: i
      !$omp simd private(br, bi, cr, ci)
      do i = 1, m
         br = a(i)*b(i, 1); bi = a(i)*b(i, 2)
         cr = a(i)*c(i, 1); ci = a(i)*c(i, 2)
         s(i, 1) = xr(i)*br - xi(i)*bi
         s(i, 2) = xr(i)*bi + xi(i)*br
         s(i, 3) = yr(i)*cr - yi(i)*ci
         s(i, 4) = yr(i)*ci + yi(i)*cr
      end do
    end subroutine products
  end subroutine mode_sums

  ! b, c, e, f in w%q, and the power and forces fx, fy integrated over u_perp.
  !   dper(u_perp) gpar(u_par): dfduper of a Maxwellian
  !   dfdup, dfdupar: derivatives of any other distribution
  !   wdot_all (if want_all): power of a Maxwellian fperp(u_perp) with all terms, see all_terms
  subroutine ql_point(md, sp, pt, w, dper, gpar, dfdup, dfdupar, wdot, fx, fy, want_all, fperp, wdot_all, &
       nresonant)
    type(modes_t), intent(in) :: md
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(inout) :: w
    real(r8), intent(in) :: dper(sp%nuper), gpar(sp%nupar)
    real(r8), intent(in) :: dfdup(sp%nuper, sp%nupar), dfdupar(sp%nuper, sp%nupar)
    real(r8), intent(out) :: wdot, fx, fy, wdot_all
    logical, intent(in) :: want_all
    real(r8), intent(in) :: fperp(sp%nuper)
    real(r8), intent(inout) :: nresonant
    real(r8), dimension(sp%nuper) :: v0r, v0i, v1r, v1i, dw, tr, ti
    real(r8), dimension(sp%nuper) :: w0r, w0i, w1r, w1i
    real(r8) :: v(12), a(maxpt)
    real(r8) :: nwcw, rr, rmax, up0, upi, f, p, g, h, beta, du, sp1, sm1, s0, rp, rm
    integer :: l, k, ir, nres, i, j, nu, npt, nn
    logical :: want

    nu = sp%nuper; npt = pt%npt; nn = pt%nnode
    du = (sp%upar(sp%nupar) - sp%upar(1))/(sp%nupar - 1)
    w%used = .false.; wdot = 0; fx = 0; fy = 0; wdot_all = 0
    dw = sp%weight
    if (sp%maxwellian) dw = sp%weight*dper

    call start_harmonics(md%nk, -sp%lmax, w)
    do l = -sp%lmax, sp%lmax
       sp1 = bessel_sign(l + 1, pt%sgnz); sm1 = bessel_sign(l - 1, pt%sgnz); s0 = bessel_sign(l, pt%sgnz)

       ! resonant modes
       if (l == -sp%lmax .or. broadening_gradient(sp, pt, 1) /= 0) then
          call parallel_index(md, sp, pt, w, l)
          rmax = 1.000001_r8*maxval(abs(w%npara(1:md%nk)))*maxval(abs(sp%upar))/pt%sqmut0
       end if
       nwcw = l*pt%wcw
       rr = 1 - nwcw
       nres = 0
       do k = 1, merge(md%nk, 0, abs(rr) <= rmax)
          rp = rr - w%npara(k)*sp%upar(sp%nupar)/pt%sqmut0
          rm = rr - w%npara(k)*sp%upar(1)/pt%sqmut0
          w%res(nres + 1) = k
          nres = nres + merge(1, 0, rp*rm <= 0)
          if (nres == md%nk) exit
       end do
       nresonant = nresonant + nres
       want = nres > 0 .or. want_all
       call mode_sums(md, sp, pt, w, l, l == -sp%lmax, want, want_all)
       if (.not. want) cycle

       ! sums S over all modes: v0 = S12 (J_l+1 and J_l-1), v1 = S3 (J_l)
       v0r = 0; v0i = 0; v1r = 0; v1i = 0
       call expand(nu, nn, 8, w%c(1, 1), sp1, w%jt(1, 1, abs(l + 1)), v0r, v0i)
       call expand(nu, nn, 8, w%c(3, 1), sm1, w%jt(1, 1, abs(l - 1)), v0r, v0i)
       call expand(nu, nn, 8, w%c(5, 1), s0, w%jt(1, 1, abs(l)), v1r, v1i)
       if (want_all) call all_terms(sp, pt, w, l, sp1, sm1, s0, fperp, v0r, v0i, v1r, v1i, wdot_all)
       if (nres == 0) cycle

       ! V = v0 + u_par v1
       v0r = v0r*sp%up; v0i = v0i*sp%up
       v1r = v1r*sq2; v1i = v1i*sq2

       w%ck(:, 1:nn) = 0
       if (sp%maxwellian) w%cw(:, 1:nn) = 0
       w0r = 0; w0i = 0; w1r = 0; w1i = 0

       do ir = 1, nres
          k = w%res(ir)
          a(1:npt) = w%a(k, 1:npt)
          up0 = pt%sqmut0/w%npara(k)*rr                      ! resonant u_par
          upi = 1/up0
          f = pi*pt%sqmut0/abs(w%npara(k))
          i = min(int((up0 - sp%upar(1))/du) + 1, sp%nupar)
          j = min(i, sp%nupar - 1)
          p = (up0 - sp%upar(j))/du
          h = f*sq2*up0
          if (.not. w%used(i)) then
             w%q(:, :, i) = 0
             w%used(i) = .true.
          end if

          ! conjugated sums with kx, ky for the forces
          v(1) = w%kx(k)*w%xr(k); v(2) = -w%kx(k)*w%xi(k)
          v(3) = w%kx(k)*w%yr(k); v(4) = -w%kx(k)*w%yi(k)
          v(5) = w%kx(k)*w%zr(k); v(6) = -w%kx(k)*w%zi(k)
          v(7) = w%ky(k)*w%xr(k); v(8) = -w%ky(k)*w%xi(k)
          v(9) = w%ky(k)*w%yr(k); v(10) = -w%ky(k)*w%yi(k)
          v(11) = w%ky(k)*w%zr(k); v(12) = -w%ky(k)*w%zi(k)
          call collect12(npt, a, v, w%ck(1, w%node(k)))

          if (sp%maxwellian) then
             ! sums of dfduper T f (for S11) and dfduper T f sqrt(2) u_par (for S31)
             g = gpar(j) + (gpar(j+1) - gpar(j))*p
             v(1) = g*f*w%xr(k); v(2) = g*f*w%xi(k)
             v(3) = g*f*w%yr(k); v(4) = g*f*w%yi(k)
             v(5) = g*h*w%zr(k); v(6) = g*h*w%zi(k)
             v(7) = g*h*w%xr(k); v(8) = g*h*w%xi(k)
             v(9) = g*h*w%yr(k); v(10) = g*h*w%yi(k)
             v(11) = g*h*sq2*up0*w%zr(k); v(12) = g*h*sq2*up0*w%zi(k)
             call collect12(npt, a, v, w%cw(1, w%node(k)))
             call bins(nu, npt, w%jt(1, w%node(k), abs(l+1)), w%jt(1, w%node(k), abs(l-1)), &
                  w%jt(1, w%node(k), abs(l)), a, sp%up, v0r, v0i, v1r, v1i, dw, up0, upi, nwcw, &
                  f*sp1*w%xr(k), f*sp1*w%xi(k), f*sm1*w%yr(k), f*sm1*w%yi(k), h*s0*w%zr(k), h*s0*w%zi(k), &
                  w%q(1, 1, i), beta, tr, ti)
             beta = beta*g
          else
             call bins(nu, npt, w%jt(1, w%node(k), abs(l+1)), w%jt(1, w%node(k), abs(l-1)), &
                  w%jt(1, w%node(k), abs(l)), a, sp%up, v0r, v0i, v1r, v1i, dw, up0, upi, nwcw, &
                  f*sp1*w%xr(k), f*sp1*w%xi(k), f*sm1*w%yr(k), f*sm1*w%yi(k), h*s0*w%zr(k), h*s0*w%zi(k), &
                  w%q(1, 1, i), beta, tr, ti)
             call general(nu, sp%weight, sp%up, dfdup(1, j), dfdup(1, j+1), dfdupar(1, j), dfdupar(1, j+1), &
                  p, nwcw, rr*upi, sq2*up0, tr, ti, v0r, v0i, v1r, v1i, up0, w0r, w0i, w1r, w1i, beta)
          end if
          wdot = wdot + beta
          fx = fx + w%kx(k)*beta
          fy = fy + w%ky(k)*beta
       end do

       if (sp%maxwellian) then
          call expand(nu, nn, 12, w%cw(1, 1), sp1, w%jt(1, 1, abs(l+1)), w0r, w0i)
          call expand(nu, nn, 12, w%cw(3, 1), sm1, w%jt(1, 1, abs(l-1)), w0r, w0i)
          call expand(nu, nn, 12, w%cw(7, 1), sp1, w%jt(1, 1, abs(l+1)), w1r, w1i)
          call expand(nu, nn, 12, w%cw(9, 1), sm1, w%jt(1, 1, abs(l-1)), w1r, w1i)
          w0r = w0r*sp%up; w0i = w0i*sp%up; w1r = w1r*sp%up; w1i = w1i*sp%up
          call expand(nu, nn, 12, w%cw(5, 1), s0, w%jt(1, 1, abs(l)), w0r, w0i)
          call expand(nu, nn, 12, w%cw(11, 1), s0, w%jt(1, 1, abs(l)), w1r, w1i)
       end if
       ! the other half of the forces: the products of the sums in w%ck with
       ! w0 = sum of dfduper f T, w1 = the same with sqrt(2) u_par
       w0r = dw*sp%up*w0r; w0i = dw*sp%up*w0i
       w1r = dw*w1r; w1i = dw*w1i
       call project(nu, nn, w%ck(1, 1), sp1, w%jt(1, 1, abs(l+1)), w0r, w0i, fx, fy)
       call project(nu, nn, w%ck(3, 1), sm1, w%jt(1, 1, abs(l-1)), w0r, w0i, fx, fy)
       call project(nu, nn, w%ck(5, 1), s0, w%jt(1, 1, abs(l)), w1r, w1i, fx, fy)
    end do
  end subroutine ql_point

  ! One resonant mode: adds b, c, e, f for all u_perp to its bin in u_par.
  !   T = u_perp (J+ x + J- y) + J0 z       (x, y, z include f and sqrt(2) u_par)
  !   b = Re(V T),  V = v0 + u_par v1
  !   e = b F,  c = e / sin(theta),  f = c F,  F = (nwcw - sin(theta)**2) / u_par
  ! sin(theta) = u_perp/u + 1e-8 and u = |u| + 1e-8 as before.
  subroutine bins(nu, npt, jp, jm, j0, a, up, v0r, v0i, v1r, v1i, dw, up0, upi, nwcw, &
       xr, xi, yr, yi, zr, zi, q, beta, tr, ti)
    integer, intent(in) :: nu, npt
    real(r8), intent(in), dimension(nu, npt) :: jp, jm, j0
    real(r8), intent(in) :: a(npt)
    real(r8), intent(in), dimension(nu) :: up, v0r, v0i, v1r, v1i, dw
    real(r8), intent(in) :: up0, upi, nwcw, xr, xi, yr, yi, zr, zi
    real(r8), intent(inout) :: q(nu, 4)
    real(r8), intent(out) :: beta, tr(nu), ti(nu)
    real(r8) :: p, m, z, u, w2, d, si, fac, b, e, c
    integer :: i, j

    if (npt == 3) then
       !$omp simd private(p, m, z)
       do i = 1, nu
          p = a(1)*jp(i, 1) + a(2)*jp(i, 2) + a(3)*jp(i, 3)
          m = a(1)*jm(i, 1) + a(2)*jm(i, 2) + a(3)*jm(i, 3)
          z = a(1)*j0(i, 1) + a(2)*j0(i, 2) + a(3)*j0(i, 3)
          tr(i) = up(i)*(p*xr + m*yr) + z*zr
          ti(i) = up(i)*(p*xi + m*yi) + z*zi
       end do
    else if (npt == 5) then                                  ! electrons with nzeta = 1
       !$omp simd private(p, m, z)
       do i = 1, nu
          p = a(1)*jp(i, 1) + a(2)*jp(i, 2) + a(3)*jp(i, 3) + a(4)*jp(i, 4) + a(5)*jp(i, 5)
          m = a(1)*jm(i, 1) + a(2)*jm(i, 2) + a(3)*jm(i, 3) + a(4)*jm(i, 4) + a(5)*jm(i, 5)
          z = a(1)*j0(i, 1) + a(2)*j0(i, 2) + a(3)*j0(i, 3) + a(4)*j0(i, 4) + a(5)*j0(i, 5)
          tr(i) = up(i)*(p*xr + m*yr) + z*zr
          ti(i) = up(i)*(p*xi + m*yi) + z*zi
       end do
    else
       tr = 0; ti = 0
       do j = 1, npt
          !$omp simd
          do i = 1, nu
             tr(i) = tr(i) + a(j)*(up(i)*(jp(i, j)*xr + jm(i, j)*yr) + j0(i, j)*zr)
             ti(i) = ti(i) + a(j)*(up(i)*(jp(i, j)*xi + jm(i, j)*yi) + j0(i, j)*zi)
          end do
       end do
    end if

    beta = 0
    !$omp simd private(u, w2, d, si, fac, b, e, c) reduction(+: beta)
    do i = 1, nu
       u = sqrt(up0*up0 + up(i)*up(i)) + 1e-8_r8
       w2 = up(i) + 1e-8_r8*u
       d = 1/(u*w2)
       si = w2*w2*d                                          ! sin(theta)
       fac = (nwcw - si*si)*upi
       b = (v0r(i) + up0*v1r(i))*tr(i) - (v0i(i) + up0*v1i(i))*ti(i)
       e = b*fac
       c = e*(u*u*d)
       q(i, 1) = q(i, 1) + b
       q(i, 2) = q(i, 2) + c
       q(i, 3) = q(i, 3) + e
       q(i, 4) = q(i, 4) + c*fac
       beta = beta + dw(i)*b
    end do
  end subroutine bins

  ! Power and force sums of one resonant mode with a general distribution
  subroutine general(nu, weight, up, d1, d2, g1, g2, p, nwcw, r, h, tr, ti, v0r, v0i, v1r, v1i, up0, &
       w0r, w0i, w1r, w1i, beta)
    integer, intent(in) :: nu
    real(r8), intent(in), dimension(nu) :: weight, up, d1, d2, g1, g2, tr, ti, v0r, v0i, v1r, v1i
    real(r8), intent(in) :: p, nwcw, r, h, up0
    real(r8), intent(inout), dimension(nu) :: w0r, w0i, w1r, w1i
    real(r8), intent(out) :: beta
    real(r8) :: u0, b
    integer :: i
    beta = 0
    !$omp simd private(u0, b) reduction(+: beta)
    do i = 1, nu
       u0 = nwcw*(d1(i) + (d2(i) - d1(i))*p) + r*up(i)*(g1(i) + (g2(i) - g1(i))*p)
       b = (v0r(i) + up0*v1r(i))*tr(i) - (v0i(i) + up0*v1i(i))*ti(i)
       beta = beta + weight(i)*u0*b
       w0r(i) = w0r(i) + u0*tr(i); w0i(i) = w0i(i) + u0*ti(i)
       w1r(i) = w1r(i) + h*u0*tr(i); w1i(i) = w1i(i) + h*u0*ti(i)
    end do
  end subroutine general

  ! Power of a Maxwellian with resonant and non-resonant terms for one harmonic, added to
  ! wdot: the imaginary part of the sum, integrated over u_perp. The sums with the Z
  ! functions are in w%cw, see mode_sums.
  subroutine all_terms(sp, pt, w, l, sp1, sm1, s0, fperp, s12r, s12i, s3r, s3i, wdot)
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(in) :: w
    integer, intent(in) :: l
    real(r8), intent(in) :: sp1, sm1, s0
    real(r8), intent(in), dimension(sp%nuper) :: fperp, s12r, s12i, s3r, s3i
    real(r8), intent(inout) :: wdot
    real(r8), parameter :: c = 2.99792458e8_r8
    real(r8), dimension(sp%nuper) :: t1r, t1i, t2r, t2i, t3r, t3i, t4r, t4i
    real(r8) :: u0, u
    integer :: k, nu, nn

    nu = sp%nuper; nn = pt%nnode
    u0 = c/(pt%alpha*pt%sqmut0)
    t1r = 0; t1i = 0; t2r = 0; t2i = 0; t3r = 0; t3i = 0; t4r = 0; t4i = 0
    call expand(nu, nn, 12, w%cw(1, 1), sp1, w%jt(1, 1, abs(l + 1)), t1r, t1i)
    call expand(nu, nn, 12, w%cw(3, 1), sm1, w%jt(1, 1, abs(l - 1)), t1r, t1i)
    call expand(nu, nn, 12, w%cw(5, 1), s0*sq2, w%jt(1, 1, abs(l)), t2r, t2i)
    call expand(nu, nn, 12, w%cw(7, 1), 2*s0, w%jt(1, 1, abs(l)), t4r, t4i)
    call expand(nu, nn, 12, w%cw(9, 1), sp1*sq2, w%jt(1, 1, abs(l + 1)), t3r, t3i)
    call expand(nu, nn, 12, w%cw(11, 1), sm1*sq2, w%jt(1, 1, abs(l - 1)), t3r, t3i)
    do k = 1, nu
       u = u0*sp%up(k)
       wdot = wdot + sp%weight(k)*fperp(k)*pt%sqmut0/u0*u*( &
            u**2*(s12r(k)*t1i(k) + s12i(k)*t1r(k)) + u*(s12r(k)*t2i(k) + s12i(k)*t2r(k)) &
            + u*(s3r(k)*t3i(k) + s3i(k)*t3r(k)) + s3r(k)*t4i(k) + s3i(k)*t4r(k))
    end do
  end subroutine all_terms

end module ql_kernel
