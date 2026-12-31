! Quasilinear coefficients and absorbed power at one grid point, for one species.
!
! The sums are those of the former QLSUM_MAXWELLIAN, QLSUM_NON_MAXWELLIAN and
! wdot_new_maxwellian_sum (Jaeger et al.), rearranged so that nothing is computed
! again for each u_perp:
!
!  - A Fourier mode k enters through J_l(k_perp u_perp), which is interpolated in
!    k_perp between a few nodes. The cell and the weights of a mode do not depend
!    on u_perp. So sums over all modes are first collected on the nodes ("collect")
!    and then multiplied by the table J_l(node, u_perp) for all u_perp.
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

  implicit none
  private
  public :: modes_t, species_t, point_t, work_t
  public :: set_modes, new_work, bessel_table, nodes_needed, set_point, ql_point

  real(r8), parameter :: pi = 3.141592653597932384_r8        ! (sic) as in the rest of the code
  real(r8), parameter :: sq2 = sqrt(2._r8)

  ! Fourier modes in one index, the wave field in rotating components
  type modes_t
     integer :: nk = 0, nkx = 0, nky = 0
     real(r8), allocatable :: kx(:), ky(:)
     complex(r8), allocatable :: ep(:), em(:), ez(:)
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

  type work_t
     real(r8), allocatable :: xr(:), xi(:), yr(:), yi(:), zr(:), zi(:)   ! fields with phases
     real(r8), allocatable :: br(:), bi(:), ir(:), ii(:)                 ! exp(i beta), its inverse
     real(r8), allocatable :: kpar(:), kperp(:), npara(:), t(:)
     real(r8), allocatable :: a(:, :)                                    ! interpolation weights
     integer, allocatable :: node(:), res(:)                             ! first node; resonant modes
     real(r8), allocatable :: jt(:, :, :)                                ! J_l(u_perp, node), l >= 0
     real(r8), allocatable :: c(:, :), ck(:, :), cw(:, :)                ! collected sums
     real(r8), allocatable :: q(:, :, :)                                 ! b, c, e, f (u_perp, 4, u_par)
     real(r8), allocatable :: z(:, :), g(:), zetar(:), zetai(:)
  end type work_t

  real(r8), parameter :: cells_per_unit = 8
  integer, parameter :: ndeg = 8, maxnode = 1200, maxpt = 8

contains

  subroutine set_modes(md, nkx, nky, kx, ky, ex, ey, ez)
    type(modes_t), intent(out) :: md
    integer, intent(in) :: nkx, nky
    real(r8), intent(in) :: kx(nkx), ky(nky)
    complex(r8), intent(in) :: ex(nkx, nky), ey(nkx, nky), ez(nkx, nky)
    complex(r8), parameter :: im = (0._r8, 1._r8)
    integer :: n, m, k
    md%nkx = nkx; md%nky = nky; md%nk = nkx*nky
    allocate(md%kx(md%nk), md%ky(md%nk), md%ep(md%nk), md%em(md%nk), md%ez(md%nk))
    do n = 1, nkx
       do m = 1, nky
          k = m + (n - 1)*nky
          md%kx(k) = kx(n); md%ky(k) = ky(m)
          md%ep(k) = sqrt(0.5_r8)*(ex(n, m) - im*ey(n, m))
          md%em(k) = sqrt(0.5_r8)*(ex(n, m) + im*ey(n, m))
          md%ez(k) = ez(n, m)
       end do
    end do
  end subroutine set_modes

  subroutine new_work(w, nk, sp, nnode)
    type(work_t), intent(out) :: w
    integer, intent(in) :: nk, nnode
    type(species_t), intent(in) :: sp
    allocate(w%xr(nk), w%xi(nk), w%yr(nk), w%yi(nk), w%zr(nk), w%zi(nk))
    allocate(w%br(nk), w%bi(nk), w%ir(nk), w%ii(nk), w%kpar(nk), w%kperp(nk), w%npara(nk), w%t(nk))
    allocate(w%a(maxpt, nk), w%node(nk), w%res(nk))
    allocate(w%jt(sp%nuper, nnode, 0:sp%lmax+1), w%c(8, nnode), w%ck(12, nnode), w%cw(12, nnode))
    allocate(w%q(sp%nuper, 4, sp%nupar))
    allocate(w%z(nk, 6), w%g(nk), w%zetar(nk), w%zetai(nk))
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
    real(r8) :: v(0:4*((sp%lmax + 5)/4) - 1), y, d
    integer :: i, k, n, ic, l, nl
    nl = size(v)
    do k = 1, nnode
       do i = 1, sp%nuper
          y = x(k)*sp%up(i)*cells_per_unit
          ic = int(y) + 1
          d = (y - (ic - 0.5_r8))/cells_per_unit
          !$omp simd
          do l = 0, nl - 1
             v(l) = sp%jtab(l, ndeg, ic)
          end do
          do n = ndeg - 1, 0, -1
             !$omp simd
             do l = 0, nl - 1
                v(l) = v(l)*d + sp%jtab(l, n, ic)
             end do
          end do
          do l = 0, sp%lmax + 1
             jt(i, k, l) = v(l)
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
    real(r8) :: kr, ke, r2, kmax, scale, x(maxnode), cr, ci, eps, s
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
       w%kpar(k) = pt%uzx*md%kx(k) + pt%uzy*md%ky(k) + pt%uzz*pt%kphi
       w%kperp(k) = sqrt(kr**2 + ke**2) + eps
       w%kperp(k) = max(w%kperp(k), 1e-8_r8)
       w%br(k) = kr/w%kperp(k)
       w%bi(k) = ke/w%kperp(k)
       r2 = max(w%br(k)**2 + w%bi(k)**2, 1e-200_r8)
       w%ir(k) = w%br(k)/r2
       w%ii(k) = -w%bi(k)/r2
       kmax = max(kmax, w%kperp(k))
    end do

    do n = 1, md%nkx
       do m = 1, md%nky
          k = m + (n - 1)*md%nky
          cr = real(cx(n))*real(cy(m)) - aimag(cx(n))*aimag(cy(m))
          ci = real(cx(n))*aimag(cy(m)) + aimag(cx(n))*real(cy(m))
          w%xr(k) = real(md%ep(k))*cr - aimag(md%ep(k))*ci
          w%xi(k) = real(md%ep(k))*ci + aimag(md%ep(k))*cr
          w%yr(k) = real(md%em(k))*cr - aimag(md%em(k))*ci
          w%yi(k) = real(md%em(k))*ci + aimag(md%em(k))*cr
          w%zr(k) = real(md%ez(k))*cr - aimag(md%ez(k))*ci
          w%zi(k) = real(md%ez(k))*ci + aimag(md%ez(k))*cr
       end do
    end do

    ! Nodes at |z| = 0 ... kmax*|zfac| for u_perp = 1. With zfac < 0 (electrons) the
    ! nodes used to start at the largest |z|. That matters because the interpolation
    ! is linear, not quadratic, in the first cell.
    call nodes_needed(sp%nzeta, kmax*abs(pt%zfac), pt%nnode, pt%npt)
    if (pt%nnode > min(maxnode, size(w%jt, 2))) error stop 'ql_kernel: k_perp*rho is too large for nzeta_wdot = 1'
    scale = (pt%nnode - 1)/kmax
    do i = 1, pt%nnode
       x(i) = kmax*abs(pt%zfac)*real(i - 1, r8)/(pt%nnode - 1)
    end do
    if (pt%npt == 3) then
       if (pt%sgnz < 0) x(1:pt%nnode) = x(pt%nnode:1:-1)
       !$omp simd private(s, i)
       do k = 1, md%nk
          s = w%kperp(k)*scale
          if (pt%sgnz < 0) s = (pt%nnode - 1) - s
          s = max(s, 0._r8)
          i = min(int(s), pt%nnode - 2)
          s = s - i
          ! quadratic with nodes i, i+1, i+2 (counted from 1); in the first cell linear
          w%node(k) = merge(i, 1, i > 0)
          w%a(1, k) = merge(0.5_r8*s*(s - 1), 1 - s, i > 0)
          w%a(2, k) = merge(1 - s*s, s, i > 0)
          w%a(3, k) = merge(0.5_r8*s*(s + 1), 0._r8, i > 0)
       end do
    else
       do k = 1, md%nk
          s = w%kperp(k)*scale
          i = max(0, min(nint(s) - pt%npt/2, pt%nnode - pt%npt))
          s = s - i
          w%node(k) = i + 1
          do j = 0, pt%npt - 1
             cr = 1
             do m = 0, pt%npt - 1
                if (m /= j) cr = cr*(s - m)/(j - m)
             end do
             w%a(j+1, k) = cr
          end do
       end do
    end if

    call bessel_nodes(sp, pt%nnode, size(w%jt, 2), x, w%jt)
  end subroutine set_point

  ! Parallel refractive index with the finite k_par correction
  subroutine parallel_index(md, sp, pt, w)
    type(modes_t), intent(in) :: md
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(inout) :: w
    real(r8), parameter :: c = 2.99792458e8_r8, y0 = 1.5_r8
    real(r8) :: kpar, sgn, g0, gam, y, fp, fm, eps
    integer :: k
    eps = merge(0._r8, 1e-8_r8, sp%nzeta == 1)
    g0 = abs(pt%omgc/(2*pt%alpha)*pt%gradb)
    if (sp%electron) g0 = 0
    !$omp simd private(kpar, sgn, gam, y, fp, fm)
    do k = 1, md%nk
       kpar = w%kpar(k)
       if (sp%upshift == 0) kpar = pt%uzz*pt%kphi
       if (sp%upshift == -1 .and. w%kperp(k) - eps > sp%xk_cutoff) kpar = pt%uzz*pt%kphi
       sgn = sign(1._r8, kpar)
       if (sp%upshift == -2 .and. abs(kpar) < sp%akprl_min) kpar = sp%akprl_min*sgn
       if (kpar == 0) kpar = 1e-6_r8
       gam = max(g0/kpar**2, 0.01_r8)
       fp = (sqrt(1 + 4*gam*y0) - 1)/(2*gam*y0)
       y = merge(y0, -y0, 1 - 4*gam*y0 >= 0)
       fm = (1 - sqrt(max(1 - 4*gam*y, 0._r8)))/(2*gam*y)
       if (sp%upshift /= 0) kpar = kpar/merge(fp, fm, sgn >= 0)
       w%npara(k) = kpar*c/sp%omega
    end do
  end subroutine parallel_index

  ! --- sums ---

  ! c(:, node) = c(:, node) + weight * v for the nodes of a mode
  subroutine collect(nc, npt, c, a, v)
    integer, intent(in) :: nc, npt
    real(r8), intent(inout) :: c(nc, npt)
    real(r8), intent(in) :: a(npt), v(nc)
    integer :: i, j
    do j = 1, npt
       !$omp simd
       do i = 1, nc
          c(i, j) = c(i, j) + a(j)*v(i)
       end do
    end do
  end subroutine collect

  ! s(:) = sum over nodes of c(ic, node) * J(:, node)
  subroutine expand(nu, nnode, nc, ic, c, sgn, jt, s)
    integer, intent(in) :: nu, nnode, nc, ic
    real(r8), intent(in) :: c(nc, nnode), sgn, jt(nu, nnode)
    real(r8), intent(inout) :: s(nu)
    real(r8) :: f
    integer :: i, j
    do j = 1, nnode
       f = sgn*c(ic, j)
       !$omp simd
       do i = 1, nu
          s(i) = s(i) + f*jt(i, j)
       end do
    end do
  end subroutine expand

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
    real(r8) :: pr, pi_, t, qr, qi
    integer :: k, i
    !$omp simd private(pr, pi_, t, qr, qi, i)
    do k = 1, nk
       pr = 1; pi_ = 0
       do i = 1, -l
          t = pr*w%ir(k) - pi_*w%ii(k); pi_ = pr*w%ii(k) + pi_*w%ir(k); pr = t
       end do
       qr = pr*w%br(k) - pi_*w%bi(k); qi = pr*w%bi(k) + pi_*w%br(k)
       t = w%xr(k)*qr - w%xi(k)*qi; w%xi(k) = w%xr(k)*qi + w%xi(k)*qr; w%xr(k) = t
       qr = pr*w%ir(k) - pi_*w%ii(k); qi = pr*w%ii(k) + pi_*w%ir(k)
       t = w%yr(k)*qr - w%yi(k)*qi; w%yi(k) = w%yr(k)*qi + w%yi(k)*qr; w%yr(k) = t
       t = w%zr(k)*pr - w%zi(k)*pi_; w%zi(k) = w%zr(k)*pi_ + w%zi(k)*pr; w%zr(k) = t
    end do
  end subroutine start_harmonics

  subroutine next_harmonic(nk, w)
    integer, intent(in) :: nk
    type(work_t), intent(inout) :: w
    real(r8) :: t
    integer :: k
    !$omp simd private(t)
    do k = 1, nk
       t = w%xr(k)*w%br(k) - w%xi(k)*w%bi(k); w%xi(k) = w%xr(k)*w%bi(k) + w%xi(k)*w%br(k); w%xr(k) = t
       t = w%yr(k)*w%br(k) - w%yi(k)*w%bi(k); w%yi(k) = w%yr(k)*w%bi(k) + w%yi(k)*w%br(k); w%yr(k) = t
       t = w%zr(k)*w%br(k) - w%zi(k)*w%bi(k); w%zi(k) = w%zr(k)*w%bi(k) + w%zi(k)*w%br(k); w%zr(k) = t
    end do
  end subroutine next_harmonic

  ! Sums over all modes on the nodes, conjugated: c(1:2) for J_l+1, c(3:4) J_l-1, c(5:6) J_l
  subroutine collect_all(nk, npt, nnode, w)
    integer, intent(in) :: nk, npt, nnode
    type(work_t), intent(inout) :: w
    real(r8) :: v(8)
    integer :: k
    w%c(:, 1:nnode) = 0
    v = 0
    do k = 1, nk
       v(1) = w%xr(k); v(2) = -w%xi(k)
       v(3) = w%yr(k); v(4) = -w%yi(k)
       v(5) = w%zr(k); v(6) = -w%zi(k)
       call collect(8, npt, w%c(1, w%node(k)), w%a(1, k), v)
    end do
  end subroutine collect_all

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
    real(r8) :: s(sp%nuper, 12), v(12)
    real(r8) :: nwcw, rr, up0, upi, f, p, g, h, beta, du, sp1, sm1, s0, rp, rm
    integer :: l, k, ir, nres, i, j, nu, npt

    call parallel_index(md, sp, pt, w)
    nu = sp%nuper; npt = pt%npt
    du = (sp%upar(sp%nupar) - sp%upar(1))/(sp%nupar - 1)
    w%q = 0; wdot = 0; fx = 0; fy = 0; wdot_all = 0
    dw = sp%weight
    if (sp%maxwellian) dw = sp%weight*dper

    call start_harmonics(md%nk, -sp%lmax, w)
    do l = -sp%lmax, sp%lmax
       if (l > -sp%lmax) call next_harmonic(md%nk, w)
       sp1 = bessel_sign(l + 1, pt%sgnz); sm1 = bessel_sign(l - 1, pt%sgnz); s0 = bessel_sign(l, pt%sgnz)

       ! resonant modes
       nwcw = l*pt%wcw
       rr = 1 - nwcw
       nres = 0
       do k = 1, md%nk
          rp = rr - w%npara(k)*sp%upar(sp%nupar)/pt%sqmut0
          rm = rr - w%npara(k)*sp%upar(1)/pt%sqmut0
          w%res(nres + 1) = k
          nres = nres + merge(1, 0, rp*rm <= 0)
          if (nres == md%nk) exit
       end do
       if (nres == 0 .and. .not. want_all) cycle
       nresonant = nresonant + nres

       ! sums S over all modes: v0 = S12 (J_l+1 and J_l-1), v1 = S3 (J_l)
       call collect_all(md%nk, npt, pt%nnode, w)
       v0r = 0; v0i = 0; v1r = 0; v1i = 0
       call expand(nu, pt%nnode, 8, 1, w%c, sp1, w%jt(1, 1, abs(l + 1)), v0r)
       call expand(nu, pt%nnode, 8, 2, w%c, sp1, w%jt(1, 1, abs(l + 1)), v0i)
       call expand(nu, pt%nnode, 8, 3, w%c, sm1, w%jt(1, 1, abs(l - 1)), v0r)
       call expand(nu, pt%nnode, 8, 4, w%c, sm1, w%jt(1, 1, abs(l - 1)), v0i)
       call expand(nu, pt%nnode, 8, 5, w%c, s0, w%jt(1, 1, abs(l)), v1r)
       call expand(nu, pt%nnode, 8, 6, w%c, s0, w%jt(1, 1, abs(l)), v1i)
       if (want_all) call all_terms(md, sp, pt, w, l, sp1, sm1, s0, fperp, v0r, v0i, v1r, v1i, wdot_all)
       if (nres == 0) cycle

       ! V = v0 + u_par v1
       v0r = v0r*sp%up; v0i = v0i*sp%up
       v1r = v1r*sq2; v1i = v1i*sq2

       w%ck(:, 1:pt%nnode) = 0
       if (sp%maxwellian) w%cw(:, 1:pt%nnode) = 0
       w0r = 0; w0i = 0; w1r = 0; w1i = 0

       do ir = 1, nres
          k = w%res(ir)
          up0 = pt%sqmut0/w%npara(k)*rr                      ! resonant u_par
          upi = 1/up0
          f = pi*pt%sqmut0/abs(w%npara(k))
          i = min(int((up0 - sp%upar(1))/du) + 1, sp%nupar)
          j = min(i, sp%nupar - 1)
          p = (up0 - sp%upar(j))/du
          h = f*sq2*up0

          ! conjugated sums with kx, ky for the forces
          v(1) = md%kx(k)*w%xr(k); v(2) = -md%kx(k)*w%xi(k)
          v(3) = md%kx(k)*w%yr(k); v(4) = -md%kx(k)*w%yi(k)
          v(5) = md%kx(k)*w%zr(k); v(6) = -md%kx(k)*w%zi(k)
          v(7) = md%ky(k)*w%xr(k); v(8) = -md%ky(k)*w%xi(k)
          v(9) = md%ky(k)*w%yr(k); v(10) = -md%ky(k)*w%yi(k)
          v(11) = md%ky(k)*w%zr(k); v(12) = -md%ky(k)*w%zi(k)
          call collect(12, npt, w%ck(1, w%node(k)), w%a(1, k), v)

          if (sp%maxwellian) then
             ! sums of dfduper T f (for S11) and dfduper T f sqrt(2) u_par (for S31)
             g = gpar(j) + (gpar(j+1) - gpar(j))*p
             v(1) = g*f*w%xr(k); v(2) = g*f*w%xi(k)
             v(3) = g*f*w%yr(k); v(4) = g*f*w%yi(k)
             v(5) = g*h*w%zr(k); v(6) = g*h*w%zi(k)
             v(7) = g*h*w%xr(k); v(8) = g*h*w%xi(k)
             v(9) = g*h*w%yr(k); v(10) = g*h*w%yi(k)
             v(11) = g*h*sq2*up0*w%zr(k); v(12) = g*h*sq2*up0*w%zi(k)
             call collect(12, npt, w%cw(1, w%node(k)), w%a(1, k), v)
             call bins(nu, npt, w%jt(1, w%node(k), abs(l+1)), w%jt(1, w%node(k), abs(l-1)), &
                  w%jt(1, w%node(k), abs(l)), w%a(1, k), sp%up, v0r, v0i, v1r, v1i, dw, up0, upi, nwcw, &
                  f*sp1*w%xr(k), f*sp1*w%xi(k), f*sm1*w%yr(k), f*sm1*w%yi(k), h*s0*w%zr(k), h*s0*w%zi(k), &
                  w%q(1, 1, i), beta, tr, ti)
             beta = beta*g
          else
             call bins(nu, npt, w%jt(1, w%node(k), abs(l+1)), w%jt(1, w%node(k), abs(l-1)), &
                  w%jt(1, w%node(k), abs(l)), w%a(1, k), sp%up, v0r, v0i, v1r, v1i, dw, up0, upi, nwcw, &
                  f*sp1*w%xr(k), f*sp1*w%xi(k), f*sm1*w%yr(k), f*sm1*w%yi(k), h*s0*w%zr(k), h*s0*w%zi(k), &
                  w%q(1, 1, i), beta, tr, ti)
             call general(nu, sp%weight, sp%up, dfdup(1, j), dfdup(1, j+1), dfdupar(1, j), dfdupar(1, j+1), &
                  p, nwcw, rr*upi, sq2*up0, tr, ti, v0r, v0i, v1r, v1i, up0, w0r, w0i, w1r, w1i, beta)
          end if
          wdot = wdot + beta
          fx = fx + md%kx(k)*beta
          fy = fy + md%ky(k)*beta
       end do

       ! the other half of the forces
       s = 0
       do i = 1, 12
          j = mod(i - 1, 6)/2                                ! 0: J_l+1, 1: J_l-1, 2: J_l
          if (j == 0) call expand(nu, pt%nnode, 12, i, w%ck, sp1, w%jt(1, 1, abs(l+1)), s(1, i))
          if (j == 1) call expand(nu, pt%nnode, 12, i, w%ck, sm1, w%jt(1, 1, abs(l-1)), s(1, i - 2))
          if (j == 2) call expand(nu, pt%nnode, 12, i, w%ck, s0, w%jt(1, 1, abs(l)), s(1, i))
       end do
       if (sp%maxwellian) then
          call expand(nu, pt%nnode, 12, 1, w%cw, sp1, w%jt(1, 1, abs(l+1)), w0r)
          call expand(nu, pt%nnode, 12, 2, w%cw, sp1, w%jt(1, 1, abs(l+1)), w0i)
          call expand(nu, pt%nnode, 12, 3, w%cw, sm1, w%jt(1, 1, abs(l-1)), w0r)
          call expand(nu, pt%nnode, 12, 4, w%cw, sm1, w%jt(1, 1, abs(l-1)), w0i)
          call expand(nu, pt%nnode, 12, 7, w%cw, sp1, w%jt(1, 1, abs(l+1)), w1r)
          call expand(nu, pt%nnode, 12, 8, w%cw, sp1, w%jt(1, 1, abs(l+1)), w1i)
          call expand(nu, pt%nnode, 12, 9, w%cw, sm1, w%jt(1, 1, abs(l-1)), w1r)
          call expand(nu, pt%nnode, 12, 10, w%cw, sm1, w%jt(1, 1, abs(l-1)), w1i)
          w0r = w0r*sp%up; w0i = w0i*sp%up; w1r = w1r*sp%up; w1i = w1i*sp%up
          call expand(nu, pt%nnode, 12, 5, w%cw, s0, w%jt(1, 1, abs(l)), w0r)
          call expand(nu, pt%nnode, 12, 6, w%cw, s0, w%jt(1, 1, abs(l)), w0i)
          call expand(nu, pt%nnode, 12, 11, w%cw, s0, w%jt(1, 1, abs(l)), w1r)
          call expand(nu, pt%nnode, 12, 12, w%cw, s0, w%jt(1, 1, abs(l)), w1i)
       end if
       ! here w0 = sum of dfduper f T, w1 = the same with sqrt(2) u_par
       do i = 1, nu
          fx = fx + dw(i)*(sp%up(i)*(s(i, 1)*w0r(i) - s(i, 2)*w0i(i)) + s(i, 5)*w1r(i) - s(i, 6)*w1i(i))
          fy = fy + dw(i)*(sp%up(i)*(s(i, 7)*w0r(i) - s(i, 8)*w0i(i)) + s(i, 11)*w1r(i) - s(i, 12)*w1i(i))
       end do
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
  ! wdot: the imaginary part of the sum, integrated over u_perp.
  subroutine all_terms(md, sp, pt, w, l, sp1, sm1, s0, fperp, s12r, s12i, s3r, s3i, wdot)
    type(modes_t), intent(in) :: md
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(inout) :: w
    integer, intent(in) :: l
    real(r8), intent(in) :: sp1, sm1, s0
    real(r8), intent(in), dimension(sp%nuper) :: fperp, s12r, s12i, s3r, s3i
    real(r8), intent(inout) :: wdot
    real(r8), parameter :: c = 2.99792458e8_r8
    real(r8), dimension(sp%nuper) :: t1r, t1i, t2r, t2i, t3r, t3i, t4r, t4i
    real(r8) :: v(12), g0, u0, u, kpar, n, wr, wi
    integer :: k, nu, npt, nn

    nu = sp%nuper; npt = pt%npt; nn = pt%nnode
    u0 = c/(pt%alpha*pt%sqmut0)

    g0 = abs(l*pt%omgc/(2*pt%alpha)*pt%gradb)
    wr = (real(pt%omgrfc) - l*pt%omgc)/pt%alpha
    wi = aimag(pt%omgrfc)/pt%alpha
    !$omp simd private(kpar)
    do k = 1, md%nk
       kpar = w%kpar(k)
       kpar = merge(1e-6_r8, kpar, kpar == 0)
       w%t(k) = kpar
       w%zetar(k) = wr/kpar
       w%zetai(k) = wi/kpar
       w%g(k) = merge(0._r8, max(g0/kpar**2, 0.01_r8), sp%electron)
    end do
    call z_approx_vec(md%nk, wi /= 0, w%t, w%zetar, w%zetai, w%g, w%z(1, 1), w%z(1, 2), w%z(1, 3), &
         w%z(1, 4), w%z(1, 5), w%z(1, 6))

    w%cw(:, 1:nn) = 0
    do k = 1, md%nk
       n = sp%omega/(w%t(k)*c)                            ! 1/n_par
       v(1) = n*(w%xr(k)*w%z(k, 1) - w%xi(k)*w%z(k, 2)); v(2) = n*(w%xr(k)*w%z(k, 2) + w%xi(k)*w%z(k, 1))
       v(3) = n*(w%yr(k)*w%z(k, 1) - w%yi(k)*w%z(k, 2)); v(4) = n*(w%yr(k)*w%z(k, 2) + w%yi(k)*w%z(k, 1))
       v(5) = n*(w%zr(k)*w%z(k, 3) - w%zi(k)*w%z(k, 4)); v(6) = n*(w%zr(k)*w%z(k, 4) + w%zi(k)*w%z(k, 3))
       v(7) = n*(w%xr(k)*w%z(k, 3) - w%xi(k)*w%z(k, 4)); v(8) = n*(w%xr(k)*w%z(k, 4) + w%xi(k)*w%z(k, 3))
       v(9) = n*(w%yr(k)*w%z(k, 3) - w%yi(k)*w%z(k, 4)); v(10) = n*(w%yr(k)*w%z(k, 4) + w%yi(k)*w%z(k, 3))
       v(11) = n*(w%zr(k)*w%z(k, 5) - w%zi(k)*w%z(k, 6)); v(12) = n*(w%zr(k)*w%z(k, 6) + w%zi(k)*w%z(k, 5))
       call collect(12, npt, w%cw(1, w%node(k)), w%a(1, k), v)
    end do
    t1r = 0; t1i = 0; t2r = 0; t2i = 0; t3r = 0; t3i = 0; t4r = 0; t4i = 0
    call expand(nu, nn, 12, 1, w%cw, sp1, w%jt(1, 1, abs(l + 1)), t1r)
    call expand(nu, nn, 12, 2, w%cw, sp1, w%jt(1, 1, abs(l + 1)), t1i)
    call expand(nu, nn, 12, 3, w%cw, sm1, w%jt(1, 1, abs(l - 1)), t1r)
    call expand(nu, nn, 12, 4, w%cw, sm1, w%jt(1, 1, abs(l - 1)), t1i)
    call expand(nu, nn, 12, 5, w%cw, s0*sq2, w%jt(1, 1, abs(l)), t2r)
    call expand(nu, nn, 12, 6, w%cw, s0*sq2, w%jt(1, 1, abs(l)), t2i)
    call expand(nu, nn, 12, 7, w%cw, sp1*sq2, w%jt(1, 1, abs(l + 1)), t3r)
    call expand(nu, nn, 12, 8, w%cw, sp1*sq2, w%jt(1, 1, abs(l + 1)), t3i)
    call expand(nu, nn, 12, 9, w%cw, sm1*sq2, w%jt(1, 1, abs(l - 1)), t3r)
    call expand(nu, nn, 12, 10, w%cw, sm1*sq2, w%jt(1, 1, abs(l - 1)), t3i)
    call expand(nu, nn, 12, 11, w%cw, 2*s0, w%jt(1, 1, abs(l)), t4r)
    call expand(nu, nn, 12, 12, w%cw, 2*s0, w%jt(1, 1, abs(l)), t4i)
    do k = 1, nu
       u = u0*sp%up(k)
       wdot = wdot + sp%weight(k)*fperp(k)*pt%sqmut0/u0*u*( &
            u**2*(s12r(k)*t1i(k) + s12i(k)*t1r(k)) + u*(s12r(k)*t2i(k) + s12i(k)*t2r(k)) &
            + u*(s3r(k)*t3i(k) + s3i(k)*t3r(k)) + s3r(k)*t4i(k) + s3i(k)*t4r(k))
    end do
  end subroutine all_terms

end module ql_kernel
