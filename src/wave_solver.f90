! Wave equation: matrix, solution and plasma currents.
!
! The unknowns are the electric field at the grid points inside the plasma. The equations
! are those of the Fourier collocation method,
!
!   sum over modes k of  D(p, k) exp(i k.r_p) E_k = source(p)    for each point p,
!
! with D from sigma_kernel.f90. The modes and the grid points are a complete Fourier
! pair, E_k = 1/N sum over q of E(q) exp(-i k.r_q), so that exactly
!
!   sum over q of  A(p, q) E(q) = source(p),   A(p, q) = 1/N sum over k of
!                                                        D(p, k) exp(i k.(r_p - r_q)).
!
! For each p this is one 2D FFT. Points where E = 0 (outside of the plasma or at the
! wall) drop out, which makes the matrix much smaller than in Fourier space.
!
! The transpose of A is stored: the equations of a point are then contiguous in memory
! and belong to one process column. One process solves with LAPACK (threaded), several
! with ScaLAPACK.
!
! Species that the kernels do not know (old = .true.) are added by the caller, who has to
! provide sigma for all modes at a point. For this the matrix is filled in batches.
!
! Compiled without SAVEd locals, because of the threads.

module wave_solver

  use, intrinsic :: iso_fortran_env, only: r8 => real64
  use sigma_kernel
  use dist_kernel
  use fft_mod
  use lu_mod
  use prof_mod
  use mpi

  implicit none
  private
  public :: default_threads, wave_setup, wave_point, wave_species, wave_dist, wave_table
  public :: wave_alloc, wave_batch, wave_fill, wave_solve
  public :: wave_operator, wave_currents, wave_add_current, wave_field
  public :: wave_my_points, wave_kz_range

  integer, parameter, public :: nspecies = 7                 ! 0: electrons ... 7: slowing-down ions

  type(options_t), public :: opt
  logical, public :: old(0:nspecies) = .false.
  integer, public :: nmodes = 0, npoints = 0                 ! Fourier modes, grid points
  integer, allocatable, public :: mode_n(:), mode_m(:)       ! mode numbers, in the order used here
  integer, public :: nfree = 0                               ! grid points where E is not zero
  real(r8), public :: rcond, anorm                           ! condition of the reduced matrix

  type(species_t) :: sp(0:nspecies)
  type(ztable_t) :: ztab
  logical :: on(0:nspecies) = .false.
  logical :: cql(0:nspecies) = .false.                       ! distribution from CQL3D ...
  logical :: dist(0:nspecies) = .false.                      ! ... and in dist_kernel, not old
  type(dist_t) :: df(0:nspecies)
  integer :: nx, ny                                          ! grid; point ip = (i-1)*ny + j
  real(r8) :: kmax
  real(r8), allocatable :: kx(:), ky(:)
  complex(r8), allocatable :: phx(:, :), phy(:, :)           ! exp(i kx x), exp(i ky y): (mode, grid point)
  type(geometry_t), allocatable :: geom(:)
  complex(r8), allocatable :: curl(:, :, :, :)
  logical, allocatable :: inside(:), free(:)                 ! in the plasma; E is unknown
  type(plan_t) :: planx, plany
  complex(r8), parameter :: zero = 0, one = 1

  type eq_work_t
     real(r8), allocatable, dimension(:, :, :) :: dr, di
     real(r8), allocatable, dimension(:) :: w1, w2, xr, xi
     integer, allocatable :: idx(:), all(:)
     type(dist_point_t) :: dp(0:nspecies)
  end type eq_work_t

  ! matrix
  integer, parameter :: nbp = 32                             ! points per block of the matrix
  integer :: nprow, npcol, myrow, mycol, icontxt, comm_col, comm_row
  integer :: nunk, nloc, nrl, ncl, nbatch                    ! unknowns, my points, local size
  integer, allocatable :: ifree(:), iloc(:)                  ! free points, those of my process column
  integer, allocatable :: rowperm(:), rowcnt(:)              ! rows sorted by process row
  complex(r8), allocatable :: a(:, :)                        ! transposed matrix
  real(r8), allocatable :: rowscale(:, :)

contains

  ! One thread per rank, unless OMP_NUM_THREADS is set: with one per core in every rank,
  ! runs with several ranks would be very slow
  subroutine default_threads
    !$ use omp_lib
    integer :: ierr
    call get_environment_variable('OMP_NUM_THREADS', status=ierr)
    if (ierr == 1) then
       !$ call omp_set_num_threads(1)
    end if
  end subroutine default_threads

  ! --- setup ---

  subroutine wave_setup(nx0, ny0, n1, n2, m1, m2, nk1, nk2, mk1, mk2, xkx, xky, xp, yp)
    integer, intent(in) :: nx0, ny0, n1, n2, m1, m2, nk1, nk2, mk1, mk2
    real(r8), intent(in) :: xkx(nk1:nk2), xky(mk1:mk2), xp(nx0), yp(ny0)
    integer :: i, j, n, m, k, ierr
    if (n2 - n1 + 1 /= nx0 .or. m2 - m1 + 1 /= ny0) then
       write(*, *) 'wave_solver: the numbers of modes and grid points have to be the same'
       call mpi_abort(mpi_comm_world, 1, ierr)
    end if
    nx = nx0; ny = ny0; npoints = nx*ny; nmodes = nx*ny
    if (allocated(kx)) deallocate(kx, ky, mode_n, mode_m, phx, phy, geom, curl, inside, free)
    allocate(kx(nmodes), ky(nmodes), mode_n(nmodes), mode_m(nmodes), phx(nx, nx), phy(ny, ny), &
         geom(npoints), curl(6, 3, 3, npoints), inside(npoints), free(npoints))
    do n = n1, n2                                            ! order of the FFT
       do m = m1, m2
          k = 1 + modulo(m, ny) + ny*modulo(n, nx)
          mode_n(k) = n; mode_m(k) = m; kx(k) = xkx(n); ky(k) = xky(m)
       end do
       do i = 1, nx
          phx(1 + modulo(n, nx), i) = exp(cmplx(0._r8, xkx(n)*xp(i), r8))
       end do
    end do
    do m = m1, m2
       do j = 1, ny
          phy(1 + modulo(m, ny), j) = exp(cmplx(0._r8, xky(m)*yp(j), r8))
       end do
    end do
    kmax = sqrt(maxval(kx**2) + maxval(ky**2))
    call fft_plan(planx, nx)
    call fft_plan(plany, ny)
    on = .false.; old = .false.; dist = .false.
  end subroutine wave_setup

  ! Grid point (i, j). u: rotation from (x, y, phi) to (alpha, beta, b), du: its derivatives
  ! d/dx, d/dy, d2/dx2, d2/dy2, d2/dxdy. gradb: grad_par(B)/B, dk: b.grad(b)
  subroutine wave_point(i, j, u, du, r, kphi, gradb, dk, in_plasma, is_free)
    integer, intent(in) :: i, j
    real(r8), intent(in) :: u(3, 3), du(3, 3, 5), r, kphi, gradb, dk(3)
    logical, intent(in) :: in_plasma, is_free
    complex(r8), parameter :: zi = (0._r8, 1._r8)
    real(r8) :: ux, uy, uz, k0, p
    integer :: ip, c
    ip = (i-1)*ny + j
    inside(ip) = in_plasma; free(ip) = is_free
    geom(ip)%u = u; geom(ip)%kphi = kphi; geom(ip)%gradb = gradb; geom(ip)%dk = dk
    k0 = opt%k0; p = kphi/k0
    do c = 1, 3
       ux = u(c, 1); uy = u(c, 2); uz = u(c, 3)
       associate(cx => curl(:, c, 1, ip), cy => curl(:, c, 2, ip), cz => curl(:, c, 3, ip), &
            dx => du(c, :, 1), dy => du(c, :, 2), dxx => du(c, :, 3), dyy => du(c, :, 4), dxy => du(c, :, 5))
         ! coefficients of 1, kx, ky, kx**2, ky**2, kx ky
         cx(1) = ux*(1 - p**2) - zi*p/k0*(uz/r + dx(3)) + (dyy(1) - dxy(2))/k0**2
         cx(2) = (p*uz - zi/k0*dy(2))/k0
         cx(3) = -zi/k0**2*(dx(2) - 2*dy(1))
         cx(4) = 0
         cx(5) = -ux/k0**2
         cx(6) = uy/k0**2
         cy(1) = uy*(1 - p**2) - zi*p/k0*dy(3) + (dxx(2) - dxy(1) - dy(1)/r + dx(2)/r)/k0**2
         cy(2) = -zi/k0**2*(dy(1) - uy/r - 2*dx(2))
         cy(3) = (p*uz - zi/k0*(dx(1) + ux/r))/k0
         cy(4) = -uy/k0**2
         cy(5) = 0
         cy(6) = ux/k0**2
         cz(1) = uz - zi*p/k0*(dy(2) + dx(1) - ux/r) - (uz/r - dx(3))/(k0**2*r) + (dxx(3) + dyy(3))/k0**2
         cz(2) = (p*ux + zi/k0*(uz/r + 2*dx(3)))/k0
         cz(3) = (p*uy + 2*zi/k0*dy(3))/k0
         cz(4) = -uz/k0**2
         cz(5) = -uz/k0**2
         cz(6) = 0
       end associate
    end do
  end subroutine wave_point

  ! Species is (0: electrons). Profiles at all grid points.
  subroutine wave_species(is, lmax, xm, q, xkt, omgc, omgp2, nu, nu_density, use_table, is_old, is_cql)
    integer, intent(in) :: is, lmax
    real(r8), intent(in) :: xm, q
    real(r8), intent(in), dimension(npoints) :: xkt, omgc, omgp2, nu, nu_density
    logical, intent(in) :: use_table, is_old, is_cql
    real(r8) :: xmax
    integer :: ip
    on(is) = .true.; old(is) = is_old; cql(is) = is_cql
    sp(is)%lmax = lmax; sp(is)%electron = is == 0; sp(is)%use_table = use_table; sp(is)%q = q
    sp(is)%alpha = sqrt(2*xkt/xm); sp(is)%omgc = omgc; sp(is)%omgp2 = omgp2
    sp(is)%nu = nu; sp(is)%nu_density = nu_density
    if (is_old .or. is_cql .and. is > 0) return
    xmax = 0
    do ip = 1, npoints
       if (inside(ip)) xmax = max(xmax, abs(sp(is)%alpha(ip)/omgc(ip))*sqrt((kmax**2 + geom(ip)%kphi**2) &
            *sum(geom(ip)%u(1:2, :)**2)))
    end do
    ! the density fluctuation of the electrons is always that of a hot plasma
    if (is == 0 .or. .not. opt%cold) call make_bessel_table(sp(is)%b, lmax, xmax)
  end subroutine wave_species

  ! Distribution of species is from CQL3D (see dist_kernel), after wave_species with is_cql.
  ! xn, rho, bratio (B on the midplane over B) at all grid points.
  subroutine wave_dist(is, nuper, nupar, npsi, nkperp, kperp_max, xm, vc, uper, upar, rhoa, fper, fpar, &
       rho, xn, bratio)
    integer, intent(in) :: is, nuper, nupar, npsi, nkperp
    real(r8), intent(in) :: kperp_max, xm, vc, uper(nuper), upar(nupar), rhoa(npsi)
    real(r8), intent(in), dimension(nuper, nupar, npsi) :: fper, fpar
    real(r8), intent(in), dimension(npoints) :: rho, xn, bratio
    dist(is) = .true.
    df(is)%nuper = nuper; df(is)%nupar = nupar; df(is)%npsi = npsi; df(is)%nkperp = nkperp
    df(is)%lmax = sp(is)%lmax; df(is)%electron = is == 0
    df(is)%dk = kperp_max/nkperp; df(is)%xm = xm; df(is)%q = sp(is)%q; df(is)%vc = vc
    df(is)%uper = uper; df(is)%upar = upar; df(is)%rhoa = rhoa; df(is)%fper = fper; df(is)%fpar = fpar
    df(is)%rho = rho; df(is)%xn = xn; df(is)%bratio = bratio; df(is)%omgc = sp(is)%omgc
  end subroutine wave_dist

  ! Tables of the species with a distribution at point ip
  subroutine dist_tables(ip, first, dp)
    integer, intent(in) :: ip, first
    type(dist_point_t), intent(inout) :: dp(0:nspecies)
    real(r8) :: kp
    integer :: is
    kp = sqrt(kmax**2 + geom(ip)%kphi**2)*(1 + 1e-9_r8)      ! no k_perp is larger
    do is = first, nspecies
       if (dist(is)) call dist_point(df(is), ip, opt%omega, geom(ip)%kphi, kp, dp(is))
    end do
  end subroutine dist_tables

  ! k_par of an ion species with a distribution: broadened as for l = 1
  subroutine dist_kz(is, ip, n, md)
    integer, intent(in) :: is, ip, n
    type(modes_t), intent(inout) :: md
    if (is > 0 .and. opt%upshift /= 0) &
         call effective_kz(n, md, abs(sp(is)%omgc(ip)/(2*sp(is)%alpha(ip))*geom(ip)%gradb), 0.01_r8)
  end subroutine dist_kz

  subroutine wave_table(n, m, x, y, ld, z0, z1, z2)
    integer, intent(in) :: n, m, ld
    real(r8), intent(in) :: x(n), y(m)
    complex(r8), intent(in), dimension(ld, m) :: z0, z1, z2
    call make_ztable(ztab, n, m, x, y, ld, z0, z1, z2)
  end subroutine wave_table

  ! --- matrix ---

  ! D(k, c, x) of the modes ks at grid point ip. sg: sigma of the old species
  subroutine wave_operator(ip, nk, ks, sg, dr, di)
    integer, intent(in) :: ip, nk, ks(nk)
    complex(r8), intent(in) :: sg(:, :)                      ! (nk, 9), or of size zero
    real(r8), intent(out), dimension(nk, 3, 3) :: dr, di
    type(dist_point_t) :: dp(0:nspecies)
    call operator_at(ip, nk, ks, sg, dr, di, dp)
  end subroutine wave_operator

  subroutine operator_at(ip, nk, ks, sg, dr, di, dp)
    integer, intent(in) :: ip, nk, ks(nk)
    complex(r8), intent(in) :: sg(:, :)
    real(r8), intent(out), dimension(nk, 3, 3) :: dr, di
    type(dist_point_t), intent(inout) :: dp(0:nspecies)      ! work space
    type(modes_t) :: md
    real(r8) :: s(nblock, 0:11), sgb(nblock, 18), x(nblock), y(nblock)
    logical :: has_sg
    integer :: k1, n, is, c
    has_sg = size(sg) > 0
    call dist_tables(ip, 0, dp)
    do k1 = 0, nk - 1, nblock
       n = min(nblock, nk - k1)
       x(1:n) = kx(ks(k1+1:k1+n)); y(1:n) = ky(ks(k1+1:k1+n))
       call mode_geometry(n, x, y, geom(ip), opt, md)
       s = 0
       do is = 0, nspecies
          if (.not. on(is)) cycle
          ! (sic) The old routine for CQL3D distributions overwrites k_par, so that the ion
          ! species after it get its broadened value. Only here, not in the currents.
          if (cql(is)) call dist_kz(is, ip, n, md)
          if (dist(is)) then
             call dist_sums(n, md, opt, df(is), dp(is), s)
          else if (.not. old(is)) then
             call species_sums(n, md, geom(ip), opt, sp(is), ztab, ip, s)
          end if
       end do
       if (has_sg) then
          do c = 1, 9
             sgb(1:n, 2*c-1) = real(sg(k1+1:k1+n, c)); sgb(1:n, 2*c) = aimag(sg(k1+1:k1+n, c))
          end do
       end if
       call dispersion_block(n, md, x, y, s, has_sg, sgb, opt%omega, geom(ip)%u, curl(1, 1, 1, ip), &
            nk, dr(k1+1, 1, 1), di(k1+1, 1, 1))
    end do
  end subroutine operator_at

  subroutine wave_alloc(ictxt, npr, npc, myr, myc, batches)
    integer, intent(in) :: ictxt, npr, npc, myr, myc
    integer, intent(out) :: batches
    integer :: ip, k, r, n, ierr
    integer, external :: numroc
    icontxt = ictxt; nprow = npr; npcol = npc; myrow = myr; mycol = myc
    if (nprow*npcol > 1) then
       call mpi_comm_split(mpi_comm_world, mycol, myrow, comm_col, ierr)
       call mpi_comm_split(mpi_comm_world, myrow, mycol, comm_row, ierr)
    end if
    nfree = count(free)
    nunk = 3*nfree
    ifree = pack([(ip, ip = 1, npoints)], free)
    iloc = pack([(k, k = 1, nfree)], [(mod((k-1)/nbp, npcol) == mycol, k = 1, nfree)])
    nloc = size(iloc)
    if (allocated(rowperm)) deallocate(rowperm, rowcnt, rowscale)
    allocate(rowperm(nfree), rowcnt(0:nprow-1), rowscale(3, nfree))
    rowscale = 0
    n = 0
    do r = 0, nprow - 1
       rowcnt(r) = 0
       do k = 1, nfree
          if (mod((k-1)/nbp, nprow) /= r) cycle
          n = n + 1
          rowperm(n) = ifree(k); rowcnt(r) = rowcnt(r) + 1
       end do
    end do
    nrl = max(1, 3*rowcnt(myrow)); ncl = 3*nloc
    if (nrl /= max(1, numroc(nunk, 3*nbp, myrow, 0, nprow)) .or. ncl /= numroc(nunk, 3*nbp, mycol, 0, npcol)) &
         stop 'wave_solver: wrong size of the local matrix'
    allocate(a(nrl, max(1, ncl)))
    ! several process rows: send buffers of an eighth of the matrix.
    ! old species: up to 64 points at a time, each with sigma for all modes
    nbatch = 1
    if (nprow > 1) nbatch = 8
    if (any(on .and. old)) nbatch = max(nbatch, (nfree/npcol + 64*nprow - 1)/(64*nprow))
    if (nbatch == 0) nbatch = 1
    batches = nbatch
  end subroutine wave_alloc

  ! Batch ib is made of my points iloc(l0+1:l1). Process row r computes the points
  ! l0 + 1 + r, l0 + 1 + r + nprow, ...
  subroutine batch_range(ib, l0, l1)
    integer, intent(in) :: ib
    integer, intent(out) :: l0, l1
    integer :: n
    n = (nloc + nbatch - 1)/nbatch
    l0 = min(nloc, (ib-1)*n); l1 = min(nloc, ib*n)
  end subroutine batch_range

  ! Grid points that this process computes in batch ib
  subroutine wave_batch(ib, ips)
    integer, intent(in) :: ib
    integer, allocatable, intent(out) :: ips(:)
    integer :: l0, l1, l
    call batch_range(ib, l0, l1)
    ips = [(ifree(iloc(l)), l = l0 + 1 + myrow, l1, nprow)]
  end subroutine wave_batch

  subroutine wave_fill(ib, sg)
    integer, intent(in) :: ib
    complex(r8), intent(in) :: sg(:, :, :)                   ! (modes, 9, points of the batch), or size zero
    integer :: l0, l1, mine, l, lc, r, k, ierr, nc, x
    integer, dimension(0:nprow-1) :: scount, rcount, sdisp, rdisp, npt
    complex(r8), allocatable :: sbuf(:), rbuf(:), eq(:, :)
    type(eq_work_t) :: w
    call batch_range(ib, l0, l1)
    mine = (l1 - l0 - 1 - myrow + nprow)/nprow
    if (l1 - l0 <= myrow) mine = 0
    if (nprow == 1) then
       !$omp parallel private(lc, w)
       call new_eq_work(w)
       !$omp do schedule(dynamic, 4)
       do l = 1, mine
          lc = l0 + l
          call equations(iloc(lc), sigma_of(l), a(1, 3*lc-2), w)
       end do
       !$omp end parallel
       return
    end if

    ! each process computes whole equations, then sends the parts to the process rows
    do r = 0, nprow - 1
       npt(r) = max(0, (l1 - l0 - 1 - r + nprow)/nprow)
       if (l1 - l0 <= r) npt(r) = 0
       scount(r) = 9*rowcnt(r)*mine
       rcount(r) = 9*rowcnt(myrow)*npt(r)
    end do
    sdisp(0) = 0; rdisp(0) = 0
    do r = 1, nprow - 1
       sdisp(r) = sdisp(r-1) + scount(r-1); rdisp(r) = rdisp(r-1) + rcount(r-1)
    end do
    allocate(sbuf(max(1, sum(scount))), rbuf(max(1, sum(rcount))))
    !$omp parallel private(lc, r, k, nc, x, w, eq)
    call new_eq_work(w)
    allocate(eq(nunk, 3))
    !$omp do schedule(dynamic, 4)
    do l = 1, mine
       lc = l0 + (l-1)*nprow + myrow + 1
       call equations(iloc(lc), sigma_of(l), eq, w)
       k = 0
       do r = 0, nprow - 1
          nc = 3*rowcnt(r)
          do x = 1, 3
             sbuf(sdisp(r) + (3*(l-1) + x-1)*nc + 1 : sdisp(r) + (3*(l-1) + x)*nc) = eq(k+1:k+nc, x)
          end do
          k = k + nc
       end do
    end do
    !$omp end parallel
    call profstart('matrix fill: exchange')
    call mpi_alltoallv(sbuf, scount, sdisp, mpi_double_complex, rbuf, rcount, rdisp, mpi_double_complex, &
         comm_col, ierr)
    nc = 3*rowcnt(myrow)
    !$omp parallel do schedule(static) private(r, l, x)
    do lc = l0 + 1, l1
       r = mod(lc - l0 - 1, nprow); l = (lc - l0 - 1)/nprow
       do x = 1, 3
          a(1:nc, 3*(lc-1)+x) = rbuf(rdisp(r) + (3*l + x-1)*nc + 1 : rdisp(r) + (3*l + x)*nc)
       end do
    end do
    call profend('matrix fill: exchange')

  contains

    pure function sigma_of(l) result(s)
      integer, intent(in) :: l
      complex(r8), allocatable :: s(:, :)
      if (size(sg) > 0) then
         s = sg(:, :, l)
      else
         allocate(s(0, 0))
      end if
    end function sigma_of

  end subroutine wave_fill

  subroutine new_eq_work(w)
    type(eq_work_t), intent(out) :: w
    integer :: l
    allocate(w%dr(nmodes, 3, 3), w%di(nmodes, 3, 3), w%w1(nmodes), w%w2(nmodes), w%xr(nmodes), &
         w%xi(nmodes), w%idx(nfree))
    w%all = [(l, l = 1, nmodes)]
  end subroutine new_eq_work

  ! The three equations of free point k, in the order of rowperm and scaled to norm 1
  subroutine equations(k, sg, eq, w)
    integer, intent(in) :: k
    complex(r8), intent(in) :: sg(:, :)
    complex(r8), intent(out) :: eq(nunk, 3)
    type(eq_work_t), intent(inout) :: w
    real(r8) :: f, norm2
    integer :: ip, i, j, q, c, x, l
    ip = ifree(k)
    call operator_at(ip, nmodes, w%all, sg, w%dr, w%di, w%dp)
    i = (ip-1)/ny; j = mod(ip-1, ny)
    do q = 1, nfree                                          ! place of r_q - r_p in the FFT
       l = rowperm(q) - 1
       w%idx(q) = 1 + modulo(l/ny - i, nx) + nx*modulo(mod(l, ny) - j, ny)
    end do
    do x = 1, 3
       norm2 = 0
       do c = 1, 3
          !$omp simd reduction(+: norm2)
          do l = 1, nmodes
             norm2 = norm2 + w%dr(l, c, x)**2 + w%di(l, c, x)**2
          end do
       end do
       norm2 = sqrt(norm2)
       f = 1
       if (norm2 >= 100*epsilon(f)) f = 1/norm2
       rowscale(x, k) = f
       f = f/nmodes
       do c = 1, 3
          call transform(w%dr(1, c, x), w%di(1, c, x), w%xr, w%xi, w%w1, w%w2)
          do q = 1, nfree
             eq(3*(q-1)+c, x) = cmplx(f*w%xr(w%idx(q)), f*w%xi(w%idx(q)), r8)
          end do
       end do
    end do
  end subroutine equations

  ! 2D transform of b(ny, nx) to c(nx, ny). b is overwritten.
  subroutine transform(br, bi, cr, ci, w1, w2)
    real(r8), intent(inout), dimension(nmodes) :: br, bi
    real(r8), intent(inout), dimension(nmodes) :: cr, ci, w1, w2
    call fft(planx, ny, br, bi, w1, w2)
    call transpose_xy(br, cr)
    call transpose_xy(bi, ci)
    call fft(plany, nx, cr, ci, w1, w2)
  end subroutine transform

  subroutine transpose_xy(b, c)
    real(r8), intent(in) :: b(ny, nx)
    real(r8), intent(out) :: c(nx, ny)
    integer :: i, j
    do i = 1, nx
       do j = 1, ny
          c(i, j) = b(j, i)
       end do
    end do
  end subroutine transpose_xy

  ! Solve for the field e(point, component); src has the same layout
  subroutine wave_solve(src, e, info)
    complex(r8), intent(in) :: src(npoints, 3)
    complex(r8), intent(out) :: e(npoints, 3)
    integer, intent(out) :: info
    complex(r8), allocatable :: b(:), work(:)
    real(r8), allocatable :: rwork(:), rsum(:), rs(:)
    integer, allocatable :: ipiv(:)
    complex(r8) :: w1(1)
    real(r8) :: w2(1)
    integer :: desca(9), descb(9), k, i, j, ierr, l
    real(r8), external :: pzlange

    if (nprow*npcol > 1) call mpi_allreduce(mpi_in_place, rowscale, 3*nfree, mpi_real8, mpi_max, &
         mpi_comm_world, ierr)

    ! 1-norm of the matrix = largest row sum of what is stored
    call profstart('matrix norm')
    allocate(rsum(nrl)); rsum = 0
    !$omp parallel private(rs)
    allocate(rs(nrl)); rs = 0
    !$omp do schedule(static)
    do j = 1, ncl
       !$omp simd
       do i = 1, nrl
          rs(i) = rs(i) + sqrt(real(a(i, j))**2 + aimag(a(i, j))**2)
       end do
    end do
    !$omp critical
    rsum = rsum + rs
    !$omp end critical
    !$omp end parallel
    if (npcol > 1) call mpi_allreduce(mpi_in_place, rsum, nrl, mpi_real8, mpi_sum, comm_row, ierr)
    anorm = maxval(rsum)
    if (nprow > 1) call mpi_allreduce(mpi_in_place, anorm, 1, mpi_real8, mpi_max, comm_col, ierr)
    call profend('matrix norm')

    allocate(ipiv(nrl + 3*nbp), b(nrl))
    e = 0
    if (nprow*npcol == 1) then
       call profstart('LU factorization')
       call lu_factor(nunk, a, nrl, ipiv, info)
       call profend('LU factorization')
       if (info /= 0) return
       call profstart('condition number')
       call lu_rcond(nunk, a, nrl, anorm, rcond)
       call profend('condition number')
       call profstart('triangular solve')
       do k = 1, nfree
          b(3*k-2:3*k) = src(ifree(k), :)*rowscale(:, k)
       end do
       call lu_solve('T', nunk, a, nrl, ipiv, b)
       do k = 1, nfree
          e(ifree(k), :) = b(3*k-2:3*k)
       end do
       call profend('triangular solve')
    else
       call descinit(desca, nunk, nunk, 3*nbp, 3*nbp, 0, 0, icontxt, nrl, info)
       call descinit(descb, nunk, 1, 3*nbp, 3*nbp, 0, 0, icontxt, nrl, info)
       call profstart('LU factorization')
       call pzgetrf(nunk, nunk, a, 1, 1, desca, ipiv, info)
       call profend('LU factorization')
       if (info /= 0) return
       call profstart('condition number')
       call pzgecon('I', nunk, a, 1, 1, desca, anorm, rcond, w1, -1, w2, -1, info)
       allocate(work(int(w1(1))), rwork(int(w2(1))))
       call pzgecon('I', nunk, a, 1, 1, desca, anorm, rcond, work, size(work), rwork, size(rwork), info)
       call profend('condition number')
       if (info /= 0) return
       call profstart('triangular solve')
       b = 0
       l = 0
       do k = 1, nfree
          if (mod((k-1)/nbp, nprow) /= myrow) cycle
          if (mycol == 0) b(l+1:l+3) = src(ifree(k), :)*rowscale(:, k)
          l = l + 3
       end do
       call pzgetrs('T', nunk, 1, a, 1, 1, desca, ipiv, b, 1, 1, descb, info)
       l = 0
       do k = 1, nfree
          if (mod((k-1)/nbp, nprow) /= myrow) cycle
          if (mycol == 0) e(ifree(k), :) = b(l+1:l+3)
          l = l + 3
       end do
       call mpi_allreduce(mpi_in_place, e, 3*npoints, mpi_double_complex, mpi_sum, mpi_comm_world, ierr)
       call profend('triangular solve')
       call mpi_comm_free(comm_col, ierr)
       call mpi_comm_free(comm_row, ierr)
    end if
    deallocate(a)
    call profcount('LU flops', 8/3._r8*real(nunk, r8)**3/(nprow*npcol))
  end subroutine wave_solve

  ! Fourier modes ek(mode, component) of the field e(point, component), or the field of the
  ! modes. The latter has the same phases as the currents: E*.J is small where the current is
  ! almost reactive, and the exact pi in the FFT would change it by up to 1e-4 there.
  subroutine wave_field(to_modes, e, ek)
    logical, intent(in) :: to_modes
    complex(r8), intent(inout), dimension(npoints, 3) :: e, ek
    real(r8), dimension(nmodes) :: xr, xi, yr, yi, w1, w2
    complex(r8) :: t(ny, nx)
    integer :: c, k, m, n
    do c = 1, 3
       if (to_modes) then
          xr = real(e(:, c)); xi = aimag(e(:, c))
          call transform(xr, xi, yr, yi, w1, w2)
          call transpose_yx(yr, xr); call transpose_yx(yi, xi)
          do n = 1, nx
             do m = 1, ny
                k = m + ny*(n-1)
                ek(k, c) = cmplx(xr(k), xi(k), r8)*conjg(phx(n, 1)*phy(m, 1))/nmodes
             end do
          end do
       else
          call zgemm('T', 'N', ny, nx, ny, one, phy, ny, ek(1, c), ny, zero, t, ny)
          call zgemm('N', 'N', ny, nx, nx, one, t, ny, phx, nx, zero, e(1, c), ny)
       end if
    end do
  end subroutine wave_field

  subroutine transpose_yx(b, c)
    real(r8), intent(in) :: b(nx, ny)
    real(r8), intent(out) :: c(ny, nx)
    integer :: i, j
    do i = 1, nx
       do j = 1, ny
          c(j, i) = b(i, j)
       end do
    end do
  end subroutine transpose_yx

  ! --- currents ---

  ! Range of the broadened k_par: largest, smallest positive, largest negative, smallest.
  ! a(point): omgc/(2 v_th) of the ions
  function wave_kz_range(a, myid, nproc) result(r)
    real(r8), intent(in) :: a(npoints)
    integer, intent(in) :: myid, nproc
    real(r8) :: r(4), hi, lo, pos, neg
    integer, allocatable :: ips(:)
    type(modes_t) :: md
    integer :: q, k0, n, k, ierr
    call wave_my_points(myid, nproc, ips)
    hi = -10000; pos = 10000; neg = -10000; lo = 10000
    !$omp parallel do private(md, k0, n, k) reduction(max: hi, neg) reduction(min: pos, lo)
    do q = 1, size(ips)
       do k0 = 0, nmodes - 1, nblock
          n = min(nblock, nmodes - k0)
          call mode_geometry(n, kx(k0+1), ky(k0+1), geom(ips(q)), opt, md)
          if (opt%upshift /= 0) call effective_kz(n, md, abs(a(ips(q))*geom(ips(q))%gradb), 0._r8)
          !$omp simd reduction(max: hi, neg) reduction(min: pos, lo)
          do k = 1, n
             hi = max(hi, md%kz(k)); lo = min(lo, md%kz(k))
             pos = min(pos, merge(md%kz(k), 10000._r8, md%kz(k) > 0))
             neg = max(neg, merge(md%kz(k), -10000._r8, md%kz(k) < 0))
          end do
       end do
    end do
    r = [hi, -pos, neg, -lo]
    if (nproc > 1) call mpi_allreduce(mpi_in_place, r, 4, mpi_real8, mpi_max, mpi_comm_world, ierr)
    r = [r(1), -r(2), r(3), -r(4)]
  end function wave_kz_range

  ! Points inside the plasma that this process computes
  subroutine wave_my_points(myid, nproc, ips)
    integer, intent(in) :: myid, nproc
    integer, allocatable, intent(out) :: ips(:)
    integer :: ip
    ips = pack([(ip, ip = 1, npoints)], inside)
    ips = ips(1+myid::nproc)
  end subroutine wave_my_points

  ! Field amplitudes times exp(i k.r) for a block of modes
  subroutine local_field(ip, k0, n, ek, e)
    integer, intent(in) :: ip, k0, n
    complex(r8), intent(in) :: ek(nmodes, 3)
    real(r8), intent(out) :: e(nblock, 2, 3)
    complex(r8) :: ph(nblock), q
    integer :: i, j, k, c
    i = (ip-1)/ny + 1; j = mod(ip-1, ny) + 1
    do k = 1, n
       ph(k) = phx((k0+k-1)/ny + 1, i)*phy(mod(k0+k-1, ny) + 1, j)
    end do
    do c = 1, 3
       !$omp simd private(q)
       do k = 1, n
          q = ph(k)*ek(k0+k, c)
          e(k, 1, c) = real(q); e(k, 2, c) = aimag(q)
       end do
    end do
  end subroutine local_field

  ! Current density cur(component, point, species) of the species in the kernels, and the
  ! density fluctuation of electrons. Only my points are set, the others are zero.
  subroutine wave_currents(ips, ek, cur, ntilda)
    integer, intent(in) :: ips(:)
    complex(r8), intent(in) :: ek(nmodes, 3)
    complex(r8), intent(out) :: cur(3, npoints, 0:nspecies), ntilda(npoints)
    type(modes_t) :: md, md1
    type(dist_point_t) :: dp(0:nspecies)
    real(r8) :: s(nblock, 0:11), none(nblock, 18), e(nblock, 2, 3), v(nblock, 6), c(2, 3, 0:nspecies), a, b
    integer :: l, ip, k0, n, is, k
    cur = 0; ntilda = 0
    !$omp parallel do schedule(dynamic, 4) private(ip, c, a, b, k0, n, md, md1, dp, e, s, none, v, is, k)
    do l = 1, size(ips)
       ip = ips(l)
       call dist_tables(ip, 1, dp)
       c = 0; a = 0; b = 0
       do k0 = 0, nmodes - 1, nblock
          n = min(nblock, nmodes - k0)
          call mode_geometry(n, kx(k0+1), ky(k0+1), geom(ip), opt, md)
          call local_field(ip, k0, n, ek, e)
          do is = 0, nspecies
             if (old(is) .or. .not. on(is)) cycle
             s = 0
             if (dist(is) .and. is > 0) then                 ! the electrons are always Maxwellian here
                md1 = md
                call dist_kz(is, ip, n, md1)
                call dist_sums(n, md1, opt, df(is), dp(is), s)
             else
                call species_sums(n, md, geom(ip), opt, sp(is), ztab, ip, s)
             end if
             call current_block(n, md, s, .false., none, e, c(1, 1, is))
          end do
          if (on(0) .and. .not. old(0)) then
             call density_sums(n, md, geom(ip), opt, sp(0), ztab, ip, v)
             do is = 1, 3
                do k = 1, n
                   a = a + v(k, 2*is-1)*e(k, 1, is) - v(k, 2*is)*e(k, 2, is)
                   b = b + v(k, 2*is-1)*e(k, 2, is) + v(k, 2*is)*e(k, 1, is)
                end do
             end do
          end if
       end do
       cur(:, ip, :) = cmplx(c(1, :, :), c(2, :, :), r8)
       ntilda(ip) = cmplx(a, b, r8)
    end do
  end subroutine wave_currents

  ! Current of one species at one point from its sigma(mode, 9)
  subroutine wave_add_current(ip, ek, sg, cur)
    integer, intent(in) :: ip
    complex(r8), intent(in) :: ek(nmodes, 3), sg(nmodes, 9)
    complex(r8), intent(out) :: cur(3)
    complex(r8) :: ph
    integer :: i, j, k, r
    i = (ip-1)/ny + 1; j = mod(ip-1, ny) + 1
    cur = 0
    do k = 1, nmodes
       ph = phx((k-1)/ny + 1, i)*phy(mod(k-1, ny) + 1, j)
       do r = 1, 3
          cur(r) = cur(r) + (sg(k, 3*r-2)*ek(k, 1) + sg(k, 3*r-1)*ek(k, 2) + sg(k, 3*r)*ek(k, 3))*ph
       end do
    end do
  end subroutine wave_add_current

end module wave_solver
