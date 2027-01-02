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
! Symmetric operator (sym_op = 1 or 2), see doc/symmetric_operator.md: sigma is the average of
! its values at r_p and at r_q, so that its reactive part neither absorbs nor generates power.
! The curl and the artificial terms conserve power as well. With sym_grad, the gradients along B
! are added with their sign, which is opposite in the two halves (gradient_z.f90). On the axis of
! a mirror the field perpendicular to B is set to zero for nphi = 0 (axis_condition). With
! sym_op = 2 the Maxwellian ions have the Bessel functions of both modes (level_b.f90), added to
! this matrix by iteration (level_b_solve).
!
! Compiled without SAVEd locals, because of the threads.

module wave_solver

  use, intrinsic :: iso_fortran_env, only: r8 => real64
  use sigma_kernel
  use gradient_z, only: gradz_make
  use level_b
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
  public :: wave_my_points, wave_kz_range, wave_artificial

  integer, parameter, public :: nspecies = 7                 ! 0: electrons ... 7: slowing-down ions

  type(options_t), public :: opt
  logical, public :: old(0:nspecies) = .false.
  integer, public :: sym_op = 0                              ! 1, 2: symmetric operator, level A or B
  logical, public :: sym_grad = .false.                      ! with the gradients along B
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
  logical :: levb(0:nspecies) = .false.                      ! with level B of the symmetric operator
  type(level_b_t) :: lb(0:nspecies)
  type(gradz_t), allocatable :: gzb(:, :)                    ! for the iterations: gradient_tables(species, point)
  integer :: nx, ny                                          ! grid; point ip = (i-1)*ny + j
  real(r8) :: kmax
  real(r8), allocatable :: kx(:), ky(:)
  complex(r8), allocatable :: phx(:, :), phy(:, :)           ! exp(i kx x), exp(i ky y): (mode, grid point)
  type(geometry_t), allocatable :: geom(:)
  complex(r8), allocatable :: curl(:, :, :, :)
  logical, allocatable :: inside(:), free(:)                 ! in the plasma; E is unknown
  real(r8), allocatable :: rpt(:)                            ! R at the grid points
  type(plan_t) :: planx, plany
  complex(r8), parameter :: zero = 0, one = 1

  type eq_work_t
     real(r8), allocatable, dimension(:, :, :) :: dr, di
     real(r8), allocatable, dimension(:, :) :: xr, xi
     real(r8), allocatable, dimension(:) :: w1, w2
     integer, allocatable :: idx(:), all(:)
     type(dist_point_t) :: dp(0:nspecies)
     type(gradz_t) :: gz(0:nspecies)
  end type eq_work_t

  ! matrix
  integer, parameter :: nbp = 32                             ! points per block of the matrix
  integer :: nprow, npcol, myrow, mycol, icontxt, comm_col, comm_row
  integer :: nunk, nloc, nrl, ncl, nbatch                    ! unknowns, my points, local size
  integer, allocatable :: ifree(:), iloc(:)                  ! free points, those of my process column
  integer, allocatable :: rowperm(:), rowcnt(:)              ! rows sorted by process row
  integer, allocatable :: colperm(:), colcnt(:)              ! equations sorted by process column
  integer, allocatable :: locrow(:)                          ! free point: its place in my rows, or 0
  integer :: nprocs = 1, rank = 0                            ! of mpi_comm_world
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
    call mpi_comm_size(mpi_comm_world, nprocs, ierr)
    call mpi_comm_rank(mpi_comm_world, rank, ierr)
    if (allocated(kx)) deallocate(kx, ky, mode_n, mode_m, phx, phy, geom, curl, inside, free, rpt)
    allocate(kx(nmodes), ky(nmodes), mode_n(nmodes), mode_m(nmodes), phx(nx, nx), phy(ny, ny), &
         geom(npoints), curl(6, 3, 3, npoints), inside(npoints), free(npoints), rpt(npoints))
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
    on = .false.; old = .false.; dist = .false.; levb = .false.
  end subroutine wave_setup

  ! Grid point (i, j). u: rotation from (x, y, phi) to (alpha, beta, b), du: its derivatives
  ! d/dx, d/dy, d2/dx2, d2/dy2, d2/dxdy. gradb: b.grad(B)/B, smoothed, dk: b.grad(b)
  subroutine wave_point(i, j, u, du, r, kphi, gradb, dlnb, dk, in_plasma, is_free)
    integer, intent(in) :: i, j
    real(r8), intent(in) :: u(3, 3), du(3, 3, 5), r, kphi, gradb, dlnb, dk(3)
    logical, intent(in) :: in_plasma, is_free
    complex(r8), parameter :: zi = (0._r8, 1._r8)
    real(r8) :: ux, uy, uz, k0, p
    integer :: ip, c
    ip = (i-1)*ny + j
    inside(ip) = in_plasma; free(ip) = is_free; rpt(ip) = r
    geom(ip)%u = u; geom(ip)%kphi = kphi; geom(ip)%gradb = gradb; geom(ip)%dk = dk
    geom(ip)%dlnb = dlnb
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
    levb(is) = sym_op == 2 .and. is > 0
    if (levb(is)) call level_b_setup(lb(is), lmax, xmax)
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

  ! Tables of the gradient terms at point ip, for the Maxwellian ions. Species with the same cyclotron
  ! frequency, thermal velocity and collisions share one: that of species is is gz(gz(is)%as)
  subroutine gradient_tables(ip, gz)
    integer, intent(in) :: ip
    type(gradz_t), intent(inout) :: gz(0:nspecies)
    real(r8) :: kp
    integer :: is, js
    if (.not. sym_grad) return
    associate (u => geom(ip)%u)                              ! no k_par is larger
      kp = (maxval(abs(u(3, 1)*kx)) + maxval(abs(u(3, 2)*ky)) + abs(u(3, 3)*geom(ip)%kphi))*(1 + 1e-9_r8)
    end associate
    do is = 1, nspecies
       gz(is)%as = 0
       if (.not. on(is) .or. old(is) .or. dist(is)) cycle
       do js = 1, is - 1
          if (gz(js)%as == js .and. sp(js)%lmax == sp(is)%lmax .and. sp(js)%nu(ip) == sp(is)%nu(ip) .and. &
               sp(js)%omgc(ip) == sp(is)%omgc(ip) .and. sp(js)%alpha(ip) == sp(is)%alpha(ip)) gz(is)%as = js
       end do
       if (gz(is)%as > 0) cycle
       gz(is)%as = is
       call gradz_make(gz(is), sp(is)%lmax, opt%omega, sp(is)%nu(ip), sp(is)%omgc(ip), sp(is)%alpha(ip), &
            geom(ip)%dlnb, kp)
    end do
  end subroutine gradient_tables

  ! Broadening of a species with a CQL3D distribution by the gradient of B, see broadened_kz
  real(r8) function dist_g1(is, ip)
    integer, intent(in) :: is, ip
    dist_g1 = 0
    if (is > 0 .and. opt%upshift /= 0) &
         dist_g1 = -sp(is)%omgc(ip)/(2*sp(is)%alpha(ip))*geom(ip)%gradb
  end function dist_g1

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
    type(gradz_t) :: gz(0:nspecies)
    call operator_at(ip, nk, ks, sg, geom(ip)%u, curl(:, :, :, ip), opt, dr, di, dp, gz)
  end subroutine wave_operator

  ! u, cc: rotation of the current and coefficients of the curl part. With the unit matrix and
  ! zero, D(k, c, r) is i sigma(r, c)/(eps0 omega) in the frame of the magnetic field.
  subroutine operator_at(ip, nk, ks, sg, u, cc, opt, dr, di, dp, gz)
    integer, intent(in) :: ip, nk, ks(nk)
    complex(r8), intent(in) :: sg(:, :), cc(6, 3, 3)
    real(r8), intent(in) :: u(3, 3)
    type(options_t), intent(in) :: opt
    real(r8), intent(out), dimension(nk, 3, 3) :: dr, di
    type(dist_point_t), intent(inout) :: dp(0:nspecies)      ! work space
    type(gradz_t), intent(in) :: gz(0:nspecies)              ! from gradient_tables, for opt%half /= 0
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
          if (dist(is)) then
             call dist_sums(n, md, opt, df(is), dp(is), dist_g1(is, ip), s)
          else if (.not. old(is)) then
             call species_sums(n, md, geom(ip), opt, sp(is), ztab, gz(gz(is)%as), ip, s)
          end if
          ! (sic) The old routine for CQL3D distributions overwrites k_par, so that the ion
          ! species after it get its value for l = 1. Only here, not in the currents.
          if (cql(is)) call effective_kz(n, md, dist_g1(is, ip))
       end do
       if (has_sg) then
          do c = 1, 9
             sgb(1:n, 2*c-1) = real(sg(k1+1:k1+n, c)); sgb(1:n, 2*c) = aimag(sg(k1+1:k1+n, c))
          end do
       end if
       call dispersion_block(n, md, x, y, s, has_sg, sgb, opt%omega, u, cc, &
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
    if (allocated(rowperm)) deallocate(rowperm, rowcnt, rowscale, colperm, colcnt, locrow)
    allocate(rowperm(nfree), rowcnt(0:nprow-1), rowscale(3, nfree), colperm(nfree), colcnt(0:npcol-1), &
         locrow(nfree))
    rowscale = 0
    locrow = 0
    n = 0
    do r = 0, nprow - 1
       rowcnt(r) = 0
       do k = 1, nfree
          if (owner_row(k) /= r) cycle
          n = n + 1
          rowperm(n) = ifree(k); rowcnt(r) = rowcnt(r) + 1
          if (r == myrow) locrow(k) = rowcnt(r)
       end do
    end do
    n = 0
    do r = 0, npcol - 1
       colcnt(r) = 0
       do k = 1, nfree
          if (owner_col(k) /= r) cycle
          n = n + 1
          colperm(n) = ifree(k); colcnt(r) = colcnt(r) + 1
       end do
    end do
    nrl = max(1, 3*rowcnt(myrow)); ncl = 3*nloc
    if (nrl /= max(1, numroc(nunk, 3*nbp, myrow, 0, nprow)) .or. ncl /= numroc(nunk, 3*nbp, mycol, 0, npcol)) &
         stop 'wave_solver: wrong size of the local matrix'
    allocate(a(nrl, max(1, ncl)))
    ! several process rows: send buffers of an eighth of the matrix.
    ! old species: up to 64 points at a time, each with sigma for all modes
    nbatch = 1
    if (nprow > 1 .and. sym_op == 0) nbatch = 8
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
    if (sym_op > 0) then
       call symmetric_fill
       return
    end if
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
    l = fft2_size(nx, ny)
    allocate(w%dr(nmodes, 3, 3), w%di(nmodes, 3, 3), w%xr(l, 3), w%xi(l, 3), w%w1(l), w%w2(l), w%idx(nfree))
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
    call operator_at(ip, nmodes, w%all, sg, geom(ip)%u, curl(:, :, :, ip), opt, w%dr, w%di, w%dp, w%gz)
    i = (ip-1)/ny; j = mod(ip-1, ny)
    do q = 1, nfree                                          ! place of r_q - r_p in the FFT
       l = rowperm(q) - 1
       w%idx(q) = fft2_place(ny, modulo(l/ny - i, nx), modulo(mod(l, ny) - j, ny))
    end do
    do x = 1, 3
       norm2 = 0
       do c = 1, 3
          call fft2(planx, plany, nx, ny, w%dr(1, c, x), w%di(1, c, x), w%xr(1, c), w%xi(1, c), &
               w%w1, w%w2, norm2)
       end do
       norm2 = sqrt(norm2)
       f = 1
       if (norm2 >= 100*epsilon(f)) f = 1/norm2
       rowscale(x, k) = f
       f = f/nmodes
       do q = 1, nfree
          l = w%idx(q)
          do c = 1, 3
             eq(3*(q-1)+c, x) = cmplx(f*w%xr(l, c), f*w%xi(l, c), r8)
          end do
       end do
    end do
  end subroutine equations

  ! --- symmetric operator ---

  ! Options for sigma. In the symmetric operator the artificial terms are not part of it
  function sigma_options() result(o)
    type(options_t) :: o
    o = opt
    if (sym_op > 0) o%delta0 = 0
    if (sym_op > 0) o%damping = 0
  end function sigma_options

  ! The whole matrix. With s(r; d) = 1/N sum over k of i sigma(r, k)/(eps0 omega) exp(i k.d),
  !   S(p, q) = 1/2 [ s(r_p; r_p - r_q) + R_q/R_p s(r_q; r_p - r_q) ]
  ! in the frame (alpha, beta, b). One point gives the first term for a whole equation (here: the row
  ! part) and the second one for a whole unknown (the column part). The processes share the points.
  ! They come in batches: the threads compute points, the parts go to the processes that have them in
  ! their matrix, and there each thread adds to the equations it owns. So the matrix does not depend
  ! on the number of threads or processes.
  subroutine symmetric_fill
    integer, parameter :: nbmax = 64                         ! points per batch and process
    real(r8), parameter :: unit(3, 3) = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
    complex(r8), allocatable, target :: sbuf(:), rbuf(:)
    complex(r8), pointer :: rb(:)
    type(options_t) :: o
    type(eq_work_t), allocatable :: w(:)
    complex(r8) :: cc(6, 3, 3), none(0, 0), m(3, 3)
    integer, dimension(0:nprocs-1) :: prow, pcol, scount, rcount, sdisp, rdisp
    integer, allocatable :: sr(:, :), sc(:, :), rr(:), rc(:)  ! where the parts of a point are in the buffers
    integer :: k0, n, nb, nt, it, l, k, ip, lc, lr, x, d, j, ierr
    real(r8) :: norm2(3, nloc)
    !$ integer, external :: omp_get_max_threads, omp_get_thread_num
    o = sigma_options()
    cc = 0
    nt = 1
    !$ nt = omp_get_max_threads()
    nb = max(nt, min(nbmax, nfree/(4*nprocs)))
    prow = myrow; pcol = mycol
    if (nprocs > 1) then
       call mpi_allgather(myrow, 1, mpi_integer, prow, 1, mpi_integer, mpi_comm_world, ierr)
       call mpi_allgather(mycol, 1, mpi_integer, pcol, 1, mpi_integer, mpi_comm_world, ierr)
    end if
    allocate(w(0:nt-1), sr(nb, 0:nprow-1), sc(nb, 0:npcol-1), rr(nb*nprocs), rc(nb*nprocs))
    !$omp parallel private(it)
    it = 0
    !$ it = omp_get_thread_num()
    call new_eq_work(w(it))
    !$omp do schedule(static)
    do lc = 1, nloc
       a(:, 3*lc-2:3*lc) = 0
    end do
    !$omp end parallel

    do k0 = 0, nfree - 1, nb*nprocs                          ! rank d computes the points k0 + 1 + d + i nprocs
       n = min(nb*nprocs, nfree - k0)
       scount = 0; rcount = 0
       do l = 1, n                                           ! sizes of what is sent and received
          k = k0 + l; d = mod(l - 1, nprocs)
          if (owner_col(k) == mycol) rcount(d) = rcount(d) + 9*rowcnt(myrow)
          if (owner_row(k) == myrow) rcount(d) = rcount(d) + 9*nloc
          if (d /= rank) cycle
          where (pcol == owner_col(k)) scount = scount + 9*rowcnt(prow)
          where (prow == owner_row(k)) scount = scount + 9*colcnt(pcol)
       end do
       sdisp(0) = 0; rdisp(0) = 0
       do d = 1, nprocs - 1
          sdisp(d) = sdisp(d-1) + scount(d-1); rdisp(d) = rdisp(d-1) + rcount(d-1)
       end do
       scount = 0; rcount = 0; rr = -1; rc = -1
       do l = 1, n                                           ! places in the buffers
          k = k0 + l; d = mod(l - 1, nprocs)
          if (owner_col(k) == mycol) then
             rr(l) = rdisp(d) + rcount(d); rcount(d) = rcount(d) + 9*rowcnt(myrow)
          end if
          if (owner_row(k) == myrow) then
             rc(l) = rdisp(d) + rcount(d); rcount(d) = rcount(d) + 9*nloc
          end if
          if (d /= rank) cycle
          j = (l - 1)/nprocs + 1
          do d = 0, nprocs - 1
             if (pcol(d) == owner_col(k)) then
                sr(j, prow(d)) = sdisp(d) + scount(d); scount(d) = scount(d) + 9*rowcnt(prow(d))
             end if
             if (prow(d) == owner_row(k)) then
                sc(j, pcol(d)) = sdisp(d) + scount(d); scount(d) = scount(d) + 9*colcnt(pcol(d))
             end if
          end do
       end do
       j = sum(scount); l = sum(rcount)
       if (allocated(sbuf)) then
          if (size(sbuf) < j) deallocate(sbuf)
       end if
       if (.not. allocated(sbuf)) allocate(sbuf(j))

       !$omp parallel do schedule(dynamic, 1) private(it, k)
       do j = 1, (n - rank - 1 + nprocs)/nprocs
          it = 0
          !$ it = omp_get_thread_num()
          k = k0 + (j - 1)*nprocs + rank + 1
          call point_parts(ifree(k), sr(j, :), sc(j, :), w(it))
       end do

       if (nprocs > 1) then
          if (allocated(rbuf)) then
             if (size(rbuf) < l) deallocate(rbuf)
          end if
          if (.not. allocated(rbuf)) allocate(rbuf(max(1, l)))
          call profstart('matrix fill: exchange')
          call mpi_alltoallv(sbuf, scount, sdisp, mpi_double_complex, rbuf, rcount, rdisp, mpi_double_complex, &
               mpi_comm_world, ierr)
          call profend('matrix fill: exchange')
          rb => rbuf
       else
          rb => sbuf
       end if

       !$omp parallel do schedule(static) private(k, ip, l, lr, x, j, m)
       do lc = 1, nloc
          k = iloc(lc); ip = ifree(k)
          l = k - k0
          if (l >= 1 .and. l <= n) then                      ! row part: layout (unknown, x, point)
             do lr = 1, rowcnt(myrow)
                do x = 1, 3
                   j = rr(l) + 9*(lr-1) + 3*(x-1)
                   a(3*lr-2:3*lr, 3*(lc-1)+x) = a(3*lr-2:3*lr, 3*(lc-1)+x) + rb(j+1:j+3)
                end do
             end do
          end if
          do l = 1, n                                        ! column part: (unknown, current, point)
             if (rc(l) < 0) cycle
             lr = locrow(k0 + l); j = rc(l) + 9*(lc-1)
             m = matmul(reshape(rb(j+1:j+9), [3, 3]), geom(ip)%u)/rpt(ip)
             a(3*lr-2:3*lr, 3*lc-2:3*lc) = a(3*lr-2:3*lr, 3*lc-2:3*lc) + m
          end do
       end do
    end do
    if (allocated(rbuf)) deallocate(rbuf)
    deallocate(sbuf, w)
    call add_conservative
    call axis_condition

    !$omp parallel do private(x)                             ! scale the equations to norm 1
    do lc = 1, nloc
       do x = 1, 3
          norm2(x, lc) = 0
          if (rowcnt(myrow) > 0) norm2(x, lc) = sum(real(a(:, 3*(lc-1)+x))**2 + aimag(a(:, 3*(lc-1)+x))**2)*nmodes
       end do
    end do
    if (nprow > 1) call mpi_allreduce(mpi_in_place, norm2, 3*nloc, mpi_real8, mpi_sum, comm_col, ierr)
    !$omp parallel do private(x, k)
    do lc = 1, nloc
       k = iloc(lc)
       do x = 1, 3
          rowscale(x, k) = 1
          if (sqrt(norm2(x, lc)) >= 100*epsilon(1._r8)) rowscale(x, k) = 1/sqrt(norm2(x, lc))
          a(:, 3*(lc-1)+x) = a(:, 3*(lc-1)+x)*rowscale(x, k)
       end do
    end do

  contains

    ! Both parts of grid point ip, in the order of rowperm and colperm. jr, jc: places in sbuf, one for
    ! each process row or column
    subroutine point_parts(ip, jr, jc, w)
      integer, intent(in) :: ip, jr(0:nprow-1), jc(0:npcol-1)
      type(eq_work_t), intent(inout) :: w
      type(options_t) :: oh
      complex(r8) :: v
      real(r8) :: f, norm2
      integer :: i, j, iq, jq, q, c, r, y, h, x, d, t
      oh = o
      i = (ip-1)/ny; j = mod(ip-1, ny)
      call gradient_tables(ip, w%gz)
      f = 0.5_r8/nmodes
      do h = 1, merge(2, 1, sym_grad)                        ! the two halves differ only with gradients
         if (sym_grad) oh%half = merge(1, -1, h == 1)
         call operator_at(ip, nmodes, w%all, none, unit, cc, oh, w%dr, w%di, w%dp, w%gz)
         do r = 1, 3
            do c = 1, 3
               call fft2(planx, plany, nx, ny, w%dr(1, c, r), w%di(1, c, r), w%xr(1, c), w%xi(1, c), &
                    w%w1, w%w2, norm2)
            end do
            if (h == 1) then
               q = 0
               do d = 0, nprow - 1
                  do t = 1, rowcnt(d)
                     q = q + 1
                     iq = (rowperm(q)-1)/ny; jq = mod(rowperm(q)-1, ny)
                     x = fft2_place(ny, modulo(iq - i, nx), modulo(jq - j, ny))     ! exp(i k.(r_ip - r_q))
                     do c = 1, 3
                        v = cmplx(f*w%xr(x, c), f*w%xi(x, c), r8)
                        do y = 1, 3
                           associate (b => sbuf(jr(d) + 9*(t-1) + 3*(y-1) + c))
                             if (r == 1) b = 0
                             b = b + geom(ip)%u(r, y)*v
                           end associate
                        end do
                     end do
                  end do
               end do
            end if
            if (h == 1 .and. sym_grad) cycle
            q = 0
            do d = 0, npcol - 1
               do t = 1, colcnt(d)
                  q = q + 1
                  iq = (colperm(q)-1)/ny; jq = mod(colperm(q)-1, ny)
                  x = fft2_place(ny, modulo(i - iq, nx), modulo(j - jq, ny))        ! exp(i k.(r_q - r_ip))
                  do c = 1, 3
                     sbuf(jc(d) + 9*(t-1) + 3*(r-1) + c) = cmplx(f*w%xr(x, c), f*w%xi(x, c), r8)*rpt(ip)
                  end do
               end do
            end do
         end do
      end do
    end subroutine point_parts

  end subroutine symmetric_fill

  ! Process row that has the unknowns, and process column that has the equations of free point k
  pure integer function owner_row(k)
    integer, intent(in) :: k
    owner_row = mod((k-1)/nbp, nprow)
  end function owner_row

  pure integer function owner_col(k)
    integer, intent(in) :: k
    owner_col = mod((k-1)/nbp, npcol)
  end function owner_col

  ! Is grid point ip next to the axis R = 0, where the field perpendicular to B has to vanish? This
  ! holds for nphi = 0. The operator at one point gives it by itself, the symmetric one does not.
  pure logical function on_axis(ip)
    integer, intent(in) :: ip
    on_axis = .false.
    if (sym_op == 0 .or. ip > ny .or. nx == 1) return
    on_axis = geom(ip)%kphi == 0 .and. rpt(1) < rpt(ny+1) - rpt(1)
  end function on_axis

  ! At the points next to the axis: E_alpha = 0, the equation along b, and E_beta = 0. (The equations
  ! are those for the directions x, y, phi, the unknowns are E_alpha, E_beta and E_b.)
  subroutine axis_condition
    integer :: k, n, l, r
    n = count([(on_axis(ifree(k)), k = 1, nfree)])
    do l = 1, nloc
       k = iloc(l); r = locrow(k)
       if (.not. on_axis(ifree(k))) cycle
       a(:, 3*l-1) = matmul(a(:, 3*l-2:3*l), cmplx(geom(ifree(k))%u(3, :), 0._r8, r8))
       a(:, 3*l-2) = 0
       a(:, 3*l) = 0
       if (r == 0) cycle
       a(3*r-2, 3*l-2) = 1; a(3*r-1, 3*l) = 1
    end do
    if (n > 0 .and. rank == 0) print '(a, i5, a)', ' nphi = 0: no field perpendicular to B at ', n, ' points next to the axis'
  end subroutine axis_condition

  ! 1 - K^H V K/(V k0**2), where K is the spectral curl of the lab components on the whole grid
  ! and V the volume: its power is zero for any field. And the artificial terms, in a form
  ! sqrt(c_p c_q) h(r_p - r_q) that cannot generate power.
  subroutine add_conservative
    complex(r8), parameter :: zi = (0._r8, 1._r8)
    complex(r8), dimension(nx, nx) :: gx, x1, x2
    complex(r8), dimension(ny, ny) :: gy, yy
    real(r8) :: r(nx), kx1(nx), ky1(ny)
    real(r8), dimension(fft2_size(nx, ny)) :: hr, hi, w1, w2
    real(r8) :: h(nmodes), none(nmodes), norm2, p, f, d0
    complex(r8) :: b(3, 3), cu(3, 3), ad
    integer :: i, j, iq, jq, l, q, ip, n, m, x, c, first
    do i = 1, nx
       r(i) = rpt((i-1)*ny + 1)
    end do
    kx1 = kx(1::ny); ky1 = ky(1:ny)
    do i = 1, nx                                             ! derivatives: g(r, r')
       do iq = 1, nx
          gx(i, iq) = sum(zi*kx1*phx(:, i)*conjg(phx(:, iq)))/nx
       end do
    end do
    do j = 1, ny
       do jq = 1, ny
          gy(j, jq) = sum(zi*ky1*phy(:, j)*conjg(phy(:, jq)))/ny
       end do
    end do
    yy = matmul(conjg(transpose(gy)), gy)
    do iq = 1, nx
       do i = 1, nx
          x1(i, iq) = sum(conjg(gx(:, i))*r*gx(:, iq))       ! integral of R |d/dR|**2
          x2(i, iq) = sum(conjg(gx(:, i))/r*gx(:, iq))
       end do
    end do
    h = 0; none = 0; norm2 = 0
    if (opt%damping /= 0) then                               ! step at high k_perp
       h = ((kx**2 + ky**2)/opt%xk_cutoff**2)**8
       h = opt%damping*h/(1 + h)/nmodes
    end if
    call fft2(planx, plany, nx, ny, h, none, hr, hi, w1, w2, norm2)
    d0 = opt%delta0*count(on)/opt%k0**2
    first = sum(rowcnt(0:myrow-1))
    !$omp parallel do private(ip, i, j, p, q, iq, jq, f, b, cu, ad, x, c, n, m)
    do l = 1, nloc
       ip = ifree(iloc(l)); i = (ip-1)/ny + 1; j = mod(ip-1, ny) + 1; p = geom(ip)%kphi
       do q = 1, rowcnt(myrow)
          m = rowperm(first + q); iq = (m-1)/ny + 1; jq = mod(m-1, ny) + 1
          f = r(iq)/r(i)
          b = 0; ad = 0
          b(1, 2) = -conjg(gy(jq, j))*gx(i, iq)
          b(2, 1) = -f*gy(j, jq)*conjg(gx(iq, i))
          if (i == iq) then
             b(1, 1) = yy(j, jq); b(3, 3) = yy(j, jq)
             b(2, 3) = zi*p*gy(j, jq); b(3, 2) = -zi*p*conjg(gy(jq, j))
             ad = ad + yy(j, jq)
          end if
          if (j == jq) then
             b(2, 2) = x1(i, iq)/r(i); b(3, 3) = b(3, 3) + r(iq)*x2(i, iq)
             b(1, 3) = zi*p*f*gx(i, iq); b(3, 1) = -zi*geom(m)%kphi*conjg(gx(iq, i))
             ad = ad + sum(conjg(gx(:, i))*gx(:, iq))
          end if
          b = -b/opt%k0**2
          if (ip == m) then
             b(1, 1) = b(1, 1) - (p/opt%k0)**2 + 1
             b(2, 2) = b(2, 2) - (p/opt%k0)**2 + 1
             b(3, 3) = b(3, 3) + 1
             ad = ad + p**2
          end if
          cu = matmul(b, transpose(geom(m)%u))               ! (x, c)
          f = sqrt(f)
          ad = zi*d0*f*ad
          do x = 1, 3
             do c = 1, 3
                cu(x, c) = cu(x, c) + geom(ip)%u(c, x)*ad
             end do
          end do
          if (opt%damping /= 0) then
             n = fft2_place(ny, modulo(iq - i, nx), modulo(jq - j, ny))
             cu(:, 3) = cu(:, 3) - geom(ip)%u(3, :)*f*cmplx(hr(n), hi(n), r8) &
                  *sqrt(sp(0)%omgp2(ip)*sp(0)%omgp2(m))/opt%omega**2
          end if
          do x = 1, 3
             a(3*q-2:3*q, 3*(l-1)+x) = a(3*q-2:3*q, 3*(l-1)+x) + cu(x, :)
          end do
       end do
    end do
  end subroutine add_conservative

  ! Power absorbed by the artificial term delta0 of sym_op = 1, sum over points of R times the
  ! power density, for the field e(point, component) in the frame of the magnetic field
  function wave_artificial(e) result(pow)
    complex(r8), intent(in) :: e(npoints, 3)
    complex(r8), dimension(npoints, 3) :: f, fk
    real(r8) :: pow
    integer :: c
    pow = 0
    if (sym_op == 0) return
    do c = 1, 3
       f(:, c) = e(:, c)*sqrt(rpt)
       pow = pow + sum(abs(f(:, c)*geom%kphi)**2)
    end do
    call wave_field(.true., f, fk)
    do c = 1, 3
       pow = pow + nmodes*sum((kx**2 + ky**2)*abs(fk(:, c))**2)
    end do
    pow = 0.5_r8*pow*opt%delta0*count(on)*eps0*opt%omega/opt%k0**2
  end function wave_artificial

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
    integer :: desca(9), k, i, j, ierr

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

    allocate(ipiv(nrl + 3*nbp), b(nunk))
    e = 0
    call profstart('LU factorization')
    if (nprow*npcol == 1) then
       call lu_factor(nunk, a, nrl, ipiv, info)
    else
       call descinit(desca, nunk, nunk, 3*nbp, 3*nbp, 0, 0, icontxt, nrl, info)
       call pzgetrf(nunk, nunk, a, 1, 1, desca, ipiv, info)
    end if
    call profend('LU factorization')
    if (info /= 0) return
    call profstart('condition number')
    if (nprow*npcol == 1) then
       call lu_rcond(nunk, a, nrl, anorm, rcond)
    else
       call pzgecon('I', nunk, a, 1, 1, desca, anorm, rcond, w1, -1, w2, -1, info)
       allocate(work(int(w1(1))), rwork(int(w2(1))))
       call pzgecon('I', nunk, a, 1, 1, desca, anorm, rcond, work, size(work), rwork, size(rwork), info)
    end if
    call profend('condition number')
    if (info /= 0) return
    call profstart('triangular solve')
    do k = 1, nfree
       b(3*k-2:3*k) = src(ifree(k), :)*rowscale(:, k)
       if (on_axis(ifree(k))) b(3*k-2:3*k) = [zero, sum(geom(ifree(k))%u(3, :)*src(ifree(k), :)) &
            *rowscale(2, k), zero]
    end do
    call apply_inverse(ipiv, b)
    call profend('triangular solve')
    if (any(levb)) call level_b_solve(ipiv, b)
    do k = 1, nfree
       e(ifree(k), :) = b(3*k-2:3*k)
    end do
    if (nprow*npcol > 1) then
       call mpi_comm_free(comm_col, ierr)
       call mpi_comm_free(comm_row, ierr)
    end if
    deallocate(a)
    call profcount('LU flops', 8/3._r8*real(nunk, r8)**3/(nprow*npcol))
  end subroutine wave_solve

  ! Solution of the equations for the right-hand side b, which all processes have, from the factors
  subroutine apply_inverse(ipiv, b)
    integer, intent(in) :: ipiv(:)
    complex(r8), intent(inout) :: b(nunk)
    complex(r8) :: x(nrl)
    integer :: desca(9), descb(9), k, l, info, ierr
    if (nprow*npcol == 1) then
       call lu_solve('T', nunk, a, nrl, ipiv, b)
       return
    end if
    call descinit(desca, nunk, nunk, 3*nbp, 3*nbp, 0, 0, icontxt, nrl, info)
    call descinit(descb, nunk, 1, 3*nbp, 3*nbp, 0, 0, icontxt, nrl, info)
    x = 0
    do k = 1, nfree
       l = locrow(k)
       if (l > 0 .and. mycol == 0) x(3*l-2:3*l) = b(3*k-2:3*k)
    end do
    call pzgetrs('T', nunk, 1, a, 1, 1, desca, ipiv, x, 1, 1, descb, info)
    b = 0
    do k = 1, nfree
       l = locrow(k)
       if (l > 0 .and. mycol == 0) b(3*k-2:3*k) = x(3*l-2:3*l)
    end do
    call mpi_allreduce(mpi_in_place, b, nunk, mpi_double_complex, mpi_sum, mpi_comm_world, ierr)
  end subroutine apply_inverse

  ! Level B of the symmetric operator, A_B = A_A + D. The matrix is that of level A, and b comes in as
  ! its solution. GMRES for (1 + A_A^-1 D) x = b, where D x is calculated without a matrix. All
  ! processes have all vectors
  subroutine level_b_solve(ipiv, b)
    integer, intent(in) :: ipiv(:)
    complex(r8), intent(inout) :: b(nunk)
    integer, parameter :: maxit = 200
    real(r8), parameter :: tol = 1e-8_r8
    complex(r8), allocatable :: v(:, :), t(:, :)
    complex(r8) :: h(maxit+1, maxit), y(maxit+1), sn(maxit), p
    real(r8) :: cs(maxit), beta, r
    integer, allocatable :: ips(:)
    integer :: i, j, n, pass, ierr
    call profstart('level B: iterations')
    allocate(v(nunk, 1), gzb(0:nspecies, npoints))
    call wave_my_points(rank, nprocs, ips)
    !$omp parallel do schedule(dynamic, 4)
    do i = 1, size(ips)
       call gradient_tables(ips(i), gzb(:, ips(i)))
    end do
    beta = sqrt(sum(abs(b)**2))
    v(:, 1) = b/beta
    h = 0; y = 0; y(1) = beta
    n = 0
    do j = 1, maxit
       allocate(t(nunk, j+1)); t(:, 1:j) = v; call move_alloc(t, v)
       call difference(v(:, j), v(:, j+1))
       call apply_inverse(ipiv, v(:, j+1))
       if (nprocs > 1) call mpi_bcast(v(1, j+1), nunk, mpi_double_complex, 0, mpi_comm_world, ierr)
       v(:, j+1) = v(:, j+1) + v(:, j)
       do pass = 1, 2
          do i = 1, j
             p = dot_product(v(:, i), v(:, j+1))
             h(i, j) = h(i, j) + p
             v(:, j+1) = v(:, j+1) - p*v(:, i)
          end do
       end do
       r = sqrt(sum(abs(v(:, j+1))**2))
       h(j+1, j) = r
       if (r > 0) v(:, j+1) = v(:, j+1)/r
       do i = 1, j - 1                                       ! Givens rotations
          p = cs(i)*h(i, j) + sn(i)*h(i+1, j)
          h(i+1, j) = -conjg(sn(i))*h(i, j) + cs(i)*h(i+1, j)
          h(i, j) = p
       end do
       r = sqrt(abs(h(j, j))**2 + abs(h(j+1, j))**2)
       p = one
       if (abs(h(j, j)) > 0) p = h(j, j)/abs(h(j, j))
       cs(j) = abs(h(j, j))/r; sn(j) = p*conjg(h(j+1, j))/r
       h(j, j) = p*r; h(j+1, j) = 0
       y(j+1) = -conjg(sn(j))*y(j); y(j) = cs(j)*y(j)
       n = j
       r = abs(y(j+1))/beta
       if (rank == 0 .and. (mod(j, 10) == 0 .or. r < tol)) print '(a, i4, a, es9.1)', ' level B: iteration', j, ', residual', r
       if (r < tol) exit
    end do
    if (r >= tol .and. rank == 0) print '(a, es9.1)', ' WARNING: the iterations for level B did not converge: residual', r
    do i = n, 1, -1
       y(i) = (y(i) - sum(h(i, i+1:n)*y(i+1:n)))/h(i, i)
    end do
    b = matmul(v(:, 1:n), y(1:n))
    deallocate(gzb)
    call profend('level B: iterations')
  end subroutine level_b_solve

  ! d = (A_B - A_A) x, scaled like the equations
  subroutine difference(x, d)
    complex(r8), intent(in) :: x(nunk)
    complex(r8), intent(out) :: d(nunk)
    complex(r8), dimension(npoints, 3) :: e, ek, cur
    complex(r8) :: q
    integer :: k, ip, c
    e = 0
    do k = 1, nfree
       e(ifree(k), :) = x(3*k-2:3*k)
    end do
    call wave_field(.true., e, ek)
    call level_difference(ek, cur)
    q = (0._r8, 1._r8)/(eps0*opt%omega)
    do k = 1, nfree
       ip = ifree(k)
       if (on_axis(ip)) then
          d(3*k-2:3*k) = [zero, q*cur(ip, 3)*rowscale(2, k), zero]
       else
          do c = 1, 3
             d(3*(k-1)+c) = q*sum(geom(ip)%u(:, c)*cur(ip, :))*rowscale(c, k)
          end do
       end if
    end do
  end subroutine difference

  ! Fourier modes ek(mode, component) of the field e(point, component), or the field of the
  ! modes. The latter has the same phases as the currents: E*.J is small where the current is
  ! almost reactive, and the exact pi in the FFT would change it by up to 1e-4 there.
  subroutine wave_field(to_modes, e, ek)
    logical, intent(in) :: to_modes
    complex(r8), intent(inout), dimension(npoints, 3) :: e, ek
    real(r8), dimension(nmodes) :: xr, xi
    real(r8), dimension(fft2_size(nx, ny)) :: yr, yi, w1, w2
    real(r8) :: norm2
    complex(r8) :: t(ny, nx)
    integer :: c, k, m, n, l
    do c = 1, 3
       if (to_modes) then
          xr = real(e(:, c)); xi = aimag(e(:, c))
          norm2 = 0
          call fft2(planx, plany, nx, ny, xr, xi, yr, yi, w1, w2, norm2)
          do n = 1, nx
             do m = 1, ny
                k = m + ny*(n-1)
                l = fft2_place(ny, n - 1, m - 1)
                ek(k, c) = cmplx(yr(l), yi(l), r8)*conjg(phx(n, 1)*phy(m, 1))/nmodes
             end do
          end do
       else
          call zgemm('T', 'N', ny, nx, ny, one, phy, ny, ek(1, c), ny, zero, t, ny)
          call zgemm('N', 'N', ny, nx, nx, one, t, ny, phx, nx, zero, e(1, c), ny)
       end if
    end do
  end subroutine wave_field

  ! --- currents ---

  ! Range of the broadened k_par: largest, smallest positive, largest negative, smallest.
  ! a(point): omgc/(2 v_th) of the ions. Broadening as for l = 1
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
          if (opt%upshift /= 0) call effective_kz(n, md, -a(ips(q))*geom(ips(q))%gradb)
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

  ! exp(i k.r) of all modes at grid point ip
  function phases(ip) result(ph)
    integer, intent(in) :: ip
    complex(r8) :: ph(nmodes)
    integer :: i, j, n
    i = (ip-1)/ny + 1; j = mod(ip-1, ny) + 1
    do n = 1, nx
       ph((n-1)*ny+1:n*ny) = phx(n, i)*phy(:, j)
    end do
  end function phases

  ! Current of the ions with level B of the symmetric operator minus that with level A, at the
  ! points inside the plasma
  subroutine level_difference(ek, cur)
    complex(r8), intent(in) :: ek(nmodes, 3)
    complex(r8), intent(out) :: cur(npoints, 3)
    complex(r8), allocatable :: g(:, :, :), gs(:, :)
    complex(r8) :: e0(npoints, 3), e2(npoints, 3), c0(3, npoints)
    type(options_t) :: o, o2
    type(modes_t) :: md
    type(level_b_work_t) :: w
    integer, allocatable :: ips(:)
    real(r8) :: f(nspecies), s(nblock, 0:11), s2(nblock, 0:11), none(nblock, 18), e(nblock, 2, 3), c(2, 3)
    integer :: l, ip, k0, n, is, js, it, nt, ierr
    !$ integer, external :: omp_get_max_threads, omp_get_thread_num
    o = sigma_options()
    if (sym_grad) o%half = 1
    o2 = o
    o2%half = -o%half
    call wave_my_points(rank, nprocs, ips)
    nt = 1
    !$ nt = omp_get_max_threads()
    allocate(g(nmodes, 3, 0:nt-1), gs(nmodes, 3))
    gs = ek
    call wave_field(.false., e0, gs)
    g = 0; c0 = 0
    !$omp parallel private(it, w)
    it = 0
    !$ it = omp_get_thread_num()
    !$omp do schedule(static, 4) private(ip, c, k0, n, md, f, e, s, s2, none, is, js)
    do l = 1, size(ips)
       ip = ips(l)
       f = 0                                                 ! ions with the same Z and Bessel functions as one
       do is = 1, nspecies
          if (.not. levb(is)) cycle
          do js = 1, is
             if (.not. levb(js) .or. sp(js)%omgc(ip) /= sp(is)%omgc(ip) .or. sp(js)%alpha(ip) /= sp(is)%alpha(ip) &
                  .or. sp(js)%nu(ip) /= sp(is)%nu(ip) .or. lb(js)%nu /= lb(is)%nu) cycle
             f(js) = f(js) + sp(is)%omgp2(ip)
             exit
          end do
       end do
       do is = 1, nspecies
          if (f(is) /= 0) call level_b_point(nmodes, kx, ky, geom(ip), o, sp(is), lb(is), gzb(gzb(is, ip)%as, ip), ip, &
               phases(ip), ek, rpt(ip)*f(is)/sp(is)%omgp2(ip), g(1, 1, it), w)
       end do
       c = 0
       do k0 = 0, nmodes - 1, nblock
          n = min(nblock, nmodes - k0)
          call mode_geometry(n, kx(k0+1), ky(k0+1), geom(ip), opt, md)
          call local_field(ip, k0, n, ek, e)
          s = 0; s2 = 0
          do is = 1, nspecies
             if (.not. levb(is)) cycle
             call species_sums(n, md, geom(ip), o, sp(is), ztab, gzb(gzb(is, ip)%as, ip), ip, s)
             if (sym_grad) call species_sums(n, md, geom(ip), o2, sp(is), ztab, gzb(gzb(is, ip)%as, ip), ip, s2)
          end do
          if (.not. sym_grad) s2 = s
          call current_block(n, md, s, .false., none, e, c)
          call source_modes(ip, k0, n, md, s2, -0.5_r8*e0(ip, :)*rpt(ip), g(1, 1, it))
       end do
       c0(:, ip) = -0.5_r8*cmplx(c(1, :), c(2, :), r8)
    end do
    !$omp end parallel
    gs = sum(g, 3)/nmodes
    if (nprocs > 1) then
       call mpi_allreduce(mpi_in_place, gs, 3*nmodes, mpi_double_complex, mpi_sum, mpi_comm_world, ierr)
       call mpi_allreduce(mpi_in_place, c0, 3*npoints, mpi_double_complex, mpi_sum, mpi_comm_world, ierr)
    end if
    call wave_field(.false., e2, gs)
    cur = 0
    do ip = 1, npoints
       if (inside(ip)) cur(ip, :) = c0(:, ip) + e2(ip, :)/rpt(ip)
    end do
  end subroutine level_difference

  ! Current density cur(component, point, species) of the species in the kernels, and the
  ! density fluctuation of electrons. Only my points are set, the others are zero.
  subroutine wave_currents(ips, ek, cur, ntilda)
    integer, intent(in) :: ips(:)
    complex(r8), intent(in) :: ek(nmodes, 3)
    complex(r8), intent(out) :: cur(3, npoints, 0:nspecies), ntilda(npoints)
    complex(r8), allocatable :: e0(:, :), g(:, :, :, :), gs(:, :), e2(:, :)   ! sym_op > 0
    type(options_t) :: o, o2                                 ! at the point of the current, of the field
    type(modes_t) :: md
    type(dist_point_t) :: dp(0:nspecies)
    type(gradz_t) :: gz(0:nspecies)
    type(level_b_work_t) :: w
    real(r8) :: s(nblock, 0:11), none(nblock, 18), e(nblock, 2, 3), v(nblock, 6), c(2, 3, 0:nspecies), a, b
    integer :: l, ip, k0, n, is, k, it, nt, ierr
    !$ integer, external :: omp_get_max_threads, omp_get_thread_num
    cur = 0; ntilda = 0
    o = sigma_options()
    if (sym_grad) o%half = 1
    o2 = o
    o2%half = -o%half
    nt = 1
    !$ nt = omp_get_max_threads()
    if (sym_op > 0) then
       allocate(e0(npoints, 3), e2(npoints, 3), gs(nmodes, 3), g(nmodes, 3, 0:nspecies, 0:nt-1))
       gs = ek
       call wave_field(.false., e0, gs)
       g = 0
    end if
    !$omp parallel private(it, w)
    it = 0
    !$ it = omp_get_thread_num()
    ! (static, so that the sums over threads are always the same)
    !$omp do schedule(static, 4) private(ip, c, a, b, k0, n, md, dp, gz, e, s, none, v, is, k)
    do l = 1, size(ips)
       ip = ips(l)
       call dist_tables(ip, 1, dp)
       call gradient_tables(ip, gz)
       c = 0; a = 0; b = 0
       do is = 1, nspecies
          if (levb(is)) call level_b_point(nmodes, kx, ky, geom(ip), o, sp(is), lb(is), gz(gz(is)%as), ip, &
               phases(ip), ek, rpt(ip), g(1, 1, is, it), w)
       end do
       do k0 = 0, nmodes - 1, nblock
          n = min(nblock, nmodes - k0)
          call mode_geometry(n, kx(k0+1), ky(k0+1), geom(ip), opt, md)
          call local_field(ip, k0, n, ek, e)
          do is = 0, nspecies
             if (old(is) .or. .not. on(is) .or. levb(is)) cycle
             s = 0
             if (dist(is) .and. is > 0) then                 ! the electrons are always Maxwellian here
                call dist_sums(n, md, o, df(is), dp(is), dist_g1(is, ip), s)
             else
                call species_sums(n, md, geom(ip), o, sp(is), ztab, gz(gz(is)%as), ip, s)
             end if
             call current_block(n, md, s, .false., none, e, c(1, 1, is))
             if (sym_grad .and. .not. (dist(is) .and. is > 0)) then
                s = 0
                call species_sums(n, md, geom(ip), o2, sp(is), ztab, gz(gz(is)%as), ip, s)
             end if
             if (sym_op > 0) call source_modes(ip, k0, n, md, s, e0(ip, :)*rpt(ip), g(:, :, is, it))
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
    !$omp end parallel
    if (sym_op == 0) return

    ! average with sigma at the point of the field: 1/R_p sum over q of R_q s(r_q; r_p - r_q) E_q
    do is = 0, nspecies
       if (old(is) .or. .not. on(is)) cycle
       gs = sum(g(:, :, is, :), 3)/nmodes
       if (nprocs > 1) call mpi_allreduce(mpi_in_place, gs, 3*nmodes, mpi_double_complex, mpi_sum, &
            mpi_comm_world, ierr)
       call wave_field(.false., e2, gs)
       do l = 1, size(ips)
          ip = ips(l)
          if (levb(is)) then
             cur(:, ip, is) = e2(ip, :)/rpt(ip)
          else
             cur(:, ip, is) = 0.5_r8*(cur(:, ip, is) + e2(ip, :)/rpt(ip))
          end if
       end do
    end do
  end subroutine wave_currents

  ! Add sigma(k).e exp(-i k.r) at grid point ip to g(mode, component), for a block of modes
  subroutine source_modes(ip, k0, n, md, s, e, g)
    integer, intent(in) :: ip, k0, n
    type(modes_t), intent(in) :: md
    real(r8), intent(in) :: s(nblock, 0:11)
    complex(r8), intent(in) :: e(3)
    complex(r8), intent(inout) :: g(nmodes, 3)
    real(r8) :: t(nblock, 2, 3, 3), none(nblock, 18)
    complex(r8) :: ph
    integer :: i, j, k, r
    call full_sigma(n, md, s, .false., none, t)
    i = (ip-1)/ny + 1; j = mod(ip-1, ny) + 1
    do k = 1, n
       ph = conjg(phx((k0+k-1)/ny + 1, i)*phy(mod(k0+k-1, ny) + 1, j))
       do r = 1, 3
          g(k0+k, r) = g(k0+k, r) + ph*(cmplx(t(k, 1, 1, r), t(k, 2, 1, r), r8)*e(1) &
               + cmplx(t(k, 1, 2, r), t(k, 2, 2, r), r8)*e(2) + cmplx(t(k, 1, 3, r), t(k, 2, 3, r), r8)*e(3))
       end do
    end do
  end subroutine source_modes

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
