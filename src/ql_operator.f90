! Quasilinear operator, absorbed power and forces of one species: loop over the grid
! points, flux average and mapping to midplane velocities. The sums over modes and
! velocities are in ql_kernel.f90.
!
! Compiled without -ffast-math, because the velocities are sorted into bins here, and
! without SAVEd locals, because of the threads.

module ql_operator

  use, intrinsic :: iso_fortran_env, only: r8 => real64
  use ql_kernel
  use ql_gradient
  use zfun_vec, only: zfun_vec_init
  use prof_mod, only: profstart, profend, profcount

  implicit none
  private
  public :: ql_myra_write

contains

  subroutine ql_myra_write(bqlavg, cqlavg, eqlavg, fqlavg, wdot, fx0, fy0, fz0, &
       vol, nrhodim, nnoderho, drho, dx, dy, nxdim, nydim, nnodex, nnodey, &
       nkx1, nkx2, nky1, nky2, nkdim1, nkdim2, mkdim1, mkdim2, &
       xm, q, xkt, omgc, omgp2, lmax, xkxsav, xkysav, exk, eyk, ezk, nphi, capr, &
       urot, icontxt, xx, yy, xnuomga, &
       psi, psilim, nboundary, myid, nproc, gradprlb, bmod, ndist, bmod_mid, &
       nupar, nuper, n_psi, n_psi_dim, UminPara, UmaxPara, uperp_cql, upara_cql, &
       vc_mks_cql, df_cql_uprp, df_cql_uprl, rho, rho_a, omgrf, nzeta_wdot, dldbavg, &
       upshift, xk_cutoff, akprl_min, use_new_wdot, dlnb, gradient)

    integer, intent(in) :: nrhodim, nnoderho, nxdim, nydim, nnodex, nnodey
    integer, intent(in) :: nkx1, nkx2, nky1, nky2, nkdim1, nkdim2, mkdim1, mkdim2
    integer, intent(in) :: nupar, nuper, n_psi, n_psi_dim, lmax, nphi, icontxt, nboundary
    integer, intent(in) :: myid, nproc, ndist, nzeta_wdot, upshift
    real(r8), intent(out), dimension(nuper, nupar, nnoderho) :: bqlavg, cqlavg, eqlavg, fqlavg
    real(r8), intent(inout), dimension(nxdim, nydim) :: wdot, fx0, fy0, fz0
    real(r8), intent(in) :: vol(nrhodim), dldbavg(nrhodim)   ! vol: sum of 2 pi R dx dy in each flux bin
    real(r8), intent(in) :: drho, dx, dy, xm, q, capr(nxdim), psilim, omgrf, xk_cutoff, akprl_min
    real(r8), intent(in) :: xkxsav(nkdim1:nkdim2), xkysav(mkdim1:mkdim2)
    complex(r8), intent(in), dimension(nkdim1:nkdim2, mkdim1:mkdim2) :: exk, eyk, ezk
    complex(r8), intent(in) :: xx(nkdim1:nkdim2, nxdim), yy(mkdim1:mkdim2, nydim)
    real(r8), intent(in) :: urot(nxdim, nydim, 3, 3)
    real(r8), intent(in), dimension(nxdim, nydim) :: xkt, omgc, omgp2, xnuomga, psi, gradprlb, bmod, bmod_mid, rho
    ! for ndist = 0 these three are set here (normalization of the velocities)
    real(r8), intent(inout) :: UminPara, UmaxPara, vc_mks_cql
    real(r8), intent(in) :: uperp_cql(nuper), upara_cql(nupar), rho_a(n_psi_dim)
    real(r8), intent(in), dimension(nuper, nupar, n_psi_dim) :: df_cql_uprp, df_cql_uprl
    logical, intent(in) :: use_new_wdot                      ! wdot with all terms (Maxwellian only)
    real(r8), intent(in) :: dlnb(nxdim, nydim)               ! b.grad(B)/B, if gradient:
    logical, intent(in) :: gradient                          ! Maxwellian ions as in gradient_z.f90

    real(r8), parameter :: eps0 = 8.85e-12_r8, pi = 3.141592653597932384_r8
    type(modes_t) :: md
    type(species_t) :: sp
    type(work_t), allocatable :: w
    type(grad_work_t), allocatable :: gw
    type(point_t) :: pt
    real(r8), allocatable :: qvol(:, :, :, :), res(:, :), ratio(:, :)
    real(r8), allocatable, dimension(:, :) :: dfdup, dfdupar, df0up, df0upar
    real(r8), allocatable, dimension(:) :: dper, gpar, fperp, upara
    integer, allocatable :: ip_i(:), ip_j(:), n0(:), m0(:, :)
    integer, allocatable :: list(:), turn(:), added(:)       ! order of the work, see make_list
    real(r8) :: duperp, dupara, alpha, vc, u0, emax, bratio, qlcoeff, wd, wall, fx, fy, xmax, kmax
    real(r8) :: a, count_res, count_pts
    integer :: nwork, i, j, k, l, n, ni, mi, ip, nnode, npt
    logical :: want_all, with_grad
    external :: dgsum2d

    sp%lmax = lmax; sp%nuper = nuper; sp%nupar = nupar; sp%nzeta = nzeta_wdot; sp%upshift = upshift
    sp%electron = xm == 9.11e-31_r8
    sp%maxwellian = ndist /= 1
    want_all = use_new_wdot .and. sp%maxwellian
    with_grad = gradient .and. sp%maxwellian .and. .not. sp%electron
    sp%omega = omgrf; sp%zspec = q/1.6e-19_r8; sp%aspec = xm/1.67e-27_r8
    sp%akprl_min = akprl_min; sp%xk_cutoff = xk_cutoff
    allocate(sp%up(nuper), sp%upar(nupar), sp%weight(nuper))
    if (sp%maxwellian) then
       do ni = 1, nuper
          sp%up(ni) = real(ni - 1, r8)/real(nuper - 1, r8)
       end do
       do mi = 1, nupar
          sp%upar(mi) = -1 + 2*(real(mi - 1, r8)/real(nupar - 1, r8))
       end do
    else
       sp%up = uperp_cql
       sp%upar = upara_cql
    end if
    duperp = (sp%up(nuper) - sp%up(1))/(nuper - 1)
    dupara = (sp%upar(nupar) - sp%upar(1))/(nupar - 1)
    sp%weight = duperp
    sp%weight(1) = duperp/2; sp%weight(nuper) = duperp/2

    ! grid points in the plasma
    allocate(ip_i(nnodex*nnodey), ip_j(nnodex*nnodey))
    nwork = 0
    do j = 1, nnodey
       do i = 1, nnodex
          if (nboundary == 1 .and. psi(i, j) > psilim) cycle
          if (nboundary /= 1 .and. nboundary /= 0) cycle
          nwork = nwork + 1
          ip_i(nwork) = i; ip_j(nwork) = j
       end do
    end do

    ! Normalization returned to the caller: that of one point which depends on the rank,
    ! see Known bugs in CLAUDE.md. Kept as it was.
    if (sp%maxwellian) then
       n = nwork/nproc
       k = nproc - mod(nwork, nproc)
       ip = (myid + 1)*n + max(0, myid + 1 - k)
       if (n > 0 .or. myid >= k) then
          vc_mks_cql = 3*sqrt(2*xkt(ip_i(ip), ip_j(ip))/xm)
          UminPara = -1; UmaxPara = 1
       end if
    end if

    call profstart('QL setup')
    call zfun_vec_init
    if (with_grad) call ql_gradient_init
    call set_modes(md, nkx2 - nkx1 + 1, nky2 - nky1 + 1, xkxsav(nkx1:nkx2), xkysav(nky1:nky2), &
         exk(nkx1:nkx2, nky1:nky2), eyk(nkx1:nkx2, nky1:nky2), ezk(nkx1:nkx2, nky1:nky2))

    ! largest argument of the Bessel functions
    xmax = 0
    a = maxval(abs(md%kx))**2 + maxval(abs(md%ky))**2
    do ip = 1 + myid, nwork, nproc
       call new_point(ip_i(ip), ip_j(ip), pt)
       kmax = sqrt(a + pt%kphi**2) + 1e-8_r8
       xmax = max(xmax, 1.001_r8*kmax*abs(bessel_factor(pt))*maxval(sp%up))
    end do
    call bessel_table(sp, xmax)
    call nodes_needed(nzeta_wdot, xmax/maxval(sp%up), nnode, npt)
    call nodes_needed(nzeta_wdot, min(0.4999_r8, xmax/maxval(sp%up)), n, npt)
    nnode = max(nnode, n)                                    ! small arguments have a finer spacing

    call make_list
    allocate(added(nnoderho))
    added = 0
    allocate(qvol(nuper, 4, nupar, nnoderho), res(4, nwork))
    qvol = 0; res = 0
    count_res = 0; count_pts = 0

    call profend('QL setup')
    call profstart('QL points')
    !$omp parallel default(shared) private(w, gw, pt, ratio, dfdup, dfdupar, df0up, df0upar, dper, gpar, fperp, &
    !$omp    n0, m0, alpha, vc, u0, emax, bratio, qlcoeff, wd, wall, fx, fy, a, i, j, k, n, ip, ni, mi) &
    !$omp    reduction(+: count_res, count_pts)
    allocate(w, gw)
    call new_work(w, md%nk, sp, nnode)
    allocate(ratio(nuper, nupar), n0(nuper), m0(nuper, nupar), dper(nuper), gpar(nupar), fperp(nuper))
    allocate(dfdup(nuper, nupar), dfdupar(nuper, nupar), df0up(nuper, nupar), df0upar(nuper, nupar))
    dfdup = 0; dfdupar = 0; dper = 0; gpar = 0; fperp = 0

    !$omp do schedule(dynamic, 1)
    do l = 1, size(list)
       ip = list(l)
       i = ip_i(ip); j = ip_j(ip)
       call new_point(i, j, pt)
       alpha = pt%alpha; vc = pt%vc
       u0 = vc/alpha
       emax = 0.5_r8*xm*vc**2
       bratio = min(1._r8, bmod_mid(i, j)/bmod(i, j))

       if (sp%maxwellian) then
          do ni = 1, nuper
             fperp(ni) = u0**3/pi**1.5_r8*exp(-sp%up(ni)**2*u0**2)
             dper(ni) = fperp(ni)*(-2*sp%up(ni)*u0**2)
          end do
          gpar = exp(-sp%upar**2*u0**2)
       else
          call midplane_distribution(rho(i, j), df0up, df0upar)
          if (bratio > 0) call map_off_midplane(bratio, df0up, df0upar, dfdup, dfdupar)
       end if

       call set_point(md, sp, pt, xx(nkx1:nkx2, i), yy(nky1:nky2, j), w)
       if (with_grad) then
          call ql_point_gradient(md, sp, pt, w, gw, dlnb(i, j), fperp, wall, fx, fy, count_res)
       else
          call ql_point(md, sp, pt, w, dper, gpar, dfdup, dfdupar, wd, fx, fy, want_all, fperp, wall, count_res)
       end if
       count_pts = count_pts + 1

       a = -pi/2*eps0*omgp2(i, j)/omgrf
       if (with_grad) then
          a = pi**1.5_r8*omgp2(i, j)*eps0/omgrf; wd = wall
       end if
       res(1, ip) = a*wd
       res(2, ip) = a*fx/(2*omgrf)
       res(3, ip) = a*fy/(2*omgrf)
       res(4, ip) = pt%kphi/omgrf*res(1, ip)
       if (want_all) res(1, ip) = pi**1.5_r8*omgp2(i, j)*eps0/omgrf*wall

       n = int(rho(i, j)/drho) + 1
       if (n <= nnoderho .and. any(w%used)) then
          if (.not. with_grad) call midplane_bins(bratio, n0, m0, ratio)
          qlcoeff = 1/(8*emax*dupara)*eps0*omgp2(i, j)/omgrf*2*pi*capr(i)*dx*dy
       end if
       if (n <= nnoderho) then
          do                                                 ! wait for the points before this one
             !$omp atomic read seq_cst
             k = added(n)
             if (k == turn(l)) exit
          end do
          if (with_grad) then
             call add_point_gradient(qlcoeff, bratio, w%q, qvol(1, 1, 1, n))
          else
             call add_point(qlcoeff, bratio, n0, m0, ratio, w%used, w%q, qvol(1, 1, 1, n))
          end if
          !$omp atomic write seq_cst
          added(n) = k + 1
       end if
    end do
    !$omp end do
    deallocate(w)
    !$omp end parallel

    call profend('QL points')
    call profcount('QL points', count_pts)
    call profcount('QL resonances', count_res)

    call dgsum2d(icontxt, 'All', ' ', 4, nwork, res, 4, -1, -1)
    call dgsum2d(icontxt, 'All', ' ', nuper*4, nupar*nnoderho, qvol, nuper*4, -1, -1)
    wdot(1:nnodex, 1:nnodey) = 0; fx0(1:nnodex, 1:nnodey) = 0
    fy0(1:nnodex, 1:nnodey) = 0; fz0(1:nnodex, 1:nnodey) = 0
    do ip = 1, nwork
       i = ip_i(ip); j = ip_j(ip)
       wdot(i, j) = res(1, ip); fx0(i, j) = res(2, ip); fy0(i, j) = res(3, ip); fz0(i, j) = res(4, ip)
    end do

    ! B and F can be negative: the sum over pairs of modes is not positive at every velocity. They
    ! used to be set to zero there, which added power.
    bqlavg = 0; cqlavg = 0; eqlavg = 0; fqlavg = 0
    do n = 1, nnoderho
       if (vol(n) == 0) cycle
       a = dldbavg(n)
       do mi = 1, nupar
          bqlavg(:, mi, n) = qvol(:, 1, mi, n)/vol(n)*a
          cqlavg(:, mi, n) = qvol(:, 2, mi, n)/vol(n)*a
          eqlavg(:, mi, n) = qvol(:, 3, mi, n)/vol(n)*a
          fqlavg(:, mi, n) = qvol(:, 4, mi, n)/vol(n)*a
       end do
    end do

  contains

    ! The points of this rank (every nproc-th one), one flux surface after the other in turn.
    ! The points of a surface are added to its sums in the order of the grid, so that the
    ! results do not depend on the number of threads. turn is the number of points of the
    ! same surface before this one. As a thread gets its point after those before it in the
    ! list, it never waits for one that nobody works on.
    subroutine make_list
      integer, allocatable :: seq(:), surf(:), key(:)
      integer :: cnt(nnoderho+1), n, k, ip, l
      n = (nwork - 1 - myid + nproc)/nproc
      if (nwork <= myid) n = 0
      allocate(list(n), turn(n), seq(n), surf(n), key(0:n))
      cnt = 0
      do k = 1, n
         ip = 1 + myid + (k-1)*nproc
         surf(k) = min(int(rho(ip_i(ip), ip_j(ip))/drho), nnoderho) + 1
         seq(k) = cnt(surf(k))
         cnt(surf(k)) = cnt(surf(k)) + 1
      end do
      key = 0                                                ! sort by seq: counting sort
      do k = 1, n
         key(seq(k)+1) = key(seq(k)+1) + 1
      end do
      do k = 1, n
         key(k) = key(k) + key(k-1)
      end do
      do k = 1, n
         l = key(seq(k)) + 1
         key(seq(k)) = l
         list(l) = 1 + myid + (k-1)*nproc
         turn(l) = seq(k)
      end do
    end subroutine make_list

    subroutine new_point(i, j, pt)
      integer, intent(in) :: i, j
      type(point_t), intent(out) :: pt
      pt%uxx = urot(i, j, 1, 1); pt%uxy = urot(i, j, 1, 2); pt%uxz = urot(i, j, 1, 3)
      pt%uyx = urot(i, j, 2, 1); pt%uyy = urot(i, j, 2, 2); pt%uyz = urot(i, j, 2, 3)
      pt%uzx = urot(i, j, 3, 1); pt%uzy = urot(i, j, 3, 2); pt%uzz = urot(i, j, 3, 3)
      pt%kphi = nphi/capr(i)
      if (pt%kphi == 0) pt%kphi = 1e-5_r8
      pt%omgc = omgc(i, j)
      pt%gradb = gradprlb(i, j)/bmod(i, j)
      pt%alpha = sqrt(2*xkt(i, j)/xm)
      pt%vc = vc_mks_cql
      if (sp%maxwellian) pt%vc = 3*pt%alpha
      pt%enorm = 0.5_r8*xm*pt%vc**2/1.6e-19_r8
      pt%bmag = omgc(i, j)*(xm/q)
      pt%omgrfc = omgrf
      if (rho(i, j) > 1) pt%omgrfc = omgrf*cmplx(1._r8, xnuomga(i, j), r8)
    end subroutine new_point

    ! k_perp u_perp times this is the argument of the Bessel functions, as in set_point
    real(r8) function bessel_factor(pt)
      type(point_t), intent(in) :: pt
      real(r8) :: wc
      wc = pt%bmag*sp%zspec*9.58084e+07_r8/sp%aspec
      bessel_factor = 2.99792458e8_r8/sqrt(0.5_r8*938271998.38_r8*sp%aspec/pt%enorm)/wc
    end function bessel_factor

    ! derivatives of the CQL3D distribution on the midplane, as cql3d_dist
    subroutine midplane_distribution(rho, dup, dupar)
      real(r8), intent(in) :: rho
      real(r8), intent(out), dimension(nuper, nupar) :: dup, dupar
      real(r8) :: a
      integer :: i, k
      i = 1
      do k = 1, n_psi - 1
         if (rho >= rho_a(k) .and. rho < rho_a(k+1)) i = k
      end do
      if (rho >= rho_a(n_psi)) i = n_psi
      if (i == n_psi) then
         dup = df_cql_uprp(:, :, i); dupar = df_cql_uprl(:, :, i)
      else
         a = (rho - rho_a(i))/(rho_a(i+1) - rho_a(i))
         dup = df_cql_uprp(:, :, i) + (df_cql_uprp(:, :, i+1) - df_cql_uprp(:, :, i))*a
         dupar = df_cql_uprl(:, :, i) + (df_cql_uprl(:, :, i+1) - df_cql_uprl(:, :, i))*a
      end if
    end subroutine midplane_distribution

    ! the same off the midplane, by conservation of energy and magnetic moment
    subroutine map_off_midplane(bratio, dup0, dupar0, dup, dupar)
      real(r8), intent(in) :: bratio
      real(r8), intent(in), dimension(nuper, nupar) :: dup0, dupar0
      real(r8), intent(out), dimension(nuper, nupar) :: dup, dupar
      real(r8) :: argd, up0, upar0, a, b, d1, d2
      integer :: ni, mi, ni0, mi0
      dup = 0; dupar = 0
      do mi = 1, nupar
         do ni = 1, nuper
            argd = sp%up(ni)**2*(1 - bratio) + sp%upar(mi)**2
            if (argd <= 0) argd = 1e-6_r8
            up0 = sp%up(ni)*sqrt(bratio)
            upar0 = sign(sqrt(argd), sp%upar(mi))
            if (upar0 < sp%upar(1) .or. upar0 > sp%upar(nupar)) cycle
            ni0 = int((up0 - sp%up(1))/duperp) + 1
            mi0 = int((upar0 - sp%upar(1))/dupara) + 1
            d1 = dup0(ni0, mi0); d2 = dupar0(ni0, mi0)
            if (ni0 < nuper .and. mi0 < nupar) then
               a = (up0 - (sp%up(1) + (ni0 - 1)*duperp))/duperp
               b = (upar0 - (sp%upar(1) + (mi0 - 1)*dupara))/dupara
               d1 = d1 + (dup0(ni0+1, mi0) - d1)*a + (dup0(ni0, mi0+1) - d1)*b &
                    + (dup0(ni0+1, mi0+1) + d1 - dup0(ni0+1, mi0) - dup0(ni0, mi0+1))*a*b
               d2 = d2 + (dupar0(ni0+1, mi0) - d2)*a + (dupar0(ni0, mi0+1) - d2)*b &
                    + (dupar0(ni0+1, mi0+1) + d2 - dupar0(ni0+1, mi0) - dupar0(ni0, mi0+1))*a*b
            end if
            dupar(ni, mi) = d2*sp%upar(mi)/upar0
            dup(ni, mi) = d1*sqrt(bratio) + d2*sp%up(ni)/upar0*(1 - bratio)
         end do
      end do
    end subroutine map_off_midplane

    ! Bins of the midplane velocities (n0, m0), m0 = 0 outside u = 1, and the ratio of
    ! cos(theta) here to that on the midplane
    subroutine midplane_bins(bratio, n0, m0, ratio)
      real(r8), intent(in) :: bratio
      integer, intent(out) :: n0(nuper), m0(nuper, nupar)
      real(r8), intent(out) :: ratio(nuper, nupar)
      real(r8) :: argd, upar0, sq(nuper)
      integer :: ni, mi, m1(nuper), m2(nuper)
      do ni = 1, nuper
         sq(ni) = sqrt(1 - sp%up(ni)**2)
         m2(ni) = ceiling(sq(ni)*(nupar - 1)/2 + (nupar + 1)/2)
         m1(ni) = floor(-sq(ni)*(nupar - 1)/2 + (nupar + 1)/2)
         n0(ni) = nint((sp%up(ni)*sqrt(bratio) - sp%up(1))/duperp) + 1
      end do
      do mi = 1, nupar
         do ni = 1, nuper
            argd = sp%up(ni)**2*(1 - bratio) + sp%upar(mi)**2
            argd = merge(argd, 1e-6_r8, argd > 0)
            upar0 = sign(sqrt(argd), sp%upar(mi))
            m0(ni, mi) = nint((upar0 - sp%upar(1))/dupara) + 1
            ratio(ni, mi) = sp%upar(mi)/upar0
            if (m0(ni, mi) < 1 .or. m0(ni, mi) > nupar .or. mi < m1(ni) .or. mi > m2(ni) &
                 .or. n0(ni) < 1 .or. n0(ni) > nuper) m0(ni, mi) = 0
         end do
      end do
    end subroutine midplane_bins

    ! Adds B, C, E and F of a grid point to the bins of its flux surface. The factors map them to the
    ! midplane (Jaeger 2006, Eq. 23, with psi = B/Bmid = 1/bratio): local u_perp is sqrt(psi) times
    ! as large, so a midplane bin gets sqrt(psi) times as many of the local mesh points.
    subroutine add_point(f, bratio, n0, m0, ratio, used, q, qvol)
      real(r8), intent(in) :: f, bratio, ratio(nuper, nupar), q(nuper, 4, nupar)
      integer, intent(in) :: n0(nuper), m0(nuper, nupar)
      logical, intent(in) :: used(nupar)
      real(r8), intent(inout) :: qvol(nuper, 4, nupar)
      real(r8) :: fb, fe, ff
      integer :: ni, mi, n, m
      if (bratio <= 0) return                                ! no midplane
      fb = f/sqrt(bratio); fe = f*sqrt(bratio); ff = f*bratio
      do mi = 1, nupar
         if (.not. used(mi)) cycle
         do ni = 1, nuper
            m = m0(ni, mi)
            if (m < 1) cycle
            n = n0(ni)
            qvol(n, 1, m) = qvol(n, 1, m) + fb*q(ni, 1, mi)
            qvol(n, 2, m) = qvol(n, 2, m) + f*ratio(ni, mi)*q(ni, 2, mi)
            qvol(n, 3, m) = qvol(n, 3, m) + fe*ratio(ni, mi)*q(ni, 3, mi)
            qvol(n, 4, m) = qvol(n, 4, m) + ff*ratio(ni, mi)**2*q(ni, 4, mi)
         end do
      end do
    end subroutine add_point

    ! The same as midplane_bins and add_point with the results of ql_point_gradient, where c and e
    ! contain u_par, and f u_par**2. So they are finite where particles turn. Those with
    ! |u_par| < dupara/2 have half of their weight in each direction.
    subroutine add_point_gradient(f, bratio, q, qvol)
      real(r8), intent(in) :: f, bratio, q(nuper, 4, nupar)
      real(r8), intent(inout) :: qvol(nuper, 4, nupar)
      real(r8) :: a, upar0, s
      integer :: ni, mi, n, m, k
      if (bratio <= 0) return
      do mi = 1, nupar
         do ni = 1, nuper
            if (sp%up(ni)**2 + sp%upar(mi)**2 > (1 + dupara/2)**2) cycle
            upar0 = sqrt(max(sp%up(ni)**2*(1 - bratio) + sp%upar(mi)**2, dupara**2/4))
            n = nint((sp%up(ni)*sqrt(bratio) - sp%up(1))/duperp) + 1
            do k = -1, 1, 2
               s = k*upar0
               a = f
               if (abs(sp%upar(mi)) < dupara/4) then
                  a = f/2
               else if (k*sp%upar(mi) < 0) then
                  cycle
               end if
               m = nint((s - sp%upar(1))/dupara) + 1
               if (m < 1 .or. m > nupar .or. n < 1 .or. n > nuper) cycle
               qvol(n, 1, m) = qvol(n, 1, m) + a/sqrt(bratio)*q(ni, 1, mi)
               qvol(n, 2, m) = qvol(n, 2, m) + a/s*q(ni, 2, mi)
               qvol(n, 3, m) = qvol(n, 3, m) + a*sqrt(bratio)/s*q(ni, 3, mi)
               qvol(n, 4, m) = qvol(n, 4, m) + a*bratio/s**2*q(ni, 4, mi)
            end do
         end do
      end do
    end subroutine add_point_gradient

  end subroutine ql_myra_write

end module ql_operator
