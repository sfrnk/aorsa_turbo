*----------------------------------------------------------------------
*     AORSA2D: RF field in the poloidal cross-section of a tokamak or of a
*     mirror, with the conductivity of a hot plasma to all orders in the
*     gyroradius. Results: aorsa2d.nc. Log: standard output
*----------------------------------------------------------------------

      program aorsa2dMain

      use rotation_mod
      use mode_sum, only: sum_mode, sum_ql, sum_finish, write_ql
      use species_io
      use fine_averages_mod, only: fine_averages
      use size_mod

      use mpi

      use wdot_check_mod

      use ql_operator

      use wave_solver, npoints_wave => npoints
      use dist_kernel, only: dist_can_do
      use electron_ztable
      use ono_dispersion_mod, only: ono_dispersion

      use prof_mod
      use nc_out
      use cql3d_input, only: cql3d_read

      use dump_mod

      use aorsa2din_mod

      implicit none

!     constants
      real,    parameter ::  q = 1.6e-19, qe = -q
      complex, parameter :: zi = cmplx(0.0,1.0)
      real,    parameter :: eps0 = 8.85e-12, pi = 3.141592654,
     &       twopi = 2.0 * pi,
     &       xmu0 = 1.26e-06, clight = 1.0 / sqrt(eps0 * xmu0)

      integer :: k
      integer  :: n_upper, n_lower, m_upper, m_lower
      integer :: jdisp, mdisp

      real  :: zetai_max, zetai_min, zetai, dKdL_max, dKdL_min

*     computed Z table: target grid spacings and cap on dKdL points
      real, parameter :: dzeta_tab = 0.01, ddKdL_tab = 0.002
      integer, parameter :: mtable_max = 101
      real :: zt_span, zt_lo, zt_hi, dk_span, dk_lo, dk_hi
      real :: sin_antang, cos_antang
      real :: antang_rad

      real :: i_ant
      real :: drho1
      real  :: Temin0
      real  :: spa_cold, spa_slow, spa_fast, c_ehst, bmaxa
      real :: xmut2,eta0, ceta, damp, r1, xm1, c1, afit, yt, cfit, xnexp
      real :: xjtild, signkz
      real :: ydiff, ydiff_min, xkprl
      real  :: akprl
      real  :: xk_cutoff, rmaxis, zmaxis, z0, ptot_wdot, xj,
     &   p_artificial
      real  :: akprl_min

      integer :: jmid, l, n_ono, m_ono
      integer :: jfinish i_seg, i0, j0, loc(2)

      integer  :: nxmx, nymx
      integer nmax, mmax
      real  :: a1

      integer :: nd
      integer :: nrow

      integer :: mkdim1, mkdim2

      integer :: nkdim1, nkdim2, nkx1, nkx2, nky1, nky2, iant, jant

      real  :: kperp_max, valfven, kalfven
      real ::  kperp_max_actual

      real  :: yant_max, a, epsa, rmaxa, rmina

      real  :: flimiter, parabola, caprmax, caprmin, rmax

      real :: time, tsolve

      real :: ops

      real :: dpsiant
      real, allocatable :: shape_ant(:,:)

      real  :: UminPara, UmaxPara

      integer :: nrhomax, nthetamax

      integer, parameter ::
     &     ntable    = 2000,
     &     mtable    = 2000
      character(len=64), external :: git_version

      complex :: z0_table1(ntable, mtable)
      complex :: z1_table1(ntable, mtable)
      complex :: z2_table1(ntable, mtable)
      real    :: zetai_table(ntable), dKdL_table(mtable)

      parameter (nxmx = nmodesmax) !from size_mod, but used to set lwork for scalapack
      parameter (nymx = mmodesmax)

      parameter (nrhomax = nmodesmax * 2)
      parameter (nthetamax = nmodesmax * 2)

      parameter (nkdim1 = - nmodesmax / 2)
      parameter (nkdim2 =   nmodesmax / 2)

      parameter (mkdim1 = - mmodesmax / 2)
      parameter (mkdim2 =   mmodesmax / 2)

      integer :: nsum

*     major radius and field on the axis, height of the box
      real :: rt, b0, ymax
*     grid point whose matrix row is checked and whose lines are printed
      integer :: idiag, jdiag

*     power to which each mode is scaled, temperatures of iprofile = 5, 6
      real :: prfin_mode, t_state(nrho_max, 0:6)

      !JCW Fix number of flux surfaces for quantities
      integer, parameter :: n_psi_dim = 64

      integer :: n_psi

      real  :: rho_a(n_psi_dim)

      real, dimension(:),     allocatable :: UPERP, UPARA

      integer  :: i_psi_eq

      integer :: info

      real  :: alphae

      real :: xkxsav(nkdim1 : nkdim2), xkysav(mkdim1 : mkdim2), ptot,
     &   ptot_edge, pcito2, pcrto2, powtot, pscale, xnustar, thetamax,
     &   dtheta

      real :: wdot_edge

      real  :: shape

      complex, dimension(:,:), allocatable :: xx, yy

      real :: dldb_tot12(nxmx, nymx)

*     rotation from the lab frame (x, y, phi) to (alpha, beta, b) at
*     (i, j), row alpha, beta or b; and its derivatives: x, y, xx, yy, xy
      real, allocatable :: urot(:,:,:,:), durot(:,:,:,:,:)

*     less than this counts as zero (fractions of a density, sums ...)
      real, parameter :: eps100 = 100. * epsilon(1.0)

*     ------------------------------------------------------------------
*     By species: 0 electrons, 1 to 6 ions
*     ------------------------------------------------------------------
      integer :: ndist_sp(0:6), is
*     numbers of the species in the plasma, for the output
      integer, allocatable :: sp(:)
*     mass, charge, temperature on the axis and at the edge in J, density
*     on the axis, and the same relative to that of the electrons
      real :: xm_sp(0:6), q_sp(0:6), t0_sp(0:6), tlimj_sp(0:6),
     &   xn0_sp(0:6), eta_sp(0:6)
*     inputs: mass and charge number, density on the axis and at the edge,
*     temperature on the axis and at the edge in eV, exponents of the
*     profiles of density and temperature
      real, dimension(0:6) :: amu_sp, z_sp, xnc_sp, xnlim_sp, alphan_sp,
     &   betan_sp
      real, dimension(0:6) :: t0ev_sp, tlim_sp, alphat_sp, betat_sp
*     minimum density and temperature outside of the plasma
      real :: nmin_sp(0:6), tmin_sp(0:6)
*     gyroradius, thermal velocity, cyclotron frequency on the axis, and
*     k_perp rho_i of the fast wave
      real, dimension(6) :: rhoi0_sp, vthi0_sp, omgci0_sp, kperprhoi_sp
      character(3), parameter :: xyz = 'xyz'
      real :: charge
*     on the grid (i, j, species): temperature, density, cyclotron and
*     square of the plasma frequency
      real, dimension(:,:,:), allocatable :: xkt_sp, xn_sp, omgc_sp,
     &   omgp2_sp
*     plasma current (i, j, component, species), 1/2 Re(E*.J), wdot
      complex, dimension(:,:,:,:), allocatable :: xjp_sp
      real, dimension(:,:,:), allocatable :: redotj_sp, wdot_sp
*     forces
      real, dimension(:,:,:), allocatable :: fx0_sp, fy0_sp, fz0_sp
*     flux surface averages (rho, species), _int: integrals over rho
      real, dimension(nrhomax, 0:6) :: xnavg_sp, redotjavg_sp,
     &   xktavg_sp, wdotavg_sp, wdot_ql_sp, fz0avg_sp, wdot_ql_int_sp
*     absorbed power and its percentage, from wdot, from the quasilinear
*     coefficients, and from E*.J
      real, dimension(0:6) :: p_sp, p_ql_sp, pedotj_sp
*     quasilinear coefficients (u_perp, u_par, rho, 1 to 4 = B, C, E, F)
      type :: ql_t
         real, allocatable :: c(:,:,:,:)
      end type ql_t
      type(ql_t) :: ql(0:6)
*     derivatives of the CQL3D distribution (u_perp, u_par, rho, species),
*     only set for species that have one; velocity for u = 1
      real, dimension(:,:,:,:), allocatable :: df_cql_uprp_sp,
     &   df_cql_uprl_sp
      real, dimension(0:6) :: vc_mks_sp, vc_cgs_sp

*     ---------------------
*     2D allocatable arrays
*     ---------------------

      complex, dimension(:,:), allocatable :: ealphak
      complex, dimension(:,:), allocatable :: ebetak
      complex, dimension(:,:), allocatable :: ebk

      complex, dimension(:,:), allocatable :: fdksav
      complex, dimension(:,:), allocatable :: feksav
      complex, dimension(:,:), allocatable :: ffksav
      complex, dimension(:,:), allocatable :: fgksav
      complex, dimension(:,:), allocatable :: faksav
      complex, dimension(:,:), allocatable :: fpksav
      complex, dimension(:,:), allocatable :: frksav
      complex, dimension(:,:), allocatable :: fqksav
      complex, dimension(:,:), allocatable :: fsksav

      real, dimension(:,:), allocatable :: capd

      real, dimension(:,:), allocatable :: xkb

      integer :: nnodex, nnodey, i, j, jequat

      integer :: nnoderho, mnodetheta
      integer  :: n, m, nphi, ndata
      real :: xnurf, psio, psimag, psi_tor_max

      real :: rholim, xwleft
      real :: xkphi(nxmx), xkphi0, xkphia, xnphi
      real :: wphase, vthe, vphase, xk0, xn1, xmh, xme, omgrf, xmax,
     &   xlnlam
      complex ::  omgrfc
      real :: xjantx, xjanty, xjantz

      real :: capr(nxmx), xprime(nxmx), x(nxmx), dx, drdx(nxmx)

      real :: capr_flux(nrhomax, nthetamax),
     &   capz_flux(nrhomax, nthetamax)

      real :: rhon(nrhomax), thetam(nthetamax), rho_in, theta_in,
     &   capr_out, capz_out, dvol(nrhomax), darea(nrhomax),
     &   rn(nrhomax), rh(nrhomax), dn(nrhomax), dh(nrhomax), dr,
     &   an(nrhomax), bn(nrhomax), cn(nrhomax), yn(nrhomax),
     &   epsn(nrhomax), drho, capr_bpol_mid(nrhomax),
     &   bmod_midavg(nrhomax), fvol(nrhomax), dvolp(nrhomax)

      real :: ank(nrhomax), bnk(nrhomax), cnk(nrhomax), ynk(nrhomax)

      real :: dldbavg(nrhomax)

      !collisional quantities
      real :: qhat, omgti, vthi0, xnuii

      real :: xjprlavg(nrhomax)

      real :: capr_fzeta_avg(nrhomax)
      real  :: gpsi_avg(nrhomax), xjhat(nrhomax)
      real :: kpsi_avg(nrhomax), xkhat(nrhomax)

      real :: epsi_avg(nrhomax), dedpsi_avg(nrhomax)

      real  :: dedpsi(nxmx, nymx)
      real :: kimag_slow(nxmx), kimag_fast(nxmx), kimag_cold(nxmx)
      real :: muhat_avg(nrhomax), nu_star_avg(nrhomax),
     &   rhom1avg(nrhomax), qsafety_avg(nrhomax), ipsi_avg(nrhomax),
     &   gamma_avg(nrhomax), beta_avg(nrhomax)

      real :: taup, taup_inv

      real :: psi_dim_avg(nrhomax), gradprlb_avg(nrhomax),
     &   bdotf_avg(nrhomax), bmod2_avg(nrhomax)

      real :: drhodx, drhodxx, drhody, drhodyy, gradrho

      real, dimension(:,:), allocatable :: psi, rho, theta, rhohatx,
     &   rhohaty, theta0, psi_dim, by, btau, bzeta, bmod, bpol,
     &   capr_bpol, qsafety, bmod_mid, capr_bpol_mid2, rho_tor2d,
     &   psi_tor2d, omglh, xnuomea, xnuomia

      real  :: omglh2i
      real :: dbdx, dbdy, d2bdx2, d2bdy2
      real :: dpsidx, dpsidy, d2psidx2, d2psidy2, gradpsi, Ix, Iy, Iz
      complex :: dezdx, dezdy, deydx, dexdy
      real :: isq2

      real, dimension(:,:), allocatable :: bmod2, rhom1, bxn, byn, bzn,
     &   pressi, muhat, nu_star, ipsi, gradprlb, dlnb, rho_pol2d,
     &   psi_pol2d, drhodr, drhodz, dthedr, dthedz

      real :: cur_mod, cur_mod_max, npar
      integer :: i_cur_max, j_cur_max

      complex, dimension(:,:), allocatable :: acold, bcold, ccold,
     &   xkperp_cold, xkperp_cold2, ex, ey, ez, bxwave, bywave, bzwave,
     &   ealpha, ebeta, eb, eplus, eminus, ntilda_e,
     &   xb, xc, xd, xjx, xjy, xjz

      complex, dimension(:,:), allocatable :: xkperp2_slow,
     &        xkperp2_fast, P_a
      real, dimension(:,:), allocatable :: xkprl_a

      complex, dimension(:,:), allocatable :: xjpx, xjpy, xjpz,
     &   xjpx_lab, xjpy_lab, xjpz_lab, pc

      real :: xjtot, r_flow

      real, dimension(:,:), allocatable :: wdot, bdotf, capr_fzeta,
     &   uzeta, utheta, gpsi, omgexb, kpsi, fx0, fy0, fz0, fpsi0,
     &   ftheta0, redotj, pcre, pcim, xjprl, redotjt, redotji

      real :: pedotjt

      real  :: pt_ql

      complex  :: capk_perp, capk_x, left, right

      real  :: yprime(nymx), y(nymx), dy

*     wave equation: source, field at the points, field of the modes
      complex, allocatable, dimension(:, :) :: esrc, epoint, emode
      integer, allocatable :: all_modes(:)
      integer :: nbatch, ipt

      integer  :: myid, nproc, myrow, mycol
      integer  :: icontxt

      integer  :: ib

      real,    dimension(:,:), allocatable :: work

*     ---------------
*     allocate arrays
*     ---------------

      allocate ( xx(nkdim1 : nkdim2, 1 : nxmx),
     &           yy(mkdim1 : mkdim2, 1 : nymx) )

      allocate (work(nxmx, nymx))

      allocate(psi(nxmx, nymx), rho(nxmx, nymx), theta(nxmx, nymx),
     &   rhohatx(nxmx, nymx), rhohaty(nxmx, nymx), theta0(nxmx, nymx),
     &   psi_dim(nxmx, nymx), by(nxmx, nymx), btau(nxmx, nymx),
     &   bzeta(nxmx, nymx), bmod(nxmx, nymx), bpol(nxmx, nymx),
     &   capr_bpol(nxmx, nymx), qsafety(nxmx, nymx),
     &   bmod_mid(nxmx, nymx), capr_bpol_mid2(nxmx, nymx),
     &   rho_tor2d(nxmx, nymx), psi_tor2d(nxmx, nymx),
     &   omglh(nxmx,nymx), xnuomea(nxmx, nymx), xnuomia(nxmx, nymx))
      allocate(xkt_sp(nxmx, nymx, 0:6), xn_sp(nxmx, nymx, 0:6),
     &   omgc_sp(nxmx, nymx, 0:6), omgp2_sp(nxmx, nymx, 0:6))

      allocate (acold(nxmx, nymx), bcold(nxmx, nymx), ccold(nxmx, nymx),
     &   xkperp_cold(nxmx, nymx),  xkperp_cold2(nxmx, nymx),
     &   ex(nxmx, nymx), ey(nxmx, nymx), ez(nxmx, nymx),
     &   bxwave(nxmx, nymx), bywave(nxmx, nymx), bzwave(nxmx, nymx),
     &   ealpha(nxmx, nymx), ebeta(nxmx, nymx), eb(nxmx, nymx),
     &   eplus(nxmx, nymx), eminus(nxmx, nymx),
     &   ntilda_e(nxmx,nymx),
     &   xb(nxmx, nymx), xc(nxmx, nymx), xd(nxmx, nymx))

      allocate (xkperp2_slow(nxmx, nymx), xkperp2_fast(nxmx, nymx) )
      allocate (xkprl_a(nxmx, nymx) )
      allocate (P_a(nxmx, nymx) )

      allocate(urot(nxmx, nymx, 3, 3), durot(nxmx, nymx, 3, 3, 5),
     &   bmod2(nxmx, nymx), rhom1(nxmx, nymx), bxn(nxmx, nymx),
     &   byn(nxmx, nymx), bzn(nxmx, nymx), pressi(nxmx, nymx),
     &   muhat(nxmx, nymx), nu_star(nxmx, nymx), ipsi(nxmx, nymx),
     &   gradprlb(nxmx, nymx), rho_pol2d(nxmx, nymx), dlnb(nxmx, nymx),
     &   psi_pol2d(nxmx, nymx), drhodr(nxmx, nymx), drhodz(nxmx, nymx),
     &   dthedr(nxmx, nymx), dthedz(nxmx, nymx), xjx(nxmx, nymx),
     &   xjy(nxmx, nymx), xjz(nxmx, nymx))

      allocate(wdot(nxmx, nymx), bdotf(nxmx, nymx),
     &   capr_fzeta(nxmx, nymx), uzeta(nxmx, nymx), utheta(nxmx, nymx),
     &   gpsi(nxmx, nymx), omgexb(nxmx, nymx), kpsi(nxmx, nymx),
     &   fx0(nxmx, nymx), fy0(nxmx, nymx), fz0(nxmx, nymx),
     &   fpsi0(nxmx, nymx), ftheta0(nxmx, nymx), redotj(nxmx, nymx),
     &   pcre(nxmx, nymx), pcim(nxmx, nymx), xjprl(nxmx, nymx),
     &   redotjt(nxmx, nymx), redotji(nxmx, nymx))
      allocate(redotj_sp(nxmx, nymx, 0:6), wdot_sp(nxmx, nymx, 0:6),
     &   fx0_sp(nxmx, nymx, 0:6), fy0_sp(nxmx, nymx, 0:6),
     &   fz0_sp(nxmx, nymx, 0:6))

      allocate(xjp_sp(nxmx, nymx, 3, 0:6))

      allocate(xjpx(nxmx, nymx), xjpy(nxmx, nymx),
     &   xjpz(nxmx, nymx), xjpx_lab(nxmx, nymx), xjpy_lab(nxmx, nymx),
     &   xjpz_lab(nxmx, nymx), pc(nxmx, nymx))

c     zero what is only set for species that are present or calculated
      xjp_sp(:,:,:,1:6) = 0.0
      redotj_sp(:,:,1:6) = 0.0
      wdot_sp = 0.0 ; wdot = 0.0
c     forces: only set when nzeta_wdote or nzeta_wdoti > 0
      fx0_sp = 0.0 ; fy0_sp = 0.0 ; fz0_sp = 0.0
      ntilda_e = 0.0
c     only set at interior points with rho below rhomax
      omgexb = 0.0 ; uzeta = 0.0 ; utheta = 0.0

      allocate ( fdksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( feksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( ffksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( fgksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( faksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( fpksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( frksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( fqksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( fsksav(nkdim1 : nkdim2, mkdim1 : mkdim2) )

      allocate(capd(nxmx, nkdim1 : nkdim2))

      allocate(xkb(nxmx, nkdim1 : nkdim2))

      allocate ( ealphak(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( ebetak(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( ebk(nkdim1 : nkdim2, mkdim1 : mkdim2) )

      capr=0.0; xprime=0.0; x=0.0; drdx=0.0

*     --------------------------
*     setup parallel environment
*     --------------------------

*     -----------------------------------------
*     some environment may not require mpi_init
*     -----------------------------------------
      call profstart('total')
      call profstart('mpi_init')
      call mpi_init( info )

      call profend('mpi_init')
      call default_threads
      call profstart('initialization')
      call blacs_pinfo( myid, nproc )
      open(unit=63, file='aorsa2d.in',
     &          status='old', form='formatted')
      call read_inputs(63, nproc, myid .eq. 0)
      close(63)

*     symmetric operator (doc/symmetric_operator.md): nzfun = 1 selects
*     the gradients of B along the field lines, with opposite signs in
*     the two halves of the average. No broadening in either case
      sym_op = symmetric_op
      if (sym_op .ne. 0) then
         sym_grad = nzfun .eq. 1
         nzfun = 0
      end if

*     inputs by species. The density of ion 1 follows from neutrality
      ndist_sp = [0, ndisti1, ndisti2, 0, 0, 0, 0]
      z_sp = [-1.0, z1, z2, z3, z4, z5, z6]
      amu_sp = [0.0, amu1, amu2, amu3, amu4, amu5, amu6]
      xnc_sp = [xn0, 0.0, xn2, xn3, xn4, xn5, xn6]
      xnlim_sp = [xnlim, 0.0, xn2lim, xn3lim, xn4lim, xn5lim, xn6lim]
      alphan_sp = [alphan, 0.0, alphan2, alphan3, alphan4, alphan5,
     &             alphan6]
      betan_sp = [betan, 0.0, betan2, betan3, betan4, betan5, betan6]
      tlim_sp = [telim, tilim, ti2lim, ti3lim, ti4lim, ti5lim, ti6lim]
      alphat_sp = [alphate, alphati, alphati2, alphati3, alphati4,
     &             alphati5, alphati6]
      betat_sp = [betate, betati, betati2, betati3, betati4, betati5,
     &            betati6]
*     density over that of the electrons; 1 and 2 are set below
      eta_sp = [1.0, 0.0, 0.0, eta3, eta4, eta5, eta6]

*     with several modes only their sum is scaled to prfin
      prfin_mode = prfin
      if (nphi_number .gt. 1) prfin_mode = 0.0

      idiag = nmodesx / 2
      jdiag = nmodesy / 2

      call blacs_get(-1,0, icontxt)

*     --------------------
*     setup processor grid
*     --------------------
*     -------------------------------------------------------
*     1 x n processor grid would simplify pivoting
*     n x 1 processor grid would simplify eqnx,eqny,eqnz
*     sqrt(n) x sqrt(n) normally would give best performance
*     -------------------------------------------------------
      call blacs_gridinit( icontxt, 'column-major', nprow,npcol)
      call blacs_gridinfo( icontxt, nprow, npcol, myrow, mycol)
      if (myid==0) write(6, '(/3a, i0, a, i0, a)') ' AORSA2D ',
     &   trim(git_version()), ', ', nprow, ' x ', npcol, ' ranks'

      call profend('initialization')

*     ----------------
*     loop over nphis
*     ----------------
      if (myid==0) then
         call nc_create('aorsa2d.nc', nphi_number)
         call write_inputs
      end if

      nsum_loop: do nsum = 1, nphi_number

         if (myid==0) call nc_mode(nsum)

         capd = 0.0
         xkb = 0.0

         nphi = nphi_array(nsum)

         signkz =  1.0
         if(nphi .lt. 0) signkz = -1.0

         ceta = 8.27
         xnexp = 2.48
         cfit = .0987
         afit = 12.3
         damp = 23.83/(0.678 + zeffcd)

      call profstart('initialization')

      nkx2 = nmodesx / 2
      nkx1 = - nmodesx / 2 + 1
      nnodex = nmodesx
      nnodey = nmodesy

      nnoderho = nnodex / 2
      mnodetheta = nnodey / 2

      nky2 = nmodesy / 2
      nky1 = - nmodesy / 2 + 1

c      jequat  = nnodey / 2

      rholim = sqrt(psilim)

      if(te0 .eq. 0.0)te0 = ti0

      t0ev_sp = [te0, ti0, ti02, ti03, ti04, ti05, ti06]
      t0_sp = t0ev_sp * q

      qhat = qavg0

      xme = 9.11e-31
      xmh = 1.67e-27
      xm_sp = amu_sp * xmh
      xm_sp(0) = xme
      q_sp = z_sp * q
      q_sp(0) = qe

      xlnlam = 20.0

      if (nphi==0) then
         xkphi0 = 1.0e-10
         xkphia = 1.0e-10
      else
         xkphi0 = nphi / 1.68
         xkphia = nphi / (rant+1e-5)
      end if

      xnurf = freqcy

      omgrf = twopi * xnurf
      omgrfc = omgrf*(1.+zi*xnuome)

      vphase = omgrf / xkphi0
      vthe = sqrt(t0_sp(0) / xme)
      wphase = 0.0
      if(vthe .ne. 0.0)wphase = vphase / vthe

      xk0 = omgrf / clight

      if (myid==0) then
         write(6, '(/a, i0, a, i0, a, i0)') ' Toroidal mode ', nsum,
     &      ' of ', nphi_number, ', nphi = ', nphi
         write(6, '(a, i0, a, i0)') '   Fourier modes  ', nnodex, ' x ',
     &      nnodey
      end if
      call show('frequency', xnurf, 'Hz')

      tlimj_sp = tlim_sp * q

      call profend('initialization')

      call profstart('equilibrium')

*------------------------------------------
*     Flux surfaces from EQDSK (ga version)
*------------------------------------------
      call blacs_barrier(icontxt, 'All')

         call profstart('eqdsk_setup')
         call eqdsk_setup(myid, eqdsk, nmodesx, nmodesy,
     &      rwleft, rwright, ytop, ybottom,
     &      rmaxis, zmaxis, b0, psio, psimag, psi_tor_max,
     &      bxn, byn, bzn, bmod, psi_pol2d, rho_pol2d, qsafety,
     &      bmod_mid,  capr_bpol_mid2,  capr_bpol_mid, rho_tor2d,
     &      i_psi_eq, dldb_tot12, dldbavg, n_prof_flux, rhomax)

         call profend('eqdsk_setup')
         call blacs_barrier(icontxt, 'All')
!JCW b0 is a normalization and reference field strength

         rt = rmaxis

         z0 = zmaxis

*        ----------------------------------------------------
*        Default:  if n_prof_flux equals 0, use poloidal flux
*        ----------------------------------------------------

            do i = 1, nnodex
               do j = 1, nnodey
                  rho(i,j) = rho_pol2d(i,j)
                  psi(i,j) = psi_pol2d(i,j)
                  psi_dim(i,j) = psi(i,j) * psio
               end do
            end do

*        --------------------------------------------------------------
*        Alternate: if n_prof_flux does not equal 0,  use toroidal flux
*        Note:  Here we use toroidal flux  inside rho_pol = 1.0
*                       and poloidal flux outside rho_pol = 1.0!!
*        --------------------------------------------------------------
         if(n_prof_flux .ne. 0)then
            do i = 1, nnodex
               do j = 1, nnodey
                  psi_tor2d(i,j) = rho_tor2d(i,j)**2

                  if(rho(i,j) .lt. 1.0)then
                     rho(i,j) = rho_tor2d(i,j)
                     psi(i,j) = psi_tor2d(i,j)
                     psi_dim(i,j) = psi(i,j) * psi_tor_max
                  end if

               end do
            end do
         end if

*        -------------------------------------------------------
*        Recalculate rnz and vphase with major radius from eqdsk
*        --------------------------------------------- ---------
         if (eqtype=='mirror') then !JCW mirror
            xkphi0 = nphi / antlen  !really ~kz,kr !rant not known yet
         else
            xkphi0 = nphi / rt
         end if
         if(xkphi0 .eq. 0.0)xkphi0 = 1.0e-10
         if(xkphia .eq. 0.0)xkphia = 1.0e-10

         vphase = omgrf / xkphi0

         wphase = 0.0
         if(vthe .ne. 0.0)wphase = vphase / vthe

         call head('Equilibrium: '//trim(eqtype)//', '//trim(eqdsk))
         call show('grid in R, from', rwleft, 'm')
         call show('   to', rwright, 'm')
         call show('grid in Z, from', ybottom, 'm')
         call show('   to', ytop, 'm')
         call show('axis, R', rmaxis, 'm')
         call show('axis, Z', zmaxis, 'm')
         call show('field on the axis', b0, 'T')
         call show('poloidal flux, edge - axis', psio, 'Wb/rad')
         if (eqtype == 'tokamak')
     &      call show('toroidal flux', psi_tor_max, 'Wb/rad')

         do is = 1, 6
            omgci0_sp(is) = q_sp(is) * b0 / xm_sp(is)
            vthi0_sp(is) = sqrt(2.0 * t0_sp(is) / xm_sp(is))
            rhoi0_sp(is) = vthi0_sp(is) / omgci0_sp(is)
         end do

         do j = 1, nnodey
            do i = 1, nnodex
               btau(i,j) = sqrt(bxn(i,j)**2 + byn(i,j)**2)
               bpol(i,j) = btau(i,j) * bmod(i,j)
               bzeta(i,j) = bzn(i,j)

*              ---------------------------
*              Calculate rotation matrix U : U.X = (xperp1,xperp2,x||) ; ||U||=1
*              ---------------------------

               urot(i,j,:,:) = rotation([bxn(i,j), byn(i,j), bzn(i,j)])
            end do
         end do

      xwleft = rwleft - rt

*     --------------------------------
*     Distribution function from CQL3D
*     --------------------------------

      allocate(UPERP(nuper), UPARA(nupar))
      UPERP = 0.0
      UPARA = 0.0

      if (any(ndist_sp .ne. 0)) then
         allocate(df_cql_uprp_sp(nuper, nupar, n_psi_dim, 0:6),
     &      df_cql_uprl_sp(nuper, nupar, n_psi_dim, 0:6))
         do is = 0, 6
            if (ndist_sp(is) .eq. 0) cycle
            df_cql_uprp_sp(:,:,:,is) = 0.0
            df_cql_uprl_sp(:,:,:,is) = 0.0
         end do

         call profstart('CQL3D distributions')
         call blacs_barrier(icontxt, 'All')
         do is = 1, 2
            if (ndist_sp(is) .eq. 1) call read_distribution(is)
         end do
         call profend('CQL3D distributions')

      else

c        not used, but passed as arguments
         allocate(df_cql_uprp_sp(1, 1, 1, 0:6),
     &            df_cql_uprl_sp(1, 1, 1, 0:6))
      end if

      xmax = rwright - rwleft  !JCW check inputs
      ymax = ytop - ybottom

*--------------------------------------------
*--   Define x mesh: x(i), xprime(i), capr(i)
*--------------------------------------------
c--   xprime: 0 to xmax
c--   x(i) : -xmax / 2.0   to   xmax / 2.0
      dx = xmax / nnodex

!> Define x'= x_i+dx/2. , x = x' + x_{left} , R=capr=R_t+x,  k_phi=n_{phi}/R
      do i = 1, nnodex
         xprime(i) = (i-1) * dx + dx / 2.0
c--   Note: the code gives slightly smoother results with dx/2.0 added
         x(i) = xprime(i) + xwleft
         capr(i) = rt + x(i)
         if (capr(i).lt.1.e-3) then !avoid div by 0 on the axis of a mirror
            xkphi(i) = nphi / 1.e-3  !JCW flag this, might be a better way to handle
         else
            xkphi(i) = nphi / capr(i)
         end if
      end do

!     JCW if rt is 0 or nearly zero, set min kpar to 1/4 (1/rmax)
      if (rt > 1.e-3) then !1mm
         akprl_min = 0.25 * abs(nphi / rt)
      else
         akprl_min = 0.25 / capr(nnodex-1)
c      akprl_min = abs(nphi / rt)
      end if

      do i = 2, nnodex - 1
         drdx(i) = (capr(i+1) - capr(i-1) ) / (2.0 * dx)
      end do
      drdx(1) = (capr(2) - capr(1)) / dx
      drdx(nnodex) = (capr(nnodex) - capr(nnodex -1)) / dx

*     -----------------------------------
*     Define y mesh: y(j), yprime(j)
*     -----------------------------------
c--   yprime: 0 to ymax
c--   y(j) : -ymax / 2.0   to   ymax / 2.0
      dy = ymax / nnodey

      do j = 1, nnodey
         yprime(j) = (j-1) * dy
     &      + dy / 2.0
c--      Note: the code gives slightly smoother results with dy/2.0 added
         y(j) = yprime(j) + ybottom
      end do

      jdisp = int((ydisp - ybottom - dy / 2.0) / dy) + 1

*--------------------------------------
*     find jmid = j in equatorial plane
*--------------------------------------
      ydiff_min = 100.0
      do j = 1, nnodey
         ydiff = abs(y(j) - zmaxis)
         if (ydiff .lt. ydiff_min) then
            jmid = j
            ydiff_min = ydiff
         end if
      end do

      jequat = jmid

!JCW theta def for mirrors? el instead?
*-------------------------------------------
*     define theta(i,j)
*        theta0(i,j) : -pi / 2.0  to  pi / 2.0
*        theta(i,j)  :       0.0  to  2.0 * pi
*-------------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey
            if(y(j) .ne. 0.0 .or. x(i) .ne. 0.0) then
               theta0(i,j) = atan2(y(j), x(i))
               if(theta0(i,j) .ge. 0.0) theta(i,j) = theta0(i,j)
               if(theta0(i,j) .lt. 0.0) theta(i,j) =
     1                                       theta0(i,j) + twopi
            end if
         end do
      end do

*----------------------------------------------------
*     Calculate derivatives of rho(i,j) and theta(i,j)
*-----------------------------------------------------
      drhodr = 0.
      drhodz = 0.
      dthedr = 0.
      dthedz = 0.

      do i = 2, nnodex - 1
         do j = 2, nnodey - 1
            drhodr(i,j) = (rho(i+1, j) - rho(i-1, j)) / (2.0 * dx)
            drhodz(i,j) = (rho(i, j+1) - rho(i, j-1)) / (2.0 * dy)
            dthedr(i,j) = (theta(i+1, j) - theta(i-1, j)) / (2.0 * dx)
            dthedz(i,j) = (theta(i, j+1) - theta(i, j-1)) / (2.0 * dy)
         end do
      end do

*-----------------------------
*     Define rho mesh: rhon(n)
*------------------------------
c--   rhon: 0 to rhomax
c      rhomax = 1.0
      drho = rhomax / (nnoderho - 1)
      do n = 1, nnoderho
         rhon(n) = (n-1) * drho
      end do

*---------------------------------
*     Define theta mesh: thetam(m)
*---------------------------------
c--   thetam: 0 to 2pi
      thetamax = twopi
      dtheta = thetamax / (mnodetheta - 1)
      do m = 1, mnodetheta
         thetam(m) = (m-1) * dtheta
      end do

*---------------------------------------------------
*     Invert mesh to get capr(nnoderho, nnodetheta)
*                    and capz(nnoderho, nnodetheta)
*---------------------------------------------------
      do n = 1, nnoderho
         do m = 1, mnodetheta
            rho_in = rhon(n)
            theta_in = thetam(m)

            call invert(rho_in, theta_in, capr_out, capz_out,
     &         nnodex, nnodey, nxmx, nymx, rho, theta, capr, y, myid,
     &         drhodr, drhodz, dthedr, dthedz, xj)

            capr_flux(n,m) = capr_out
            capz_flux(n,m) = capz_out
         end do
      end do

      antang_rad = antang / 180. * pi
      sin_antang = sin(antang_rad)
      cos_antang = cos(antang_rad)

c--   note curden is in Amps per meter of toroidal length (2.*pi*rt).
! assumes thickness of strap is in major radial (x) direction
! really acts as a scale factor anyway to just keep it consistent      
      xjantx = curdnx / dx
      xjanty = curdny / dx
      xjantz = curdnz / dx

*     ----------------------------------------
*     Set up r mesh for circular flux surfaces
*     ----------------------------------------
      j = jequat
      do i = 2, nnodex -1
         if(rho(i,j) .lt. 1. .and. rho(i-1,j) .ge. 1.)caprmin = capr(i)
         if(rho(i,j) .gt. 1. .and. rho(i-1,j) .le. 1.)caprmax =capr(i-1)
      end do

      rmax = (caprmax - caprmin) / 2.0

      do n = 1, nnoderho
         rn(n) = rhon(n) * rmax
         if (eqtype=='tokamak') then
            epsn(n) = rn(n) / rt
         else
            epsn(n) = 100.0
         end if
         dn(n) = rmax**2 / taue
      end do
      i0 = 0; j0=0
      do i = 1, nnodex
         do j = 1, nnodey
            n = int(rho(i,j) / drho) + 1
            if (n .eq. 1) then
               i0 = i
               j0 = j
            end if
         end do
      end do

      if(i0 .eq. 0 .and. j0 .eq. 0) then
         do i = 1, nnodex
            do j = 1, nnodey
               n = int(rho(i,j) / drho) + 1
               if (n .eq. 2) then
                  i0 = i
                  j0 = j
               end if
            end do
         end do

      end if
      loc=minloc(int(rho(1:nnodex,1:nnodey) / drho ))
      i0 = loc(1) ; j0 = loc(2)

      dr = drho * rmax

      do n = 1, nnoderho - 1
         rh(n) = (rn(n) + rn(n+1)) / 2.0
         dh(n) = (dn(n) + dn(n+1)) / 2.0
      end do
      rh(nnoderho) = 0.0
      dh(nnoderho) = 0.0

*     -------------------------------------
*     Calculate capr * bpol in the midplane
*     -------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey
            capr_bpol(i,j) = capr(i) * bpol(i,j)
            if (eqtype=='mirror' .or. capr(i).lt.1.e-3) then
               ipsi(i,j)= capr_bpol(i,j) ! the same makes the most sense
            else
               ipsi(i,j)= capr(i) * bzeta(i,j) * bmod(i,j) !because bmod to added from eqdsk setup for some reason
            end if
         end do
      end do

      do i = 1, nnodex
         do j = 1, nnodey
            call midplane(i, j, capr_bpol, capr_bpol_mid2(i,j),
     &          rho, nxmx, nymx, nnodex, nnodey, capr, rt, 0.0, jmid)
         end do
      end do

      call polavg(capr_bpol_mid2, capr_bpol_mid, rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvolp, fvol)

*     -----------------------
*     Calculate bmod_mid(i,j)
*     -----------------------
      do i = 1, nnodex
         do j = 1, nnodey
            call midplane(i, j, bmod, bmod_mid(i,j), rho,
     &                nxmx, nymx, nnodex, nnodey, capr, rt, b0, jmid)
         end do
      end do

      call polavg(bmod_mid, bmod_midavg, rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvolp, fvol)

*     ---------------
*     Antenna current
*     ---------------

      dpsiant = dpsiant0
      yant_max = antlen / 2.0

      if (.not. allocated(shape_ant)) allocate(shape_ant(nxmx, nymx))
      xjx = 0 ; xjy = 0 ; xjz = 0
      nant_loop: do k = 1, nant

      jant=int((yant(k) - ybottom) / dy) + 1
      if (jant > nnodey .or. jant < 1) stop 'jant out of bounds'      
*     rant = 0 with curved_ant: the antenna is at the input psiant
      if (rant .ne. 0.0 .or. .not. curved_ant) then
         iant=int((rant - rwleft) / dx) + 1
         if (iant > nnodex .or. iant < 1) stop 'iant out of bounds'
         if (k==1 .and. curved_ant) psiant = psi(iant, jant)
      end if

      call antenna_shape(yant(k), shape_ant)

      do i = 1, nnodex
         do j = 1, nnodey

            call deriv_x(psi, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dpsidx, d2psidx2)
            call deriv_y(psi, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dpsidy, d2psidy2)

            gradpsi = sqrt(dpsidx**2 + dpsidy**2)
            if (gradpsi .le. 1.0e-06)gradpsi = 1.0e-06

            Ix = - dpsidy / gradpsi * cos_antang
            Iy =   dpsidx / gradpsi * cos_antang
            Iz =   sin_antang

            xjx(i,j) = xjx(i,j)+xjantx * shape_ant(i,j) *
     &          Ix * exp(zi*phaseant(k))*ampant(k)
            xjy(i,j) = xjy(i,j)+xjanty * shape_ant(i,j) *
     &          Iy * exp(zi*phaseant(k))*ampant(k)
            xjz(i,j) = xjz(i,j)+xjantz * shape_ant(i,j) *
     &          Iz * exp(zi*phaseant(k))*ampant(k)

         end do
      end do
      end do nant_loop !k
*     ----------------------------
*     find maximum antenna current
*     ----------------------------
      cur_mod_max = 0.0 ; i_cur_max =0 ; j_cur_max = 0
      do i = 1, nnodex
         do j = 1, nnodey
            cur_mod = sqrt(abs(xjx(i,j))**2 + abs(xjy(i,j))**2 +
     &       abs(xjz(i,j))**2)
            if (cur_mod .gt. cur_mod_max) then
               cur_mod_max = cur_mod
               i_cur_max = i
               j_cur_max = j
            end if
         end do
      end do

      if (i_cur_max == 0) stop 'the antenna current is zero everywhere'

! Set k_phi = n_phi/R_ant where Rant is the location of the current peak
      xkphia = nphi / capr(i_cur_max)
      npar = xkphia / xk0

      call head('Antenna')
      call show('largest current at R', capr(i_cur_max), 'm')
      call show('   Z', y(j_cur_max), 'm')
      if (curved_ant) call show('   psi', psiant, ' ')
      call show('nphi/(R k0) there', npar, ' ')

*    ----------------
*    plasma profiles:
*    ----------------
c     collision rates are zero except where iprofile = 5 sets them below:
c     everywhere if nboundary = 1, outside rholim only if nboundary = 0
      xnuomea = 0.0
      xnuomia = 0.0

      do i = 1, nnodex
         do j = 1, nnodey

            if(psimol .eq. 1.0)flimiter = 1.0
            if(psimol .ne. 1.0)
     &         flimiter = 1.0 / (1.0 + (psi(i,j) / psimol)**16)

            if (iprofile .eq. 3) then

               do is = 0, 6
                  if (is .eq. 1) cycle
                  shape = 0.0
                  if (rho(i,j) .le. rholim)
     &               shape = 1.0 - rho(i,j)**betan_sp(is)
                  xn_sp(i,j,is) = xnlim_sp(is) + (xnc_sp(is) -
     &               xnlim_sp(is)) * shape**alphan_sp(is) * flimiter
               end do

*              mixture of the edge, or of the centre if xnlim = 0
               nmin_sp = nmin
               if (xnlim .gt. 0.0) then
                  nmin_sp(1:6) = xnlim_sp(1:6) / xnlim * nmin
               else if (xnc_sp(0) .gt. 0.0) then
                  nmin_sp(1:6) = xnc_sp(1:6) / xnc_sp(0) * nmin
               end if
               if(rho(i,j) .gt. rholim) then
                  drho1 = rho(i,j) - rholim
                  do is = 0, 6
                     if (is .eq. 1) cycle
                     xn_sp(i,j,is) = nmin_sp(is) + (xnlim_sp(is) -
     &                  nmin_sp(is)) * exp(- drho1 / scrape)
                  end do
               end if

               call neutralize(i, j)
               if (xn_sp(i,j,1) .le. 0.0) then
                  xn_sp(i,j,1) = 1.0e-10
                  if (myid .eq. 0) write(6, '(a/1p,7e12.4)')
     &               ' negative density of ion 1. Densities e, 1 to 6:',
     &               xn_sp(i,j,:)
                  stop 3
               end if

               eta_sp(2:6) = xnc_sp(2:6) / xn0
               charge = 1.0
               do is = 2, 6
                  charge = charge - z_sp(is) * eta_sp(is)
               end do
               eta_sp(1) = 1.0 / z_sp(1) * charge
               xn1 = eta_sp(1) * xn0

               do is = 0, 6
                  shape = 0.0
                  if (rho(i,j) .le. rholim)
     &               shape = 1.0 - rho(i,j)**betat_sp(is)
                  xkt_sp(i,j,is) = tlimj_sp(is) + (t0_sp(is) -
     &               tlimj_sp(is)) * shape**alphat_sp(is) * flimiter
                  if (rho(i,j) .gt. rholim) xkt_sp(i,j,is)=tlimj_sp(is)
               end do

            end if
*          --------------------
*           end iprofile .eq. 3:
*          --------------------

            if (iprofile .eq. 1 .or. iprofile .eq. 2) then

               charge = 1.0 - z_sp(2) * eta
               do is = 3, 6
                  charge = charge - z_sp(is) * eta_sp(is)
               end do
               xn1 = xn0 / z_sp(1) * charge
               eta_sp(1) = xn1 / xn0
               eta_sp(2) = xn0 * eta / xn0

               parabola = (1. - psi(i,j) / psilim)
               if (parabola .le. 0.0) parabola = 0.0

               if(iprofile .eq. 1) shape = exp(-psi(i,j) / psipne)
               if(iprofile .eq. 2) shape = parabola * flimiter

               xn_sp(i,j,0) = xnlim + (xn0 - xnlim) * shape**alphan
               xn_sp(i,j,2:6) = xn_sp(i,j,0) * eta_sp(2:6)
               call neutralize(i, j)
               if (xn_sp(i,j,1) .le. 0.0) xn_sp(i,j,1) = 1.0e-10

*              all ions use the exponent of ion 1
               do is = 0, 6
                  xkt_sp(i,j,is) = tlimj_sp(is) + (t0_sp(is) -
     &               tlimj_sp(is)) * shape**alphat_sp(min(is, 1))
               end do

            end if

         end do
      end do

*     ---------------------------------------
*     read profile data from the plasma state:
*     ---------------------------------------
      if (iprofile .eq. 5 .or. iprofile .eq. 6) then
*        ----------------------------------------------------------
*        iprofile = 5: numerical profiles for core but analytic SOL
*        iprofile = 6: numerical profiles for both core and SOL
*        ----------------------------------------------------------
*        ------------------
*        read profile data:
*        ------------------
         ndata = s_nrho_n

         t_state = q * s_t_s * 1.0e3    !input is kev TEMPS IN JOULES
         Temin0 = q * Temin * 1.0e3    !input is kev TEMPS IN JOULES

         nmin_sp(0) = nmin
         tmin_sp(0) = Temin0
*        mixture of the edge, or of the centre if the edge has no density
         n = merge(ndata, 1, s_n_s(ndata,0) .gt. 0.0)
         do is = 1, 6
            nmin_sp(is) = s_n_s(n,is) / s_n_s(n,0) * nmin
            tmin_sp(is) = t_state(ndata,is) / t_state(ndata,0) * Temin0
         end do

*        -----------------------------
*        deposit data on 2D flux grid:
*        -----------------------------
         do is = 0, 6
            xn_sp(1:nnodex, 1:nnodey, is) = 1.0e-10
            call flux_to_rz(nnodex,nnodey,s_n_s(1:s_nrho_n,is),
     &           xn_sp(1:nnodex,1:nnodey,is),s_rho_n_grid(1:s_nrho_n),
     &           s_nrho_n, rho(1:nnodex,1:nnodey))

            xkt_sp(1:nnodex, 1:nnodey, is) = 1.0e-10 * q
            call flux_to_rz(nnodex,nnodey,t_state(1:s_nrho_n,is),
     &           xkt_sp(1:nnodex,1:nnodey,is),s_rho_n_grid(1:s_nrho_n),
     &           s_nrho_n, rho(1:nnodex,1:nnodey))
         end do

         if (nboundary .eq. 0) then
            if (iprofile .eq. 5)then
*           -------------------------
*           analytic scrape off layer
*           -------------------------

            do i = 1, nnodex
               do j = 1, nnodey
                  drho1 = rho(i,j) - rholim
                  if(rho(i,j) .gt. rholim) then

                     xnuomea(i,j) = xnuome
                     xnuomia(i,j) = xnuomi

                     do is = 0, 6
                        xn_sp(i,j,is) = nmin_sp(is) + (s_n_s(ndata,is)
     &                     - nmin_sp(is)) * exp(- drho1/ scrape)
                        xkt_sp(i,j,is) = tmin_sp(is) +
     &                     (t_state(ndata,is) - tmin_sp(is))
     &                     * exp(- drho1/ scrape)
                     end do
                  end if
               end do
            end do
            end if
         end if

         if (nboundary .eq. 1) then
            do i = 1, nnodex
               do j = 1, nnodey
                  xnuomea(i,j) = xnuome !JCW can modify for internal resonances
                  xnuomia(i,j) = xnuomi
                  if(rho(i,j) .gt. rholim) then
c                    not for the density of 2, 4, 5, 6 and the
c                    temperature of 2, 4, 5, 6
                     xn_sp(i,j,[0, 3]) = 1.0e-10
                     xkt_sp(i,j,[0, 1, 3]) = 1.0e-10 * q
                  end if
               end do
            end do
         end if

*        ---------------------------------
*        Minority ion (species 2) profiles:
*        ---------------------------------
*        for now leave the species 2 minority option open
*        if eta comes in as zero or small, use namelist values
*        else create a minority

         if (eta .ge. 1.0e-6) xn_sp(1:nnodex, 1:nnodey, 2) =
     &      eta * xn_sp(1:nnodex, 1:nnodey, 0)

*        --------------------------------------------------
*        Adjust ni1a for charge neutrality on all processors:
*        --------------------------------------------------
         do i = 1, nnodex
            do j = 1, nnodey
               call neutralize(i, j)
               if (xn_sp(i,j,1) .le. 0.0) xn_sp(i,j,1) = 1.0e-10
            end do
         end do

         xn0_sp = xn_sp(i0, j0, :)
         eta_sp = xn0_sp / xn0_sp(0)
         xn1 = xn0_sp(1) !JCW for valfven
      end if

*     --------------------------
*     End of iprofile = 5 option
*     --------------------------

! JCW xn1 (charge neutrality is not set by iprofile=5, existing issue not related to mirrors
      valfven = sqrt(b0**2/(xmu0 * xn1 * xm_sp(1)))
      kalfven = omgrf / valfven

      kperprhoi_sp = 0.0
      where (eta_sp(1:6) >= eps100)
     &   kperprhoi_sp = kalfven * rhoi0_sp

*     electrons always, ions if they have a density on the axis
      sp = pack([(is, is = 0, 6)],
     &   eta_sp .ge. eps100 .or. [(is .eq. 0, is = 0, 6)])

*     ----------------------------------------------
*     Calculate the differential volume on half mesh:
*     ----------------------------------------------

      dvol  = 0.0
      darea = 1.0e-05

      do i = 1, nnodex
         do j = 1, nnodey
            n = int(rho(i,j) / drho) + 1
            if(n .le. nnoderho)then
               dvol(n)  =  dvol(n) + dx * dy * twopi * capr(i)
               darea(n) = darea(n) + dx * dy  !JCW wrong  * capr(i) / rt
            end if
         end do
      end do

*     ------------------------
*     Do flux surface averages:
*     ------------------------

      do is = 0, 6
         call favg(xn_sp(:,:,is), xnavg_sp(:,is))
         call favg(xkt_sp(:,:,is), xktavg_sp(:,is))
      end do

c      call polavg(dldb_tot12, dldbavg, rho, nxmx, nymx, nrhomax,
c     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvolp, fvol)

      do i = 1, nnodex
         do j = 1, nnodey

            rhom1(i,j) = xn_sp(i, j, 1) * xm_sp(1)
            pressi(i,j) = xn_sp(i, j, 1) * xkt_sp(i, j, 1)

            xnuii = 2.859e-27 * xn_sp(i,j, 1) * xlnlam /
     &                      (sqrt(xm_sp(1)) * (xkt_sp(i,j, 1)/q)**1.5)

            if(xnuii >= eps100)then

               vthi0 = sqrt(2.0 * xkt_sp(i,j, 1) / xm_sp(1))

               if (eqtype/='tokamak') then !JCW mirror, dipole
                  ! The bounce frequency for a mirror is just from axial dist.
                  omgti = vthi0 / (ytop - ybottom)
               else if (eqtype=='tokamak') then
                  omgti =  vthi0 / (rt * qhat)
               end if

*              -----------------------------
*              Assume circular flux surfaces
*              -----------------------------

               a = sqrt(x(i)**2 + (y(j)-z0)**2) !minor radius, not meaningful for mirrors

               rmaxa = rt + a
               rmina = rt - a

               if (eqtype=='mirror') then
                  rmaxa = rt + a
                  rmina = rt
               end if

               epsa = (rmaxa - rmina) / (rmaxa + rmina)
               if( epsa .eq. 0.0 ) epsa = 1.0e-08

               xnustar = xnuii / (omgti * epsa**1.5)
               nu_star(i, j) = xnustar

*              -----------------------------------------------
*              bananna (collisionless) regime:   xnuii/omgti << eps**1.5
*              -----------------------------------------------
*              taup_b = 1.29 * epsa**1.5 * tauii

*              -------------------------------------------------
*              plateau regime:    eps**1.5  << xnuii/omgti << 1
*              -------------------------------------------------
*              taup_pl = 2.0 / sqrt(pi) / omgti

*              --------------------------------------------
*              Pfirsch - Schluter regime:  xnuii/omgti >> 1
*              --------------------------------------------
*              taup_ps = 1.0 / ( omgti * tauii) * (1.0 / omgti)

*              ----------------------------------------
*              Mult-regime model:  arbitray xnuii/omgti
*              ----------------------------------------
               taup_inv = 1.5 * omgti * xnustar / (1.0 + xnustar)
     &                             * 1.0 / (1.0 + xnustar * epsa**1.5)
               taup = 1.0 / taup_inv

*              ---------------------
*              poloidal viscosities:
*              ---------------------
               muhat(i, j) = epsa**2 / taup

            end if

*           The direction of B is in bxn, byn, bzn and the rotation matrix
            do is = 0, 6
               omgc_sp(i,j,is) = q_sp(is) * bmod(i,j) / xm_sp(is)
               omgp2_sp(i,j,is) = xn_sp(i,j,is) * q_sp(is)**2
     &                           / (eps0 * xm_sp(is))
            end do

            omglh2i = 1.0 / (omgc_sp(i,j, 1)**2 + omgp2_sp(i,j, 1))
     &           + 1.0 / abs(omgc_sp(i,j, 1) * omgc_sp(i,j, 0))

            omglh(i,j) =  sqrt(1.0 / omglh2i)

!XJrf = -zi/(omgrf*eps0)*XJ ; RHS of matrix equation ~ Jrf
!     (the real frequency: collisions act on the particles only)
            xb(i,j) = -zi / omgrf / eps0 * xjx(i,j)
            xc(i,j) = -zi / omgrf / eps0 * xjy(i,j)
            xd(i,j) = -zi / omgrf / eps0 * xjz(i,j)

            capk_perp = 1.0
            capk_x = 0.0
            do is = 0, 6
               capk_perp = capk_perp - omgp2_sp(i,j,is)
     &            / (omgrfc**2 - omgc_sp(i,j,is)**2)
               capk_x = capk_x + omgc_sp(i,j,is) * omgp2_sp(i,j,is)
     &            / (omgrfc**2 - omgc_sp(i,j,is)**2)
            end do
            capk_x = capk_x / omgrf

           left  = capk_perp - capk_x
           right = capk_perp + capk_x

            xnphi = bzn(i,j) * xkphi(i) / xk0

            acold(i,j) = capk_perp - xnphi**2
            bcold(i,j) = left - xnphi**2
            ccold(i,j) = right - xnphi**2

            xkperp_cold2(i,j) = bcold(i,j) * ccold(i,j) / acold(i,j)
            xkperp_cold(i,j) = csqrt(xkperp_cold2(i,j))
            if (j .eq. jmid) kimag_cold(i) = aimag(xkperp_cold(i,j))

         end do
      end do
      spa_cold = single_pass(kimag_cold)

      if (myid==0) then
         write(6, '(/a, t24, a6, a12, 3a15)') ' Species on the axis',
     &      'charge', 'mass (u)', 'density (1/m3)', 'T (eV)',
     &      'gyroradius (m)'
         do k = 1, size(sp)
            is = sp(k)
            write(6, '(3x, a, t24, f6.2, f12.4, 1p, 3e15.4)')
     &         trim(species_name(is)), q_sp(is) / q, xm_sp(is) / xmh,
     &         xn_sp(i0,j0,is), xkt_sp(i0,j0,is) / q,
     &         sqrt(2. * xkt_sp(i0,j0,is) * xm_sp(is))
     &         / (abs(q_sp(is)) * bmod(i0,j0))
         end do
      end if
      call head('Fast wave, cold plasma')
      call show('Alfven speed', valfven, 'm/s')
      call show('omega over Alfven speed', kalfven, '1/m')
      call show('single pass absorption', spa_cold, ' ')

      !> define Kx=xkxsave= (2pi/Lx)*n
      do n = nkx1, nkx2
         xkxsav(n) = twopi * n / xmax
      end do

      !> define Ky=xkysave= (2pi/Lx)*n
      do m = nky1, nky2
         xkysav(m) = twopi * m / ymax
      end do

      mdisp = xkydisp * ymax / twopi

      n_ono = xkx_ono * xmax / twopi
      m_ono = xky_ono * ymax / twopi

      kperp_max_actual = sqrt(xkxsav(nkx2)**2 + xkysav(nky2)**2)

      kperp_max = kperp_max_actual * 2.0

      xk_cutoff = kperp_max_actual * xkperp_cutoff

      call show('largest k_perp of the grid', kperp_max_actual, '1/m')
      call show('k_perp is limited to', xk_cutoff, '1/m')

c     ---------------------------
c     precompute xx(n,i), yy(m,j) == e^{i kx * x}, e^{i ky * y}
c     ---------------------------

      do i = 1, nnodex
         do n = nkx1, nkx2
            xx(n, i) = exp(zi * xkxsav(n) * xprime(i))
         end do
      end do

      do j = 1, nnodey
         do m = nky1, nky2
            yy(m, j) = exp(zi * xkysav(m) * yprime(j))
         end do
      end do

*     -----------------------------------------
*     Numerical derivatives of B and rotation
*     -----------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey

            call deriv_x(bmod, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dbdx, d2bdx2)
            call deriv_y(bmod, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dbdy, d2bdy2)

*           Gradient of B along B
            gradprlb(i,j) = urot(i,j,3,1) * dbdx
     &                    + urot(i,j,3,2) * dbdy
            if (nzfun .eq. 0) gradprlb(i,j) = 0.0

            call deriv_x(rho, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         drhodx, drhodxx)
            call deriv_y(rho, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         drhody, drhodyy)

            gradrho = sqrt(drhodx**2 + drhody**2)
            if (gradrho .eq. 0.0) gradrho = 1.0e-08

            rhohatx(i,j) = drhodx / gradrho
            rhohaty(i,j) = drhody / gradrho

            do k = 1, 3
               do l = 1, 3
                  call deriv_x(urot(:,:,k,l), nxmx, nymx, i, j, nnodex,
     &               nnodey, dx, durot(i,j,k,l,1), durot(i,j,k,l,3))
                  call deriv_y(urot(:,:,k,l), nxmx, nymx, i, j, nnodex,
     &               nnodey, dy, durot(i,j,k,l,2), durot(i,j,k,l,4))
                  call deriv_xy(urot(:,:,k,l), nxmx, nymx, i, j, nnodex,
     &               nnodey, dx, dy, durot(i,j,k,l,5))
               end do
            end do
         end do
      end do

      call smooth2d_(nsmooth, gradprlb, nxmx, nymx, nnodex, nnodey,work)
      call smooth2d_(nsmooth, rhohatx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, rhohaty, nxmx, nymx, nnodex, nnodey, work)

      do n = 1, 5
         do k = 1, 3
            do l = 1, 3
               call smooth2d_(nsmooth, durot(:,:,k,l,n), nxmx, nymx,
     &            nnodex, nnodey, work)
            end do
         end do
      end do

      call profend('equilibrium', .true.)

*     --------------------------------------------------
*     Calculate minimum and maximum of zetai and dKdL
*     --------------------------------------------------
      call profstart('range of zetai and dKdL')
      zetai_max = 0.0
      zetai_min = 0.0
      dKdL_max = 0.0
      dKdL_min = 0.0

*     both are linear in kx and ky: only the 4 modes with the largest and
*     smallest kx and ky are needed
      do i = 1, nnodex
         do j = 1, nnodey
            if (psi(i,j) .gt. psilim .and. nboundary .eq. 1) cycle
            alphae = sqrt(2.0 * xkt_sp(i,j, 0) / xme)
            do n = nkx1, nkx2, max(nkx2 - nkx1, 1)
               do m = nky1, nky2, max(nky2 - nky1, 1)
                  zetai = (urot(i, j,3,1) * xkxsav(n)
     &                   + urot(i, j,3,2) * xkysav(m)
     &                   + urot(i, j,3,3) * xkphi(i)) * alphae / omgrf
                  zetai_max = max(zetai_max, zetai)
                  zetai_min = min(zetai_min, zetai)
                  dKdL_max = max(dKdL_max, dKdL(i, j, n, m))
                  dKdL_min = min(dKdL_min, dKdL(i, j, n, m))
               end do
            end do
         end do
      end do
      call profend('range of zetai and dKdL', .true.)

*     ------------------------------------------------------------------
*     Z2 table for electrons: z0, z1, z2 as functions of zetai and dKdL
*     (used when z2_electron .ne. 0), over the range of zetai and dKdL
*     found above, with a margin of 30% at each end of the zetai range
*     ------------------------------------------------------------------
      nmax = 0
      mmax = 0

      if (z2_electron .ne. 0) then

         call profstart('Z table')

*        ---------------------------------------------------------------
*        ranges; keep a minimum width so that the grid spacing is never
*        zero (zetai and dKdL start at 0 and are only ever extended)
*        ---------------------------------------------------------------
         zt_span = max(zetai_max - zetai_min, 1.0e-02)
         zt_lo = zetai_min - 0.3 * zt_span
         zt_hi = zetai_max + 0.3 * zt_span

         dk_span = max(dKdL_max - dKdL_min, 1.0e-06)
         dk_lo = dKdL_min
         dk_hi = dKdL_min + dk_span

         nmax = min(ntable,
     &         max(21, nint((zt_hi - zt_lo) / dzeta_tab) + 1))
         mmax = min(mtable_max,
     &         max(5, nint(dk_span / ddKdL_tab) + 1))

         do n = 1, nmax
            zetai_table(n) = zt_lo
     &                     + (n - 1) * (zt_hi - zt_lo) / (nmax - 1)
         end do
         zetai_table(nmax) = zt_hi

         do m = 1, mmax
            dKdL_table(m) = dk_lo
     &                     + (m - 1) * (dk_hi - dk_lo) / (mmax - 1)
         end do
         dKdL_table(mmax) = dk_hi

*        ---------------------------------------------------------------
*        table points are shared among processors, then summed so that
*        every processor has the whole table
*        ---------------------------------------------------------------
         call ztable_sums(nmax, mmax, zetai_table, dKdL_table, ntable,
     &      z0_table1, z1_table1, z2_table1, myid, nproc)

         call zgsum2d(icontxt, 'All', ' ', nmax, mmax, z0_table1,
     &      ntable, -1, -1)
         call zgsum2d(icontxt, 'All', ' ', nmax, mmax, z1_table1,
     &      ntable, -1, -1)
         call zgsum2d(icontxt, 'All', ' ', nmax, mmax, z2_table1,
     &      ntable, -1, -1)

         if (myid==0) write(6, '(/a, i0, a, i0)')
     &      ' Z functions of the electrons: table of ', nmax, ' x ',
     &      mmax
         call show('omega/(k_par v) inverted, from', zetai_min, ' ')
         call show('   to', zetai_max, ' ')
         call show('dk_par/dl, normalized, from', dKdL_min, ' ')
         call show('   to', dKdL_max, ' ')
         call profend('Z table', .true.)
      end if

      call profstart('kernel setup')
      call setup_waves
      call profend('kernel setup')

      call profstart('dispersion diagnostics')
      call dispersion_diagnostics
      call profend('dispersion diagnostics')

      if (read_solution) then
         call profstart('read solution')
         call read_modes
         call profend('read solution', .true.)
      else

*     ------------------------------------------------------------------
*     Matrix: one group of three equations per grid point where E is not
*     zero (wave_solver.f90)
*     ------------------------------------------------------------------
      call profstart('matrix fill')
      call wave_alloc(icontxt, nprow, npcol, myrow, mycol, nbatch)
      nrow = 3 * nfree
      if (myid==0) write(6, '(/a)') ' Matrix'
      call show_int('unknowns in Fourier space', 3 * nmodes)
      call show_int('unknowns in the plasma', nrow)
      call show('memory per rank', 16.e-6 * nrow * nrow / nproc, 'MB')

      do ib = 1, nbatch
         call wave_fill(ib)
      end do
      call profend('matrix fill', .true.)

*     --------------------------------------------
*     Source: zero where the field is zero
*     --------------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey
            if (e_is_zero(i, j)) then
               xb(i,j) = 0.0
               xc(i,j) = 0.0
               xd(i,j) = 0.0
            end if
            ipt = (i-1) * nnodey + j
            esrc(ipt, 1) = xb(i,j)
            esrc(ipt, 2) = xc(i,j)
            esrc(ipt, 3) = xd(i,j)
         end do
      end do

      call profstart('solve')
      tsolve = proftime()
      call wave_solve(esrc, epoint, info)
      if (info.ne.0) then
         write(6,*) 'wave_solve returns info = ', info
         stop 'the matrix could not be solved'
      endif
      time = proftime() - tsolve
      call profend('solve', .true.)

      call wave_field(.true., epoint, emode)
      do k = 1, nmodes
         ealphak(mode_n(k), mode_m(k)) = emode(k, 1)
         ebetak(mode_n(k), mode_m(k)) = emode(k, 2)
         ebk(mode_n(k), mode_m(k)) = emode(k, 3)
      end do

      ops = 8. / 3. * (real(nrow))**3 + 7. * (real(nrow))**2
      call show('1/condition number', rcond, ' ')
      call show('speed of the solver', ops / time / 1.0e+09, 'Gflop/s')

*     the operator of symmetric_op > 0 is not local
      if (myid .eq. 0 .and. sym_op .eq. 0) then
         write(6, '(/a, 2f9.4, a)') ' Wave equation at R, Z =',
     &      capr(idiag), y(jdiag), ' m: left side, right side'
         call check_row('alpha', fdksav, feksav, ffksav,xb(idiag,jdiag))
         call check_row('beta', fgksav, faksav, fpksav, xc(idiag,jdiag))
         call check_row('b', frksav, fqksav, fsksav, xd(idiag, jdiag))
      end if

      end if

      call blacs_barrier(icontxt, 'All')

      if (anti_alias .eqv. .true.) then
*        --------------------------------------
*        Anti-aliasing filter (two-thirds rule):
*        --------------------------------------
         n_upper = 2. / 3. * nkx2
         n_lower = 2. / 3. * nkx1
         m_upper = 2. / 3. * nky2
         m_lower = 2. / 3. * nky1

*        ----------------------------------------------
*        Anti-aliasing filter on R only (one-half rule):
*        ----------------------------------------------
c         n_upper = 1. / 2. * nkx2
c         n_lower = 1. / 2. * nkx1
c         m_upper = nky2
c         m_lower = nky1

c         fnmax = 1. / 2. * real(nkx2)
c         fmmax = real(nky2)

*        -----------------------------------------------
*        Anti-aliasing filter on R and Z (one-half rule):
*        -----------------------------------------------
c         n_upper = 1. / 2. * nkx2
c         n_lower = 1. / 2. * nkx1
c         m_upper = 1. / 2. * nky2
c         m_lower = 1. / 2. * nky1

c         fnmax = 1. / 2. * real(nkx2)
c         fmmax = 1. / 2. * real(nky2)

         do n = nkx1, nkx2
            do m = nky1, nky2

               if (n .gt. n_upper .or. n .lt. n_lower .or.
     &            m .gt. m_upper .or. m .lt. m_lower)then

                  ealphak(n, m) = 0.0
                  ebetak(n, m) = 0.0
                  ebk(n, m) = 0.0
               end if

            end do
         end do

      end if

      call profstart('inverse Fourier transform')

      ealpha = 0.0
      ebeta  = 0.0
      eb     = 0.0

*     ------------------------------------------
*     Invert Fourier transform to real :: space:
*     ------------------------------------------

      do k = 1, nmodes
         emode(k, 1) = ealphak(mode_n(k), mode_m(k))
         emode(k, 2) = ebetak(mode_n(k), mode_m(k))
         emode(k, 3) = ebk(mode_n(k), mode_m(k))
      end do
      call wave_field(.false., epoint, emode)
      ealpha(1:nnodex, 1:nnodey) =
     &   transpose(reshape(epoint(:, 1), [nnodey, nnodex]))
      ebeta(1:nnodex, 1:nnodey) =
     &   transpose(reshape(epoint(:, 2), [nnodey, nnodex]))
      eb(1:nnodex, 1:nnodey) =
     &   transpose(reshape(epoint(:, 3), [nnodey, nnodex]))

*     ------------------------------------------------------------
*     Slow and fast wave from the dispersion relation of one mode
*     ------------------------------------------------------------
      xkperp2_slow = 0.0
      xkperp2_fast = 0.0
      xkprl_a = 0.0
      P_a = 0.0
      if (n_ono .ge. nkx1 .and. n_ono .le. nkx2 .and.
     &    m_ono .ge. nky1 .and. m_ono .le. nky2) then
         do i = 1, nnodex
            do j = 1, nnodey
               call ono_dispersion(omgrf,
     &            [xkxsav(n_ono), xkysav(m_ono), xkphi(i)],
     &            urot(i,j,:,:), xkt_sp(i,j,0), xme, omgc_sp(i,j,0),
     &            omgc_sp(i,j,1), omgp2_sp(i,j,0), omgp2_sp(i,j,1),
     &            upshift, xk_cutoff, akprl_min, xkperp2_slow(i,j),
     &            xkperp2_fast(i,j), xkprl_a(i,j), P_a(i,j))
            end do
         end do
      end if

      do i = 1, nnodex
         kimag_slow(i) = aimag(sqrt(xkperp2_slow(i,jmid)))
         kimag_fast(i) = aimag(sqrt(xkperp2_fast(i,jmid)))
      end do

      spa_slow = single_pass(kimag_slow)
      spa_fast = single_pass(kimag_fast)

      call profend('inverse Fourier transform', .true.)

      call profstart('lab frame fields')

*     ----------------------------------------------
*     Calculate E in the Lab frame and eplus, eminus
*     ----------------------------------------------
      isq2 = SQRT(0.5)
      do i = 1, nnodex
         do j = 1, nnodey

            ex(i,j) = to_lab(i, j, 1, ealpha(i,j), ebeta(i,j), eb(i,j))
            ey(i,j) = to_lab(i, j, 2, ealpha(i,j), ebeta(i,j), eb(i,j))
            ez(i,j) = to_lab(i, j, 3, ealpha(i,j), ebeta(i,j), eb(i,j))

            eplus(i,j)  = isq2 * (ealpha(i,j) + zi * ebeta(i,j))
            eminus(i,j) = isq2 * (ealpha(i,j) - zi * ebeta(i,j))

         end do
      end do

      call profend('lab frame fields')

!*     --------------------------------------
!*     calculate individual species currents:
!*     --------------------------------------

      call profstart('currents')
      call plasma_currents
      call profend('currents', .true.)

      call profstart('total currents')

!*     total plasma current (sum over species) in the Stix frame and in
!*     the lab frame
      do i = 1, nnodex
         do j = 1, nnodey
            xjpx(i,j) = sum(xjp_sp(i,j,1,:))
            xjpy(i,j) = sum(xjp_sp(i,j,2,:))
            xjpz(i,j) = sum(xjp_sp(i,j,3,:))

            xjpx_lab(i,j) = to_lab(i,j,1, xjpx(i,j),xjpy(i,j),xjpz(i,j))
            xjpy_lab(i,j) = to_lab(i,j,2, xjpx(i,j),xjpy(i,j),xjpz(i,j))
            xjpz_lab(i,j) = to_lab(i,j,3, xjpx(i,j),xjpy(i,j),xjpz(i,j))
         end do
      end do

      call profend('total currents')

      call profstart('QL operator')

!     ------------------------------------------------------------------
!     Electrons and ion 1 always have coefficients, the other ions only
!     if they are in the plasma. The electrons are always Maxwellian here.
!     ------------------------------------------------------------------
      do is = 0, 6
         if (is .gt. 1 .and. eta_sp(is) < eps100) cycle
         allocate(ql(is)%c(nuper, nupar, nnoderho, 4))
         ql(is)%c = 0.0
      end do

      if (nzeta_wdote .gt. 0)
     &   call ql_species(0, 0, lmaxe, nzeta_wdote, xnuomea)
      if (nzeta_wdoti .gt. 0) then
         do is = 1, 6
            if (allocated(ql(is)%c)) call ql_species(is, ndist_sp(is),
     &         lmax, nzeta_wdoti, xnuomia)
         end do
      end if

      call profend('QL operator', .true.)

#include "dump_ql.inc"

      call profstart('QL check')

!     power per flux surface from the coefficients
      wdot_ql_sp = 0.0
      do is = 0, 6
         if (.not. allocated(ql(is)%c)) cycle
         call wdot_qlcheck(wdot_ql_sp(:,is), nnoderho, nrhomax,
     &      ql(is)%c(:,:,:,1), ql(is)%c(:,:,:,2), xm_sp(is),
     &      xktavg_sp(:,is), ndist_sp(is), nupar, nuper, n_psi,
     &      n_psi_dim, uperp, upara, vc_mks_sp(is),
     &      df_cql_uprp_sp(:,:,:,is), df_cql_uprl_sp(:,:,:,is), rhon,
     &      rho_a, dldbavg)
      end do

      call profend('QL check', .true.)

      call profstart('E* dot J and Poynting flux')

!*     -------------------------------------------------------
!*     Calculate E* dot J, Poynting flux (sp), and zero order
!*     poloidal force (fz0) in real space:
!*     -------------------------------------------------------

      do i = 1, nnodex
         do j = 1, nnodey

            fx0(i,j) = sum(fx0_sp(i,j,:))
            fy0(i,j) = sum(fy0_sp(i,j,:))
            fz0(i,j) = sum(fz0_sp(i,j,:))
            wdot(i,j) = sum(wdot_sp(i,j,:))

            bdotf(i,j) = bmod(i,j) * (bxn(i,j) * fx0(i,j)
     &                             +  byn(i,j) * fy0(i,j)
     &                             +  bzn(i,j) * fz0(i,j))

            bmod2(i,j) = bmod(i,j)**2

            capr_fzeta(i,j) = capr(i) * fz0(i,j)

            redotj(i, j) = 0.5 * real(conjg(ealpha(i, j)) * xjpx(i, j)
     &                              + conjg(ebeta(i, j)) * xjpy(i, j)
     &                              + conjg(eb(i, j)) * xjpz(i, j) )

            pc(i, j) = -0.5 * (conjg(ex(i, j)) * xjx(i, j)
     &                       + conjg(ey(i, j)) * xjy(i, j)
     &                       + conjg(ez(i, j)) * xjz(i, j) )

            pcre(i, j) = real(pc(i, j))
            pcim(i, j) = aimag(pc(i, j))

            bxwave(i, j) = 0.0
            bzwave(i, j) = 0.0
            bywave(i, j) = 0.0

            if (i .ne. 1 .and. i .ne. nnodex) then !assumes values at 1,1 are zero.
               if (j .ne. 1 .and. j .ne. nnodey) then

                   dezdx = (ez(i+1, j) - ez(i-1, j)) / (2.0 * dx)
                   dezdy = (ez(i, j+1) - ez(i, j-1)) / (2.0 * dy)
                   deydx = (ey(i+1, j) - ey(i-1, j)) / (2.0 * dx)
                   dexdy = (ex(i, j+1) - ex(i, j-1)) / (2.0 * dy)

                   bxwave(i, j) = 1. / (zi * omgrf)
     1                * (zi * xkphi(i) * ey(i,j) - dezdy)
                   bzwave(i, j) = 1. / (zi * omgrf)
     1                * (dexdy - deydx)
                   bywave(i, j) = 1. / (zi * omgrf) * (ez(i,j) / capr(i)
     1                + dezdx - zi * xkphi(i) * ex(i,j))

               end if
            end if
*           The first point, i = 1, could be done with dEx/dy = dEy/dx = 0 on
*           the axis of a mirror. This was tried and switched off.

!*           ---------------------------------
!*           Calculate radial and theta force:
!*           ---------------------------------
            fpsi0(i, j)  = fx0_sp(i, j, 2) * rhohatx(i, j)
     &                   + fy0_sp(i, j, 2) * rhohaty(i, j)

            ftheta0(i,j) = fy0_sp(i, j, 2) * rhohatx(i, j)
     &                   - fx0_sp(i, j, 2) * rhohaty(i, j)
!*           --------------------------------------------------------------
!*           Calculate driven current from wdote(i,j) for xkprl = nphi / R:
!*           First calculate C_ehst
!*           --------------------------------------------------------------

            xkprl = urot(i, j,3,3) * xkphi(i)
            akprl = abs(xkprl)
            if(akprl .lt. 1.0e-05)akprl = 1.0e-05

            vphase = omgrf / akprl
            if (vphase .ge. clight) vphase = clight

            c_ehst = 0.0

            if(xkt_sp(i, j, 0) >= eps100) then

               xlnlam = 24. - alog(sqrt(xn_sp(i, j, 0)
     &                     /1.e+06) / (xkt_sp(i, j, 0)/ abs(qe)))
               wphase = vphase / sqrt(xkt_sp(i, j, 0) / xme)

               if (wphase .lt. 10.0 .and. wphase .gt. 0.1)then

!*                 -----------------------------
!*                 Assume circular flux surfaces
!*                 -----------------------------
                     a = sqrt(x(i)**2 + (y(j) - z0)**2)
                     rmaxa = rt + a
                     rmina = rt - a
                     bmaxa = b0 * rt / rmina
!*                 ------------------------------------
!*                 End circular flux surface assumption
!*                 ------------------------------------

                  epsa = (rmaxa - rmina)/(rmaxa + rmina)

                  xmut2 = 1. - bmod(i, j) / bmaxa
                  eta0 = 8. * wphase**2 / (5. + zeffcd) +
     &                     ceta / zeffcd**.707 + damp / wphase
                  r1 = 1. - epsa**.77 * sqrt(3.5**2 + wphase**2)
     &                     /(3.5 * epsa**.77 + wphase)
                  xm1 = 1.0
                  c1 = 1.0

                  if(ftrap .ne. 0)then
                     if (xmut2 .gt. 1.0E-06) then
                         xm1 = 1.0 + afit * (xmut2**1.5 / wphase**3)
                         yt = (1. - xmut2) * wphase**2 / xmut2
                         if(yt.ge.0.0)c1 = 1. - exp(-(cfit*yt)**xnexp)
                     endif
                  endif

                  xjtild = c1 * xm1 * eta0 * r1

                  c_ehst = -19.19E+15 / xlnlam * (xkt_sp(i, j, 0)
     &                     / abs(qe))/ xn_sp(i, j, 0) * xjtild * signkz
c                 c_ehst = 1.0
               end if
            end if

            if (vphase .ge. clight .or. akprl .lt. 1.e-05) c_ehst = 0.0

            xjprl(i,j) = c_ehst * wdot_sp(i,j, 0)

         end do !nnodey
      end do    !nnodex

      call profend('E* dot J and Poynting flux', .true.)

      p_artificial = 0.0
      if (sym_op .ne. 0) call power_balance

      call profstart('power scaling')

!*     -------------------------
!*     Integrate antenna current
!*     -------------------------
      pcrto2 = total(pcre)
      pcito2 = total(pcim)

!*     ---------------------------
!*     Integrate 1/2 Re (E* dot J):
!*     ---------------------------
      ptot = total(redotj)

      ptot_edge = total(redotj, rho .gt. 1.0)

!*     ---------------
!*     Integrate Wdot:
!*     ---------------
      ptot_wdot = total(wdot)

      wdot_edge = total(wdot, rho .gt. 1.0)

!*     -----------------
!*     Integrate Wdot_ql:
!*     -----------------

      do is = 0, 6
         call rhograte(rhon, wdot_ql_sp(:,is), 1, nnoderho,
     &      wdot_ql_int_sp(:,is), nrhomax, dvol)
         p_ql_sp(is) = wdot_ql_int_sp(nnoderho, is)
      end do
      pt_ql = sum(p_ql_sp(0:6))

! cannot use rt here
!*     ------------------
!*     Normalize to jdote:
!*     ------------------
      if(norm .eq. 1)powtot = twopi * ptot !*rt  sgrator also divides by rt
! which seems wrong. Is this a volume avg?
! regardless these would cancel out

!*     -----------------
!*     Normalize to wdot:
!*     -----------------
      if(norm .eq. 2)powtot = twopi * ptot_wdot !*rt

!*     --------------------
!*     Normalize to wdot_ql:
!*     --------------------
      if(norm .eq. 3)powtot = pt_ql

      if (powtot >= eps100) pscale = prfin_mode / powtot
      if (powtot .eq. 0.0) pscale = 1.0

      if (prfin_mode .eq. 0.0) pscale = 1.0
      if (pscale .le. 0.0) pscale = 1.0

!*     -----------------------
!*     Scale powers to Prf,in:
!*     -----------------------

      p_ql_sp(0:6) = p_ql_sp(0:6) * pscale
      pt_ql  = pt_ql  * pscale

      powtot = powtot * pscale
      ptot = ptot * pscale

      ptot_edge = ptot_edge * pscale

      pcrto2 = pcrto2 * pscale
      pcito2 = pcito2 * pscale

*     ------------------------------------
*     Scale fields and current to Prf, in:
*     ------------------------------------

      xjx = xjx * sqrt(pscale)
      xjy = xjy * sqrt(pscale)
      xjz = xjz * sqrt(pscale)

      do i = 1, nnodex
         do j = 1, nnodey

            ex(i,j) = ex(i,j) * sqrt(pscale)
            ey(i,j) = ey(i,j) * sqrt(pscale)
            ez(i,j) = ez(i,j) * sqrt(pscale)

            bxwave(i,j) = bxwave(i,j) * sqrt(pscale)
            bywave(i,j) = bywave(i,j) * sqrt(pscale)
            bzwave(i,j) = bzwave(i,j) * sqrt(pscale)

            ealpha(i,j) = ealpha(i,j) * sqrt(pscale)
            ebeta(i,j) = ebeta(i,j) * sqrt(pscale)
            eb(i,j) = eb(i,j) * sqrt(pscale)

            eplus(i,j) = eplus(i,j) * sqrt(pscale)
            eminus(i,j) = eminus(i,j) * sqrt(pscale)

            ntilda_e(i,j) = ntilda_e(i,j) * sqrt(pscale)

            xjp_sp(i,j,:,:) = xjp_sp(i,j,:,:) * sqrt(pscale)

            redotj(i,j) = redotj(i,j) * pscale

            pc(i,j) = pc(i,j) * pscale
            pcre(i,j) = pcre(i,j) * pscale
            pcim(i,j) = pcim(i,j) * pscale

            wdot_sp(i,j,:) = wdot_sp(i,j,:) * pscale
            wdot(i,j)   = wdot(i,j)  * pscale

            xjprl(i,j)  = xjprl(i,j)  * pscale

            fz0_sp(i,j,:) = fz0_sp(i,j,:) * pscale
            fz0(i,j)   = fz0(i,j)   * pscale

            capr_fzeta(i,j) = capr_fzeta(i,j) * pscale

            fpsi0(i, j)  = fpsi0(i, j)  * pscale
            ftheta0(i,j) = ftheta0(i,j) * pscale
            bdotf(i,j) = bdotf(i,j) * pscale

         end do
      end do

      wdot_ql_sp = wdot_ql_sp * pscale
      do is = 0, 6
         if (allocated(ql(is)%c)) ql(is)%c = ql(is)%c * pscale
      end do

      call profend('power scaling', .true.)

      call profstart('QL operator in cgs units')

*     -------------------------------------------------------------------
*     Quasilinear coefficients for CQL3D in cgs units, of ions with a
*     distribution from CQL3D
*
*     1. divide out the density since CQL includes density in f
*     2. multiply by 100 to change xlamda to cm
*     3. multiply by powers of vc_cgs to change to a dimensional velocity
*     -------------------------------------------------------------------

      vc_cgs_sp = vc_mks_sp * 100.

      do is = 0, 6
         if (ndist_sp(is) .ne. 1 .or. .not. allocated(ql(is)%c)) cycle
         do n = 1, nnoderho
            if (xnavg_sp(n, is) >= eps100) then
               ql(is)%c(:,:,n,1) = ql(is)%c(:,:,n,1) / xnavg_sp(n, is)
     &                             * vc_cgs_sp(is)**4 * 100.
               ql(is)%c(:,:,n,2) = ql(is)%c(:,:,n,2) / xnavg_sp(n, is)
     &                             * vc_cgs_sp(is)**3 * 100.
               ql(is)%c(:,:,n,3) = ql(is)%c(:,:,n,3) / xnavg_sp(n, is)
     &                             * vc_cgs_sp(is)**3 * 100.
               ql(is)%c(:,:,n,4) = ql(is)%c(:,:,n,4) / xnavg_sp(n, is)
     &                             * vc_cgs_sp(is)**2 * 100.
            else
               ql(is)%c(:,:,n,:) = 0.
            end if
         end do

         if (myid .eq. 0 .and. nphi_number .eq. 1) then
            call write_ql(is, vc_cgs_sp(is), rhon(1:nnoderho), uperp,
     &         upara, ql(is)%c)
         else if (myid .eq. 0) then
            call sum_ql(nphi, is, vc_cgs_sp(is), rhon(1:nnoderho),
     &         uperp, upara, ql(is)%c)
         end if
      end do

      call profend('QL operator in cgs units', .true.)

      call profstart('flux averages')
*     ------------------------------------------------------------------------
*     calculate individual species edotjs and driven current on solution mesh
*     ------------------------------------------------------------------------

      do i = 1, nnodex
         do j = 1, nnodey
            do is = 0, 6
               redotj_sp(i, j, is) = 0.5 * real(
     &              conjg(ealpha(i, j)) * xjp_sp(i, j, 1, is)
     &            + conjg(ebeta(i, j)) * xjp_sp(i, j, 2, is)
     &            + conjg(eb(i, j)) * xjp_sp(i, j, 3, is) )
            end do
            redotjt(i, j) = redotj_sp(i, j, 0)
            do is = 1, 6
               redotjt(i, j) = redotjt(i, j) + redotj_sp(i, j, is)
            end do
            redotji(i, j) = redotj_sp(i, j, 1)
            do is = 2, 6
               redotji(i, j) = redotji(i, j) + redotj_sp(i, j, is)
            end do

         end do
      end do

*     ----------------------------------------------------------
*     Integrate individual species Estar dot J on solution mesh:
*     ----------------------------------------------------------

      do is = 0, 6
         pedotj_sp(is) = total(redotj_sp(:,:,is))
      end do
      pedotjt = total(redotjt)

      if (eqtype=='mirror') then !JCW mirror
         call sgrator1(x, y, abs(xjz), 1, nnodex, 1, nnodey, i_ant,
     &        capr, rt, nxmx, nymx , j_cur_max)
      else
         call sgrator1(x, y, abs(xjy), 1, nnodex, 1, nnodey, i_ant,
     &        capr, rt, nxmx, nymx , j_cur_max)
      end if

*     a current is the integral over the area, without R
      xjtot = sum(xjprl(1:nnodex, 1:nnodey)) * dx * dy

      do is = 0, 6
         p_sp(is) = total(wdot_sp(:,:,is))
      end do

*     -------------------------
*     Do flux surface averages:
*     -------------------------
      do is = 0, 6
         call favg(redotj_sp(:,:,is), redotjavg_sp(:,is))
         call favg(wdot_sp(:,:,is), wdotavg_sp(:,is))
         call favg(fz0_sp(:,:,is), fz0avg_sp(:,is))
      end do
      call favg(xjprl, xjprlavg)
      call favg(capr_fzeta, capr_fzeta_avg)
      call favg(rhom1, rhom1avg)
      call favg(muhat, muhat_avg)
      call favg(nu_star, nu_star_avg)
      call favg(qsafety, qsafety_avg)
      call favg(ipsi, ipsi_avg)
      call favg(psi_dim, psi_dim_avg)
      call favg(bdotf, bdotf_avg)
      call favg(gradprlb, gradprlb_avg)
      call favg(bmod2, bmod2_avg)

      call profend('flux averages', .true.)

      if(muhat_avg(1) .eq. 0.0) go to 9945
c      go to 9945

*     ----------------------------------------
*     Calculate force and flow velocities:
*     ----------------------------------------
      call profstart('omg_ExB')

*     ----------------------------------------
*     Calculate coefficients for Khat equation
*     ----------------------------------------
*     major radius in the averages of R * F_zeta and R * B_zeta. In a
*     mirror these equations have no meaning

      r_flow = merge(rt, 1.0, eqtype == 'tokamak')

      do n = 1, nnoderho
         if (rhom1avg(n) .gt. 1.0e-15)then
            gamma_avg(n) = muhat_avg(n)
     &                   * bmod2_avg(n) / (ipsi_avg(n) / r_flow)**2
         endif
         if (eqtype=='tokamak') then
            beta_avg(n) = (epsn(n) / qsafety_avg(n))**2
     &           * (1. + 2.0 * qsafety_avg(n)**2)
         else
            beta_avg(n)=1.0
         end if
      end do

*     -----------------------------
*     Solve for Khat with diffusion
*     -----------------------------

      ank(1) = 0.0
      bnk(1) = - gamma_avg(1) - 4.0 * dn(1) * beta_avg(1) / dr**2
      cnk(1) =   4.0 * dn(1) * beta_avg(2) / dr**2
      ynk(1) = capr_fzeta_avg(1) / r_flow
     &       - r_flow * bdotf_avg(1) / ipsi_avg(1)

      do n = 2, nnoderho - 1
         ank(n) = rh(n-1) * beta_avg(n-1) * dh(n-1) / (rn(n) * dr**2)
         cnk(n) = rh(n)   * beta_avg(n+1) * dh(n)   / (rn(n) * dr**2)
         bnk(n) = - gamma_avg(n)
     &            - rh(n-1) * beta_avg(n) * dh(n-1) / (rn(n) * dr**2)
     &            - rh(n)   * beta_avg(n) * dh(n)   / (rn(n) * dr**2)
         ynk(n) = capr_fzeta_avg(n) / r_flow
     &          - r_flow * bdotf_avg(n) / ipsi_avg(n)

      end do

      ank(nnoderho) = 0.0
      bnk(nnoderho) = 1.0
      cnk(nnoderho) = 0.0
      ynk(nnoderho) = 0.0

      call tridag(ank, bnk, cnk, ynk, xkhat, nnoderho)

      do n = 1, nnoderho
         kpsi_avg(n) = 0.0
         if (rhom1avg(n) .gt. 1.0e-10)then
            kpsi_avg(n) = xkhat(n)
     &         / (rhom1avg(n) * ipsi_avg(n) / r_flow)
         endif
      end do

!JCW review flow calc.
*     --------------
*     Solve for Jhat
*     --------------
      an(1) = 0.0
      bn(1) = - 4.0 * dn(1) / dr**2
      cn(1) = - bn(1)
      yn(1) = - capr_fzeta_avg(1) / r_flow

      do n = 2, nnoderho - 1
         an(n) = rh(n-1) * dh(n-1) / (rn(n) * dr**2)
         cn(n) = rh(n) * dh(n)     / (rn(n) * dr**2)
         bn(n) = - an(n) - cn(n)
         yn(n) = - capr_fzeta_avg(n) / r_flow
      end do

      an(nnoderho) = 0.0
      bn(nnoderho) = 1.0
      cn(nnoderho) = 0.0
      yn(nnoderho) = 0.0

      call tridag(an, bn, cn, yn, xjhat, nnoderho)
      if (eqtype=='mirror') xjhat=1.0 !for mirrors to avoid NaN

*     -------------------------
*     Calculate G(psi) and Epsi
*     -------------------------
      do n = 1, nnoderho
         gpsi_avg(n) = 0.0
         epsi_avg(n) = 0.0

         if (rhom1avg(n) .gt. 1.0e-10)then

*           b0 is a magnitude, the toroidal field has a sign
            gpsi_avg(n) = (xjhat(n) - rhom1avg(n) * kpsi_avg(n)
     &         * sign(b0, ipsi_avg(n)))
     &         / (rhom1avg(n) * r_flow * (1. + 1.5 * epsn(n)**2))

            !jcw not used ! term2 = rhom1avg(n) * kpsi_avg(n) * b0

            epsi_avg(n) = gpsi_avg(n)
c     &                 - fpsi1_avg(n)
c     &                 + 1. / (qi2 * xn2avg(n)) * dpdpsi(n)

         endif
      end do

*     --------------------
*     Calculate dE / dpsi
*     --------------------

      dedpsi_avg(1) = 0.0

      do n = 2, nnoderho - 1
         dedpsi_avg(n) = (epsi_avg(n+1) - epsi_avg(n-1))
     &                 / (psi_dim_avg(n+1) - psi_dim_avg(n-1))
      end do

      dedpsi_avg(nnoderho) = (epsi_avg(nnoderho) - epsi_avg(nnoderho-1))
     &               / (psi_dim_avg(nnoderho) - psi_dim_avg(nnoderho-1))

*     -----------------------------------
*     Put G, K, E, Jhat and dE/dpsi on 2D grid
*     -----------------------------------

      do i = 1, nnodex
         do j = 1, nnodey
            gpsi(i,j) = at_rho(gpsi_avg, rho(i,j))
            kpsi(i,j) = at_rho(kpsi_avg, rho(i,j))
            dedpsi(i,j) = at_rho(dedpsi_avg, rho(i,j))
         end do
      end do

*     -----------------------------------------------
*     Calculate ExB shearing rate and flow velocities
*     -----------------------------------------------

      do i = 2, nnodex - 1
         do j = 1, nnodey

            omgexb(i,j) = (capr(i) * bpol(i,j))**2 / bmod(i,j)
     &                                           * dedpsi(i,j)
            uzeta(i,j) = gpsi(i,j) * capr(i) +
     &                      kpsi(i,j) * bzeta(i,j) * bmod(i,j)

            utheta(i,j) = kpsi(i,j) * bpol(i,j)

         end do
      end do

      call profend('omg_ExB', .true.)

 9945 continue

*     total() has no factor 2 pi
      pedotj_sp = pedotj_sp * twopi
      pedotjt = pedotjt * twopi
      p_sp = p_sp * twopi
      i_ant = i_ant * twopi

      if (myid==0) call power_table(
     &   reshape([pedotj_sp, p_sp, p_ql_sp], [7, 3]))
      call show('power of the antenna', pcrto2 * twopi, 'W')
      call show('   reactive', pcito2 * twopi, 'VA')
      if (ptot .ne. 0.0) call show('absorbed at rho > 1, from E*.J',
     &   ptot_edge / ptot * 100.0, '%')
      if (abs(ptot_wdot) .ge. eps100) call show('   from wdot',
     &   wdot_edge / ptot_wdot * 100.0, '%')
      call show('antenna current', i_ant, 'A')
      call show('antenna loading', pedotjt / i_ant**2, 'Ohm')
      call show('driven current', xjtot, 'A')
      call show('single pass absorption', spa_fast, ' ')
      call show('factor of the powers, from prfin', pscale, ' ')

      call profstart('averages on a fine grid')
      if (myid==0) call fine_averages(nnodex, nnodey, rwleft, rwright,
     &   ybottom, ytop, rt, rho, rhomax, redotj_sp, wdot_sp, xjprl, sp)
      call profend('averages on a fine grid', .true.)

      call profstart('wait at barriers')

      call blacs_barrier(icontxt, 'All')

      call profend('wait at barriers')

#include "dump_results.inc"

      call profstart('aorsa2d.nc')
      if (myid==0) call write_results
      if (myid==0 .and. nphi_number .gt. 1) call sum_mode(nsum, nphi,
     &   reshape([pedotj_sp, p_sp, p_ql_sp], [7, 3]), ptot * twopi,
     &   xjtot, spa_fast)
      call profend('aorsa2d.nc')

      call profstart('cleanup')
!     -----------------
!     deallocate arrays
!     -----------------

      deallocate(UPERP, UPARA, df_cql_uprp_sp,
     &   df_cql_uprl_sp)
      do is = 0, 6
         if (allocated(ql(is)%c)) deallocate(ql(is)%c)
      end do

      call profend('cleanup')

      end do nsum_loop

!     -----------------------
!     End of loop over nphis
!     -----------------------

      ! cleanup and shutdown

      call profstart('cleanup')
      deallocate (xx, yy)

      deallocate(urot, durot, bmod2, rhom1, bxn, byn, bzn, pressi,
     &   muhat, nu_star, ipsi, gradprlb, rho_pol2d, psi_pol2d, drhodr,
     &   drhodz, dthedr, dthedz, xjx, xjy, xjz)

      deallocate ( acold, bcold, ccold,
     &   xkperp_cold, xkperp_cold2, ex, ey, ez, bxwave, bywave, bzwave,
     &   ealpha, ebeta, eb, eplus, eminus, ntilda_e,
     &   xb, xc, xd )

      deallocate(wdot, bdotf, capr_fzeta, uzeta, utheta, gpsi, omgexb,
     &   kpsi, fx0, fy0, fz0, fpsi0, ftheta0, redotj, pcre, pcim,
     &   xjprl, redotjt, redotji)
      deallocate(redotj_sp, wdot_sp, fx0_sp, fy0_sp, fz0_sp)

      deallocate(psi, rho, theta, rhohatx, rhohaty, theta0, psi_dim,
     &   by, btau, bzeta, bmod, bpol, capr_bpol, qsafety, bmod_mid,
     &   capr_bpol_mid2, rho_tor2d, psi_tor2d, omglh)
      deallocate(xkt_sp, xn_sp, omgc_sp, omgp2_sp)

      deallocate(xjp_sp)

      deallocate(xjpx, xjpy, xjpz, xjpx_lab, xjpy_lab, xjpz_lab, pc)

      deallocate ( ealphak )
      deallocate ( ebetak )
      deallocate ( ebk )

      deallocate ( fdksav )
      deallocate ( feksav )
      deallocate ( ffksav )
      deallocate ( fgksav )
      deallocate ( faksav )
      deallocate ( fpksav )
      deallocate ( frksav )
      deallocate ( fqksav )
      deallocate ( fsksav )

      deallocate (capd)

      deallocate (xkb)

      deallocate (xkperp2_slow, xkperp2_fast)
      deallocate (xkprl_a, P_a)
      deallocate (work)

      call profend('cleanup')

      if (myid==0 .and. nphi_number .gt. 1) call sum_finish

      call profstat
      if (myid==0) call nc_close

!     -------------------------
!     stop parallel environment
!     -------------------------

      call blacs_barrier(icontxt, 'All')

      call blacs_gridexit( icontxt )
*     mpi_init was called above, so tell blacs not to finalize mpi
*     and finalize it here to give a clean exit status
      call blacs_exit(1)
      call mpi_finalize( info )

      contains

*     ------------------------------------------------------------------
*     Name of a species: e, 1 to 6
*     ------------------------------------------------------------------
      pure function sp_name(isp) result(c)
      integer, intent(in) :: isp
      character(1) :: c

      c = 'e'
      if (isp .gt. 0) c = achar(iachar('0') + isp)
      end function sp_name

*     the same with i before the number: e, i1 to i6
      pure function ion_name(isp) result(c)
      integer, intent(in) :: isp
      character(2) :: c

      c = 'e'
      if (isp .gt. 0) c = 'i'//sp_name(isp)
      end function ion_name

*     ------------------------------------------------------------------
*     Density of ion 1 at a grid point from charge neutrality
*     ------------------------------------------------------------------
      subroutine neutralize(i, j)
      integer, intent(in) :: i, j
      integer :: k
      real :: rest

      rest = xn_sp(i,j,0)
      do k = 2, 6
         rest = rest - z_sp(k) * xn_sp(i,j,k)
      end do
      xn_sp(i,j,1) = rest / z_sp(1)
      end subroutine neutralize

*     ------------------------------------------------------------------
*     Head of aorsa2d.nc: the inputs as text, and the species
*     ------------------------------------------------------------------
      subroutine write_inputs
      character(200), allocatable :: lines(:)
      integer :: lun, n, io

      call put_attribute('title', 'AORSA2D, RF field and absorption')
      call put_attribute('git_commit', trim(git_version()))
      call put_attribute('eqtype', trim(eqtype))

*     the input file, and all inputs with their defaults
      allocate(lines(100000))
      open(newunit=lun, file='aorsa2d.in', status='old', action='read')
      n = 0
      do
         read(lun, '(a)', iostat=io) lines(n + 1)
         if (io .ne. 0 .or. n .ge. size(lines) - 1) exit
         n = n + 1
      end do
      close(lun)
      call put('input_file', lines(1:n), 'text,input_line',
     &   'the file aorsa2d.in', ' ')
      lines = ' '
      write(lines, aorsa2din)
      n = findloc(lines .ne. ' ', .true., dim=1, back=.true.)
      call put('namelist', lines(1:n), 'text,namelist_line',
     &   'all inputs, with the defaults', ' ')
      end subroutine write_inputs

*     ------------------------------------------------------------------
*     Results of one toroidal mode, and what is the same for all modes.
*     Only species in the plasma: sp has their numbers
*     ------------------------------------------------------------------
      subroutine write_results
      integer :: nx, ny, nr
      real :: to_total

      nx = nnodex
      ny = nnodey
      nr = nnoderho

*     --- grids, species, scalars ---

      call put('species', sp, 'species',
     &   'species: 0 electrons, 1 to 6 ions', ' ')
      call put('charge', q_sp(sp), 'species', 'charge', 'C')
      call put('mass', xm_sp(sp), 'species', 'mass', 'kg')
      call put('cql3d', ndist_sp(sp), 'species',
     &   '1: distribution function from CQL3D, 0: Maxwellian', ' ')
      call put('R', capr(1:nx), 'R', 'major radius', 'm')
      call put('Z', y(1:ny), 'Z', 'height', 'm')
      call put('kx', xkxsav(nkx1:nkx2), 'kx', 'wave number along R',
     &   '1/m')
      call put('ky', xkysav(nky1:nky2), 'ky', 'wave number along Z',
     &   '1/m')
      call put('rhon', rhon(1:nr), 'rhon',
     &   'flux surfaces. An average with index n is that between '//
     &   'rhon(n) and rhon(n+1)', ' ')
      call put('thetam', thetam(1:mnodetheta), 'thetam',
     &   'poloidal angle', 'rad')
      call put('uperp', uperp, 'uperp',
     &   'velocity across B over vc', ' ')
      call put('upara', upara, 'upara',
     &   'velocity along B over vc', ' ')
      call put('vc', merge(vc_mks_sp(sp), 0.0, ndist_sp(sp) .eq. 1),
     &   'species', 'velocity at uperp = 1 with a distribution of '//
     &   'CQL3D. 0: follows the local temperature', 'm/s')

      call put('freq', freqcy, ' ', 'frequency', 'Hz')
      call put('omgrf', omgrf, ' ', 'angular frequency', '1/s')
      call put('prfin', prfin, ' ',
     &   'power to which the results are scaled, 0: not scaled', 'W')
      call put('psilim', psilim, ' ', 'psi at the plasma edge', ' ')
      call put('R_axis', rt, ' ', 'R of the magnetic axis', 'm')
      call put('Z_axis', zmaxis, ' ', 'Z of the magnetic axis', 'm')
      call put('b0', b0, ' ', 'reference field: on the axis', 'T')
      call put('jmid', jmid, ' ', 'index in Z of the midplane, from 1',
     &   ' ')
      call put('xk_cutoff', xk_cutoff, ' ',
     &   'limit of k_perp: xkperp_cutoff times its largest value',
     &   '1/m')
      call put('ranks', nproc, ' ', 'number of MPI ranks', ' ')
      call put('box', [rwleft, rwright, ybottom, ytop], 'box',
     &   'limits of the grid: left, right, bottom, top', 'm')

*     --- equilibrium ---

      call put('rho', rho(1:nx,1:ny), 'R,Z',
     &   'flux surface label of the profiles', ' ')
      call put('rho_pol', rho_pol2d(1:nx,1:ny), 'R,Z',
     &   'square root of the normalized poloidal flux', ' ')
      call put('rho_tor', rho_tor2d(1:nx,1:ny), 'R,Z',
     &   'square root of the normalized toroidal flux', ' ')
      call put('theta', theta(1:nx,1:ny), 'R,Z', 'poloidal angle',
     &   'rad')
      call put('bmod', bmod(1:nx,1:ny), 'R,Z', 'magnitude of B', 'T')
      call put('bxn', bxn(1:nx,1:ny), 'R,Z', 'B_R over B', ' ')
      call put('byn', byn(1:nx,1:ny), 'R,Z', 'B_Z over B', ' ')
      call put('bzn', bzn(1:nx,1:ny), 'R,Z', 'B_phi over B', ' ')
      call put('bmod_mid', bmod_mid(1:nx,1:ny), 'R,Z',
     &   'B at the midplane on the same flux surface', 'T')
      call put('qsafety', qsafety(1:nx,1:ny), 'R,Z', 'safety factor',
     &   ' ')
      call put('gradprlb', gradprlb(1:nx,1:ny), 'R,Z',
     &   'gradient of B along B', 'T/m')
      call put('dldb', dldb_tot12(1:nx,1:ny), 'R,Z',
     &   'integral of B_mid/B dl along the field line', 'm')
      call put('R_flux', capr_flux(1:nr,1:mnodetheta), 'rhon,thetam',
     &   'R of the grid of rhon and thetam', 'm')
      call put('Z_flux', capz_flux(1:nr,1:mnodetheta), 'rhon,thetam',
     &   'Z of the grid of rhon and thetam', 'm')

*     --- profiles ---

      call put('density', xn_sp(1:nx,1:ny,sp), 'R,Z,species',
     &   'density', '1/m3')
      call put('temperature', xkt_sp(1:nx,1:ny,sp)/q, 'R,Z,species',
     &   'temperature', 'eV')
      call put('nu_star', nu_star(1:nx,1:ny), 'R,Z',
     &   'collisionality of ion 1', ' ')
      call put('xjx', xjx(1:nx,1:ny), 'R,Z', 'antenna current along R',
     &   'A/m2')
      call put('xjy', xjy(1:nx,1:ny), 'R,Z', 'antenna current along Z',
     &   'A/m2')
      call put('xjz', xjz(1:nx,1:ny), 'R,Z',
     &   'antenna current along phi', 'A/m2')

*     --- flux averages of the equilibrium ---

      call put('dvol', dvol(1:nr), 'rhon',
     &   'volume between rhon(n) and rhon(n+1)', 'm3')
      call put('darea', darea(1:nr), 'rhon',
     &   'area between rhon(n) and rhon(n+1)', 'm2')
      call put('dldbavg', dldbavg(1:nr), 'rhon', 'average of dldb',
     &   'm')
      call put('bmod_midavg', bmod_midavg(1:nr), 'rhon',
     &   'average of bmod_mid', 'T')
      call put('capr_bpol_mid', capr_bpol_mid(1:nr), 'rhon',
     &   'average of R times the poloidal field at the midplane', 'T m')
      call put('gradprlb_avg', gradprlb_avg(1:nr), 'rhon',
     &   'average of gradprlb', 'T/m')
      call put('ipsi_avg', ipsi_avg(1:nr), 'rhon',
     &   'average of R times the toroidal field', 'T m')
      call put('muhat_avg', muhat_avg(1:nr), 'rhon',
     &   'average of the poloidal viscosity', '1/s')
      call put('nu_star_avg', nu_star_avg(1:nr), 'rhon',
     &   'average of nu_star', ' ')
      call put('density_avg', xnavg_sp(1:nr,sp), 'rhon,species',
     &   'average of the density', '1/m3')
      call put('temperature_avg', xktavg_sp(1:nr,sp)/q, 'rhon,species',
     &   'average of the temperature', 'eV')

*     --- cold plasma ---

      call put('nphi', nphi, 'mode', 'toroidal mode number', ' ')
      call put('kphi', xkphi(1:nx), 'R,mode', 'nphi over R', '1/m')
      call put('acold', acold(1:nx,1:ny), 'R,Z,mode',
     &   'cold plasma: S - n_par**2, zero at the resonance', ' ')
      call put('bcold', bcold(1:nx,1:ny), 'R,Z,mode',
     &   'cold plasma: L - n_par**2, zero at a cutoff', ' ')
      call put('ccold', ccold(1:nx,1:ny), 'R,Z,mode',
     &   'cold plasma: R - n_par**2, zero at a cutoff', ' ')
      call put('xkperp_cold2', xkperp_cold2(1:nx,1:ny), 'R,Z,mode',
     &   'cold plasma: square of k_perp of the fast wave', '1/m2')

*     --- wave ---

      call put('pscale', pscale, 'mode',
     &   'factor of the powers, from the input antenna current', ' ')
      call put('ealphak', ealphak(nkx1:nkx2,nky1:nky2) * sqrt(pscale),
     &   'kx,ky,mode', 'modes of E_alpha', 'V/m')
      call put('ebetak', ebetak(nkx1:nkx2,nky1:nky2) * sqrt(pscale),
     &   'kx,ky,mode', 'modes of E_beta', 'V/m')
      call put('ebk', ebk(nkx1:nkx2,nky1:nky2) * sqrt(pscale),
     &   'kx,ky,mode', 'modes of E parallel', 'V/m')
      call put('ealpha', ealpha(1:nx,1:ny), 'R,Z,mode',
     &   'E across B, mostly along R', 'V/m')
      call put('ebeta', ebeta(1:nx,1:ny), 'R,Z,mode',
     &   'E across B and alpha', 'V/m')
      call put('eb', eb(1:nx,1:ny), 'R,Z,mode', 'E parallel to B',
     &   'V/m')
      call put('ex', ex(1:nx,1:ny), 'R,Z,mode', 'E along R', 'V/m')
      call put('ey', ey(1:nx,1:ny), 'R,Z,mode', 'E along Z', 'V/m')
      call put('ez', ez(1:nx,1:ny), 'R,Z,mode', 'E along phi', 'V/m')
      call put('bxwave', bxwave(1:nx,1:ny), 'R,Z,mode',
     &   'B of the wave along R', 'T')
      call put('bywave', bywave(1:nx,1:ny), 'R,Z,mode',
     &   'B of the wave along Z', 'T')
      call put('bzwave', bzwave(1:nx,1:ny), 'R,Z,mode',
     &   'B of the wave along phi', 'T')
      call put('ntilda_e', ntilda_e(1:nx,1:ny), 'R,Z,mode',
     &   'electron density of the wave', '1/m3')
      call put('xjpx', sum(xjp_sp(1:nx,1:ny,1,:), 3), 'R,Z,mode',
     &   'plasma current along alpha', 'A/m2')
      call put('xjpy', sum(xjp_sp(1:nx,1:ny,2,:), 3), 'R,Z,mode',
     &   'plasma current along beta', 'A/m2')
      call put('xjpz', sum(xjp_sp(1:nx,1:ny,3,:), 3), 'R,Z,mode',
     &   'plasma current along B', 'A/m2')
      call put('xjpxe', xjp_sp(1:nx,1:ny,1,0), 'R,Z,mode',
     &   'electron current along alpha', 'A/m2')
      call put('xjpye', xjp_sp(1:nx,1:ny,2,0), 'R,Z,mode',
     &   'electron current along beta', 'A/m2')
      call put('xjpze', xjp_sp(1:nx,1:ny,3,0), 'R,Z,mode',
     &   'electron current along B', 'A/m2')

*     --- absorption and forces ---

      call put('redotj', redotj_sp(1:nx,1:ny,sp), 'R,Z,species,mode',
     &   'absorbed power from the currents, 1/2 Re E*.J', 'W/m3')
      call put('wdot', wdot_sp(1:nx,1:ny,sp), 'R,Z,species,mode',
     &   'absorbed power from the quasilinear theory', 'W/m3')
      call put('fz0', fz0_sp(1:nx,1:ny,sp), 'R,Z,species,mode',
     &   'force along phi', 'N/m3')
      call put('fpsi0', fpsi0(1:nx,1:ny), 'R,Z,mode',
     &   'force on ion 2 across the flux surfaces', 'N/m3')
      call put('ftheta0', ftheta0(1:nx,1:ny), 'R,Z,mode',
     &   'force on ion 2 along theta', 'N/m3')
      call put('redotjavg', redotjavg_sp(1:nr,sp), 'rhon,species,mode',
     &   'average of redotj', 'W/m3')
      call put('wdotavg', wdotavg_sp(1:nr,sp), 'rhon,species,mode',
     &   'average of wdot', 'W/m3')
      call put('wdot_ql', wdot_ql_sp(1:nr,sp), 'rhon,species,mode',
     &   'absorbed power from the quasilinear coefficients B and C',
     &   'W/m3')
      call put('fz0avg', fz0avg_sp(1:nr,sp), 'rhon,species,mode',
     &   'average of fz0', 'N/m3')
      call put('xjprlavg', xjprlavg(1:nr), 'rhon,mode',
     &   'average of the driven current', 'A/m2')

*     --- flows ---

      call put('xjhat', xjhat(1:nr), 'rhon,mode',
     &   'toroidal momentum J', 'kg/(m2 s)')
      call put('xkhat', xkhat(1:nr), 'rhon,mode',
     &   'poloidal momentum K', 'kg/(m2 s)')
      call put('gpsi_avg', gpsi_avg(1:nr), 'rhon,mode',
     &   'toroidal angular speed', '1/s')
      call put('kpsi_avg', kpsi_avg(1:nr), 'rhon,mode',
     &   'poloidal speed over the poloidal field', 'm/(s T)')
      call put('omgexb', omgexb(1:nx,1:ny), 'R,Z,mode',
     &   'shearing rate of ExB', '1/s')
      call put('uzeta', uzeta(1:nx,1:ny), 'R,Z,mode',
     &   'toroidal velocity', 'm/s')
      call put('utheta', utheta(1:nx,1:ny), 'R,Z,mode',
     &   'poloidal velocity', 'm/s')

*     --- dispersion: matrix at y = ydisp, and roots for one mode ---

      call put('capd', capd(1:nx,nkx1:nkx2), 'R,kx,mode',
     &   'determinant of the dispersion relation at Z = ydisp', ' ')
      call put('xkb', xkb(1:nx,nkx1:nkx2), 'R,kx,mode',
     &   'k parallel at Z = ydisp', '1/m')
      if (n_ono .ge. nkx1 .and. n_ono .le. nkx2 .and.
     &    m_ono .ge. nky1 .and. m_ono .le. nky2) then
         call put('xkperp2_slow', xkperp2_slow(1:nx,1:ny), 'R,Z,mode',
     &      'square of k_perp of the slow wave', '1/m2')
         call put('xkperp2_fast', xkperp2_fast(1:nx,1:ny), 'R,Z,mode',
     &      'square of k_perp of the fast wave', '1/m2')
         call put('xkprl_ono', xkprl_a(1:nx,1:ny), 'R,Z,mode',
     &      'k parallel of these waves', '1/m')
         call put('p_ono', P_a(1:nx,1:ny), 'R,Z,mode',
     &      'P of these waves', ' ')
      end if

*     --- total powers and currents. total() has no factor 2 pi ---

      to_total = twopi
      call put('p_redotj', pedotj_sp(sp), 'species,mode',
     &   'absorbed power, from redotj', 'W')
      call put('p_wdot', p_sp(sp), 'species,mode',
     &   'absorbed power, from wdot', 'W')
      call put('p_wdot_ql', p_ql_sp(sp), 'species,mode',
     &   'absorbed power, from wdot_ql', 'W')
      call put('p_antenna', cmplx(pcrto2, pcito2) * to_total, 'mode',
     &   'power of the antenna', 'W')
      call put('p_redotj_edge', ptot_edge * to_total, 'mode',
     &   'absorbed power at rho > 1, from redotj', 'W')
      call put('p_wdot_edge', wdot_edge * pscale * to_total, 'mode',
     &   'absorbed power at rho > 1, from wdot', 'W')
      call put('p_artificial', p_artificial * pscale, 'mode',
     &   'absorbed power, from the artificial terms', 'W')
      call put('i_antenna', i_ant, 'mode',
     &   'antenna current, whole torus', 'A')
      call put('i_driven', xjtot, 'mode', 'driven current', 'A')
      call put('unknowns', nrow, 'mode',
     &   'size of the matrix', ' ')
      call put('rcond', rcond, 'mode',
     &   'reciprocal condition number of the matrix', ' ')
      call put('anorm', anorm, 'mode', '1-norm of the matrix', ' ')
      call put('spa_cold', spa_cold, 'mode',
     &   'single pass absorption, cold plasma', ' ')
      call put('spa_slow', spa_slow, 'mode',
     &   'single pass absorption, slow wave', ' ')
      call put('spa_fast', spa_fast, 'mode',
     &   'single pass absorption, fast wave', ' ')
      end subroutine write_results

*     ------------------------------------------------------------------
*     Lines of the log, standard output of rank 0. All ranks may call these
*     ------------------------------------------------------------------
      subroutine head(title)
      character(*), intent(in) :: title

      if (myid .eq. 0) write(6, '(/1x, a)') title
      end subroutine head

      subroutine show(name, v, unit)
      character(*), intent(in) :: name, unit
      real, intent(in) :: v

      if (myid .eq. 0) write(6, '(3x, a, t40, 1p, e13.5, 1x, a)')
     &   name, v, unit
      end subroutine show

      subroutine show_int(name, n)
      character(*), intent(in) :: name
      integer, intent(in) :: n

      if (myid .eq. 0) write(6, '(3x, a, t40, i13)') name, n
      end subroutine show_int

*     ------------------------------------------------------------------
*     Component k (x, y, phi) of a vector given along alpha, beta and b
*     ------------------------------------------------------------------
      complex function to_lab(i, j, k, a, b, c)
      integer, intent(in) :: i, j, k
      complex, intent(in) :: a, b, c

      to_lab = urot(i,j,1,k) * a + urot(i,j,2,k) * b + urot(i,j,3,k) * c
      end function to_lab

*     ------------------------------------------------------------------
*     Modes of this toroidal mode from solution.nc, the aorsa2d.nc of an
*     earlier run with the same grid
*     ------------------------------------------------------------------
      subroutine read_modes
      integer :: ierr
      integer, parameter :: n = (nkdim2 - nkdim1 + 1)
     &                        * (mkdim2 - mkdim1 + 1)

      if (myid .eq. 0) call get_modes('solution.nc', nphi,
     &   xkxsav(nkx1:nkx2), xkysav(nky1:nky2),
     &   ealphak(nkx1:nkx2, nky1:nky2), ebetak(nkx1:nkx2, nky1:nky2),
     &   ebk(nkx1:nkx2, nky1:nky2))
      call mpi_bcast(ealphak, n, mpi_double_complex, 0, mpi_comm_world,
     &   ierr)
      call mpi_bcast(ebetak, n, mpi_double_complex, 0, mpi_comm_world,
     &   ierr)
      call mpi_bcast(ebk, n, mpi_double_complex, 0, mpi_comm_world,
     &   ierr)
      end subroutine read_modes

*     ------------------------------------------------------------------
*     Quasilinear coefficients, wdot and forces of species is.
*     nd = 0: Maxwellian; UminPara and UmaxPara are changed by one species
*     and used by the next
*     ------------------------------------------------------------------
      subroutine ql_species(is, nd, lmx, nzeta, xnu)
      integer, intent(in) :: is, nd, lmx, nzeta
      real, intent(in) :: xnu(nxmx, nymx)

      call profstart('QL '//sp_name(is))
      call ql_myra_write(ql(is)%c(:,:,:,1), ql(is)%c(:,:,:,2),
     &   ql(is)%c(:,:,:,3), ql(is)%c(:,:,:,4), wdot_sp(:,:,is),
     &   fx0_sp(:,:,is), fy0_sp(:,:,is), fz0_sp(:,:,is),
     &   dvol, nrhomax, nnoderho, drho, dx, dy,
     &   nxmx, nymx, nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   xm_sp(is), q_sp(is), xkt_sp(:,:,is), omgc_sp(:,:,is),
     &   omgp2_sp(:,:,is), lmx, xkxsav, xkysav,
     &   ealphak, ebetak, ebk, nphi, capr, urot, icontxt,
     &   xx, yy, xnu, psi, psilim, nboundary, myid, nproc,
     &   gradprlb, bmod, nd, bmod_mid, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(is), df_cql_uprp_sp(:,:,:,is),
     &   df_cql_uprl_sp(:,:,:,is), rho, rho_a, omgrf,
     &   nzeta, dldbavg, upshift, xk_cutoff, akprl_min, use_new_wdot,
     &   dlnb, sym_grad)
      call profend('QL '//sp_name(is), .true.)
      end subroutine ql_species

*     ------------------------------------------------------------------
*     Emitted and absorbed power, as sums over the grid points (total uses
*     other weights in the first column). E*.J of the species, plus the
*     artificial terms of symmetric_op > 0, should be the emitted power;
*     wdot has the resonant particles only. With symmetric_op = 1 it differs
*     from E*.J where the Bessel functions of both modes differ. With 2 both
*     agree for the ions, except for those with a CQL3D distribution.
*     ------------------------------------------------------------------
      subroutine power_balance
      integer :: i, is
      real :: pe, pa, pj(0:nspecies), pw(0:nspecies)

      pe = 0.0
      pj = 0.0
      pw = 0.0
      do i = 1, nnodex
         pe = pe + capr(i) * sum(pcre(i, 1:nnodey))
         do is = 0, nspecies
            pj(is) = pj(is) + capr(i) * 0.5 * real(sum(
     &         conjg(ealpha(i,1:nnodey)) * xjp_sp(i,1:nnodey,1,is)
     &       + conjg(ebeta(i,1:nnodey)) * xjp_sp(i,1:nnodey,2,is)
     &       + conjg(eb(i,1:nnodey)) * xjp_sp(i,1:nnodey,3,is)))
            pw(is) = pw(is) + capr(i) * sum(wdot_sp(i,1:nnodey,is))
         end do
      end do
      epoint(:, 1) = cmplx(points(real(ealpha)), points(aimag(ealpha)))
      epoint(:, 2) = cmplx(points(real(ebeta)), points(aimag(ebeta)))
      epoint(:, 3) = cmplx(points(real(eb)), points(aimag(eb)))
      pa = wave_artificial(epoint)
      p_artificial = pa * twopi * dx * dy
      if (myid .ne. 0 .or. pe .eq. 0.0) return
      write (6, 2101) pe * twopi * dx * dy
      do i = 1, size(sp)
         write (6, 2102) species_name(sp(i)),
     &      pj(sp(i)) / pe * 100.0, pw(sp(i)) / pe * 100.0
      end do
      write (6, 2102) 'sum', sum(pj) / pe * 100.0, sum(pw) / pe * 100.0
      write (6, 2102) 'artificial', pa / pe * 100.0
      write (6, 2102) 'E*.J + artificial', (sum(pj) + pa) / pe * 100.0
 2101 format(/' Power balance before scaling to prfin. Emitted: ',
     &   1p, e13.5, ' W'/'   in % of it', t28, 'E*.J',t38,
     &   'wdot (resonant)')
 2102 format(3x, a, t22, 2f12.4)
      end subroutine power_balance

*     ==================================================================
*     Shape of the current of an antenna strap at height yk: the average
*     of its profile over each grid cell. With the values at the grid
*     points, a layer thinner than the cells has a different current on
*     every grid. Only the part inside the boundary counts. What lies in
*     a cell with its center outside, where E = 0, goes to the neighbor
*     with the smallest psi.
*     ==================================================================
      subroutine antenna_shape(yk, sh)
      real, intent(in) :: yk
      real, intent(out) :: sh(nxmx, nymx)
      integer, parameter :: m = 20
      integer :: i, j, ii, jj, l, n, in, jn, i1, j1
      real :: s, t, p, r, d, v

      sh = 0.0
      do i = 1, nnodex
         if (capr(i) .le. rt) cycle !select lfs in tokamak
         do j = 1, nnodey
            v = 0.0
            do n = 1, m
               t = (n - 0.5) / m - 0.5
               d = abs(y(j) + t * dy - yk)
               if (i_antenna .eq. 1 .and. d .ge. yant_max) cycle
               jj = max(1, min(nnodey, j + merge(1, -1, t .gt. 0.0)))
               t = abs(t)
               do l = 1, m
                  s = (l - 0.5) / m - 0.5
                  r = capr(i) + s * dx
                  ii = max(1, min(nnodex, i + merge(1, -1, s .gt. 0.0)))
                  s = abs(s)
                  p = (psi(i,j) * (1.0 - s) + psi(ii,j) * s) * (1.0 - t)
     &              + (psi(i,jj) * (1.0 - s) + psi(ii,jj) * s) * t
                  if (nboundary .eq. 1 .and. p .gt. psilim) cycle
                  if (curved_ant) then
                     p = exp(-(p - psiant)**2 / dpsiant**2)
                  else
                     p = exp(-(r - rant)**2 / dpsiant**2)
                  end if
*                 Gaussian (0) or cos(ky * y) (1, default) along y
                  if (i_antenna .eq. 0) then
                     p = p * exp(-d**2 / yant_max**2)
                  else
                     p = p * cos(xk0 * antlc * d)
                  end if
                  v = v + p / m**2
               end do
            end do
            if (v .eq. 0.0) cycle
            i1 = i
            j1 = j
            if (nboundary .eq. 1 .and. psi(i,j) .gt. psilim) then
               do in = max(1, i - 1), min(nnodex, i + 1)
                  do jn = max(1, j - 1), min(nnodey, j + 1)
                     if (psi(in,jn) .lt. psi(i1,j1)) then
                        i1 = in
                        j1 = jn
                     end if
                  end do
               end do
            end if
            sh(i1,j1) = sh(i1,j1) + v
         end do
      end do
      end subroutine antenna_shape

*     ------------------------------------------------------------------
*     Flux function on the mesh rhon at the radius r, 0 beyond rholim
*     ------------------------------------------------------------------
      real function at_rho(avg, r) result(f)
      real, intent(in) :: avg(nrhomax), r
      integer :: n

      n = int(r / drho) + 1
      f = 0.0
      if (r .gt. rholim .or. n .gt. nnoderho) return
      f = avg(n)
      if (n .lt. nnoderho)
     &   f = avg(n) + (avg(n + 1) - avg(n)) / drho * (r - rhon(n))
      end function at_rho

*     ------------------------------------------------------------------
*     Power absorbed in one pass through the plasma along the midplane.
*     kimag: imaginary part of k_perp, whose sign depends on the root.
*     A wave that only decays (cutoff) counts as absorbed
*     ------------------------------------------------------------------
      real function single_pass(kimag)
      real, intent(in) :: kimag(nxmx)
      logical :: plasma(nnodex)

      plasma = psi(1:nnodex, jmid) .le. psilim .or. nboundary .eq. 0
      single_pass = 1.0 - exp(-2.0 * dx *
     &   sum(abs(kimag(1:nnodex)), mask = plasma))
      end function single_pass

*     ------------------------------------------------------------------
*     Flux surface average on the mesh rhon
*     ------------------------------------------------------------------
      subroutine favg(f, avg)
      real, intent(in) :: f(nxmx, nymx)
      real, intent(out) :: avg(nrhomax)

      call fluxavg(f, avg, rho, nxmx, nymx, nrhomax, nnodex, nnodey,
     &   nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      end subroutine favg

*     ==================================================================
*     Integral of f * R over the cross-section, or over the region: the
*     grid points are in the centre of their cells
*     ==================================================================
      real function total(f, region)
      real, intent(in) :: f(nxmx, nymx)
      logical, intent(in), optional :: region(nxmx, nymx)
      integer :: i, j
      total = 0.0
      do i = 1, nnodex
         do j = 1, nnodey
            if (present(region)) then
               if (.not. region(i,j)) cycle
            end if
            total = total + capr(i) * f(i, j)
         end do
      end do
      total = total * (x(2) - x(1)) * (y(2) - y(1))
      end function total

*     ==================================================================
*     Check of one row of the matrix: its product with the solution should
*     be the right-hand side
*     ==================================================================
      subroutine check_row(name, a1, a2, a3, rhs)
      character(*), intent(in) :: name
      complex, intent(in), dimension(nkdim1:nkdim2, mkdim1:mkdim2) ::
     &   a1, a2, a3
      complex, intent(in) :: rhs
      complex :: term1, term2, term3
      integer :: n, m

      term1 = 0.0
      term2 = 0.0
      term3 = 0.0
      do n = nkx1, nkx2
         do m = nky1, nky2
            term1 = term1 + a1(n, m) * ealphak(n, m)
            term2 = term2 + a2(n, m) * ebetak(n, m)
            term3 = term3 + a3(n, m) * ebk(n, m)
         end do
      end do

      write(6, '(3x, a, t12, 1p, 2(2e12.4, 2x))') name,
     &   term1 + term2 + term3, rhs
      end subroutine check_row

*     ==================================================================
*     CQL3D distribution of ion species is: derivatives of f in u_perp and
*     u_par on every flux surface, from the netCDF file
*     ==================================================================
      subroutine read_distribution(is)
      integer, intent(in) :: is
      integer :: ierr

      if (myid == 0) call cql3d_read(is, merge(netcdf_file1,
     &   netcdf_file2, is .eq. 1), xm_sp(is), enorm_factor, uperp,
     &   upara, n_psi, rho_a, vc_mks_sp(is), df_cql_uprp_sp(:,:,:,is),
     &   df_cql_uprl_sp(:,:,:,is))
      call mpi_bcast(n_psi, 1, mpi_integer, 0, mpi_comm_world, ierr)
      call send(rho_a, size(rho_a))
      call send(vc_mks_sp(is), 1)
      call send(uperp, nuper)
      call send(upara, nupar)
      call send(df_cql_uprp_sp(:,:,1:n_psi,is), nuper * nupar * n_psi)
      call send(df_cql_uprl_sp(:,:,1:n_psi,is), nuper * nupar * n_psi)
      end subroutine read_distribution

*     from rank 0 to all ranks
      subroutine send(a, n)
      integer, intent(in) :: n
      real, intent(inout) :: a(n)
      integer :: ierr

      call mpi_bcast(a, n, mpi_real8, 0, mpi_comm_world, ierr)
      end subroutine send

*     ==================================================================
*     Data of the conductivity kernels: geometry, species, Z table
*     ==================================================================
      subroutine setup_waves
      real :: nue(nxmx, nymx), nued(nxmx, nymx)
      logical :: in_plasma, table, cql
      integer :: i, j, is

      if (nboundary .ne. 0 .and. nboundary .ne. 1)
     &   stop 'nboundary has to be 0 or 1'

      opt%upshift = upshift
      opt%cold = isigma .eq. 0
      opt%broaden = nzfun .ne. 0
      opt%omega = omgrf
      opt%k0 = xk0
      opt%delta0 = delta0
      opt%damping = damping
      opt%xk_cutoff = xk_cutoff
      opt%akprl_min = akprl_min

      call wave_setup(nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2, xkxsav, xkysav, xprime, yprime)
      if (.not. allocated(esrc)) allocate(esrc(nmodes, 3),
     &   epoint(nmodes, 3), emode(nmodes, 3))
      all_modes = [(k, k = 1, nmodes)]

      do i = 1, nnodex
         do j = 1, nnodey
            in_plasma = psi(i,j) .le. psilim .or. nboundary .eq. 0
            call deriv_x(bmod, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dbdx, d2bdx2)
            call deriv_y(bmod, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dbdy, d2bdy2)
            dlnb(i,j) = (urot(i,j,3,1) * dbdx
     &         + urot(i,j,3,2) * dbdy) / bmod(i,j)
            call wave_point(i, j, urot(i,j,:,:), durot(i,j,:,:,:),
     &         capr(i), xkphi(i), gradprlb(i,j) / bmod(i,j),
     &         dlnb(i,j), b_grad_b(i, j), in_plasma,
     &         .not. e_is_zero(i, j))
         end do
      end do

*     collisions of electrons: only outside of the last closed flux
*     surface in a tokamak
      nue = xnuomea
      nued = merge(xnuomea, 0.0, rho .gt. 1.0)
      if (eqtype .ne. 'mirror' .and. isigma .ne. 0) nue = nued

      table = z2_electron .eq. 1 .and. (nzfun .eq. 1 .or. sym_grad)
      if (table) call wave_table(nmax, mmax, zetai_table, dKdL_table,
     &   ntable, z0_table1, z1_table1, z2_table1)

*     a distribution from CQL3D needs its own kernel
      if (isigma .eq. 1 .and. any(ndist_sp .ne. 0) .and.
     &   .not. dist_can_do(nupar, nkperp, upara)) stop
     &   'CQL3D distribution: needs nkperp > 0, an odd nupar and ' //
     &   'a uniform mesh in u_par'

      do is = 0, 6
*        electrons and ion 1 are always there
         if (is .gt. 1 .and. eta_sp(is) < eps100) cycle
         cql = isigma .eq. 1 .and. ndist_sp(is) .ne. 0
         if (is .gt. 0) then
            nue = xnuomia
            nued = xnuomia
         end if
         call wave_species(is, merge(lmaxe, lmax, is .eq. 0),
     &      xm_sp(is), q_sp(is), points(xkt_sp(:,:,is)),
     &      points(omgc_sp(:,:,is)), points(omgp2_sp(:,:,is)),
     &      points(nue), points(nued), table .and. is .eq. 0, cql)
         if (cql) call distribution(is)
      end do
      end subroutine setup_waves

*     distribution of CQL3D for the kernel in dist_kernel.f90
      subroutine distribution(is)
      integer, intent(in) :: is
      call wave_dist(is, nuper, nupar, n_psi, nkperp, kperp_max,
     &   xm_sp(is), vc_mks_sp(is), uperp, upara, rho_a,
     &   df_cql_uprp_sp(:, :, 1:n_psi, is),
     &   df_cql_uprl_sp(:, :, 1:n_psi, is), points(rho),
     &   points(xn_sp(:,:,is)), points(bmod_mid) / points(bmod))
      end subroutine distribution

*     values at the grid points (i-1)*nnodey + j
      function points(a) result(b)
      real, intent(in) :: a(nxmx, nymx)
      real :: b(nnodex * nnodey)
      b = reshape(transpose(a(1:nnodex, 1:nnodey)), 
     &   [nnodex * nnodey])
      end function points

*     E = 0 outside of the plasma or at the edge of the grid
      logical function e_is_zero(i, j)
      integer, intent(in) :: i, j
      if (nboundary .eq. 1) then
         e_is_zero = psi(i,j) .gt. psilim
      else
         e_is_zero = i .eq. 1 .or. i .eq. nnodex .or.
     &               j .eq. 1 .or. j .eq. nnodey
      end if
      end function e_is_zero

*     ==================================================================
*     Dispersion matrix at the point (idiag, jdiag), for checkx, checky
*     and checkz, and its determinant along the line j = jdisp
*     ==================================================================
      subroutine dispersion_diagnostics
      real, allocatable, dimension(:, :, :) :: dr, di
      complex, allocatable :: d(:, :, :)
      integer, allocatable :: ks(:)
      integer :: i, j, k, ip, n, m

*     all locals here are SAVEd (-fno-automatic)
      if (allocated(d)) deallocate(dr, di, d)
      allocate(dr(nmodes, 3, 3), di(nmodes, 3, 3), d(nmodes, 3, 3))
      ip = (idiag - 1) * nnodey + jdiag
      if (psi(idiag, jdiag) .le. psilim .or. nboundary .eq. 0) then
         call wave_operator(ip, nmodes, all_modes, dr, di)
         d = cmplx(dr, di)
      end if
      if (e_is_zero(idiag, jdiag)) then
         d = 0.0
         do i = 1, 3
            d(:, i, i) = 1.0
         end do
      end if
      do k = 1, nmodes
         n = mode_n(k)
         m = mode_m(k)
         d(k, :, :) = d(k, :, :) * xx(n, idiag) * yy(m, jdiag)
         fdksav(n, m) = d(k, 1, 1)
         feksav(n, m) = d(k, 2, 1)
         ffksav(n, m) = d(k, 3, 1)
         fgksav(n, m) = d(k, 1, 2)
         faksav(n, m) = d(k, 2, 2)
         fpksav(n, m) = d(k, 3, 2)
         frksav(n, m) = d(k, 1, 3)
         fqksav(n, m) = d(k, 2, 3)
         fsksav(n, m) = d(k, 3, 3)
      end do

      if (mdisp .lt. nky1 .or. mdisp .gt. nky2) return
      ks = pack(all_modes, mode_m .eq. mdisp)
      deallocate(dr, di, d)
      allocate(dr(size(ks), 3, 3), di(size(ks), 3, 3),
     &         d(size(ks), 3, 3))
      j = jdisp
      do i = 1, nnodex
         if (psi(i,j) .gt. psilim .and. nboundary .eq. 1) cycle
         ip = (i - 1) * nnodey + j
         call wave_operator(ip, size(ks), ks, dr, di)
         d = cmplx(dr, di)
         do k = 1, size(ks)
            n = mode_n(ks(k))
            capd(i, n) = abs(
     &           d(k,3,3) * (d(k,1,1) * d(k,2,2) - d(k,2,1) * d(k,1,2))
     &         - d(k,2,3) * (d(k,1,1) * d(k,3,2) - d(k,3,1) * d(k,1,2))
     &         + d(k,1,3) * (d(k,2,1) * d(k,3,2) - d(k,3,1) * d(k,2,2)))
            xkb(i, n) = urot(i, j,3,1) * xkxsav(n)
     &                + urot(i, j,3,2) * xkysav(mdisp)
     &                + urot(i, j,3,3) * xkphi(i)
         end do
      end do
      end subroutine dispersion_diagnostics

*     ==================================================================
*     Plasma currents of all species and density fluctuation of electrons
*     ==================================================================
      subroutine plasma_currents
      complex, allocatable :: cur(:, :, :), ntil(:)
      integer, allocatable :: ips(:)
      integer :: i, j, k, ip, ierr

      opt%delta0 = delta0
      opt%damping = damping
      do k = 1, nmodes
         emode(k, 1) = ealphak(mode_n(k), mode_m(k))
         emode(k, 2) = ebetak(mode_n(k), mode_m(k))
         emode(k, 3) = ebk(mode_n(k), mode_m(k))
      end do
      allocate(cur(3, nmodes, 0:nspecies), ntil(nmodes))
      call wave_my_points(myid, nproc, ips)
      call wave_currents(ips, emode, cur, ntil)

      call profstart('global sums')
      if (nproc .gt. 1) then
         call mpi_allreduce(mpi_in_place, cur, size(cur),
     &      mpi_double_complex, mpi_sum, mpi_comm_world, ierr)
         call mpi_allreduce(mpi_in_place, ntil, size(ntil),
     &      mpi_double_complex, mpi_sum, mpi_comm_world, ierr)
      end if
      call profend('global sums')

      do i = 1, nnodex
         do j = 1, nnodey
            ip = (i-1) * nnodey + j
            xjp_sp(i,j,:,:) = cur(:, ip, :)
            ntilda_e(i,j) = ntil(ip)
         end do
      end do

      deallocate(cur, ntil)
      end subroutine plasma_currents

*     ==================================================================
*     Driven current per absorbed power (Ehst-Karney)
*     ==================================================================
      real function ehst_efficiency(i, j) result(c_ehst)
      integer, intent(in) :: i, j
      real, parameter :: ceta = 8.27, xnexp = 2.48, cfit = .0987,
     &   afit = 12.3
      real :: signkz, damp, akprl, vphase, xlnlam, vth, wphase, a,
     &   rmaxa, rmina, bmaxa, epsa, xmut2, eta0, r1, xm1, c1, yt, xjtild

      damp = 23.83/(0.678 + zeffcd)
      signkz = 1.0
      if (nphi .lt. 0) signkz = -1.0

      c_ehst = 0.0
      akprl = max(abs(urot(i, j,3,3) * xkphi(i)), 1.0e-05)
      vphase = omgrf / akprl
      if (vphase .ge. clight .or. xkt_sp(i,j, 0) .eq. 0.0
     &    .or. eqtype .eq. 'mirror') return

      xlnlam = 24. - alog(sqrt(xn_sp(i, j, 0)
     &   /1.e+06) / (xkt_sp(i, j, 0)/ abs(qe)))
      vth = sqrt(xkt_sp(i, j, 0) / xme)
      wphase = vphase / vth
      if (wphase .ge. 10.0 .or. wphase .le. 0.1) return

*     assume circular flux surfaces
      a = sqrt(x(i)**2 + (y(j) - z0)**2)
      rmaxa = rt + a
      rmina = rt - a
      bmaxa = b0 * rt / rmina
      epsa = (rmaxa - rmina)/(rmaxa + rmina)

      xmut2 = 1. - bmod(i, j) / bmaxa !mirrorfactor 1-db
      eta0 = 8. * wphase**2 / (5. + zeffcd) +
     &   ceta / zeffcd**.707 + damp / wphase
      r1 = 1. - epsa**.77 * sqrt(3.5**2 +wphase**2)
     &   /(3.5 * epsa**.77 + wphase)
      xm1 = 1.0
      c1 = 1.0
      if (ftrap .ne. 0 .and. xmut2 .gt. 1.0E-06) then
         xm1 = 1.0 + afit * (xmut2**1.5 / wphase**3)
         yt = (1. - xmut2) * wphase**2 / xmut2
         if (yt.ge.0.0) c1 = 1. - exp(-(cfit*yt)**xnexp)
      end if
      xjtild = c1 * xm1 * eta0 * r1

      c_ehst = -19.19E+15 / xlnlam * (xkt_sp(i, j, 0) / abs(qe))
     &   / xn_sp(i, j, 0) * xjtild * signkz
      end function ehst_efficiency

*     b.grad of the three components of b, which gives b.grad of k_par
      function b_grad_b(i, j) result(g)
      integer, intent(in) :: i, j
      real :: g(3)
      g(1) = bxn(i,j) * durot(i,j,3,1,1) + byn(i,j) * durot(i,j,3,1,2)
      g(2) = bxn(i,j) * durot(i,j,3,2,1) + byn(i,j) * durot(i,j,3,2,2)
      g(3) = bxn(i,j) * (durot(i,j,3,3,1)
     &                   - bzn(i,j) / capr(i) * drdx(i))
     &     + byn(i,j) * durot(i,j,3,3,2)
      end function b_grad_b

*     normalized b.grad of k_par for the Z functions of the electrons
      real function dKdL(i, j, n, m)
      integer, intent(in) :: i, j, n, m
      real :: g(3), alphae
      g = b_grad_b(i, j)
      alphae = sqrt(2. * xkt_sp(i,j, 0) / xme)
      dKdL = (alphae / omgrf)**2 * (xkxsav(n) * g(1)
     &     + xkysav(m) * g(2) + xkphi(i) * g(3))
      end function dKdL

      end

!***********************************************************************

      subroutine fluxavg(f, favg, rho, nxdim, nydim, nrhodim,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, r0, vol, fvol)

      implicit none

      integer :: nxdim, nydim, nrhodim, nnodex, nnodey, nnoderho
      integer :: n, i, j

      real :: f(nxdim, nydim), favg(nrhodim), rho(nxdim, nydim), r0,
     &   drho, dx, dy, fvol(nrhodim), vol(nrhodim), capr(nxdim), pi,
     &   twopi

      pi = 3.141592654
      twopi = 2.0 * pi

      fvol = 0.0
      vol = 0.0
      favg = 0.0

      do i = 1, nnodex
         do j = 1, nnodey
            n = int(rho(i,j) / drho) + 1
            if(n .le. nnoderho)then
               fvol(n) = fvol(n) + dx * dy * twopi * capr(i) * f(i,j)
               vol(n) =  vol(n)  + dx * dy * twopi * capr(i)
            end if
         end do
      end do

      do n = 1, nnoderho
         favg(n) = 0.0
         if(vol(n) >= 1.e-10) favg(n) = fvol(n) / vol(n)
      end do

      do n = 2, nnoderho - 1
         if(favg(n) .eq. 0.0)then
            favg(n) = (favg(n-1) + favg(n+1)) / 2.0
         end if
      end do

      if (favg(1) .eq. 0.0) favg(1) = favg(2)
      if (favg(nnoderho) .eq. 0.0) favg(nnoderho) = favg(nnoderho - 1)

      return
      end

!**************************************************************************

!***************************************************************************

      subroutine rhograte(x, f, nx1, nx2, ans, nxdim, dvol)
!     Integral of f from x(nx1) to x(n). f(n) and dvol(n) are the average and
!     the volume of the bin from x(n) to x(n+1), so this is a sum over bins.
!     Bin nx2 is outside of the interval (in most cases outside of the plasma)
      implicit none

      integer :: n, nx1, nx2, nxdim
      real :: f(nxdim), x(nxdim), ans(nxdim), dvol(nxdim)

      ans(nx1) = 0.0
!jcw assumes nx2<nxdim
      do n = nx1, nx2 - 1

         ans(n+1) = ans(n) + f(n) * dvol(n)
      end do

      return
      end

!***************************************************************************
