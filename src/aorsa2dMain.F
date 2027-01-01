
*----------------------------------------------------------------------
*     AORSA2D: version 30 (10-28-2026)
*     This version is modernized for fortran 2008, support for mirrors
*     Anistropic resolution
*      
*     This version 24 includes odd-order derivative in the conductivity
*     Does not change the sign of psi for abnormal eqdsks
*     Uses simple but slower load and solve
*     - good out to the outer box wall
*----------------------------------------------------------------------

      program aorsa2dMain

      use rotation_mod
      use fieldws_mod, only: fieldws
      use mode_sum_mod, only: aorsa2dSum
      use species_io
      use size_mod

      use mpi

      use ql_myra_mod

      use ql_operator

      use wave_solver, npoints_wave => npoints
      use dist_kernel, only: dist_can_do
      use sigma_mod
      use electron_ztable
      use text_io

      use profile_mod

      use prof_mod

      use dump_mod

      use aorsa2din_mod
!c      use zfun_hilbert

      implicit none

      ! for pgplot
      integer, parameter :: real32=selected_real_kind(6,37)
!     constants
      real,    parameter ::  q = 1.6e-19, qe = -q
      complex, parameter :: zi = cmplx(0.0,1.0)
      real,    parameter :: eps0 = 8.85e-12, pi = 3.141592654,
     &       twopi = 2.0 * pi,
     &       xmu0 = 1.26e-06, clight = 1.0 / sqrt(eps0 * xmu0)

      integer  :: n_theta_max, n_psi_max, nt, k, nbessj
      integer  :: n_upper, n_lower, m_upper, m_lower
      integer :: jdisp, mdisp, norbit
      integer  :: nlen_exitp, nlen_exitm, nlen_exit

      integer :: nphi1 =   0 !should be namelist JCW
      integer :: nphi2 =  50

      CHARACTER(LEN=60) :: rowfmt

      real  :: zetai_max, zetai_min, zetai, dKdL_max, dKdL_min

*     computed Z table: target grid spacings and cap on dKdL points
      real, parameter :: dzeta_tab = 0.01, ddKdL_tab = 0.002
      integer, parameter :: mtable_max = 101
      real :: zt_span, zt_lo, zt_hi, dk_span, dk_lo, dk_hi
      real :: zetai_max_table, zetai_min_table,
     &    dKdL_max_table, dKdL_min_table, psiorb, sin_antang, cos_antang
      real :: antang_rad

      real  :: i_ant, z_load, ranval
      real  :: nperp, fnmax, fmmax, drho1
      real  :: Temin0
      real  :: ans, spa_cold, spa_slow, spa_fast, c_ehst, bmaxa
      real :: xmut2,eta0, ceta, damp, r1, xm1, c1, afit, yt, cfit, xnexp
      real :: xjtild, signkz
      real :: ydiff, ydiff_min, xkprl
      real  :: dKdL_giv, sgn_vprl
      real :: ntilda_e_max
      real :: xkalp, xkbet
      real :: kz_range(4)
      real  :: akprl
      real  :: xk_cutoff, rmaxis, zmaxis, z0, ptot_wdot, xj
      real  :: akprl_min

      integer :: jmid, nxdim, nydim, l, lmaxdim, n_ono, m_ono
      integer  :: jfinish i_seg, i0, j0, loc(2)

      integer  :: nxmx, nymx, nlmx, nkldim1, nkldim2, nkl, nkl1, nkl2
      integer nmax, mmax
      real  :: a1, psil
      real :: rt_init, b0_init

      integer  :: ndfmax, nd, izoom1, izoom2, jzoom1, jzoom2
      integer :: nrow

      integer :: mkdim1, mkdim2

      integer :: nkdim1, nkdim2, nkx1, nkx2, nldim, nldim3,
     &   nky1, nky2, iant, jant

      real  :: kperp_max, valfven, kalfven
      real ::  kperp_max_actual

      real  :: eslow, yant_max, a, epsa, rmaxa, rmina

      real  :: flimiter, parabola, caprmax, caprmin, rmax

      real :: time, tsolve

      real  :: gflops, gflopsp, ops

      real  :: signb, dpsiant, theta_antr
      real, allocatable :: shape_ant(:,:)

      real  :: UminPara, UmaxPara

      integer ::  nrhomax, nthetamax, ndim

      integer, parameter ::
     &     ntable    = 2000,
     &     mtable    = 2000,
     &     norb_dim  = 4000,
     &     norb_dim2 = norb_dim*2
      real :: capr_xp(norb_dim), capz_xp(norb_dim), phin_xp(norb_dim)
      real :: capr_xm(norb_dim), capz_xm(norb_dim), phin_xm(norb_dim)
      real :: len_xm(norb_dim),  len_xp(norb_dim)
      real :: b_capr(norb_dim2),  c_capr(norb_dim2),  d_capr(norb_dim2)
      real :: b_capz(norb_dim2),  c_capz(norb_dim2),  d_capz(norb_dim2)
      real :: b_phin(norb_dim2),  c_phin(norb_dim2),  d_phin(norb_dim2)
      real :: len_x(norb_dim2),  capr_x(norb_dim2),
     &     capz_x(norb_dim2), phin_x(norb_dim2)

      real, external :: ispline
      character(len=64), external :: git_version

      complex :: z0_table1(ntable, mtable)
      complex :: z1_table1(ntable, mtable)
      complex :: z2_table1(ntable, mtable)
      real    :: zetai_table(ntable), dKdL_table(mtable)

      parameter (n_theta_max = 200)
      parameter (n_psi_max = 200)

      parameter (nxmx = nmodesmax) !from size_mod, but used to set lwork for scalapack
      parameter (nymx = mmodesmax)

      parameter (nlmx = 512)
      parameter (nkldim1 = -nlmx / 2)
      parameter (nkldim2 =  nlmx / 2)

      parameter (nrhomax = nmodesmax * 2)
      parameter (nthetamax = nmodesmax * 2)

      parameter (nkdim1 = - nmodesmax / 2)
      parameter (nkdim2 =   nmodesmax / 2)

      parameter (mkdim1 = - mmodesmax / 2)
      parameter (mkdim2 =   mmodesmax / 2)

      parameter (nldim  = nxmx * nymx)
      parameter (nldim3 = 3 * nldim)
      parameter (ndfmax = nldim3)
!      parameter (lwork = ndfmax) !jcw temp
!      parameter (lrwork = ndfmax)

      parameter (lmaxdim = 99)

      parameter (ndim = 256)

      integer :: nsum

      real  :: xn_maj(ndim), xn_min(ndim)

      !JCW Fix number of flux surfaces for quantities
      integer, parameter :: n_psi_dim = 64

      integer :: n_psi

      real  :: rho_a(n_psi_dim)

      real, dimension(:),     allocatable :: UPERP, UPARA
      real, dimension(:),     allocatable :: VPERP, VPARA
      real, dimension(:),     allocatable :: UPERP_work, UPARA_work


      real, allocatable :: ql_work(:,:,:)

      integer  :: i_uperp, i_upara, i_psi_eq

      real :: factl_sav(0:lmaxdim), factrl

      integer :: info

      real  :: alphae

      real  :: xkxsav(nkdim1 : nkdim2), xkysav(mkdim1 : mkdim2), xkperp,
     &   ptot, ptot_core, ptot_edge, pcito2, pcrto2, powtot, pscale,
     &   gaussian, fedge, fcore, dthetant, gaussantth, xnustar,
     &   thetamax, dtheta

      real :: wdot_edge, wdot_core, f_wdot_edge, f_wdot_core

      real  :: shape

      real :: frho, dxfrho, dxxfrho, dxyfrho, dyfrho, dyyfrho

      complex, dimension(:,:), allocatable :: xx, yy

      real :: dldb_tot12(nxmx, nymx)

      integer  :: mask(nxmx, nymx)

*     rotation from the lab frame (x, y, phi) to (alpha, beta, b) at
*     (i, j), row alpha, beta or b; and its derivatives: x, y, xx, yy, xy
      real, allocatable :: urot(:,:,:,:), durot(:,:,:,:,:)
      real :: db(3,5)

*     less than this counts as zero (fractions of a density, sums ...)
      real, parameter :: eps100 = 100. * epsilon(1.0)

*     ------------------------------------------------------------------
*     By species: 0 electrons, 1 to 6 ions, 7 slowing-down ions
*     ------------------------------------------------------------------
      integer :: ndist_sp(0:6), is
*     mass, charge, temperature on the axis and at the edge in J, density
*     on the axis, and the same relative to that of the electrons
      real :: xm_sp(0:7), q_sp(0:7), t0_sp(0:6), tlimj_sp(0:6),
     &   xn0_sp(0:7), eta_sp(0:7)
*     inputs: mass and charge number, density on the axis and at the edge,
*     temperature on the axis and at the edge in eV, exponents of the
*     profiles of density and temperature
      real, dimension(0:7) :: amu_sp, z_sp, xnc_sp, xnlim_sp, alphan_sp,
     &   betan_sp
      real, dimension(0:6) :: t0ev_sp, tlim_sp, alphat_sp, betat_sp
*     minimum density and temperature outside of the plasma
      real :: nmin_sp(0:7), tmin_sp(0:6)
*     gyroradius, thermal velocity, cyclotron frequency on the axis, and
*     k_perp rho_i of the fast wave
      real, dimension(6) :: rhoi0_sp, vthi0_sp, omgci0_sp, kperprhoi_sp
*     units of the printed output: standard output and out15
      integer, parameter :: out_units(2) = [6, 15]
      character(3), parameter :: xyz = 'xyz'
      integer :: iu, u
      character(1) :: c_sp
      real :: charge
      integer :: is2
*     on the grid (i, j, species): temperature, density, cyclotron and
*     square of the plasma frequency
      real, dimension(:,:,:), allocatable :: xkt_sp, xn_sp, omgc_sp,
     &   omgp2_sp
*     plasma current (i, j, component, species), 1/2 Re(E*.J), wdot
      complex, dimension(:,:,:,:), allocatable :: xjp_sp
      real, dimension(:,:,:), allocatable :: redotj_sp, wdot_sp
*     forces
      real, dimension(:,:,:), allocatable :: fyp_sp, fx0_sp, fy0_sp,
     &   fz0_sp, fpol0_sp, fprl0_sp, fpol1_sp, dfpol1_sp
*     flux surface averages (rho, species), _int: integrals over rho
      real, dimension(nrhomax, 0:7) :: xnavg_sp, redotjavg_sp
      real, dimension(nrhomax, 0:6) :: xktavg_sp, wdotavg_sp,
     &   wdot_ql_sp, fypavg_sp, fz0avg_sp, redotjavg_int_sp,
     &   wdotavg_int_sp, wdot_ql_int_sp
*     absorbed power and its percentage, from wdot, from the quasilinear
*     coefficients, and from E*.J
      real, dimension(0:7) :: p_sp, pct_sp, p_ql_sp, pct_ql_sp,
     &   pedotj_sp, pcedotj_sp
*     quasilinear coefficients (u_perp, u_par, rho, 1 to 4 = B, C, E, F)
      type :: ql_t
         real, allocatable :: c(:,:,:,:)
      end type ql_t
      type(ql_t) :: ql(0:6)
*     derivatives of the CQL3D distribution (u_perp, u_par, rho, species),
*     only set for species that have one; velocity for u = 1
      real, dimension(:,:,:,:), allocatable :: df_cql_uprp_sp,
     &   df_cql_uprl_sp
      real, dimension(0:6) :: vc_mks_sp, vc_cgs_sp, vc_mks_cql3d_sp,
     &   vc_cgs_cql3d_sp
      real, allocatable :: dfduper(:,:), dfdupar(:,:), fperp(:)

*     ---------------------
*     2D allocatable arrays
*     ---------------------

      complex, dimension(:,:), allocatable :: ealphak
      complex, dimension(:,:), allocatable :: ebetak
      complex, dimension(:,:), allocatable :: ebk

      real, dimension(:,:), allocatable :: ealphakmod
      real, dimension(:,:), allocatable :: ebetakmod
      real, dimension(:,:), allocatable :: ebkmod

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

      integer  :: nnodex, nnodey, i, j, jequat, iflag, nrhs, icenter
      integer :: nnodelb, nnodelb0, nl
      real  :: lbmax, dlb

      integer :: nnodexm1, nnodeym1
      integer :: nnoderho, mnodetheta
      integer  :: n, m, nphi, ndata
      real :: xant, delta, xnurf, psio, psimag, psi_tor_max

      real  :: r0, xiota0, rholim, delta_theta, xwleft, xwright,
     &   psi_lim, psi1
      real  :: xkphi(nxmx), xkphi0, xkphia, xnphi, rlim
      real  :: xkthrho, wphase, vsound, xkthdx, vthe, vphase, rnz, xk0,
     &   xn1, xmh, xme, teedge, omgrf, xmax, xlnlam, sinth
      complex ::  omgrfc
      real :: xjantx, xjanty, xjantz, xjant
      complex :: djxdx, djydy

      real  :: capr(nxmx), xprime(nxmx), x(nxmx), dx, drdx(nxmx),
     &   d2rdx2(nxmx)

      real  :: dbxdx, dbxdy, dbydx, dbydy, dbphidx, dbphidy

      real :: capr_flux(nrhomax, nthetamax),
     &   capz_flux(nrhomax, nthetamax),xgiv, ygiv
      complex :: eplus_flux(nrhomax, nthetamax), fout
      complex :: eminus_flux(nrhomax, nthetamax)
      real :: bmod_flux(nrhomax, nthetamax)

      real  :: rhon(nrhomax), thetam(nthetamax), rho_in, theta_in,
     &   capr_out, capz_out, dvol(nrhomax), darea(nrhomax), rn(nrhomax),
     &   rh(nrhomax), dn(nrhomax), dh(nrhomax), dr, an(nrhomax),
     &   bn(nrhomax), cn(nrhomax), yn(nrhomax), epsn(nrhomax),
     &   wdotavg(nrhomax), drho, capr_bpol_mid(nrhomax),
     &   bmod_midavg(nrhomax), fvol(nrhomax), dvolp(nrhomax),
     &   volume(nrhomax)

      real :: ank(nrhomax), bnk(nrhomax), cnk(nrhomax), ynk(nrhomax)

      real :: dldbavg(nrhomax)

      !collisional quantities
      real  :: qhat, omgte, omgti, vthe0, vthi0, xnuee, xnuii, xnu7omg

      real :: redotjtavg(nrhomax), xjprlavg(nrhomax)

      real :: xjprl_int(nrhomax), fyp_int(nrhomax), fz0_int(nrhomax)

      real :: fypavg(nrhomax)

      real :: fz0avg(nrhomax)

      real :: capr_fzeta_avg(nrhomax), capr2_avg(nrhomax)
      real  :: gpsi_avg(nrhomax), xjhat(nrhomax)
      real :: kpsi_avg(nrhomax), xkhat(nrhomax)

      real :: dpdpsi(nrhomax)
      real :: epsi_avg(nrhomax), dedpsi_avg(nrhomax)

      real  :: dedpsi(nxmx, nymx)
      real :: kimag_slow(nxmx), kimag_fast(nxmx), kimag_cold(nxmx)
      real  :: vyavg(nrhomax)
      real :: muhat_avg(nrhomax), nu_star_avg(nrhomax),
     &     pressiavg(nrhomax),
     &     rhom1avg(nrhomax), qsafety_avg(nrhomax), ipsi_avg(nrhomax),
     &     gamma_avg(nrhomax), beta_avg(nrhomax), pitch_avg(nrhomax)

      real  :: taup, tauii, taup_inv, angle

      real :: dvydrho(nrhomax), psi_dim_avg(nrhomax),
     &     fpsi1_avg(nrhomax), ftheta1_avg(nrhomax),
     &     gradprlb_avg(nrhomax),
     &     bdotf_avg(nrhomax), bmod2_avg(nrhomax)

      real :: drhodx, drhodxx, drhody, drhodyy, gradrho

      real :: dxpsi, dxxpsi, dxypsi, dypsi, dyypsi

      real, dimension(:,:), allocatable :: psi, rho, theta, rhohatx,
     &   rhohaty, theta0, psi_dim, bx, by, bz, btau, bzeta, dxdth,
     &   dzdth, xntau, bmod, bpol, capr_bpol, xiota, qsafety, bmod_mid,
     &   capr_bpol_mid2, rho_tor2d, psi_tor2d, omglh, pitch, xnuomea,
     &   xnuomia

      real  :: omglh2i
      real :: dbdx, dbdy, d2bdx2, d2bdy2
      real :: dpsidx, dpsidy, d2psidx2, d2psidy2, gradpsi, Ix, Iy, Iz
      complex :: dezdx, dezdy, deydx, dexdy
      real :: re_acold, rho_giv, the_giv, isq2

      real, dimension(:,:), allocatable :: spx, spy, spz, bmod2, rhom1,
     &   bxn, byn, bzn, pressi, muhat, nu_star, ipsi, gradprlb, zeff,
     &   rho_pol2d, psi_pol2d, drhodr, drhodz, dthedr, dthedz, reomg1a,
     &   reomg2a, reomg3a, ntilda_e_real, reomglha

      real :: cur_mod, cur_mod_max, npar
      integer :: i_cur_max, j_cur_max

      real, dimension(:,:), allocatable :: kappa_hatx, kappa_haty,
     &   kappa_hatz, rc, bhatx, bhaty, bhatz

      real :: xjy_max, xjx_max, xjz_max, mod_kappa
      real :: xjy_min, xjx_min, xjz_min

      complex, dimension(:,:), allocatable :: acold, bcold, ccold,
     &   xkperp_cold, xkperp_cold2, ex, ey, ez, bxwave, bywave, bzwave,
     &   eplus_flux_plot, eminus_flux_plot, xkperp_flux_plot,
     &   ealpha, ebeta, eb, eplus, eminus,
     &   rho_ant, rho_pla, ntilda_e,
     &   xb, xc, xd, xjx, xjy, xjz

      complex, dimension(:,:), allocatable :: xkperp2_slow,
     &        xkperp2_fast, P_a
      real, dimension(:,:), allocatable :: xkprl_a

      complex :: xkperp_flux(nrhomax, nthetamax)

      complex, dimension(:,:), allocatable :: xjpx_ehst, xjpy_ehst,
     &   xjpz_ehst, xjpx, xjpy, xjpz, xjpx_lab, xjpy_lab, xjpz_lab, pc

      complex, dimension(:,:), allocatable ::  xjpxe_lab, xjpye_lab,
     &      xjpze_lab

      real :: denom, xjtot, fyptot, fz0tot
      real :: fxtot_ant, fytot_ant, fztot_ant
      real :: fxtot_plasma, fytot_plasma, fztot_plasma

      real, dimension(:,:), allocatable :: wdot, fyp, bdotf, capr_fzeta,
     &   capr2, uzeta, utheta, gpsi, omgexb, jhat, kpsi, epsi, fx0, fy0,
     &   fz0, fpsi0, fpsi1, ftheta0, ftheta1, redotj, divq, pcre, pcim,
     &   fx_ant, fy_ant, fz_ant, fx_pla, fy_pla, fz_pla, xjprl, redotjt,
     &   redotji, redotj_ehst

      real :: pcedotjt

      real :: pedotjt

      real  :: pt

      real  :: pt_ql

      real :: pctt

      real :: pctt_ql

      complex  :: sige3_new

      complex  :: capk_perp, capk_x, left, right

      real  :: yprime(nymx), y(nymx), dy

      real :: lb(nlmx), lbprime(nlmx), capr_lb(nlmx), capz_lb(nlmx),
     &                                              phin_lb(nlmx)
      complex :: El(nlmx), workl(nlmx), Eln(nkldim1:nkldim2)
      complex :: Esum

      complex  :: Jzzsum

      real :: xklsav(nkldim1 : nkldim2)

* ------------------------------
* storage for parallel scalapack
* ------------------------------
      INTEGER ::            DLEN_
      PARAMETER          ( DLEN_ = 9 )

      logical use_cur_mod
      parameter(use_cur_mod=.true.)

*     wave equation: source, field at the points, field of the modes
      complex, allocatable, dimension(:, :) :: esrc, epoint, emode
      complex, allocatable :: sigold(:, :, :)
      integer, allocatable :: ips(:), all_modes(:)
      integer :: nbatch, ipt

      integer, external :: numroc

      character(4):: suffix

      integer  :: myid, nproc, myrow, mycol
      integer  :: icontxt

!efd-begin
c      integer, allocatable, dimension(:) ::
c     &         itable,jtable,ntable,mtable
      integer, parameter :: undefined=-987654321

*       ---------------------------------------------------
*       local variables for transformation to real :: space
*       ---------------------------------------------------
        integer  :: ib

!        complex :: aij, beta
        real,    dimension(:,:), allocatable :: work

!if static
!        complex :: workn(lwork)
!        real :: rwork(lrwork)
!else
!fi

        logical, parameter :: use_fft = .true.

*       ---------------------------------------------------------
*       further permutation to avoid load imbalance due to
*       assigning cells in resonance region to the same processor
*       ---------------------------------------------------------
        logical, parameter :: need_shuffle = .true.
        integer  :: ip

      common/upcom/akprl_min

      integer :: indxg2p,indxg2l,indxl2g
      external indxg2p,indxg2l,indxl2g

*     ---------------
*     allocate arrays
*     ---------------

      allocate ( xx(nkdim1 : nkdim2, 1 : nxmx),
     &           yy(mkdim1 : mkdim2, 1 : nymx) )

      allocate (work(nxmx, nymx))

      allocate(psi(nxmx, nymx), rho(nxmx, nymx), theta(nxmx, nymx),
     &   rhohatx(nxmx, nymx), rhohaty(nxmx, nymx), theta0(nxmx, nymx),
     &   psi_dim(nxmx, nymx), bx(nxmx, nymx), by(nxmx, nymx),
     &   bz(nxmx, nymx), btau(nxmx, nymx), bzeta(nxmx, nymx),
     &   dxdth(nxmx, nymx), dzdth(nxmx, nymx), xntau(nxmx, nymx),
     &   bmod(nxmx, nymx), bpol(nxmx, nymx), capr_bpol(nxmx, nymx),
     &   xiota(nxmx, nymx), qsafety(nxmx, nymx), bmod_mid(nxmx, nymx),
     &   capr_bpol_mid2(nxmx, nymx), rho_tor2d(nxmx, nymx),
     &   psi_tor2d(nxmx, nymx), omglh(nxmx,nymx), pitch(nxmx, nymx),
     &   xnuomea(nxmx, nymx), xnuomia(nxmx, nymx))
      allocate(xkt_sp(nxmx, nymx, 0:6), xn_sp(nxmx, nymx, 0:7),
     &   omgc_sp(nxmx, nymx, 0:7), omgp2_sp(nxmx, nymx, 0:7))

      allocate (acold(nxmx, nymx), bcold(nxmx, nymx), ccold(nxmx, nymx),
     &   xkperp_cold(nxmx, nymx),  xkperp_cold2(nxmx, nymx),
     &   ex(nxmx, nymx), ey(nxmx, nymx), ez(nxmx, nymx),
     &   bxwave(nxmx, nymx), bywave(nxmx, nymx), bzwave(nxmx, nymx),
     &   eplus_flux_plot(nxmx, nymx),
     &   eminus_flux_plot(nxmx, nymx),
     &   xkperp_flux_plot(nxmx, nymx),
     &   ealpha(nxmx, nymx), ebeta(nxmx, nymx), eb(nxmx, nymx),
     &   eplus(nxmx, nymx), eminus(nxmx, nymx),
     &   rho_ant(nxmx, nymx), rho_pla(nxmx, nymx), ntilda_e(nxmx,nymx),
     &   xb(nxmx, nymx), xc(nxmx, nymx), xd(nxmx, nymx),
     &   ntilda_e_real(nxmx, nymx)  )

      allocate (xkperp2_slow(nxmx, nymx), xkperp2_fast(nxmx, nymx) )
      allocate (xkprl_a(nxmx, nymx) )
      allocate (P_a(nxmx, nymx) )

      allocate (kappa_hatx(nxmx, nymx), kappa_haty(nxmx, nymx),
     &   kappa_hatz(nxmx, nymx), rc(nxmx, nymx),
     &   bhatx(nxmx, nymx), bhaty(nxmx, nymx), bhatz(nxmx, nymx))

      allocate(urot(nxmx, nymx, 3, 3), durot(nxmx, nymx, 3, 3, 5),
     &   spx(nxmx, nymx), spy(nxmx, nymx), spz(nxmx, nymx),
     &   bmod2(nxmx, nymx), rhom1(nxmx, nymx), bxn(nxmx, nymx),
     &   byn(nxmx, nymx), bzn(nxmx, nymx), pressi(nxmx, nymx),
     &   muhat(nxmx, nymx), nu_star(nxmx, nymx), ipsi(nxmx, nymx),
     &   gradprlb(nxmx, nymx), zeff(nxmx, nymx), rho_pol2d(nxmx, nymx),
     &   psi_pol2d(nxmx, nymx), drhodr(nxmx, nymx), drhodz(nxmx, nymx),
     &   dthedr(nxmx, nymx), dthedz(nxmx, nymx), reomg1a(nxmx, nymx),
     &   reomg2a(nxmx, nymx), reomg3a(nxmx, nymx), xjx(nxmx, nymx),
     &   xjy(nxmx, nymx), xjz(nxmx, nymx), reomglha(nxmx, nymx))

      allocate(wdot(nxmx, nymx), fyp(nxmx, nymx), bdotf(nxmx, nymx),
     &   capr_fzeta(nxmx, nymx), capr2(nxmx, nymx), uzeta(nxmx, nymx),
     &   utheta(nxmx, nymx), gpsi(nxmx, nymx), omgexb(nxmx, nymx),
     &   jhat(nxmx, nymx), kpsi(nxmx, nymx), epsi(nxmx, nymx),
     &   fx0(nxmx, nymx), fy0(nxmx, nymx), fz0(nxmx, nymx),
     &   fpsi0(nxmx, nymx), fpsi1(nxmx, nymx), ftheta0(nxmx, nymx),
     &   ftheta1(nxmx, nymx), redotj(nxmx, nymx), pcre(nxmx, nymx),
     &   pcim(nxmx, nymx), divq(nxmx, nymx), fx_ant(nxmx, nymx),
     &   fy_ant(nxmx, nymx), fz_ant(nxmx, nymx), fx_pla(nxmx, nymx),
     &   fy_pla(nxmx, nymx), fz_pla(nxmx, nymx), xjprl(nxmx, nymx),
     &   redotjt(nxmx, nymx), redotji(nxmx, nymx),
     &   redotj_ehst(nxmx, nymx))
      allocate(redotj_sp(nxmx, nymx, 0:7), wdot_sp(nxmx, nymx, 0:6),
     &   fyp_sp(nxmx, nymx, 0:6), fx0_sp(nxmx, nymx, 0:6),
     &   fy0_sp(nxmx, nymx, 0:6), fz0_sp(nxmx, nymx, 0:6),
     &   fpol0_sp(nxmx, nymx, 0:6), fprl0_sp(nxmx, nymx, 0:6),
     &   fpol1_sp(nxmx, nymx, 0:6), dfpol1_sp(nxmx, nymx, 0:6))

      allocate(xjp_sp(nxmx, nymx, 3, 0:7))

      allocate(xjpx_ehst(nxmx, nymx), xjpy_ehst(nxmx, nymx),
     &   xjpz_ehst(nxmx, nymx), xjpx(nxmx, nymx), xjpy(nxmx, nymx),
     &   xjpz(nxmx, nymx), xjpx_lab(nxmx, nymx), xjpy_lab(nxmx, nymx),
     &   xjpz_lab(nxmx, nymx), pc(nxmx, nymx))

c     zero what is only set for species that are present or calculated
      xjp_sp(:,:,:,1:7) = 0.0
      xjpx_ehst = 0.0 ; xjpy_ehst = 0.0 ; xjpz_ehst = 0.0
      redotj_sp(:,:,1:7) = 0.0
      wdot_sp = 0.0 ; wdot = 0.0
c     forces: only set when nzeta_wdote or nzeta_wdoti > 0
      fx0_sp = 0.0 ; fy0_sp = 0.0 ; fz0_sp = 0.0
c     Poynting flux: only set at interior points
      spx = 0.0 ; spy = 0.0 ; spz = 0.0
      ntilda_e = 0.0 ; ntilda_e_real = 0.0
c     fpsi1 is only set with a second ion species, fyp never
      fyp_sp = 0.0 ; fyp = 0.0
      fpsi1 = 0.0
c     only set at interior points with rho below rhomax
      omgexb = 0.0 ; uzeta = 0.0 ; utheta = 0.0

      allocate (xjpxe_lab(nxmx, nymx), xjpye_lab(nxmx, nymx),
     &   xjpze_lab(nxmx, nymx) )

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

      allocate ( ealphakmod(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( ebetakmod(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( ebkmod(nkdim1 : nkdim2, mkdim1 : mkdim2) )

      allocate ( ealphak(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( ebetak(nkdim1 : nkdim2, mkdim1 : mkdim2) )
      allocate ( ebk(nkdim1 : nkdim2, mkdim1 : mkdim2) )

      capr=0.0; xprime=0.0; x=0.0; drdx=0.0; d2rdx2=0.0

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
      open(unit=63, file='aorsa2d.in',
     &          status='old', form='formatted')
      rewind(63)

*     ------------------------
*     Read namelist input data
*     ------------------------
      read (63, aorsa2din)

*     symmetric operator (doc/symmetric_operator.md): nzfun = 1 selects
*     the gradients of B along the field lines, with opposite signs in
*     the two halves of the average. No broadening in either case
      sym_op = symmetric_op
      if (sym_op .ne. 0) then
         if (sym_op .ne. 1) stop
     &      'symmetric_op has to be 0 or 1. What was 2 until ' //
     &      'January 2027 is now 1; 2 and 3 are reserved'
         if (nprow * npcol .ne. 1)
     &      stop 'symmetric_op needs one process: nprow = npcol = 1'
         if (use_new_wdot)
     &      stop 'symmetric_op needs use_new_wdot = .false.'
         if (nzfun .gt. 1 .or. odd_order .ne. 0 .or. isigma .eq. 0
     &       .or. z2_electron .eq. 2 .or. eta_slo .ne. 0.0)
     &      stop 'symmetric_op: not with nzfun > 1, odd_order,
     & isigma = 0, z2_electron = 2 or slowing-down ions'
         sym_grad = nzfun .eq. 1
         nzfun = 0
      end if

*     inputs by species. The density of ion 1 follows from neutrality
      ndist_sp = [ndiste, ndisti1, ndisti2, ndisti3, ndisti4, ndisti5,
     &            ndisti6]
      z_sp = [-1.0, z1, z2, z3, z4, z5, z6, z_slo]
      amu_sp = [0.0, amu1, amu2, amu3, amu4, amu5, amu6, amu_slo]
      xnc_sp = [xn0, 0.0, xn2, xn3, xn4, xn5, xn6, xnslo]
      xnlim_sp = [xnlim, 0.0, xn2lim, xn3lim, xn4lim, xn5lim, xn6lim,
     &            xnslolim]
      alphan_sp = [alphan, 0.0, alphan2, alphan3, alphan4, alphan5,
     &             alphan6, alphan_slo]
      betan_sp = [betan, 0.0, betan2, betan3, betan4, betan5, betan6,
     &            betan_slo]
      tlim_sp = [telim, tilim, ti2lim, ti3lim, ti4lim, ti5lim, ti6lim]
      alphat_sp = [alphate, alphati, alphati2, alphati3, alphati4,
     &             alphati5, alphati6]
      betat_sp = [betate, betati, betati2, betati3, betati4, betati5,
     &            betati6]
*     density over that of the electrons; 1 and 2 are set below
      eta_sp = [1.0, 0.0, 0.0, eta3, eta4, eta5, eta6, eta_slo]

! DLG - check to make sure the problem size you are running is <= the
! compile time parameters, i.e.,

      if (nmodesx .gt. nmodesmax .or. nmodesy .gt. mmodesmax) then
        stop 'ERROR - nmodesx and nmodesy must be <= nmodesmax and '//
     &        'mmodesmax respectively (see src/size_mode.f90)'
      end if

      rt_init = rt
      b0_init = b0  !JCW value only from namelist at this point

      if (z2_electron .eq. 0) then
         use_new_z2 = .false.
         use_fourier_z2 = .false.
      end if

      if (z2_electron .eq. 1) then
         use_new_z2 = .true.
         use_fourier_z2 = .false.
      end if

      if (z2_electron .eq. 2) then
         use_new_z2 = .false.
         use_fourier_z2 = .true.
      end if

      if (eqdsk_special .ne. 0) stop
     &   'eqdsk_special: the special equilibrium was removed'

*     -------------------------------------------
*     Set the remainder of the nphi_array to zero
*     -------------------------------------------
      do i = nphi_number + 1, nphimx
         nphi_array(i) = 0.0
      end do

*     ---------------------------------------------------------
*     if (nphi_number .gt. 1), set prfin=0.0 so that pscale=1.0
*     ---------------------------------------------------------
      if(nphi_number .gt. 1) prfin=0.0

      idiag = nmodesx / 2
      jdiag = nmodesy / 2

!      idiag = 104  !bad assumes certain problem size
!      jdiag = 90

      nbessj = lmax + 2

      call blacs_pinfo( myid, nproc )
      if (nproc .lt. 1) then
         write(6,*) '** blacs_pinfo returns:myid,nproc',myid,nproc
         write(15,*) '** blacs_pinfo returns:myid,nproc',myid,nproc
         stop '** blacs not setup '
      else if (nproc .ne. nprow*npcol) then
         stop '** nproc is not equal to nprow*npcol '
      endif

#ifdef DEBUG
      write(*,*) 'myid', myid
#endif
      if (myid==0) then
         open(unit=53, file='out_fields', status='unknown',
     &      form='formatted')
         rewind (53)

         open(unit=963, file='namelist_input',
     &                               status='unknown', form='formatted')
         if (.not. plot_only)
     &    open(unit=15, file='out15', status='unknown',
     &    form='formatted')

         open(unit=166,file='bharvey_3d',status='unknown', !also aorsa_flds_xyz.dat in mcgo for nphi>1
     &                                                 form='formatted')
         if(nphi_sum_only .neqv. .true.) then
            open(unit=34, file='fpm',status='unknown', form='formatted')
            write(34,309) nphi1, nphi2
         end if
*        ------------------------
*        Write namelist input data
*        ------------------------
         write (963, aorsa2din)
      end if

      call blacs_get(-1,0, icontxt)

*     --------------------
*     setup processor grid
*     --------------------
*     -------------------------------------------------------
*     1 x n processor grid would simplify pivoting
*     n x 1 processor grid would simplify eqnx,eqny,eqnz
*     sqrt(n) x sqrt(n) normally would give best performance
*     -------------------------------------------------------
      if (myid==0) then
         write(6,*) "setting up processor grid"
         write(6, *) "nphi_sum_only = ", nphi_sum_only
      end if

      call blacs_gridinit( icontxt, 'column-major', nprow,npcol)
      call blacs_gridinfo( icontxt, nprow, npcol, myrow, mycol)

      call profend('initialization')
      if(nphi_sum_only .eqv. .true.)go to 9001

*     ----------------
*     loop over nphis
*     ----------------
      nt = 0

*     -------------------------------------------------------------
*     Leave all modes out of the sum except the pre-determined ones
*     -------------------------------------------------------------
      nsum_loop: do nsum = 1, nphi_number

         capd = 0.0
         xkb = 0.0

         nphi = nphi_array(nsum)
         nt = nt + 1

         signkz =  1.0
         if(nphi .lt. 0) signkz = -1.0

         ceta = 8.27
         xnexp = 2.48
         cfit = .0987
         afit = 12.3
         damp = 23.83/(0.678 + zeffcd)

      call profstart('initialization')

*     ----------------------------------------------------------
*     simplifying assumption that all processors can open
*     same files and perform read
*     no need to re-broadcast input data
*     ----------------------------------------------------------
         if (myid==0) then
            write(6,*) 'blacs started: nprow,npcol,nproc ',
     &            nprow,npcol,nproc,icontxt
c          write(15,*) 'blacs started: nprow,npcol,nproc ',
c     &            nprow,npcol,nproc
         end if

c      write(6, *) 'myid = ', myid

*     --------------------------------------------------
*     may need to open different files like 'out38.001'
*     for processor '001'
*     --------------------------------------------------
      suffix = '.000'
      suffix(4:4) = char(ichar('0') + mod( myid,    10))
      suffix(3:3) = char(ichar('0') + mod( myid/10, 10))
      suffix(2:2) = char(ichar('0') + mod( myid/100,10))

      open(unit=54, file='fields_fourier', status='unknown',
     &      form='formatted')
      rewind (54)

      if (myid.eq.0) then
         open(unit=38,file='out38',status='unknown',form='formatted')
         open(unit=130, file='Ono_disp', status='unknown',
     &      form='formatted')
         open(unit=59,file='movie_eb',status='unknown',form='formatted')
         open(unit=60,file='movie_ealpha',status='unknown',
     &      form='formatted')
         open(unit=51,file='rho',status='unknown',form='formatted')
         open(unit=69,file='movie_wdot',status='unknown',
     &        form='formatted')
         open(unit=28, file='fields_local',   status='unknown',
     &      form='formatted')

         do is = 0, 4
            if (ndist_sp(is) .eq. 1) open(unit=40+is, status='unknown',
     &         file='out_cql3d.coef'//sp_name(is), form='formatted')
         end do
      endif

      nrhs = 1

      nkx2 = nmodesx / 2
      nkx1 = - nmodesx / 2 + 1
      nnodex = nmodesx
      nnodey = nmodesy

      nnodelb = nmodeslb
      nnodelb0 = nnodelb / 2 + 1
      nkl2 = nnodelb / 2
      nkl1= nkl2 - nnodelb + 1

      nnodexm1 = nnodex - 1
      nnodeym1 = nnodey - 1

      nnoderho = nnodex / 2
      mnodetheta = nnodey / 2

      nky2 = nmodesy / 2
      nky1 = - nmodesy / 2 + 1

c      jequat  = nnodey / 2
      icenter = nnodex / 2

      if (qavg0 .ne. 0.0) xiota0 = 1./qavg0

      rholim = sqrt(psilim)

      if(te0 .eq. 0.0)te0 = ti0

      t0ev_sp = [te0, ti0, ti02, ti03, ti04, ti05, ti06]
      t0_sp = t0ev_sp * q

      teedge = 400.0

      qhat = qavg0

      eslow = eslowev * q

      teedge = teedge * q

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
         xkphi0 = nphi / (rt_init+1.e-5)  !JCW fix better. cylindrical equations at the origin
         xkphia = nphi / (rant+1e-5)
      end if

      xnurf = freqcy

      omgrf = twopi * xnurf
      omgrfc = omgrf*(1.+zi*xnuome)

      call profend('initialization')
      if (plot_only .eqv. .true.)go to 9002

      call profstart('initialization')
      vphase = omgrf / xkphi0
      vthe = sqrt(t0_sp(0) / xme)
      vsound = sqrt(teedge / xm_sp(1))
      wphase = 0.0
      if(vthe .ne. 0.0)wphase = vphase / vthe

      xkthrho = 0.2

      xkthdx = 1.0

      xk0 = omgrf / clight
      rnz = xkphi0 / xk0

      if (myid==0) then

         do iu = 1, 2
         u = out_units(iu)
         write (u, *) "AORSA2D: version_number = ", version_number
         write (u, *) "AORSA2D: GIT hash  = "//trim(git_version())
         write (u, *) "z2_electron = ", z2_electron
         write (u, *) "use_new_Z2 = ", use_new_Z2
         write (u, *) "use_fourier_Z2 = ", use_fourier_Z2

         write (u, *) "nphi_number = ", nphi_number
         write (u, *) "nphi_array = ", nphi_array(1:nphi_number)

         write (u, *)
         write (u, *) "xkperp_cutoff = ", xkperp_cutoff
         write (u, *) "damping       = ", damping
         write (u, *) "upshift = ", upshift
         write (u, *)
         write (u, *) "n_prof_flux = ", n_prof_flux
         write (u, *) "eqdsk       = ", eqdsk
         write (u, *) "netcdf_file1 = ", netcdf_file1
         write (u, *) "netcdf_file2 = ", netcdf_file2
         write (u, *)
         write (u, *) "nnodex  = ", nnodex
         write (u, *) "nnodey  = ", nnodey
         write (u, *) "nnodelb  = ", nnodelb
         write (u, *)
         write (u, *) "nprow   = ", nprow
         write (u, *) "npcol   = ", npcol
         write (u, *)
         write (u, *) "i_antenna = ", i_antenna
         write (u, *) "prfin   = ", prfin
         write (u, *) "freqcy  = ", freqcy
         write (u, *) "nphi    = ", nphi
         write (u, *) "antlen  = ", antlen
         write (u, *) "antlc   = ", antlc
         write (u, *) "rant    = ", rant
         write (u, *) "antang    = ", antang
         write (u, *) "yant    = ", yant(1:nant)
         write (u, *)
         write (u, *) "delta0  = ", delta0
         write (u, *) "xnuome  = ", xnuome
         write (u, *) "xnuomi  = ", xnuomi
         write (u, *)
         write (u, *) "lmax    = ", lmax
         write (u, *) "lmaxe    = ", lmaxe
         write (u, *) "zeffcd  = ", zeffcd
         write (u, *)

         write (u, *) "xn0     = ", xn0
         write (u, *) "xnlim   = ", xnlim
         write (u, *) "alphan  = ", alphan
         write (u, *) "betan   = ", betan
         write (u, *) "te0     = ", te0
         write (u, *) "telim   = ", telim
         write (u, *) "alphate = ", alphate
         write (u, *) "betate  = ", betate
         write (u, *)
         write (u, *) "ndisti1 = ", ndisti1
         write (u, *) "amu1    = ", amu1
         write (u, *) "z1      = ", z1
         write (u, *) "ti0     = ", ti0
         write (u, *) "tilim   = ", tilim
         write (u, *) "alphati = ", alphati
         write (u, *) "betati  = ", betati
         write (u, *)
         do is = 2, 6
            c_sp = sp_name(is)
            write (u, *) "ndisti"//c_sp//" = ", ndist_sp(is)
            write (u, *) "amu"//c_sp//"    = ", amu_sp(is)
            write (u, *) "z"//c_sp//"      = ", z_sp(is)
            write (u, *) "xn"//c_sp//"     = ", xnc_sp(is)
            write (u, *) "xn"//c_sp//"lim  = ", xnlim_sp(is)
            write (u, *) "alphan"//c_sp//" = ", alphan_sp(is)
            write (u, *) "betan"//c_sp//"  = ", betan_sp(is)
            write (u, *) "ti0"//c_sp//"    = ", t0ev_sp(is)
            write (u, *) "ti"//c_sp//"lim  = ", tlim_sp(is)
            write (u, *) "alphati"//c_sp//"= ", alphat_sp(is)
            write (u, *) "betati"//c_sp//" = ", betat_sp(is)
            write (u, *)
         end do

         write (u, 1815) te0
         write (u, 1821) ti0

         write (u, 7217) qavg0
         write (u, 7014) lmax
         write (u,17014) lmaxe

         write (u, 7015) ibessel
         write (u, 7115) nzfun
         write (u, 71160) xnuome
         write (u, 71161) xnuomi
         write (u, 7217) qavg0
         write (u, 1013) nphi
         write (u, 1321) wphase
         write (u, 1323) vthe
         write (u, 1021) rnz
         write (u, 1882) rt_init
         write (u, 1822) aplasm
         write (u, 1823) rant
         write (u, 1889) b0_init
         write (u, 6813) xn0
         write (u, 1813) xn1
         write (u, 1814) xn2
         write (u, 1834) xn3

         write (u, 1012) omgrf
         write (u, 1009) xnurf
         write (u, 1013) nphi
         write (u, 1321) wphase
         write (u, 1322) vphase
         write (u, 1323) vthe
         write (u, 1714) xk0
         write (u, 1016) xnuead
         write (u, 1017) xnu1ad
         write (u, 1018) xnu2ad
         write (u, 1020) nnodex, nnodey

         write (u, 7113) nwdot
         write (u, *) "iprofile = ", iprofile
         write (u, *) "psilim = ", psilim
         end do
      endif

      tlimj_sp = tlim_sp * q

*------------------------------------
*     Store factorials from 0 to lmax
*------------------------------------
      do l = 0, lmax
         factl_sav(l) = factrl(l)
      end do

      call profend('initialization')

      call profstart('equilibrium')

*------------------------------------------
*     Flux surfaces from EQDSK (ga version)
*------------------------------------------
      call blacs_barrier(icontxt, 'All')

      if(igeom .eq. 5) then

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

         r0 = rmaxis
         z0 = zmaxis

         if (myid==0)then
            do iu = 1, 2
               u = out_units(iu)
               write (u, *)
               write (u, *) "rwleft  = ", rwleft
               write (u, *) "rwright = ", rwright
               write (u, *) "ybottom = ", ybottom
               write (u, *) "ytop    = ", ytop
               write (u, *) "eqdsk       = ", eqdsk
            end do
         end if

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
         rnz = xkphia / xk0

         if(myid==0)then
            do iu = 1, 2
               u = out_units(iu)
               if (n_prof_flux .eq. 0) then
                  write(u, *) 'use sqrt(poloidal flux)'
               else
                  write(u, *) 'use sqrt(toroidal flux)'
               end if
               write(u, 1321)wphase
               write(u, 1323)vthe
               write(u, 1812)rt
               write(u, 1809)b0
               write(u, *) "rmaxis = ", rmaxis
               write(u, *) "zmaxis = ", zmaxis
            end do
         end if

         do is = 1, 6
            omgci0_sp(is) = q_sp(is) * b0 / xm_sp(is)
            vthi0_sp(is) = sqrt(2.0 * t0_sp(is) / xm_sp(is))
            rhoi0_sp(is) = vthi0_sp(is) / omgci0_sp(is)
         end do
         if (myid==0) write(15, *) "rhoi0 = ", rhoi0_sp

         do j = 1, nnodey
            do i = 1, nnodex
               btau(i,j) = sqrt(bxn(i,j)**2 + byn(i,j)**2)
               bpol(i,j) = btau(i,j) * bmod(i,j)
               bzeta(i,j) = bzn(i,j)
               if (eqtype=='mirror' .or. eqtype=='dipole') then !JCW mirror
                  if (abs(byn(i,j)) > 1.e-6) then
                     pitch(i,j) = bxn(i,j)/byn(i,j)
                  else
                     pitch(i,j) = bxn(i,j)/1.e-6
                  end if
               else
                  pitch(i,j) = btau(i,j) / bzeta(i,j)
               end if

*              ---------------------------
*              Calculate rotation matrix U : U.X = (xperp1,xperp2,x||) ; ||U||=1
*              ---------------------------

               urot(i,j,:,:) = rotation([bxn(i,j), byn(i,j), bzn(i,j)])
            end do
         end do

      end if
*     -------------------
*     End of igeom .eq. 5
*     -------------------

c----------------------------------------------------
c     Solovev flux surfaces with analytic derivatives:
c----------------------------------------------------
      if(igeom .eq. 2)then

         psi_lim = xiota0 * b0 / 2.0 *
     &       ( (rlim**2 - rt**2)**2 / 4. / rt**2 )

         do j = 1, nnodey
            do i = 1, nnodex
               psi1 = b0 * xiota0 / 2. *
     1             ((capr(i) * y(j) / rt / ekappa)**2
     1             + (capr(i)**2 - rt**2)**2 / 4. / rt**2 )

               psi(i,j) = psi1 / psi_lim
               if(psi(i,j) .eq. 0.0)psi(i,j) = 1.0e-10

               rho(i,j) = sqrt(psi(i,j))

               dxpsi = b0 * xiota0 / (2. * psi_lim) *
     &             (2. * capr(i) * (y(j) / rt / ekappa)**2
     &             + (capr(i)**2 - rt**2) * capr(i) / rt**2 )

               dxxpsi = b0 * xiota0 / (2. * psi_lim) *
     &             (2. * (y(j) / rt / ekappa)**2
     &             + 3.0 * capr(i)**2 / rt**2 - 1.0 )

               dxypsi = b0 * xiota0 / psi_lim *
     &             2.0 * capr(i) * y(j) / (rt * ekappa)**2

               dypsi = b0 * xiota0 / psi_lim *
     &             capr(i)**2 * y(j) / (rt * ekappa)**2

               dyypsi = b0 * xiota0 / psi_lim *
     &                       (capr(i) / rt / ekappa)**2

               denom = ekappa / 2. / capr(i) *(capr(i)**2 - rt**2)
               if(y(j) .ne. 0.0 .or. denom .ne. 0.0) then
                  theta0(i,j) = atan2(y(j), denom)
                  if(theta0(i,j) .ge. 0.0) theta(i,j) = theta0(i,j)
                  if(theta0(i,j) .lt. 0.0) theta(i,j) =
     1                                       theta0(i,j) + twopi
               end if

               bx(i,j) = -b0 * xiota0 * capr(i) * y(j)
     1             / rt**2 / ekappa**2
               by(i,j) = xiota0 * b0 / 2.0 *
     1                ( 2.0 * y(j)**2 / rt**2 / ekappa**2
     1                 + capr(i)**2 / rt**2 - 1.0)

               gaussian =  exp(-psi(i,j) / psipne)

c--            use for regular runs (default):
               if (iqprof .eq. 1)then
                  frho = gaussian
                  dxfrho = - frho / psipne * dxpsi
                  dyfrho = - frho / psipne * dypsi
                  dxxfrho = dxfrho**2 / frho - frho / psipne * dxxpsi
                  dyyfrho = dyfrho**2 / frho - frho / psipne * dyypsi
                  dxyfrho = dxfrho * dyfrho / frho
     &                                        - frho / psipne * dxypsi
               end if

c--            use for TAE modes:
               if (iqprof .eq. 2)then
                  frho = gaussian**(0.5)
               end if

               bx(i,j) = bx(i,j) * frho
               by(i,j) = by(i,j) * frho
               bz(i,j) = b0 * rt / capr(i)

*              derivatives of B: x, y, xx, yy, xy
               db(1,1) = bx(i,j) * (1. / capr(i) + dxfrho / frho)

               db(1,2) = - b0 * xiota0 * capr(i)
     &             / rt**2 / ekappa**2 * frho + bx(i,j) / frho * dyfrho

               db(1,3) = db(1,1)**2 / bx(i,j)
     &            + bx(i,j) * (-1.0 / capr(i)**2
     &            - (dxfrho / frho)**2 + dxxfrho / frho)

               db(1,4) = - b0 * xiota0 * capr(i)
     &             / rt**2 / ekappa**2 * dyfrho
     &             + db(1,2) * dyfrho / frho
     &             + bx(i,j) * (- dyfrho**2 / frho**2 + dyyfrho / frho)

               db(1,5) = db(1,1) * db(1,2) / bx(i,j) + bx(i,j) * (
     &            - dxfrho * dyfrho / frho**2 + dxyfrho / frho)

               db(2,1) = xiota0 * b0 * capr(i) / rt**2 * frho
     &                                       + by(i,j) / frho * dxfrho
               db(2,2) = xiota0 * b0 * 2.0 * y(j) / rt**2
     &                    / ekappa**2 * frho + by(i,j) / frho * dyfrho

               db(2,3) =  xiota0 * b0 / rt**2
     &            * (frho + capr(i) * dxfrho)
     &            + db(2,1) * dxfrho / frho  + by(i,j) *
     &                        ( - (dxfrho / frho)**2  + dxxfrho / frho)
               db(2,4) =  xiota0 * b0 * 2.0 / rt**2 / ekappa**2
     &                * (frho + y(j) * dyfrho) + db(2,2) * dyfrho / frho
     &            + by(i,j) * (- (dyfrho / frho)**2  + dyyfrho / frho)
               db(2,5) =  xiota0 * b0 * capr(i) / rt**2 * dyfrho +
     &             db(2,2) * dxfrho / frho + by(i,j) *
     &                (- dxfrho * dyfrho / frho**2  + dxyfrho / frho)

               db(3,1) = - bz(i,j) / capr(i)
               db(3,3) = - db(3,1) / capr(i) + bz(i,j) / capr(i)**2
               db(3,2) = 0.0
               db(3,4) = 0.0
               db(3,5) = 0.0

               bmod(i, j) = sqrt(bx(i, j)**2 + by(i, j)**2
     1                      + bz(i, j)**2)

               dxdth(i, j) = - y(j) / ekappa
               dzdth(i, j) = ekappa * (capr(i)**2 - rt**2) /
     1            (2. *capr(i)) + y(j)**2 / (capr(i) * ekappa)
               xntau(i, j) = sqrt(dxdth(i, j)**2 + dzdth(i, j)**2)
               if(xntau(i,j) .eq. 0.0)xntau(i,j) = 1.0e-08

               btau(i,j) = 1.0 / xntau(i, j) *
     1               (dxdth(i, j) * bx(i, j) + dzdth(i, j) * by(i, j))
     1               / bmod(i,j)
               bpol(i,j) = btau(i,j) * bmod(i,j)
               bzeta(i,j) = bz(i,j) / bmod(i,j)

               bxn(i,j) = bx(i,j) / bmod(i,j)
               byn(i,j) = by(i,j) / bmod(i,j)
               bzn(i,j) = bz(i,j) / bmod(i,j)

               xiota(i,j) = btau(i,j)/ bzeta(i,j) * capr(i) / xntau(i,j)
               if(xiota(i,j) .eq. 0.0) xiota(i,j) = 1.0e-06
               qsafety(i,j) = 1.0 / xiota(i,j)

c               if(j .eq. jequat)write(6, 1312) i, capr(i), btau(i,j),
c     1             bzeta(i,j)

               urot(i,j,:,:) = rotation([bxn(i,j), byn(i,j), bzn(i,j)])
               durot(i,j,:,:,:) = rotation_derivatives(
     &            [bx(i,j), by(i,j), bz(i,j)], db)

*              -----
*              Exact:
*              -----
c               gradprlb(i,j) = b_x dB/dx + b_y dB/dy

*              -----------------------
*              Brambilla approximation:
*              -----------------------
               sinth = y(j) / sqrt(x(i)**2 + y(j)**2)
               gradprlb(i,j) = bmod(i,j) / capr(i)
     &                                       * abs(btau(i,j) * sinth)

*              -------------------------------
*              Constant gradient scale length:
*              -------------------------------
c               gradprlb(i,j) = bmod(i,j) / capr(i)

               if (nzfun .eq. 0)gradprlb(i,j) = 1.0e-10

               drhodx = 0.5 / sqrt(psi(i,j)) * dxpsi
               drhody = 0.5 / sqrt(psi(i,j)) * dypsi

               gradrho = sqrt(drhodx**2 + drhody**2)
               if (gradrho .eq. 0.0) gradrho = 1.0e-08

               rhohatx(i,j) = drhodx / gradrho
               rhohaty(i,j) = drhody / gradrho

            end do
         end do

      end if
*     --------------------------------------------
*     End of igeom .eq. 2 and analytic derivatives
*     --------------------------------------------

      xwleft = rwleft - rt
      xwright = rwright - rt

*     --------------------------------
*     Distribution function from CQL3D
*     --------------------------------

      allocate(UPERP(nuper), UPARA(nupar), VPERP(nuper), VPARA(nupar),
     &   UPERP_work(nuper), UPARA_work(nupar),
     &   dfduper(nuper, nupar), dfdupar(nuper, nupar), fperp(nuper))
      UPERP = 0.0
      UPARA = 0.0
      UPERP_work = 0.0
      UPARA_work = 0.0
      dfduper = 0.0
      dfdupar = 0.0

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

         if (myid==0) then
            do iu = 1, 2
               u = out_units(iu)
               write(u, *)
               write(u, *) "nuper = ",  nuper
               write(u, *) "nupar = ",  nupar
               write(u, *) "n_psi = ",  n_psi
               write(u, *)
               do is = 0, 6
                  write(u, *) "vc"//sp_name(is)//"_mks = ",
     &               vc_mks_sp(is), vc_mks_cql3d_sp(is)
               end do
               write(u, *)
               write(u, *) "rho/a(i_psi)"
               write(u, 310) rho_a(1:n_psi)
               write(u, *)
               write(u, *) "uperp ="
               write(u, 310) uperp
               write(u, *)
               write(u, *) "upara ="
               write(u, 310) upara
            end do
         end if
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
#ifdef DEBUG
         write(*,*) "rt small :", rt,capr(1:nxmx) !capr seems to be zero as well? capr defined later
#endif
         akprl_min = 0.25 / capr(nnodex-1)
c      akprl_min = abs(nphi / rt)
      end if

      do i = 2, nnodex - 1
         drdx(i) = (capr(i+1) - capr(i-1) ) / (2.0 * dx)
         d2rdx2(i) = (capr(i+1) - 2.0 * capr(i) + capr(i-1)) / dx**2
      end do
      drdx(1) = (capr(2) - capr(1)) / dx
      d2rdx2(1) = 0.0
      drdx(nnodex) = (capr(nnodex) - capr(nnodex -1)) / dx
      d2rdx2(nnodex) = 0.0

      if(rzoom1 .eq. 0.0)rzoom1 = capr(1)
      if(rzoom2 .eq. 0.0)rzoom2 = capr(nnodex)

      izoom1 = int((rzoom1 - rwleft - dx / 2.0) / dx) + 1
      izoom2 = int((rzoom2 - rwleft - dx / 2.0) / dx) + 1
c      write(6, 1312) izoom1
c      write(6, 1312) izoom2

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

c         write(6, 1312)j, y(j), yprime(j)
      end do

      if(yzoom1 .eq. 0.0)yzoom1 = ybottom
      if(yzoom2 .eq. 0.0)yzoom2 = ytop

      jzoom1 = int((yzoom1 - ybottom - dy / 2.0) / dy) + 1
      jzoom2 = int((yzoom2 - ybottom - dy / 2.0) / dy) + 1

      jdisp = int((ydisp - ybottom - dy / 2.0) / dy) + 1
      if(myid==0)write(6, *)  "ydisp = ", ydisp, "jdisp = ", jdisp

c      write(6, 1312) jzoom1
c      write(6, 1312) jzoom2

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
         if(myid==0)write(6, *)m, thetam(m)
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
c           if(myid==0)write(6,*)n, m, capr_flux(n,m), xj
         end do
      end do

      delta = sqrt(dx**2 + dy**2)

      xant = rant - rt !not used

      antang_rad = antang / 180. * pi
      sin_antang = sin(antang_rad)
      cos_antang = cos(antang_rad)

c--   note curden is in Amps per meter of toroidal length (2.*pi*rt).
! assumes thickness of strap is in major radial (x) direction
! really acts as a scale factor anyway to just keep it consistent      
      xjantx = curdnx / dx
      xjanty = curdny / dx
      xjantz = curdnz / dx

      xjant=sqrt(xjantx**2 + xjanty**2 + xjantz**2) !not used

      rlim   = rt + alim

*     ----------------------------------------
*     Set up r mesh for circular flux surfaces
*     ----------------------------------------
      j = jequat
      do i = 2, nnodex -1
c         if (myid==0)write(6, 1312)i, rho(i,j), x(i), xprime(i),
c     &       capr(i)
         if(rho(i,j) .lt. 1. .and. rho(i-1,j) .ge. 1.)caprmin = capr(i)
         if(rho(i,j) .gt. 1. .and. rho(i-1,j) .le. 1.)caprmax =capr(i-1)
      end do

      rmax = (caprmax - caprmin) / 2.0

      if(myid==0)write(6, 311)caprmax, caprmin, rmax

      do n = 1, nnoderho
         rn(n) = rhon(n) * rmax
         if (eqtype=='tokamak') then
            epsn(n) = rn(n) / rt
         else
            epsn(n) = 100.0
         end if
         dn(n) = rmax**2 / taue
c         if (myid==0)write(6, 1312)n, rn(n), rhon(n), dn(n)
c         if (myid==0)write(15, 1312)n, rn(n), rhon(n), dn(n)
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
      write(*,*) 'i0,j0',i0,j0
      loc=minloc(int(rho(1:nnodex,1:nnodey) / drho ))
      i0 = loc(1) ; j0 = loc(2)
      write(*,*) 'i0,j0',i0,j0
      
      dr = drho * rmax

      do n = 1, nnoderho - 1
         rh(n) = (rn(n) + rn(n+1)) / 2.0
         dh(n) = (dn(n) + dn(n+1)) / 2.0
c         if (myid==0)write(6, 1312)n, rh(n), dh(n)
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

      if (myid==0)then

         write(15, *)"rt = ", rt
         write(15, *)"b0 = ", b0
         write(15, *)"dx = ", dx
         write(15, *)"dy = ", dy
         write(15, *)"drho = ", drho

         do iu = 1, 2
            u = out_units(iu)
            write(u, *) "jmid = ", jmid
            write(u, *) "psio = ", psio
            write(u, *) "psi_tor_max = ", psi_tor_max
            write(u, *)
            write(u, *) "     i    capr  rhoij  capr_bpol",
     &                  "  capr_bpol_mid2"
            write(u, *)
            do i = 1, nnodex
               write(u, 1312)i, capr(i), rho(i, jequat),
     &            capr_bpol(i, jequat), capr_bpol_mid2(i, jequat)
            end do
            write(u, *)
            write(u, *) "     n   capr_bpol_mid"
            do n = 1, nnoderho
               write(u, 1312)n, capr_bpol_mid(n)
            end do
         end do
      end if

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

      if (myid==0)then

         do iu = 1, 2
            write(out_units(iu), *)
            do i = 1, nnodex
               write(out_units(iu), 1312)i, x(i), bmod(i, jequat),
     &            bmod_mid(i, jequat)
            end do
         end do

c         do i = 1, nnodex
c            do j = 1, nnodey
c               if (i .eq. 5 .and. j .eq. 5)then
c                  write(6, *) "bmod_mid(i, j) = ", bmod_mid(i, j)
c                  write(6, *) "bxn(i, j) = ", bxn(i, j)
c                  write(6, *) "byn(i, j) = ", byn(i, j)
c                  write(6, *) "bzn(i, j) = ", bzn(i, j)
c               end if
c            end do
c         end do

      end if

*     ---------------
*     Antenna current
*     ---------------

      theta_antr = theta_ant / 180. * pi

      dpsiant = dpsiant0
      dthetant = dthetant0 / 360. * twopi
      yant_max = antlen / 2.0

      if (.not. allocated(shape_ant)) allocate(shape_ant(nxmx, nymx))
      xjx = 0 ; xjy = 0 ; xjz = 0
      nant_loop: do k = 1, nant

      iant=int((rant - rwleft) / dx) + 1
      if (iant > nnodex .or. iant < 1) stop 'iant out of bounds'
      jant=int((yant(k) - ybottom) / dy) + 1
      if (jant > nnodey .or. jant < 1) stop 'jant out of bounds'      
      if(rant .ne. 0.0 .and. k==1 .and. curved_ant) then
         psiant = psi(iant, jant) !change jequat to jant
      end if

      if (i_antenna .eq. 0 .or. i_antenna .eq. 1)
     &   call antenna_shape(yant(k), shape_ant)

      do i = 1, nnodex
         do j = 1, nnodey

            call deriv_x(psi, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dpsidx, d2psidx2)
            call deriv_y(psi, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dpsidy, d2psidy2)

            gradpsi = sqrt(dpsidx**2 + dpsidy**2)
            if (gradpsi .le. 1.0e-06)gradpsi = 1.0e-06

            delta_theta = theta0(i,j) - theta_antr
            gaussantth = exp(-delta_theta**2 / dthetant**2) !JCW not presently used

            if(i_antenna .eq. 0 .or. i_antenna .eq. 1) then

               Ix = - dpsidy / gradpsi * cos_antang
               Iy =   dpsidx / gradpsi * cos_antang
               Iz =   sin_antang

               xjx(i,j) = xjx(i,j)+xjantx * shape_ant(i,j) *
     &             Ix * exp(zi*phaseant(k))*ampant(k)
               xjy(i,j) = xjy(i,j)+xjanty * shape_ant(i,j) * 
     &             Iy * exp(zi*phaseant(k))*ampant(k)
               xjz(i,j) = xjz(i,j)+xjantz * shape_ant(i,j) * 
     &             Iz * exp(zi*phaseant(k))*ampant(k)
            end if

            if(i_antenna .eq. 2) then
               call random_number(ranval)
               xjx(i,j) = 0
               xjy(i,j) = ranval * 1.0e-06
               xjz(i,j) = 0
            end if

            if(i_antenna .eq. 3) then
               call random_number(ranval)
               xjx(i,j) = ranval * 1.0e-06
               xjy(i,j) = 0
               xjz(i,j) = 0
            end if

            if(i_antenna .eq. 4) then
               call random_number(ranval)
               xjx(i,j) = 0
               xjy(i,j) = 0
               xjz(i,j) = ranval * 1.0e-06
            end if

         end do
      end do
      end do nant_loop !k
      if (myid==0) write(15,*) 'psiant', psiant,rant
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
!            if (myid==0) write(*,*) 'xjz',i,j,xjz(i,j)
         end do
      end do

      if (i_cur_max==0) then  !probably an issue if this happens - JCW
         write(*,*) 'warning check doesnt find max for i_cur_max'
         stop !i_cur_max=nnodex
      end if
      if (j_cur_max==0) then
         write(*,*) 'warning check doesnt find max for j_cur_max'
         stop !j_cur_max=nnodex
      end if

! Set k_phi = n_phi/R_ant where Rant is the location of the current peak
      if (myid==0) write(*,*) 'current location',i_cur_max,j_cur_max,
     &   cur_mod_max,capr(i_cur_max),y(j_cur_max)
      xkphia = nphi / capr(i_cur_max)
      npar = xkphia / xk0

      if(myid==0)then
         write (15, 1022) npar
         write ( 6, 1022) npar
      end if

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

               do is = 0, 7
                  if (is .eq. 1) cycle
                  shape = 0.0
                  if (rho(i,j) .le. rholim)
     &               shape = 1.0 - rho(i,j)**betan_sp(is)
                  xn_sp(i,j,is) = xnlim_sp(is) + (xnc_sp(is) -
     &               xnlim_sp(is)) * shape**alphan_sp(is) * flimiter
               end do

               nmin_sp = xnlim_sp / xnlim * nmin
               nmin_sp(0) = nmin
               if(rho(i,j) .gt. rholim) then
                  drho1 = rho(i,j) - rholim
                  do is = 0, 7
                     if (is .eq. 1) cycle
c                    species 5 uses the minimum of 6 here: probably a typo
                     is2 = merge(6, is, is .eq. 5)
                     xn_sp(i,j,is) = nmin_sp(is) + (xnlim_sp(is) -
     &                  nmin_sp(is2)) * exp(- drho1 / scrape)
                  end do
               end if

               call neutralize(i, j)
               if (xn_sp(i,j,1) .le. 0.0) then
                  xn_sp(i,j,1) = 1.0e-10
                  if (myid .eq. 0) write(6, *) xn_sp(i,j,:)
                  stop 3
               end if

               eta_sp(2:7) = xnc_sp(2:7) / xn0
               charge = 1.0
               do is = 2, 7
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
               do is = 3, 7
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
               xn_sp(i,j,2:7) = xn_sp(i,j,0) * eta_sp(2:7)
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
*        The plasma state has no slowing-down species; xna_slo is used below
*        for charge neutrality
         xn_sp(:,:,7) = 0.0

*        ----------------------------------------------------------
*        iprofile = 5: numerical profiles for core but analytic SOL
*        iprofile = 6: numerical profiles for both core and SOL
*        ----------------------------------------------------------
*        ------------------
*        read profile data:
*        ------------------
         rewind (63)
         read(63, state)

         ndata = s_nrho_n
         if (minval(s_n_s(1:s_nrho_n,0:s_nspec_th) )< 0.0) 
     &   stop "density is le zero"

         if(myid==0)then
            do n = 1, s_nrho_n
               xn_min(n) = s_n_s(n,2)
               if(eta .gt. 0.0) xn_min(n) = eta * s_n_s(n,0)
               xn_maj(n) = (s_n_s(n,0) - z_sp(2) * xn_min(n)
     &                                 - z_sp(3) * s_n_s(n,3)
     &                                 - z_sp(4) * s_n_s(n,4)
     &                                 - z_sp(5) * s_n_s(n,5)
     &                                 - z_sp(6) * s_n_s(n,6)) / z_sp(1)
            end do

            do iu = 1, 2
               u = out_units(iu)
               write(u, *)
               write(u, *) "ndata = ", s_nrho_n
               write(u, 66164)
               write(u, *)
               do n = 1, s_nrho_n
                  write(u, 1312) n, s_rho_n_grid(n), s_n_s(n,0),
     &               s_t_s(n,0:3), s_zeff(n), s_n_s(n,1:3)
               end do
            end do
66164       format(" " ,5x,"   n  ",3x," rhod ",
     &                 6x,"  ne  ",6x,"  te  ",6x,"  ti1 ",6x," ti2  ",
     &                 6x,"  ti3 ",6x," zeff ",6x,"  n1  ",6x,"  n2  ",
     &                 6x,"  n3  ")

            call print_profile("rhod", s_rho_n_grid(1:ndata))
            call print_profile("xneavg", s_n_s(1:ndata,0))
            call print_profile("xn_majority", xn_maj(1:ndata))
            call print_profile("xn_minority", xn_min(1:ndata))
            do is = 3, 6
               call print_profile("xn_ion"//sp_name(is),
     &            s_n_s(1:ndata,is))
            end do
            call print_profile("xneavg_cgs", s_n_s(1:ndata,0) * 1.e-6)
            call print_profile("xn_majority_cgs", xn_maj(1:ndata)*1.e-6)
            call print_profile("xn_minority_cgs", xn_min(1:ndata)*1.e-6)
            call print_profile("zeffavg", s_zeff(1:ndata))
            call print_profile("tekev", s_t_s(1:ndata,0))
            do is = 1, 6
               call print_profile("T_ion"//sp_name(is)//" (keV)",
     &            s_t_s(1:ndata,is))
            end do
            do iu = 1, 2
               write(out_units(iu), *) "mass, charge (e, 1 to 6):"
               write(out_units(iu), 100) xm_sp(0:6)
               write(out_units(iu), 100) q_sp(0:6)
            end do
         end if
  100    format(1p,6e12.3)

         s_t_s  = q * s_t_s * 1.0e3    !input is kev TEMPS IN JOULES
         Temin0 = q * Temin * 1.0e3    !input is kev TEMPS IN JOULES

         nmin_sp(0) = nmin
         tmin_sp(0) = Temin0
         do is = 1, 6
            nmin_sp(is) = s_n_s(ndata,is) / s_n_s(ndata,0) * nmin
            tmin_sp(is) = s_t_s(ndata,is) / s_t_s(ndata,0) * Temin0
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
            call flux_to_rz(nnodex,nnodey,s_t_s(1:s_nrho_n,is),
     &           xkt_sp(1:nnodex,1:nnodey,is),s_rho_n_grid(1:s_nrho_n),
     &           s_nrho_n, rho(1:nnodex,1:nnodey))
         end do

c        if(nboundary .eq. 0)zeff = s_zeff(ndata)

         call flux_to_rz(nnodex,nnodey,s_zeff(1:s_nrho_n),
     &        zeff(1:nnodex,1:nnodey),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         if (nboundary .eq. 0) then
            if (iprofile .eq. 5)then
*           -------------------------
*           analytic scrape off layer
*           -------------------------

            do i = 1, nnodex
               do j = 1, nnodey
                  drho1 = rho(i,j) - rholim
                  if(rho(i,j) .gt. rholim) then

                     xn_sp(i,j, 7) = 0.0e-10

                     xnuomea(i,j) = xnuome
                     xnuomia(i,j) = xnuomi

                     do is = 0, 6
                        xn_sp(i,j,is) = nmin_sp(is) + (s_n_s(ndata,is)
     &                     - nmin_sp(is)) * exp(- drho1/ scrape)
                        xkt_sp(i,j,is) = tmin_sp(is) + (s_t_s(ndata,is)
     &                     - tmin_sp(is)) * exp(- drho1/ scrape)
                     end do
                     zeff(i,j) = s_zeff(ndata)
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
                     zeff(i,j) = 1.0e-10
                     xn_sp(i,j,[0, 3]) = 1.0e-10
                     xn_sp(i,j,7) = 0.0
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

c     write (6, *) "b0 = ", b0
c     write (6, *) "xmu0 = ", xmu0
c     write (6, *) "xn1 = ", xn1
c     write (6, *) "xmi1 = ", xmi1
! JCW xn1 (charge neutrality is not set by iprofile=5, existing issue not related to mirrors
      valfven = sqrt(b0**2/(xmu0 * xn1 * xm_sp(1)))
      kalfven = omgrf / valfven

      kperprhoi_sp = 0.0
      where (eta_sp(1:6) >= eps100)
     &   kperprhoi_sp = kalfven * rhoi0_sp

*     -----------
*     Mask array:
*     -----------
      do i = 1, nnodex
         do j = 1, nnodey

            mask(i,j) = 1
            if (psi(i,j) .gt. psimask) mask(i,j) = 0

         end do
      end do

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

*     --------------------------------------------
*     Calculate the integrated volume on even mesh:
*     --------------------------------------------

      volume = 0.0

      volume(1) = 0.0
      do n = 1, nnoderho - 1
         volume(n+1) = volume(n) + dvol(n)
      end do

*     ------------------------
*     Do flux surface averages:
*     ------------------------

      do is = 0, 7
         call favg(xn_sp(:,:,is), xnavg_sp(:,is))
         if (is .le. 6) call favg(xkt_sp(:,:,is), xktavg_sp(:,is))
      end do

c      call polavg(dldb_tot12, dldbavg, rho, nxmx, nymx, nrhomax,
c     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvolp, fvol)

      if(myid==0) then
         do iu = 1, 2
            u = out_units(iu)
            write(u, *)
            write(u, *)"        i    taup        tauii        nustar",
     &                "     epsa         xnea        xkti"
            write(u, *)
         end do
      end if

      do i = 1, nnodex
         do j = 1, nnodey

            rhom1(i,j) = xn_sp(i, j, 1) * xm_sp(1)
            pressi(i,j) = xn_sp(i, j, 1) * xkt_sp(i, j, 1)

            xnuee = 2.859e-27 * xn_sp(i,j, 0) * xlnlam /
     &                      (sqrt(xme) * (xkt_sp(i,j, 0)/q)**1.5)

            xnuii = 2.859e-27 * xn_sp(i,j, 1) * xlnlam /
     &                      (sqrt(xm_sp(1)) * (xkt_sp(i,j, 1)/q)**1.5)

            if(xnuii >= eps100)then

               vthi0 = sqrt(2.0 * xkt_sp(i,j, 1) / xm_sp(1))
               vthe0 = sqrt(2.0 * xkt_sp(i,j, 0) / xme)

               tauii = 1.0 / xnuii
               if (eqtype/='tokamak') then !JCW mirror, dipole
                  ! The bounce frequency for a mirror is just from axial dist.
                  omgti = vthi0 / (ytop - ybottom)
                  omgte = vthe0 / (ytop - ybottom)
               else if (eqtype=='tokamak') then
                  omgti =  vthi0 / (rt * qhat)
                  omgte =  vthe0 / (rt * qhat) !qhat is 0 for mirror but never changed from 1.0 initial value
               end if
               xnu7omg = xnuii / omgti

*              -----------------------------
*              Assume circular flux surfaces
*              -----------------------------

               a = sqrt((x(i)-r0)**2 + (y(j)-z0)**2) !minor radius, not meaningful for mirrors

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

               if (myid==0 .and. j .eq. 16) then
                  do iu = 1, 2
                     write(out_units(iu), 1312) i, taup, tauii, xnustar,
     &                  epsa, xn_sp(i,j, 0), xkt_sp(i,j, 1)
                  end do
               end if

*              ---------------------
*              poloidal viscosities:
*              ---------------------
               muhat(i, j) = epsa**2 / taup

            end if

            signb = b0 / abs(b0)

            do is = 0, 7
               omgc_sp(i,j,is) = q_sp(is) * bmod(i,j) / xm_sp(is)
     &                           * signb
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

*           without the slowing-down ions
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
      call dgrate(xprime, kimag_cold, 1, nnodex, ans, nxmx)
      spa_cold = 1.0 - exp(-2.0 * ans)

      if (myid==0) then

         do iu = 1, 2
            u = out_units(iu)
            write(u, *) "spa_cold = ", spa_cold
            write(u, *) 'valfven = ', valfven, 'm/s'
            write(u, *) 'kalfven = ', kalfven, 'm-1'
            do is = 1, 6
               write(u, *) 'kperprhoi'//sp_name(is)//' = ',
     &            kperprhoi_sp(is)
            end do
            do is = 1, 6
               write(u, *) 'eta'//sp_name(is)//' = ', eta_sp(is)
            end do
            write(u, 920)
            write(u, 164)
            write(u, 920)
         end do
      endif

      do i = 1, nnodex
         do j = 1, nnodey
            reomg1a(i,j) = omgrf / omgc_sp(i, j, 1)
            reomg2a(i,j) = omgrf / omgc_sp(i, j, 2)
            reomg3a(i,j) = omgrf / omgc_sp(i, j, 3)
            reomglha(i,j) = omgrf / omglh(i, j)
         end do
      end do

      j = jequat
      do i = 1, nnodex
         re_acold = real(acold(i,j))
         if (myid==0) call print_plasma(i, x(i))
      end do

      if (myid==0) then
         do iu = 1, 2
            write(out_units(iu), 920)
            write(out_units(iu), 9164)
            write(out_units(iu), 920)
         end do
      endif

c     re_acold is still that of the last point above
      i = icenter
      do j = 1, nnodey
         if (myid==0) call print_plasma(j, y(j))
      end do

      if (myid==0) then
         do iu = 1, 2
            u = out_units(iu)
            write(u, 920)
            write(u, 8164)
            write(u, 920)

            j = jequat
            do i = 1, nnodex
               write(u, 2163) i, capr(i), x(i), bmod(i,j),
     &            (xn_sp(i,j,is), xkt_sp(i,j,is) / q, is = 1, 3),
     &            xn_sp(i,j,0), xn_sp(i,j,4)
            end do
         end do
      endif

 8164 format(" ",1x," i  ",  3x," R(x) ",
     &           6x,"  x   ",6x," bmod ",6x,"   n1 ",6x,"  T1  ",
     &           6x,"  n2  ",6x,"  T2  ",6x,"   n3 ",6x,"  T3  ",
     &           6x,"  ne  ",6x,"  n4  ")

      !> define Kx=xkxsave= (2pi/Lx)*n
      if(myid==0)write(6, *) "      n       xkxsav"
      do n = nkx1, nkx2
         xkxsav(n) = twopi * n / xmax
         if(myid==0)write(6, *) n,  xkxsav(n)
      end do

      !> define Ky=xkysave= (2pi/Lx)*n
      if(myid==0)write(6, *) "      m       xkysav"
      do m = nky1, nky2
         xkysav(m) = twopi * m / ymax
         if(myid==0)write(6, *) m,  xkysav(m)
      end do

      mdisp = xkydisp * ymax / twopi

      n_ono = xkx_ono * xmax / twopi
      m_ono = xky_ono * ymax / twopi

      kperp_max_actual = sqrt(xkxsav(nkx2)**2 + xkysav(nky2)**2)

      kperp_max = kperp_max_actual * 2.0

      xk_cutoff = kperp_max_actual * xkperp_cutoff

      if(myid==0) then
         write (6, *) "kperp_max = ", kperp_max
         write(6, *) "xkydisp = ", xkydisp, "mdisp = ",mdisp
         write(6, *) "xkx_ono = ", xkx_ono, "xky_ono = ", xky_ono
         call echo("xk_cutoff", xk_cutoff)
      end if

c     -----------------------------
c     Initialize Hilbert Z function
c     -----------------------------
c      call zfun_hil_init(ieer)

c     -------------------------------------
c     setup Smithes Z function table when nzfun = 3
c     -------------------------------------
      if (nzfun .eq. 3) then

         iflag = 0

         call ztable_setup(myid, iflag)

         call blacs_barrier(icontxt, 'All')

         if(iflag .eq. 1)call ztable_setup(myid, nproc)

      end if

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

*     ----------------------------------------
*     Take numerical derivatives for igeom = 5
*     ----------------------------------------
      if (igeom .eq. 5) then
      do i = 1, nnodex
         do j = 1, nnodey

            call deriv_x(bmod, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dbdx, d2bdx2)
            call deriv_y(bmod, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dbdy, d2bdy2)

*           -----
*           Exact:
*           -----
c            gradprlb(i,j) = abs(uzx(i,j) * dbdx + uzy(i,j) * dbdy)

*           -----------------------
*           Brambilla approximation:
*           -----------------------
            sinth = y(j) / sqrt(x(i)**2 + y(j)**2)
            gradprlb(i,j) = bmod(i,j) / capr(i) * abs(btau(i,j) * sinth)

*           That is for a tokamak (B ~ 1/R). Use the exact form in a mirror:
            if (eqtype .eq. 'mirror') gradprlb(i,j) =
     &         abs(urot(i,j,3,1) * dbdx + urot(i,j,3,2) * dbdy)

*           -------------------------------
*           Constant gradient scale length:
*           -------------------------------
c            gradprlb(i,j) = bmod(i,j) / capr(i)

            if (nzfun .eq. 0)gradprlb(i,j) = 1.0e-10

c            if (myid==0 .and. i .eq. 34) then
c                  write(6,*) "j = ", j,
c     &                       "gradprlb(34,j) = ", gradprlb(34,j)
c            end if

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

      do i = 1, nnodex
         do j = 1, nnodey

            dbxdx = durot(i,j,3,1,1)
            dbxdy = durot(i,j,3,1,2)
            dbydx = durot(i,j,3,2,1)
            dbydy = durot(i,j,3,2,2)
            dbphidx = durot(i,j,3,3,1)
            dbphidy = durot(i,j,3,3,2)

            kappa_hatx(i,j) = bxn(i,j) * dbxdx + byn(i,j) * dbxdy
     &                            - bzn(i,j)**2 / capr(i)

            kappa_haty(i,j) = bxn(i,j) * dbydx + byn(i,j) * dbydy

            kappa_hatz(i,j) = bxn(i,j) * dbphidx + byn(i,j) * dbphidy
     &                            + bzn(i,j) * bxn(i,j) / capr(i)

            mod_kappa = sqrt(kappa_hatx(i,j)**2
     &              + kappa_haty(i,j)**2 + kappa_hatz(i,j)**2)

            rc(i,j) = 1.0 / mod_kappa

            bhatx(i,j) = bxn(i,j)
            bhaty(i,j) = byn(i,j)
            bhatz(i,j) = bzn(i,j)

         end do
      end do

      end if

*     ----------------------------------------------
*     End of numerical devivatives for igeom .eq. 5
*     ---------------------------------------------

      call profend('equilibrium', .true.)

*     --------------------------------------------------
*     Calculate minimum and maximum of zetai and dKdL
*     --------------------------------------------------
      call profstart('range of zetai and dKdL')
      zetai_max = 0.0
      zetai_min = 0.0
      dKdL_max = 0.0
      dKdL_min = 0.0

      xjx_max = maxval(abs(xjx))
      xjy_max = maxval(abs(xjy))
      xjz_max = maxval(abs(xjz))

      xjx_min = minval(abs(xjx))
      xjy_min = minval(abs(xjy))
      xjz_min = minval(abs(xjz))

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

      if (myid==0) then

         call echo("xjx_max", xjx_max)
         call echo("xjy_max", xjy_max)
         call echo("xjz_max", xjz_max)
         call echo("xjx_min", xjx_min)
         call echo("xjy_min", xjy_min)
         call echo("xjz_min", xjz_min)
         call echo("dKdL_min", dKdL_min)
         call echo("dKdL_max", dKdL_max)
         call echo("zetai_min", zetai_min)
         call echo("zetai_max", zetai_max)
      end if

*     ------------------------------------------------------------------
*     Z2 table for electrons: z0, z1, z2 as functions of zetai and dKdL
*     (used when z2_electron .ne. 0)
*       read_ztable = .true. : read the 2D table from file 'Ztable'
*       read_ztable = .false.: calculate the table (electron_ztable.f90)
*         over the range of zetai and dKdL found in the scan above, with
*         a 30% buffer on each end of the zetai range (default)
*     ------------------------------------------------------------------
      nmax = 0
      mmax = 0

      if (read_ztable .eqv. .true.) then

         call get_open('Ztable')
         call get_integers(nmax, mmax)
         call get_reals(zetai_table(1:nmax), 14, 8)
         call get_reals(dKdL_table(1:mmax), 14, 8)
         call get_reals(z0_table1(1:nmax, 1:mmax), 14, 8)
         call get_reals(z1_table1(1:nmax, 1:mmax), 14, 8)
         call get_reals(z2_table1(1:nmax, 1:mmax), 14, 8)
         call get_close

      else if (z2_electron .ne. 0) then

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

*        ---------------------------------------------------------------
*        write the computed table in the same format as the 'Ztable'
*        input file, so a later run can read it with read_ztable = .true.
*        (copy or rename it to 'Ztable'; it is not written to 'Ztable'
*        itself so that an existing input table is never overwritten)
*        ---------------------------------------------------------------
         call profstart('Z table file')
         if (myid==0) then
            open(unit=196,file='Ztable_computed',status='unknown',
     &           form='formatted')
            write(196, 3409) nmax, mmax
            call put_reals(196, zetai_table(1:nmax), 14, 8)
            call put_reals(196, dKdL_table(1:mmax), 14, 8)
            call put_reals(196, z0_table1(1:nmax, 1:mmax), 14, 8)
            call put_reals(196, z1_table1(1:nmax, 1:mmax), 14, 8)
            call put_reals(196, z2_table1(1:nmax, 1:mmax), 14, 8)
            close(196)
         end if
         call profend('Z table file')

         if (myid==0) then
            write(6 , 387) nmax, mmax
            write(15, 387) nmax, mmax
         end if
         call profend('Z table', .true.)
  387    format('size of the Z table: ',i5,' x',i5)

      end if

 3409 format (2i10)

      if (nmax .gt. 0 .and. mmax .gt. 0) then

         zetai_max_table = zetai_table(nmax)
         zetai_min_table = zetai_table(1)

         dKdL_max_table = dKdL_table(mmax)
         dKdL_min_table = dKdL_table(1)

         if (myid==0) then
            write(15, *) "read_ztable = ", read_ztable
            write(6 , *) "read_ztable = ", read_ztable

            call echo("dKdL_min_table", dKdL_min_table)
            call echo("dKdL_max_table", dKdL_max_table)
            call echo("zetai_min_table", zetai_min_table)
            call echo("zetai_max_table", zetai_max_table)
         end if

      end if

      call profstart('kernel setup')
      call setup_waves
      call profend('kernel setup')

      if (read_solution .eqv. .true.) then
         call profstart('read solution')
!        ---------------------------------------------
!        read solution in Fourier space to all processors
!        ---------------------------------------------
         read(54, 309) nkx1, nkx2, nky1, nky2
         read(54, 8310)((ealphak(n, m), n = nkx1, nkx2), m = nky1,nky2)
         read(54, 8310)((ebetak(n, m), n = nkx1, nkx2), m = nky1, nky2)
         read(54, 8310)((ebk(n, m), n = nkx1, nkx2), m = nky1, nky2)
         read(54, 8310)(xkxsav(n), n = nkx1, nkx2)
         read(54, 8310)(xkysav(m), m = nky1, nky2)

         call profend('read solution', .true.)

      else if (isolve .ne. 0) then

*     ------------------------------------------------------------------
*     Matrix: one group of three equations per grid point where E is not
*     zero (wave_solver.f90). Species with options that the kernels do not
*     know are added from old_sigma, for one batch of points at a time.
*     ------------------------------------------------------------------
      call profstart('matrix fill')
      call wave_alloc(icontxt, nprow, npcol, myrow, mycol, nbatch)
      nrow = 3 * nfree
      if (myid.eq.0) then
         do iu = 1, 2
            write (out_units(iu), 6839) 3 * nmodes, nrow,
     &         (16. * nrow / 1000000.) * nrow / nproc
         end do
      end if
 6839 format('unknowns in Fourier space = ', i7,
     &   ',  in the plasma = ', i7,
     &   ',  matrix = ', f9.1, ' MBytes per process')

      do ib = 1, nbatch
         if (any(old)) then
            call wave_batch(ib, ips)
            allocate(sigold(nmodes, 9, size(ips)))
            do k = 1, size(ips)
               call old_species(ips(k), nmodes, all_modes,
     &                          sigold(1, 1, k))
            end do
         else
            allocate(sigold(0, 0, 0))
         end if
         call wave_fill(ib, sigold)
         deallocate(sigold)
      end do
      call profend('matrix fill', .true.)

      call profstart('dispersion diagnostics')
      call dispersion_diagnostics
      call profend('dispersion diagnostics')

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
         write(15,*) 'wave_solve returns info = ', info
         stop '** error ** '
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
      gflops  = ops / time / 1.0e+09
      gflopsp = gflops / nproc
      if (myid.eq.0) then
         do iu = 1, 2
            u = out_units(iu)
            write(u, *) 'Condition number is ', rcond, anorm
            write(u, 839) nrow, nproc
            write(u, 837) gflops
            write(u, 838) gflopsp
         end do
      endif
  839 format('nrow =', i10, 5x, 'nproc =', i10)
  837 format('operations per sec of the solve ='
     1   ,f11.3," Gflops/sec")
  838 format('operations per sec per processor ='
     1   ,f9.3," Gflops/sec/processor")

      if (write_for_azzam .and. nproc .eq. 1) call write_full_matrix

      end if

      call blacs_barrier(icontxt, 'All')

      call profstart('solution output')
!     -----------------------------------
!     write out solution in Fourier modes
!     -----------------------------------

      if (myid .eq.0) then
         write(54, 309) nkx1, nkx2, nky1, nky2
         call put_reals(54, ealphak(nkx1:nkx2, nky1:nky2), 6)
         call put_reals(54, ebetak(nkx1:nkx2, nky1:nky2), 6)
         call put_reals(54, ebk(nkx1:nkx2, nky1:nky2), 6)
         call put_reals(54, xkxsav(nkx1:nkx2), 6)
         call put_reals(54, xkysav(nky1:nky2), 6)

         close(54)

      end if

      call profend('solution output')

      call profstart('checkx, checky, checkz')

      if (myid .eq. 0) then
         call check_row('u', fdksav, feksav, ffksav, xb(idiag, jdiag))
         call check_row('v', fgksav, faksav, fpksav, xc(idiag, jdiag))
         call check_row('w', frksav, fqksav, fsksav, xd(idiag, jdiag))
      end if

      call profend('checkx, checky, checkz')

      if (anti_alias .eqv. .true.) then
*        --------------------------------------
*        Anti-aliasing filter (two-thirds rule):
*        --------------------------------------
         n_upper = 2. / 3. * nkx2
         n_lower = 2. / 3. * nkx1
         m_upper = 2. / 3. * nky2
         m_lower = 2. / 3. * nky1

         fnmax = 2. / 3. * real(nkx2)
         fmmax = 2. / 3. * real(nky2)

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

         if (myid==0) then
            write(6, *) "n_lower = ", n_lower, "   n_upper = ", n_upper
            write(6, *) "m_lower = ", m_lower, "   m_upper = ", m_upper
            write(6, *) "fnmax = ", fnmax, "   fmmax = ", fmmax
         end if

         do n = nkx1, nkx2
            do m = nky1, nky2

               nperp = sqrt((real(n) / fnmax)**2 + (real(m) / fmmax)**2)

c              if (nperp .gt. 1.0) then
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

      if (root .eq. 'none') then
         do k = 1, nmodes
            emode(k, 1) = ealphak(mode_n(k), mode_m(k))
            emode(k, 2) = ebetak(mode_n(k), mode_m(k))
            emode(k, 3) = ebk(mode_n(k), mode_m(k))
         end do
         call wave_field(.false., epoint, emode)
         ealpha(1:nnodex, 1:nnodey) =
     &      transpose(reshape(epoint(:, 1), [nnodey, nnodex]))
         ebeta(1:nnodex, 1:nnodey) =
     &      transpose(reshape(epoint(:, 2), [nnodey, nnodex]))
         eb(1:nnodex, 1:nnodey) =
     &      transpose(reshape(epoint(:, 3), [nnodey, nnodex]))
      else

*     include only modes close to the slow or fast wave
      call filtered_field(ealphak, ealpha, 0)
      call filtered_field(ebetak, ebeta, 0)

      end if

*     for root = 'none', only the dispersion relation of one mode
      call filtered_field(ebk, eb, 1)

      do i = 1, nnodex
         kimag_slow(i) = aimag(sqrt(xkperp2_slow(i,jmid)))
         kimag_fast(i) = aimag(sqrt(xkperp2_fast(i,jmid)))
      end do

      call dgrate(xprime, kimag_slow, 1, nnodex, ans, nxmx)
      spa_slow = 1.0 - exp(-2.0 * ans)

      call dgrate(xprime, kimag_fast, 1, nnodex, ans, nxmx)
      spa_fast = 1.0 - exp(-2.0 * ans)

      if (myid==0) then
         call echo("spa_slow", spa_slow)
         call echo("spa_fast", spa_fast)
      end if

      call profend('inverse Fourier transform', .true.)

      call profstart('field output')

!     --------------------------------
!     write out solution in real space
!     --------------------------------

      if (myid .eq.0) then

         write(53, 1314) nnodex, nnodey
         call put_reals(53, capr(1:nnodex))
         call put_reals(53, y(1:nnodey))
         call put_reals(53, ealpha(1:nnodex, 1:nnodey), 6)
         call put_reals(53, ebeta(1:nnodex, 1:nnodey), 6)
         call put_reals(53, eb(1:nnodex, 1:nnodey), 6)

         close (53)
      end if

      call profend('field output')

      call profstart('lab frame fields')

      do n = nkx1, nkx2
         do m = nky1, nky2

            ealphakmod(n, m) = sqrt(
     &                    real(conjg(ealphak(n, m))* ealphak(n, m)))
            ebetakmod(n, m) = sqrt(
     &                    real(conjg(ebetak(n, m)) *  ebetak(n, m)))
            ebkmod(n, m) = sqrt(
     &                    real(conjg(ebk(n, m)) * ebk(n, m)))

         end do
      end do

      if (myid==0) call print_field('Stix', 'e alp', 'e bet',
     &   ' eb  ', ealpha, ebeta, eb)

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

*-----------------------------------------------------------------*
*     Interpolate Eplus, Eminus and mod B onto (rho, theta) grid  *
*-----------------------------------------------------------------*
      do n = 1, nnoderho
         do m = 1, mnodetheta

            xgiv = capr_flux(n, m) - rt - xwleft
            ygiv = capz_flux(n, m) - ybottom

            call intplt(xgiv, ygiv, fout, nnodex, nnodey, eplus,
     &         nxmx, nymx, dx, dy)
            eplus_flux(n, m) = fout

            call intplt(xgiv, ygiv, fout, nnodex, nnodey, eminus,
     &         nxmx, nymx, dx, dy)
            eminus_flux(n, m) = fout

            call intplt(xgiv, ygiv, fout, nnodex, nnodey, xkperp_cold,
     &         nxmx, nymx, dx, dy)
            xkperp_flux(n, m) = fout

            call intplt_re(xgiv, ygiv, fout, nnodex, nnodey, bmod,
     &         nxmx, nymx, dx, dy)
            bmod_flux(n, m) = fout

         end do
      end do

*---------------------------------------------------
*     Interpolate back onto (R, Z) grid for plotting
*---------------------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey

            rho_giv = rho(i, j)
            the_giv = theta(i,j)

            call intplt(rho_giv, the_giv, fout, nnoderho, mnodetheta,
     &         eplus_flux, nrhomax, nthetamax, drho, dtheta)
            eplus_flux_plot(i, j) = fout

            call intplt(rho_giv, the_giv, fout, nnoderho, mnodetheta,
     &         eminus_flux, nrhomax, nthetamax, drho, dtheta)
            eminus_flux_plot(i, j) = fout

            call intplt(rho_giv, the_giv, fout, nnoderho, mnodetheta,
     &         xkperp_flux, nrhomax, nthetamax, drho, dtheta)
            xkperp_flux_plot(i, j) = fout

         end do
      end do

      if (myid==0) call print_field('Lab', ' ex  ', ' ey  ',
     &   ' ez  ', ex, ey, ez)

      call profend('lab frame fields')

*     -----------------------------------
*     Calculate minimum and maximum xkprl
*     -----------------------------------
      call profstart('range of k_parallel')
      kz_range = wave_kz_range(points(omgc_sp(:,:,2)
     &   / (2.0 * vthi0_sp(2))), myid, nproc)
      call profend('range of k_parallel', .true.)

      if (myid==0) then

         call echo("xkprl_max", kz_range(1))
         call echo("xkprl_pos_min", kz_range(2))
         call echo("xkprl_neg_max", kz_range(3))
         call echo("xkprl_min", kz_range(4))
      end if

!*     ---------------------------------
!*     set artificial absorption to zero
!*     ---------------------------------
      if (use_no_damp .eqv. .true.)then
         delta0 = 0.0
         damping = 0.0
      end if

!*     --------------------------------------
!*     calculate individual species currents:
!*     --------------------------------------

      call profstart('currents')
      call plasma_currents
      call profend('currents', .true.)

      call profstart('total currents and charge')

!*     --------------------------------------------------------------
!*     total plasma current (sum over species) in the Stix frame, and
!*     total and electron current in the lab frame
!*     --------------------------------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey
            xjpx(i,j) = sum(xjp_sp(i,j,1,:))
            xjpy(i,j) = sum(xjp_sp(i,j,2,:))
            xjpz(i,j) = sum(xjp_sp(i,j,3,:))

            xjpx_lab(i,j) = to_lab(i,j,1, xjpx(i,j),xjpy(i,j),xjpz(i,j))
            xjpy_lab(i,j) = to_lab(i,j,2, xjpx(i,j),xjpy(i,j),xjpz(i,j))
            xjpz_lab(i,j) = to_lab(i,j,3, xjpx(i,j),xjpy(i,j),xjpz(i,j))

            xjpxe_lab(i,j) = to_lab(i, j, 1, xjp_sp(i,j,1,0),
     &                              xjp_sp(i,j,2,0), xjp_sp(i,j,3,0))
            xjpye_lab(i,j) = to_lab(i, j, 2, xjp_sp(i,j,1,0),
     &                              xjp_sp(i,j,2,0), xjp_sp(i,j,3,0))
            xjpze_lab(i,j) = to_lab(i, j, 3, xjp_sp(i,j,1,0),
     &                              xjp_sp(i,j,2,0), xjp_sp(i,j,3,0))
         end do
      end do

!*     ----------------------------------------------------------------
!*     Calculate fluctuating charge density (rho_plasma) for electrons:
!*     ----------------------------------------------------------------
      do i = 2, nnodex - 1
         do j = 2, nnodey - 1

            djxdx = (xjpxe_lab(i+1, j) - xjpxe_lab(i-1, j)) / (2.0 * dx)
            djydy = (xjpye_lab(i, j+1) - xjpye_lab(i, j-1)) / (2.0 * dy)

            rho_pla(i,j) = (djxdx + djydy + xjpxe_lab(i,j) / capr(i)
     &                     + zi * nphi / capr(i) * xjpze_lab(i,j) )
     &                  / (zi * omgrf)

c           ntilda_e(i,j) = rho_pla(i,j) / qe

         end do
      end do

!*     -------------------------------------------------
!*     Calculate charge density (rho_ant) on the antenna:
!*     -------------------------------------------------
      do i = 2, nnodex - 1
         do j = 2, nnodey - 1

            djxdx = (xjx(i+1, j) - xjx(i-1, j)) / (2.0 * dx)
            djydy = (xjy(i, j+1) - xjy(i, j-1)) / (2.0 * dy)

            rho_ant(i,j) = (  djxdx + djydy
     &                   + xjx(i,j)/min(capr(i),1.e-3)
     &                   + zi * nphi / min(capr(i),1.e-3) * xjz(i,j) )
     &                   / (zi * omgrf)

         end do
      end do

      call profend('total currents and charge')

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
     &      ql(is)%c(:,:,:,1), ql(is)%c(:,:,:,2), xm_sp(is), omgrf,
     &      xktavg_sp(:,is), merge(0, ndist_sp(is), is .eq. 0),
     &      nupar, nuper, n_psi, n_psi_dim, dfduper, dfdupar, fperp,
     &      UminPara, UmaxPara, UPERP, UPARA, UPERP_work, UPARA_work,
     &      vc_mks_sp(is), df_cql_uprp_sp(:,:,:,is),
     &      df_cql_uprl_sp(:,:,:,is), rhon, rho_a, myid, dldbavg)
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
            capr2(i,j) = capr(i)**2

            redotj(i, j) = 0.5 * real(conjg(ealpha(i, j)) * xjpx(i, j)
     &                              + conjg(ebeta(i, j)) * xjpy(i, j)
     &                              + conjg(eb(i, j)) * xjpz(i, j) )

            divq(i, j) = redotj(i,j) - wdot(i,j)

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

                   spx(i, j) = 1. / (2. * xmu0) * real(
     1                         conjg(ez(i,j)) * bywave(i,j)
     1                       - conjg(ey(i,j)) * bzwave(i,j)  )
                   spz(i, j) = 1. / (2. * xmu0) * real(
     1                         conjg(ey(i,j)) * bxwave(i,j)
     1                       - conjg(ex(i,j)) * bywave(i,j)  )
                   spy(i, j) = 1. / (2. * xmu0) * real(
     1                         conjg(ex(i,j)) * bzwave(i,j)
     1                       - conjg(ez(i,j)) * bxwave(i,j)  )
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
            if (eta_sp(2) .gt. 0) then
            fpsi1(i,j) = 1.0 / (q_sp(2) * xn_sp(i, j, 2) )
     &                 * fpsi0(i, j) / (capr(i) * bpol(i, j))
            end if

            ftheta1(i,j) = ftheta0(i,j) * bpol(i,j)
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
                     a = sqrt(x(i)**2 + y(j)**2)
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

      ptot_core = total(redotj, rho .le. 1.0)

      ptot_edge = total(redotj, rho .gt. 1.0)

!*     ---------------
!*     Integrate Wdot:
!*     ---------------
      ptot_wdot = total(wdot)

      wdot_core = total(wdot, rho .le. 1.0)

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

      if (powtot >= eps100) pscale = prfin / powtot
      if (powtot .eq. 0.0) pscale = 1.0

      if (prfin .eq. 0.0) pscale = 1.0
      if (pscale .le. 0.0) pscale = 1.0

      if (myid==0) then
         write(6, 1218) pscale
         write(15, 1218) pscale
      endif

!*     -----------------------
!*     Scale powers to Prf,in:
!*     -----------------------

      p_ql_sp(0:6) = p_ql_sp(0:6) * pscale
      pt_ql  = pt_ql  * pscale

      powtot = powtot * pscale
      ptot = ptot * pscale

      ptot_edge = ptot_edge * pscale
      ptot_core = ptot_core * pscale

      pcrto2 = pcrto2 * pscale
      pcito2 = pcito2 * pscale

      fxtot_ant = fxtot_ant * pscale
      fytot_ant = fytot_ant * pscale
      fztot_ant = fztot_ant * pscale

      fxtot_plasma = fxtot_plasma * pscale
      fytot_plasma = fytot_plasma * pscale
      fztot_plasma = fztot_plasma * pscale

*     ------------------------------------
*     Scale fields and current to Prf, in:
*     ------------------------------------

      xjx = xjx * sqrt(pscale)
      xjy = xjy * sqrt(pscale)
      xjz = xjz * sqrt(pscale)

      do n = nkx1, nkx2
         do m = nky1, nky2
            ealphakmod(n, m) = ealphakmod(n, m) * sqrt(pscale)
            ebetakmod(n, m) = ebetakmod(n, m) * sqrt(pscale)
            ebkmod(n, m) = ebkmod(n, m) * sqrt(pscale)
         end do
      end do

      do n = 1, nnoderho
         do m = 1, mnodetheta
            eplus_flux(n, m) = eplus_flux(n, m) * sqrt(pscale)
            eminus_flux(n, m) = eminus_flux(n, m) * sqrt(pscale)
         end do
      end do

      do i = 1, nnodex
         do j = 1, nnodey

            eplus_flux_plot(i,j) = eplus_flux_plot(i,j) * sqrt(pscale)
            eminus_flux_plot(i,j) = eminus_flux_plot(i,j) * sqrt(pscale)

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
            eminus(i,j) = eplus(i,j) * sqrt(pscale)

            ntilda_e(i,j) = ntilda_e(i,j) * sqrt(pscale)
            ntilda_e_real(i,j) = real(ntilda_e(i,j))

            xjp_sp(i,j,:,:) = xjp_sp(i,j,:,:) * sqrt(pscale)

            xjpxe_lab(i,j) = xjpxe_lab(i,j) * sqrt(pscale)
            xjpye_lab(i,j) = xjpye_lab(i,j) * sqrt(pscale)
            xjpze_lab(i,j) = xjpze_lab(i,j) * sqrt(pscale)

            xjpx_ehst(i,j) = xjpx_ehst(i,j) * sqrt(pscale)
            xjpy_ehst(i,j) = xjpy_ehst(i,j) * sqrt(pscale)
            xjpz_ehst(i,j) = xjpz_ehst(i,j) * sqrt(pscale)

            redotj(i,j) = redotj(i,j) * pscale
            divq(i,j) = divq(i,j) * pscale

            pc(i,j) = pc(i,j) * pscale
            pcre(i,j) = pcre(i,j) * pscale
            pcim(i,j) = pcim(i,j) * pscale

            wdot_sp(i,j,:) = wdot_sp(i,j,:) * pscale
            wdot(i,j)   = wdot(i,j)  * pscale

            xjprl(i,j)  = xjprl(i,j)  * pscale

            fyp_sp(i,j,:) = fyp_sp(i,j,:) * pscale
            fyp(i,j)   = fyp(i,j)   * pscale

            fz0_sp(i,j,:) = fz0_sp(i,j,:) * pscale
            fz0(i,j)   = fz0(i,j)   * pscale

            capr_fzeta(i,j) = capr_fzeta(i,j) * pscale

            fpsi0(i, j)  = fpsi0(i, j)  * pscale
            ftheta0(i,j) = ftheta0(i,j) * pscale
            bdotf(i,j) = bdotf(i,j) * pscale

            fpsi1(i,j)= fpsi1(i,j) * pscale
            ftheta1(i,j) = ftheta1(i,j) * pscale

         end do
      end do

      wdot_ql_sp = wdot_ql_sp * pscale
      do is = 0, 6
         if (allocated(ql(is)%c)) ql(is)%c = ql(is)%c * pscale
      end do

      call profend('power scaling', .true.)

      call profstart('QL operator in cgs units')

*     -------------------------------------------------------------------
*     Convert quasilinear diffusion coefficients to CGS units for
*     Bob Harvey and CQL3D:
*
*     1. divide out the density since CQL includes density in f
*     2. multiply by 100 to change xlamda to cm
*     3. multiply by powers of vc_cgs to change to a dimensional velocity
*     -------------------------------------------------------------------

      vc_cgs_sp = vc_mks_sp * 100.

      do is = 0, 6
         if (.not. allocated(ql(is)%c)) cycle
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
      end do

*     --------------------------------------------------------
*     Interpolate quasilinear coefficients onto the CQL3D grid
*     --------------------------------------------------------

      if(enorm_factor >= -eps100 .and. eqtype/='mirror') then
!     JCW disable, we want to output on aorsa grid now for better resolution, cql will properly interpolate
         !Have to interpolate if enorm_factor is used
         allocate(ql_work(nuper, nupar, nnoderho))
         do is = 1, 2
            if (eta_sp(is) < eps100 .or. ndist_sp(is) .ne. 1) cycle
            vperp = uperp * vc_mks_sp(is)
            vpara = upara * vc_mks_sp(is)

            do k = 1, 4
               do n = 1, nnoderho
                  do i_upara = 1, nupar
                     do i_uperp = 1, nuper
                        call intplt_to_cql3d(
     &                     uperp(i_uperp) * vc_mks_cql3d_sp(is),
     &                     upara(i_upara) * vc_mks_cql3d_sp(is),
     &                     ql_work(i_uperp, i_upara, n),
     &                     nuper, nupar, nnoderho, ql(is)%c(:,:,:,k),
     &                     nuper, nupar, nnoderho, vperp, vpara, n)
                     end do
                  end do
               end do
               ql(is)%c(:,:,:,k) = ql_work
            end do
         end do
         deallocate(ql_work)
      end if

*     ------------------------------------------------------------------
*     Write the coefficients to out_cql3d.coefe and out_cql3d.coef1 to 4,
*     units 40 to 44 (ions 5 and 6 have no file). The velocity in the
*     file of ions 2 to 4 is that of CQL3D.
*     ------------------------------------------------------------------
      if (myid==0) then
         do is = 0, 4
            if (.not. allocated(ql(is)%c) .or. ndist_sp(is) .ne. 1)
     &         cycle
            call write_ql_grid(40 + is, [merge(vc_cgs_sp(is),
     &         vc_cgs_cql3d_sp(is), is .le. 1)], UminPara, UmaxPara,
     &         rhon(1:nnoderho), uperp, upara)
            call write_ql(40 + is, ql(is)%c, xm_sp(is))
            close (40 + is)
            call dql_write_nc('out_cql3d.coef'//sp_name(is))
         end do
      end if

      call profend('QL operator in cgs units', .true.)

      call profstart('flux averages')
*     ------------------------------------------------------------------------
*     calculate individual species edotjs and driven current on solution mesh
*     ------------------------------------------------------------------------

      do i = 1, nnodex
         do j = 1, nnodey
            do is = 0, 7
               redotj_sp(i, j, is) = 0.5 * real(
     &              conjg(ealpha(i, j)) * xjp_sp(i, j, 1, is)
     &            + conjg(ebeta(i, j)) * xjp_sp(i, j, 2, is)
     &            + conjg(eb(i, j)) * xjp_sp(i, j, 3, is) )
            end do
            redotj_ehst(i, j) =
     &                 0.5 * real(conjg(ealpha(i, j)) * xjpx_ehst(i, j)
     &                           + conjg(ebeta(i, j)) * xjpy_ehst(i, j)
     &                            + conjg(eb(i, j)) * xjpz_ehst(i, j) )

            redotjt(i, j) = redotj_sp(i, j, 0)
            do is = 1, 7
               redotjt(i, j) = redotjt(i, j) + redotj_sp(i, j, is)
            end do
*           without the slowing-down ions
            redotji(i, j) = redotj_sp(i, j, 1)
            do is = 2, 6
               redotji(i, j) = redotji(i, j) + redotj_sp(i, j, is)
            end do

c           if(nnode_local .le. 0)xjprl(i,j) = redotj_ehst(i,j)

         end do
      end do

*     ----------------------------------------------------------
*     Integrate individual species Estar dot J on solution mesh:
*     ----------------------------------------------------------

      do is = 0, 7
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

      xjtot = total(xjprl)

      do is = 0, 6
         p_sp(is) = total(wdot_sp(:,:,is))
      end do
      pt = total(wdot)

      fyptot = total(fyp)

      fz0tot = total(fz0)

*     -------------------------
*     Do flux surface averages:
*     -------------------------
      do is = 0, 7
         call favg(redotj_sp(:,:,is), redotjavg_sp(:,is))
      end do
      do is = 0, 6
         call favg(wdot_sp(:,:,is), wdotavg_sp(:,is))
         call favg(fyp_sp(:,:,is), fypavg_sp(:,is))
         call favg(fz0_sp(:,:,is), fz0avg_sp(:,is))
      end do
      call favg(redotjt, redotjtavg)
      call favg(xjprl, xjprlavg)
      call favg(wdot, wdotavg)
      call favg(fyp, fypavg)
      call favg(fz0, fz0avg)
      call favg(capr_fzeta, capr_fzeta_avg)
      call favg(capr2, capr2_avg)
      call favg(rhom1, rhom1avg)
      call favg(muhat, muhat_avg)
      call favg(nu_star, nu_star_avg)
      call favg(qsafety, qsafety_avg)
      call favg(pitch, pitch_avg)
      call favg(ipsi, ipsi_avg)
      call favg(pressi, pressiavg)
      call favg(psi_dim, psi_dim_avg)
      call favg(fpsi1, fpsi1_avg)
      call favg(ftheta1, ftheta1_avg)
      call favg(bdotf, bdotf_avg)
      call favg(gradprlb, gradprlb_avg)
      call favg(bmod2, bmod2_avg)

      dpdpsi(1) = 0.0
      do n = 2, nnoderho - 1
         dpdpsi(n) = (pressiavg(n+1) - pressiavg(n-1))
     &              / (psi_dim_avg(n+1) - psi_dim_avg(n-1))
      end do

*     --------------------------------------------
*     Integrate flux averaged quantities over rhon:
*     --------------------------------------------

      do is = 0, 6
         call rhograte(rhon, wdotavg_sp(:,is), 1, nnoderho,
     &      wdotavg_int_sp(:,is), nrhomax, dvol)
         call rhograte(rhon, redotjavg_sp(:,is), 1, nnoderho,
     &      redotjavg_int_sp(:,is), nrhomax, dvol)
      end do
      call rhograte(rhon, xjprlavg, 1, nnoderho, xjprl_int,
     &   nrhomax, darea)
      call rhograte(rhon, fypavg, 1, nnoderho, fyp_int,
     &   nrhomax, darea)
      call rhograte(rhon, fz0avg, 1, nnoderho, fz0_int,
     &   nrhomax, darea)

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

      do n = 1, nnoderho
         if (rhom1avg(n) .gt. 1.0e-15)then
            gamma_avg(n) = muhat_avg(n)
     &                   * bmod2_avg(n) / ipsi_avg(n)**2  !/rt)**2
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
!      ynk(1) = capr_fzeta_avg(1) / rt - rt * bdotf_avg(1) / ipsi_avg(1)
      ynk(1) = capr_fzeta_avg(1) - bdotf_avg(1) / ipsi_avg(1)

      do n = 2, nnoderho - 1
         ank(n) = rh(n-1) * beta_avg(n-1) * dh(n-1) / (rn(n) * dr**2)
         cnk(n) = rh(n)   * beta_avg(n+1) * dh(n)   / (rn(n) * dr**2)
         bnk(n) = - gamma_avg(n)
     &            - rh(n-1) * beta_avg(n) * dh(n-1) / (rn(n) * dr**2)
     &            - rh(n)   * beta_avg(n) * dh(n)   / (rn(n) * dr**2)
!         ynk(n) = capr_fzeta_avg(n) /rt - rt * bdotf_avg(n) /ipsi_avg(n)
         ynk(n) = capr_fzeta_avg(n) - bdotf_avg(n) /ipsi_avg(n)

      end do

      ank(nnoderho) = 0.0
      bnk(nnoderho) = 1.0
      cnk(nnoderho) = 0.0
      ynk(nnoderho) = 0.0

      call tridag(ank, bnk, cnk, ynk, xkhat, nnoderho)

      do n = 1, nnoderho
         kpsi_avg(n) = 0.0
         if (rhom1avg(n) .gt. 1.0e-10)then
            kpsi_avg(n) = xkhat(n) / (rhom1avg(n) * ipsi_avg(n) )
!/ rt)
         endif
      end do

      if (myid==0) then
         do iu = 1, 2
            u = out_units(iu)
            write(u, *)
            write(u, 76164)
            write(u, *)
            do n = 1, nnoderho - 1
               angle = atan2(pitch_avg(n), 1.0)
               angle = angle / pi * 180.0  !JCW some inf here
               write(u, 1312) n, rhon(n), pitch_avg(n), angle,
     &                        beta_avg(n), qsafety_avg(n), epsn(n)
            end do
         end do
      end if
76164 format(" ",5x,"   n  ",3x," rhon ",
     &             6x," pitch",4x,"angle(deg)",4x,"betaavg",6x,"qavg  ",
     &             6x,"epsn  ")

!JCW review flow calc.
*     --------------
*     Solve for Jhat
*     --------------
      an(1) = 0.0
      bn(1) = - 4.0 * dn(1) / dr**2
      cn(1) = - bn(1)
      yn(1) = - capr_fzeta_avg(1) ! / rt  !keep for tokamak, review JCW

      do n = 2, nnoderho - 1
         an(n) = rh(n-1) * dh(n-1) / (rn(n) * dr**2)
         cn(n) = rh(n) * dh(n)     / (rn(n) * dr**2)
         bn(n) = - an(n) - cn(n)
         yn(n) = - capr_fzeta_avg(n) ! / rt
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

            gpsi_avg(n) = (xjhat(n) - rhom1avg(n) * kpsi_avg(n) * b0)
     &         / (rhom1avg(n)  * (1. + 1.5 * epsn(n)**2)) !/rt

            !jcw not used ! term2 = rhom1avg(n) * kpsi_avg(n) * b0

            epsi_avg(n) = gpsi_avg(n)
c     &                 - fpsi1_avg(n)
c     &                 + 1. / (qi2 * xn2avg(n)) * dpdpsi(n)

         endif
      end do

      if (myid==0) then
         do iu = 1, 2
            write(out_units(iu), *)
            write(out_units(iu), *)  "        n    xjhat      yn"
            do n = 1, nnoderho
               if (rhom1avg(n) .gt. 1.0e-10)
     &            write(out_units(iu), 1312) n, xjhat(n), yn(n)
            end do
         end do
      end if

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
            epsi(i,j) = at_rho(epsi_avg, rho(i,j))
            dedpsi(i,j) = at_rho(dedpsi_avg, rho(i,j))
            jhat(i,j) = at_rho(xjhat, rho(i,j))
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

c            uzeta(i,j) = jhat(i,j) / rhom1(i,j)

            utheta(i,j) = kpsi(i,j) * bpol(i,j)

         end do
      end do

      call profend('omg_ExB', .true.)

 9945 continue

      call profstart('output')
      if (myid==0) then
         fedge = ptot_edge / ptot * 100.0
         fcore = ptot_core / ptot * 100.0

         f_wdot_edge = 0.0
         f_wdot_core = 0.0
         if (ptot_wdot >= eps100) then
            f_wdot_edge = wdot_edge / ptot_wdot * 100.0
            f_wdot_core = wdot_core / ptot_wdot * 100.0
         end if

         ntilda_e_max = maxval(ntilda_e_real)

         do iu = 1, 2
            u = out_units(iu)
            write(u, 1309) ptot
            write(u, 1110) pcrto2, pcito2
            write(u, *) "fraction absorbed in edge = ", fedge, " %"
            write(u, *) "fraction absorbed in core = ", fcore, " %"
            write(u, *) "wdot fraction in edge = ", f_wdot_edge, " %"
            write(u, *) "wdot fraction in core = ", f_wdot_core, " %"
            write(u, 1216) powtot
            write(u, 1217) xjtot
            write(u, *) "ntilda_e_max = ", ntilda_e_max, "m-3"
            write(u, 169)
            write(u, 1120) fxtot_ant, fxtot_plasma
            write(u, 1121) fytot_ant, fytot_plasma
            write(u, 1122) fztot_ant, fztot_plasma
            write(u, 1123) fz0tot
         end do
      endif

*     ---------------------------------------------
*     Calculate species fractions from Estar dot J:
*     ---------------------------------------------
      pcedotj_sp = pedotj_sp / pedotjt * 100.
      pcedotjt = sum(pcedotj_sp)

      pedotj_sp = pedotj_sp * twopi !* rt
      pedotjt = pedotjt * twopi !* rt

      i_ant = i_ant * twopi !* rt

      if (myid==0) then

         call power_table(out_units,
     &      'Species absorption from Estar dot J:',
     &      pedotj_sp, pcedotj_sp, pedotjt, pcedotjt)

         z_load = pedotjt / (i_ant**2)
         do iu = 1, 2
            u = out_units(iu)
            write(u, 169)
            write(u, 1148) i_ant
            write(u, 1149) z_load
         end do
 1148    format(3x, "                  antenna current = ",1e12.5,
     &      " Amps")
 1149    format(3x, "                  antenna loading = ",1e12.5,
     &      " Ohms")

c--      Calculate species fractions from Wdot:
         if (pt >= eps100) pct_sp(0:6) = p_sp(0:6) / pt * 100.
         pctt = sum(pct_sp(0:6))
         p_sp(0:6) = p_sp(0:6) * twopi !* rt
         pt  = pt  * twopi !* rt
         call power_table(out_units, 'Species absorption from Wdot:',
     &      p_sp(0:6), pct_sp(0:6), pt, pctt)

         z_load = pt / (i_ant**2)
         write(15, 169)
         write(15, 1149) z_load

         if (pt_ql >= eps100)
     &      pct_ql_sp(0:6) = p_ql_sp(0:6) / pt_ql * 100.
         pctt_ql = sum(pct_ql_sp(0:6))
         call power_table(out_units,
     &      'Species absorption from quasilinear Wdot:',
     &      p_ql_sp(0:6), pct_ql_sp(0:6), pt_ql, pctt_ql)

         z_load = pt_ql / (i_ant**2)
         write(15, 169)
         write(15, 1149) z_load

         write(38, 309) nmax, mmax
         call put_reals(38, zetai_table(1:nmax))
         call put_reals(38, dKdL_table(1:mmax))
         call put_reals(38, z0_table1(1:nmax, 1:mmax))
         call put_reals(38, z1_table1(1:nmax, 1:mmax))
         call put_reals(38, z2_table1(1:nmax, 1:mmax))

         write(38, 309) nnodex, nnodey, jmid, idiag, jdiag
         write(38, 310) psilim, prfin, omgrf
         call put_reals(38, x(1:nnodex))
         call put_reals(38, y(1:nnodey))
         call put_reals(38, capr(1:nnodex))
         call put_reals(38, xkphi(1:nnodex))

         write(130, 309) nnodex, nnodey, jmid
         write(130, 310) psilim
         call put_reals(130, capr(1:nnodex))
         call put_reals(130, y(1:nnodey))
         call put_reals(130, xkperp2_slow(1:nnodex, 1:nnodey))
         call put_reals(130, xkperp2_fast(1:nnodex, 1:nnodey))
         call put_reals(130, rho(1:nnodex, 1:nnodey))
         call put_reals(130, xkprl_a(1:nnodex, 1:nnodey))
         call put_reals(130, P_a(1:nnodex, 1:nnodey))

         call put_reals(38, rho(1:nnodex, 1:nnodey))
         call put_reals(38, theta(1:nnodex, 1:nnodey))

         call put_reals(38, xn_sp(1:nnodex, 1:nnodey, 0))
         do is = 0, 1
            call put_reals(38, xkt_sp(1:nnodex, 1:nnodey, is))
         end do

         call put_reals(38, xkperp_cold(1:nnodex, 1:nnodey))
         call put_reals(38, xkperp_cold2(1:nnodex, 1:nnodey))

         call put_reals(38, acold(1:nnodex, 1:nnodey))
         call put_reals(38, bcold(1:nnodex, 1:nnodey))
         call put_reals(38, ccold(1:nnodex, 1:nnodey))

         call put_reals(38, reomg1a(1:nnodex, 1:nnodey))
         call put_reals(38, reomg2a(1:nnodex, 1:nnodey))
         call put_reals(38, reomg3a(1:nnodex, 1:nnodey))

         call put_reals(38, reomglha(1:nnodex, 1:nnodey))

         call put_reals(38, real(xjx(1:nnodex, 1:nnodey)))
         call put_reals(38, real(xjy(1:nnodex, 1:nnodey)))
         call put_reals(38, real(xjz(1:nnodex, 1:nnodey)))

         call put_reals(38, ex(1:nnodex, 1:nnodey))
         call put_reals(38, ey(1:nnodex, 1:nnodey))
         call put_reals(38, ez(1:nnodex, 1:nnodey))

         do k = 1, 3
            call put_reals(38, xjp_sp(1:nnodex, 1:nnodey, k, 0))
         end do

         write(38, 309) nkx1, nkx2
         write(38, 309) nky1, nky2

         call put_reals(38, xkxsav(nkx1:nkx2))
         call put_reals(38, xkysav(nky1:nky2))

         call put_reals(38, ealphakmod(nkx1:nkx2, nky1:nky2))
         call put_reals(38, ebetakmod(nkx1:nkx2, nky1:nky2))
         call put_reals(38, ebkmod(nkx1:nkx2, nky1:nky2))

         do is = 0, 3
            call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, is))
         end do
         call put_reals(38, redotjt(1:nnodex, 1:nnodey))

         call put_reals(38, bmod(1:nnodex, 1:nnodey))
         call put_reals(38, qsafety(1:nnodex, 1:nnodey))

         call put_reals(38, ealpha(1:nnodex, 1:nnodey))
         call put_reals(38, ebeta(1:nnodex, 1:nnodey))
         call put_reals(38, eb(1:nnodex, 1:nnodey))

         !JCW btau is 1.0 bzeta is 0. for mirror
         call put_reals(38, btau(1:nnodex, 1:nnodey))
         call put_reals(38, bzeta(1:nnodex, 1:nnodey))

         call put_reals(38, spx(1:nnodex, 1:nnodey))
         call put_reals(38, spy(1:nnodex, 1:nnodey))
         call put_reals(38, spz(1:nnodex, 1:nnodey))

         call put_reals(38, ealphak(nkx1:nkx2, nky1:nky2))
         call put_reals(38, ebetak(nkx1:nkx2, nky1:nky2))
         call put_reals(38, ebk(nkx1:nkx2, nky1:nky2))

         do is = 0, 2
            call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, is))
         end do
         call put_reals(38, wdot(1:nnodex, 1:nnodey))

         call put_reals(38, divq(1:nnodex, 1:nnodey))
         call put_reals(38, capd(1:nnodex, nkx1:nkx2))
         call put_reals(38, xkb(1:nnodex, nkx1:nkx2))

         do n = nkx1, nkx2 !JCW magic numbers fix
            write(6, *) "n = ", n, "xkb(nxmx/2, n) = ", xkb(nxmx/2, n)
         end do

         write(38, 309) nnoderho
         call put_reals(38, rhon(1:nnoderho))
         call put_reals(38, gradprlb_avg(1:nnoderho))

         write(38, 309) mnodetheta
         call put_reals(38, thetam(1:mnodetheta))

         call put_reals(38, dvol(1:nnoderho))
         call put_reals(38, volume(1:nnoderho))

         call put_reals(38, xnavg_sp(1:nnoderho, 0))
         do is = 0, 2
            call put_reals(38, wdotavg_sp(1:nnoderho, is))
         end do
         call put_reals(38, vyavg(1:nnoderho))
         call put_reals(38, dvydrho(1:nnoderho))

         do is = 0, 3
            call put_reals(38, redotjavg_sp(1:nnoderho, is))
         end do
         call put_reals(38, redotjtavg(1:nnoderho))

         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 7))
         call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, 3))
         call put_reals(38, wdotavg_sp(1:nnoderho, 3))

         do is = 0, 3
            call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, is))
         end do
         call put_reals(38, fz0(1:nnodex, 1:nnodey))

         do is = 0, 3
            call put_reals(38, fz0avg_sp(1:nnoderho, is))
         end do
         call put_reals(38, fz0avg(1:nnoderho))

         call put_reals(38, xjprlavg(1:nnoderho))

         call put_reals(38, xjprl_int(1:nnoderho))
         call put_reals(38, fz0_int(1:nnoderho))

         call put_reals(38, xjhat(1:nnoderho))
         call put_reals(38, xkhat(1:nnoderho))

         call put_reals(38, gpsi_avg(1:nnoderho))
         call put_reals(38, gpsi(1:nnodex, 1:nnodey))

         call put_reals(38, kpsi_avg(1:nnoderho))
         call put_reals(38, kpsi(1:nnodex, 1:nnodey))

         call put_reals(38, muhat_avg(1:nnoderho))
         call put_reals(38, muhat(1:nnodex, 1:nnodey))

         call put_reals(38, nu_star_avg(1:nnoderho))
         call put_reals(38, nu_star(1:nnodex, 1:nnodey))

         call put_reals(38, ipsi_avg(1:nnoderho))
         call put_reals(38, ipsi(1:nnodex, 1:nnodey))

         call put_reals(38, omgexb(1:nnodex, 1:nnodey))
         call put_reals(38, uzeta(1:nnodex, 1:nnodey))
         call put_reals(38, utheta(1:nnodex, 1:nnodey))

         do is = 1, 3
            call put_reals(38, xnavg_sp(1:nnoderho, is))
         end do
         call put_reals(38, xnavg_sp(1:nnoderho, 7))
         do is = 0, 3
            call put_reals(38, xktavg_sp(1:nnoderho, is))
         end do

         call put_reals(38, redotjavg_sp(1:nnoderho, 7))

         call put_reals(38, bmod_mid(1:nnodex, 1:nnodey))
         call put_reals(38, bmod_midavg(1:nnoderho))

         call put_reals(38, capr_bpol_mid2(1:nnodex, 1:nnodey))
         call put_reals(38, capr_bpol_mid(1:nnoderho))

         do is = 4, 6
            call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, is))
         end do

         do is = 4, 6
            call put_reals(38, redotjavg_sp(1:nnoderho, is))
         end do

         do is = 4, 6
            call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, is))
         end do

         do is = 4, 6
            call put_reals(38, wdotavg_sp(1:nnoderho, is))
         end do

         do is = 4, 6
            call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, is))
         end do

         do is = 4, 6
            call put_reals(38, fz0avg_sp(1:nnoderho, is))
         end do

         do is = 4, 6
            call put_reals(38, xnavg_sp(1:nnoderho, is))
         end do

         do is = 4, 6
            call put_reals(38, xktavg_sp(1:nnoderho, is))
         end do

         do is = 0, 6
            call put_reals(38, wdotavg_int_sp(1:nnoderho, is))
         end do

         do is = 0, 6
            call put_reals(38, wdot_ql_int_sp(1:nnoderho, is))
         end do

         do is = 0, 6
            call put_reals(38, redotjavg_int_sp(1:nnoderho, is))
         end do

         write(59,309) nnodex, nnodey
         call put_reals(59, eb(1:nnodex, 1:nnodey))

         write(60,309) nnodex, nnodey
         call put_reals(60, ealpha(1:nnodex, 1:nnodey))

         write(51,309) nnodex, nnodey
         write(51,310) psilim
         call put_reals(51, rho(1:nnodex, 1:nnodey))

         write(69,309) nnodex, nnodey
         do is = 0, 3
            call put_reals(69, wdot_sp(1:nnodex, 1:nnodey, is))
         end do

!        -------------------------------
!        write edotj data to edotj.out
!        -------------------------------

         open(unit=39, file='out_edotj', status='unknown',
     &      form='formatted')
         rewind(39)

         write(39, 1314) nnodex, nnodey
         call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, 0))
         call put_reals(39, redotji(1:nnodex, 1:nnodey))

         do is = 1, 6
            call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, is))
         end do

         close (39)

!     -----------------------------------------------
!     Write file 46, "naoto_2d" for synthetic diagnostic
!     -----------------------------------------------
      open(unit=46, file='naoto_2d', status='unknown',
     &                                              form= 'formatted')
      write (46, 309) nnodex, nnodey, nphi
      call put_reals(46, capr(1:nnodex))
      call put_reals(46, y(1:nnodey))

      call put_reals(46, ealpha(1:nnodex, 1:nnodey))
      call put_reals(46, ebeta(1:nnodex, 1:nnodey))
      call put_reals(46, eb(1:nnodex, 1:nnodey))

      do k = 1, 3
         call put_reals(46, xjp_sp(1:nnodex, 1:nnodey, k, 0))
      end do

      call put_reals(46, xjpxe_lab(1:nnodex, 1:nnodey))
      call put_reals(46, xjpye_lab(1:nnodex, 1:nnodey))
      call put_reals(46, xjpze_lab(1:nnodex, 1:nnodey))

      call put_reals(46, ntilda_e(1:nnodex, 1:nnodey))

      close (46)

      endif

      call profend('output')

      call profstart('run_rf2x')

      nxdim = nxmx
      nydim = nymx

      call run_rf2x(nmodesx, nmodesy, rwleft, rwright,
     &   ytop, ybottom, myid, nxdim, nydim,
     &   rt, b0, rho,
     &   redotj_sp, redotji, xjprl, wdot_sp, rhomax)

      call profend('run_rf2x', .true.)

      call profstart('output')
      if (myid.eq.0) then

         do is = 0, 6
            call put_reals(38, wdot_ql_sp(1:nnoderho, is))
         end do

         call put_reals(38, dldbavg(1:nnoderho))

         call put_reals(38, bxwave(1:nnodex, 1:nnodey))
         call put_reals(38, bywave(1:nnodex, 1:nnodey))
         call put_reals(38, bzwave(1:nnodex, 1:nnodey))

         call put_reals(38, ntilda_e(1:nnodex, 1:nnodey))

         call put_reals(38, fpsi0(1:nnodex, 1:nnodey))
         call put_reals(38, ftheta0(1:nnodex, 1:nnodey))
         call put_reals(38, pressi(1:nnodex, 1:nnodey))
         call put_reals(38, dldb_tot12(1:nnodex, 1:nnodey))

         write (38, 309) ndist_sp(1), ndist_sp(2), ndist_sp(3)

         call put_reals(38, eplus_flux_plot(1:nnodex, 1:nnodey))

         call put_reals(38, eminus_flux_plot(1:nnodex, 1:nnodey))

         call put_reals(38, xkperp_flux_plot(1:nnodex, 1:nnodey))

         call put_reals(38, eplus_flux(1:nnoderho, 1:mnodetheta))

         call put_reals(38, eminus_flux(1:nnoderho, 1:mnodetheta))

         call put_reals(38, xkperp_flux(1:nnoderho, 1:mnodetheta))

         call put_reals(38, capr_flux(1:nnoderho, 1:mnodetheta))
         call put_reals(38, capz_flux(1:nnoderho, 1:mnodetheta))
         call put_reals(38, bmod_flux(1:nnoderho, 1:mnodetheta))

         call put_reals(38, durot(1:nnodex, 1:nnodey,2,2,3))
         call put_reals(38, durot(1:nnodex, 1:nnodey,3,3,4))
         call put_reals(38, gradprlb(1:nnodex, 1:nnodey))

         call put_reals(38, xkperp2_slow(1:nnodex, 1:nnodey))
         call put_reals(38, xkperp2_fast(1:nnodex, 1:nnodey))
         call put_reals(38, xkprl_a(1:nnodex, 1:nnodey))
         call put_reals(38, P_a(1:nnodex, 1:nnodey))

         close (38)

         close (130)

      end if

      call profend('output')

      call profstart('wait at barriers')

      call blacs_barrier(icontxt, 'All')

      call profend('wait at barriers')

#include "dump_results.inc"

      call profstart('output')
*     -------------------
*     write fpm (34) file
*     -------------------
      if (myid.eq.0) then

         if(nphi .eq. nphi1 .or. nt .eq. 1)then

            write(34,309) nmodesx, nmodesy
            write(34,310) rwleft, rwright, ytop, ybottom

            write(34,309) nnodex, nnodey
            call put_reals(34, capr(1:nnodex))
            call put_reals(34, y(1:nnodey))

            write(166, 309) nnodex, nnodey
            call put_reals(166, capr(1:nnodex))
            call put_reals(166, y(1:nnodey))
            write(166, 310) psilim
            call put_reals(166, rho(1:nnodex, 1:nnodey))

            write(166, 309) nphi_number
            write(166, 309) (nphi_array(n), n = 1, nphi_number)

            write(34,310) psilim, rt, b0
            call put_reals(34, rho(1:nnodex, 1:nnodey))
            call put_reals(34, xn_sp(1:nnodex, 1:nnodey, 0))

            call write_ql_grid(34, pack(vc_cgs_sp(1:2),
     &         ndist_sp(1:2) .eq. 1), UminPara, UmaxPara,
     &         rhon(1:nnoderho), uperp, upara)
         end if

         write(34,309) nphi

         call put_reals(34, ealpha(1:nnodex, 1:nnodey))
         call put_reals(34, ebeta(1:nnodex, 1:nnodey))
         call put_reals(34, eb(1:nnodex, 1:nnodey))

         call put_reals(166, eplus(1:nnodex, 1:nnodey))
         call put_reals(166, eminus(1:nnodex, 1:nnodey))
         call put_reals(166, eb(1:nnodex, 1:nnodey))

         call put_reals(166, ex(1:nnodex, 1:nnodey))
         call put_reals(166, ey(1:nnodex, 1:nnodey))
         call put_reals(166, ez(1:nnodex, 1:nnodey))

         call put_reals(166, bxwave(1:nnodex, 1:nnodey))
         call put_reals(166, bywave(1:nnodex, 1:nnodey))
         call put_reals(166, bzwave(1:nnodex, 1:nnodey))

         call put_reals(166, xjpx(1:nnodex, 1:nnodey))
         call put_reals(166, xjpy(1:nnodex, 1:nnodey))
         call put_reals(166, xjpz(1:nnodex, 1:nnodey))

         call put_reals(34, xjpx(1:nnodex, 1:nnodey))
         call put_reals(34, xjpy(1:nnodex, 1:nnodey))
         call put_reals(34, xjpz(1:nnodex, 1:nnodey))

         call put_reals(34, real(xjx(1:nnodex, 1:nnodey)))
         call put_reals(34, real(xjy(1:nnodex, 1:nnodey)))
         call put_reals(34, real(xjz(1:nnodex, 1:nnodey)))

         call put_reals(34, xjpxe_lab(1:nnodex, 1:nnodey))
         call put_reals(34, xjpye_lab(1:nnodex, 1:nnodey))
         call put_reals(34, xjpze_lab(1:nnodex, 1:nnodey))

         call put_reals(34, bxwave(1:nnodex, 1:nnodey))
         call put_reals(34, bywave(1:nnodex, 1:nnodey))
         call put_reals(34, bzwave(1:nnodex, 1:nnodey))

         call put_reals(34, ex(1:nnodex, 1:nnodey))
         call put_reals(34, ey(1:nnodex, 1:nnodey))
         call put_reals(34, ez(1:nnodex, 1:nnodey))

         call put_reals(34, ntilda_e(1:nnodex, 1:nnodey))

         write(34,310) ptot, pcrto2, pcito2, xjtot, spa_fast

         write(34, 309) nnoderho
         call put_reals(34, rhon(1:nnoderho))

         do is = 0, 6
            call put_reals(34, redotjavg_sp(1:nnoderho, is))
         end do

         do is = 0, 6
            call put_reals(34, wdotavg_sp(1:nnoderho, is))
         end do

         do is = 0, 5
            call put_reals(34, wdot_ql_sp(1:nnoderho, is))
         end do

         call put_reals(34, xjprlavg(1:nnoderho))

         do is = 1, 2
            if (ndist_sp(is) .eq. 1)
     &         call write_ql(34, ql(is)%c, xm_sp(is))
         end do

         write(6,*) "finished writing fpm; starting plots"

      end if

      call profend('output')

      call profstart('cleanup')
!     -----------------
!     deallocate arrays
!     -----------------

      deallocate(UPERP, UPARA, VPERP, VPARA, UPERP_work, UPARA_work,
     &   dfduper, dfdupar, fperp, df_cql_uprp_sp, df_cql_uprl_sp)
      do is = 0, 6
         if (allocated(ql(is)%c)) deallocate(ql(is)%c)
      end do

      call profend('cleanup')

 9002 continue

      call profstart('wait at barriers')
      call blacs_barrier(icontxt, 'All')

      call profend('wait at barriers')

      call profstart('plots')
!     -----------------------
!     do plotting with pgplot
!     -----------------------
      if (myid.eq.0) then

         call profstart('fieldws')
         call fieldws( REAL(dfquotient, real32),REAL(rmin_zoom, real32),
     &                 REAL(rmax_zoom, real32) )

         call profend('fieldws')
         call profstart('disp_ono')
         call disp_ono( REAL(yplot, real32) )
         call profend('disp_ono')

      end if
      call profend('plots', .true.)

c      write(6,*) "finished plots; starting deallocation"
      call profstart('wait at barriers')
      call blacs_barrier(icontxt, 'All')
      call profend('wait at barriers')
      call profstart('cleanup')

  310 format(1p,6e12.4)
 8310 format(1p,6e14.6)
  309 format(10i10)
  311 format(1p,10e12.4)
 1312 format(i10, 1p,10e12.4)
 1314 format (2i10, 1p,11e12.4)
 1009 format(3x,"        frequency  = ",1p,e12.4," hertz ")
 1012 format(3x,"             omgrf = ",1p,e12.4," hertz ")
 1321 format(3x,"         vph / vth = ",1p,e12.4,"       ")
 1322 format(3x,"               vph = ",1p,e12.4,"       ")
 1323 format(3x,"               vth = ",1p,e12.4,"       ")
 1714 format(3x,"               xk0 = ",1p,e12.4," m-1   ")
 1021 format(3x,"          npar(R0) = ",1p,e12.4,"       ")
 1022 format(3x,"     npar(antenna) = ",1p,e12.4,"       ")
 1812 format(3x,"                rt = ",1p,e12.4," m     ")
 1882 format(3x,"           rt_init = ",1p,e12.4," m     ")
 1822 format(3x,"            aplasm = ",1p,e12.4," m     ")
 1823 format(3x,"              rant = ",1p,e12.4," m     ")
 1809 format(3x,"                b0 = ",1p,e12.4," T     ")
 1889 format(3x,"           b0_init = ",1p,e12.4," T     ")
 1813 format(3x,"              xn10 = ",1p,e12.4," m-3   ")
 6813 format(3x,"              xne0 = ",1p,e12.4," m-3   ")
 1814 format(3x,"              xn20 = ",1p,e12.4," m-3   ")
 1834 format(3x,"              xn30 = ",1p,e12.4," m-3   ")

 1815 format(3x,"               te0 = ",1p,e12.4," eV    ")
 1821 format(3x,"               ti0 = ",1p,e12.4," eV    ")
 1016 format(3x," xnue/omgrf ad hoc = ",1p,e12.4,"       ")
 1017 format(3x," xnu1/omgrf ad hoc = ",1p,e12.4,"       ")
 1018 format(3x," xnu2/omgrf ad hoc = ",1p,e12.4,"       ")
 1013 format(3x,"              nphi = ",i12,"       ")

 7113 format(3x,"             nwdot = ",i12,"       ")

 7014 format(3x,"              lmax = ",i12,"       ")
17014 format(3x,"             lmaxe = ",i12,"       ")
 7015 format(3x,"           ibessel = ",i12,"       ")
 7115 format(3x,"             nzfun = ",i12,"       ")
 7217 format(3x,"             qavg0 = ",1p,e12.4,"       ")
 1020 format(3x,"            nnodex = ",i12, "       "/
     &       3x,"            nnodey = ",i12, "       ")

71160 format(3x,"        xnue / omg = ",1p,e12.4,"       ")
71161 format(3x,"        xnui / omg = ",1p,e12.4,"       ")

 1309 format(3x,
     &   "             total power absorbed = ",1p,e12.4," watts/m ")

 1110 format(
     &   3x,"               real power emitted = ",1p,e12.4," watts/m "/
     &   3x,"          imaginary power emitted = ",1p,e12.4," watts/m ")
 1216 format(3x,'total RF power = ',1p,e12.4,' Watts')
 1217 format(3x,'total driven current = ',1p,e12.4,' Amps')

 1120 format(3x,'total x force on antenna = ',1p,e12.4,' Nt/m'/
     &       3x,'total x force on  plasma = ',1p,e12.4,' Nt/m'/)

 1121 format(3x,'total y force on antenna = ',1p,e12.4,' Nt/m'/
     &       3x,'total y force on  plasma = ',1p,e12.4,' Nt/m'/)

 1122 format(3x,'total z force on antenna = ',1p,e12.4,' Nt/m'/
     &       3x,'total z force on  plasma = ',1p,e12.4,' Nt/m'/)

 1123 format(3x,'total toroidal force on plasma = ',1p,e12.4,' Nt/m'/)

 1218 format(3x,'pscale = ',1p,e12.4,' ')
  169 format(" ")

 2163 format(i5, 1p,11e12.3)

  164 format(1x ,1x," i  ",  3x," R(x) ",
     &           6x,"  x   ",6x," btau ",6x," bmod ",6x,"re om1",
     &           6x,"re om2",6x,"re om3",6x,"re omgpi",4x,"re omglh",
     &           4x," xne  ",6x," Acold")

  920 format ("0")
 9164 format(" ",1x," j  ",  3x," R(x) ",
     &           6x,"  y   ",6x," btau ",6x," bmod ",6x,"re om1",
     &           6x,"re om2",6x,"re om3",6x,"re omgpi",4x,"re omglh",
     &           4x," xne  ",6x," Acold")

      call profend('cleanup')
      call profstart('wait at barriers')
      call blacs_barrier(icontxt, 'All')
      call profend('wait at barriers')
      call profstart('cleanup')

      if (myid.eq.0) then

         close(29)
         close(30)

         close(59)
         close(60)
         close(51)
         close(69)

         close(28)

         close(40)
         close(41)
         close(42)
         close(43)
         close(44)

      endif

      call profend('cleanup')

      end do nsum_loop

!     -----------------------
!     End of loop over nphis
!     -----------------------

 9001 continue

      ! cleanup and shutdown

      call profstart('cleanup')
      deallocate (xx, yy)

      deallocate(urot, durot, spx, spy, spz,
     &   bmod2, rhom1, bxn, byn, bzn,
     &   pressi, muhat, nu_star, ipsi, gradprlb, zeff, rho_pol2d,
     &   psi_pol2d, drhodr, drhodz, dthedr, dthedz, reomg1a, reomg2a,
     &   reomg3a, xjx, xjy, xjz)

      deallocate (kappa_hatx, kappa_haty, kappa_hatz, rc,
     &   bhatx, bhaty, bhatz)

      deallocate ( acold, bcold, ccold,
     &   xkperp_cold, xkperp_cold2, ex, ey, ez, bxwave, bywave, bzwave,
     &   eplus_flux_plot, eminus_flux_plot, xkperp_flux_plot,
     &   ealpha, ebeta, eb, eplus, eminus,
     &   rho_ant, rho_pla, ntilda_e,
     &   xb, xc, xd )

      deallocate(wdot, fyp, bdotf, capr_fzeta, capr2, uzeta, utheta,
     &   gpsi, omgexb, jhat, kpsi, epsi, fx0, fy0, fz0, fpsi0, fpsi1,
     &   ftheta0, ftheta1, redotj, pcre, pcim, fx_ant, fy_ant, fz_ant,
     &   fx_pla, fy_pla, fz_pla, xjprl, redotjt, redotji, redotj_ehst,
     &   divq)
      deallocate(redotj_sp, wdot_sp, fyp_sp, fx0_sp, fy0_sp, fz0_sp,
     &   fpol0_sp, fprl0_sp, fpol1_sp, dfpol1_sp)

      deallocate(psi, rho, theta, rhohatx, rhohaty, theta0, psi_dim, bx,
     &   by, bz, btau, bzeta, dxdth, dzdth, xntau, bmod, bpol,
     &   capr_bpol, xiota, qsafety, bmod_mid, capr_bpol_mid2, rho_tor2d,
     &   psi_tor2d, omglh, reomglha)
      deallocate(xkt_sp, xn_sp, omgc_sp, omgp2_sp)

      deallocate(xjp_sp)

      deallocate(xjpx_ehst, xjpy_ehst, xjpz_ehst, xjpx, xjpy, xjpz,
     &   xjpx_lab, xjpy_lab, xjpz_lab, pc)

      deallocate (xjpxe_lab, xjpye_lab, xjpze_lab)

      deallocate ( ealphakmod )
      deallocate ( ebetakmod )
      deallocate ( ebkmod )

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

      if (myid==0) then
         close (963)
         close (34)
         close (166)
      endif

      close (63)

      call profend('cleanup')

      if(myid==0 .and. nphi_number .gt. 1)then
         call profstart('sum over toroidal modes')

         call aorsa2dSum

         call profend('sum over toroidal modes', .true.)

      end if

      call profstat

      if (myid==0 .and. .not. plot_only) then
         close (15)
      endif

!stderr, cannot close      close(6)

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
      do k = 2, 7
         rest = rest - z_sp(k) * xn_sp(i,j,k)
      end do
      xn_sp(i,j,1) = rest / z_sp(1)
      end subroutine neutralize

*     ------------------------------------------------------------------
*     Print an input profile to standard output and out15
*     ------------------------------------------------------------------
      subroutine print_profile(name, f)
      character(*), intent(in) :: name
      real, intent(in) :: f(:)
      integer :: k

      do k = 1, 2
         write(out_units(k), *) name//" = "
         write(out_units(k), '(1p,6e12.3)') f
         write(out_units(k), *)
      end do
      end subroutine print_profile

*     ------------------------------------------------------------------
*     Print field, omega / omega_c of ions 1 to 3 and density at (i, j)
*     ------------------------------------------------------------------
      subroutine print_plasma(n, xy)
      integer, intent(in) :: n
      real, intent(in) :: xy
      integer :: k

      do k = 1, 2
         write(out_units(k), 2163) n, capr(i), xy, btau(i,j),
     &      bmod(i,j), omgrf / omgc_sp(i,j,1:3), sqrt(omgp2_sp(i,j,1)),
     &      reomglha(i,j), xn_sp(i,j,0), re_acold
      end do
 2163 format(i5, 1p,11e12.3)
      end subroutine print_plasma

*     ------------------------------------------------------------------
*     Component k (x, y, phi) of a vector given along alpha, beta and b
*     ------------------------------------------------------------------
      complex function to_lab(i, j, k, a, b, c)
      integer, intent(in) :: i, j, k
      complex, intent(in) :: a, b, c

      to_lab = urot(i,j,1,k) * a + urot(i,j,2,k) * b + urot(i,j,3,k) * c
      end function to_lab

*     ------------------------------------------------------------------
*     Print name and value to standard output and out15
*     ------------------------------------------------------------------
      subroutine echo(name, v)
      character(*), intent(in) :: name
      real, intent(in) :: v

      write(6, *) name//" = ", v
      write(15, *) name//" = ", v
      end subroutine echo


*     ------------------------------------------------------------------
*     Print a field along the lines i = idiag and j = jdiag
*     ------------------------------------------------------------------
      subroutine print_field(frame, name1, name2, name3, f1, f2, f3)
      character(*), intent(in) :: frame, name1, name2, name3
      complex, intent(in), dimension(nxmx, nymx) :: f1, f2, f3
      integer :: i, j, iu, u, line

      do iu = 1, 2
         u = out_units(iu)
         do line = 1, 2
            write(u, '("1")')
            write(u, '(3x, a)') 'rf electric field in '//frame//' frame'
            write(u, 940) 're '//name1, 'im '//name1, 're '//name2,
     &         'im '//name2, 're '//name3, 'im '//name3
            do i = 1, nnodex
               do j = 1, nnodey
                  if (line .eq. 1 .and. i .eq. idiag .or.
     &                line .eq. 2 .and. j .eq. jdiag) write(u, 900)
     &               i, j, capr(i), y(j), f1(i,j), f2(i,j), f3(i,j)
               end do
            end do
         end do
      end do
  900 format(i5, i5, 1p,9e12.3)
  940 format("    i    j", 7x, "R(i)", 8x, "Z(j)", 1x, 6(4x, a8))
      end subroutine print_field


*     ------------------------------------------------------------------
*     Field in real space from the modes fk that are close to the slow or
*     fast wave (root), and with ono = 1 the dispersion of one mode
*     ------------------------------------------------------------------
      subroutine filtered_field(fk, f, ono)
      complex, intent(in) :: fk(nkdim1:nkdim2, mkdim1:mkdim2)
      complex, intent(inout) :: f(nxmx, nymx)
      integer, intent(in) :: ono

      call sftinv_filter(root, xprime, yprime, xkxsav, xkysav,
     &   f, fk, nxmx, nymx, nkdim1, nkdim2, mkdim1, mkdim2,
     &   nnodex, nnodey, nkx1, nkx2, nky1, nky2, xx, yy,
     &   myid, nproc, icontxt, urot,
     &   z_sp(1), xkt_sp(:,:,0), xkt_sp(:,:,1), xm_sp(1), omgrf,
     &   omgc_sp(:,:,1), omgc_sp(:,:,0), xkphi,
     &   omgp2_sp(:,:,0), omgp2_sp(:,:,1), xme, upshift, nphi, rt, ono,
     &   capr, y, jmid,
     &   n_ono, m_ono, xkperp2_slow, xkperp2_fast, xkprl_a, P_a,
     &   xk_cutoff)
      end subroutine filtered_field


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
     &   nzeta, dldbavg, upshift, xk_cutoff, akprl_min, use_new_wdot)
      call profend('QL '//sp_name(is), .true.)
      end subroutine ql_species

*     ------------------------------------------------------------------
*     Emitted and absorbed power, as sums over the grid points (total uses
*     other weights in the first column). E*.J of the species, plus the
*     artificial terms of symmetric_op = 1, should be the emitted power;
*     wdot has the resonant particles only.
*     ------------------------------------------------------------------
      subroutine power_balance
      integer :: i, is, iu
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
            if (is .lt. 7) pw(is) = pw(is)
     &         + capr(i) * sum(wdot_sp(i, 1:nnodey, is))
         end do
      end do
      epoint(:, 1) = cmplx(points(real(ealpha)), points(aimag(ealpha)))
      epoint(:, 2) = cmplx(points(real(ebeta)), points(aimag(ebeta)))
      epoint(:, 3) = cmplx(points(real(eb)), points(aimag(eb)))
      pa = wave_artificial(epoint)
      if (myid .ne. 0 .or. pe .eq. 0.0) return
      do iu = 1, 2
         write (out_units(iu), 2101) pe * twopi * dx * dy,
     &      (pj(is) / pe * 100.0, pw(is) / pe * 100.0, is = 0, 6),
     &      sum(pj) / pe * 100.0, sum(pw) / pe * 100.0,
     &      pa / pe * 100.0, (sum(pj) + pa) / pe * 100.0
         if (sym_grad) write (out_units(iu), 2102)
      end do
 2101 format(/'Power balance before scaling to prfin. Emitted: ',
     &   1p, e13.5, ' W'/'in % of it:     E*.J     wdot (resonant)'/
     &   0p, 'electrons', 2f11.4/ 6('ion      ', 2f11.4/),
     &   'sum      ', 2f11.4/'artificial', f10.4/
     &   'E*.J + artificial', f11.6/)
 2102 format('Warning: wdot and the quasilinear coefficients do not ',
     &   'contain the gradients of B'/'that are in the matrix and in ',
     &   'E*.J. Use nzfun = 0 where they have to agree.'/)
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
*     Flux surface average on the mesh rhon
*     ------------------------------------------------------------------
      subroutine favg(f, avg)
      real, intent(in) :: f(nxmx, nymx)
      real, intent(out) :: avg(nrhomax)

      call fluxavg(f, avg, rho, nxmx, nymx, nrhomax, nnodex, nnodey,
     &   nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      end subroutine favg

*     ==================================================================
*     Integral of f * R over the cross-section, or over the cells whose
*     lower left corner is in the region
*     ==================================================================
      real function total(f, region)
      real, intent(in) :: f(nxmx, nymx)
      logical, intent(in), optional :: region(nxmx, nymx)
      integer :: i, j
      real :: dx, dy
      total = 0.0
      do i = 1, nnodex - 1
         dx = x(i+1) - x(i)
         do j = 1, nnodey - 1
            dy = y(j+1) - y(j)
            if (present(region)) then
               if (.not. region(i,j)) cycle
            end if
            total = total + dx * dy* (capr(i)   * f(i, j)
     &                              + capr(i+1) * f(i+1, j)
     &                              + capr(i)   * f(i, j+1)
     &                              + capr(i+1) * f(i+1, j+1) ) / 4.0
         end do
      end do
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
      integer :: n, m, nc, mc, iu, unit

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

      nc = nnodex / 2
      mc = nnodey / 2
      do iu = 1, 2
         unit = merge(15, 6, iu == 1)
         write(unit, 910)
         write(unit, 930) name
         write(unit, 920)
         write(unit, 940)
         write(unit, 920)
         write(unit, 900) idiag, jdiag, xprime(idiag), yprime(jdiag),
     &      term1 + term2 + term3, rhs
         write(unit, 901) term1, term2, term3
         write(unit, 901) ealphak(nc,mc), ebetak(nc,mc), ebk(nc,mc)
         write(unit, 901) a1(nc,mc), a2(nc,mc), a3(nc,mc)
      end do
  900 format(i5, i5, 1p9e12.3)
  901 format(10x, 1p9e12.3)
  910 format ("1")
  920 format ("0")
  930 format(3x, " ", a, " diagnostics")
  940 format(" ", "   i", "    j", 4x, " x(i) ", 6x, " y(j) ",
     &                    6x,  "re lhs", 6x, "im lhs", 6x,
     &                         "re rhs", 6x, "im rhs")
      end subroutine check_row

*     ==================================================================
*     CQL3D distribution of ion species isp: f and its derivatives in
*     u_perp and u_par on every flux surface, from the netCDF file.
*     Rank 0 converts it to text, which all ranks read.
*     ==================================================================
      subroutine read_distribution(is)
      integer, intent(in) :: is
      real, allocatable :: fdist(:,:,:)
      character(*), parameter :: cqlfile(2) = [character(12) ::
     &   'cql3d.out', 'cql3d_f2.out']

      if (myid == 0) call cql3d_setup(is, merge(netcdf_file1,
     &   netcdf_file2, is .eq. 1), nuper, nupar, xm_sp(is),
     &   enorm_factor, vc_mks_cql3d_sp(is))
      vc_cgs_cql3d_sp(is) = vc_mks_cql3d_sp(is) * 100.
      call blacs_barrier(icontxt, 'All')

      call get_open(trim(cqlfile(is)))
      call get_integers(nuper)
      call get_integers(nupar)
      call get_integers(n_psi)
      call get_reals(vc_mks_sp(is), digits=10)
      call get_reals(UminPara, UmaxPara, digits=10)
      call get_reals(rho_a(1:n_psi), 10)
      call get_reals(uperp(1:nuper), 10)
      call get_reals(upara(1:nupar), 10)
*     the distribution itself is not used
      allocate(fdist(nuper, nupar, n_psi))
      call get_reals(fdist, 10)
      deallocate(fdist)
      call get_reals(df_cql_uprp_sp(1:nuper, 1:nupar, 1:n_psi, is), 10)
      call get_reals(df_cql_uprl_sp(1:nuper, 1:nupar, 1:n_psi, is), 10)
      call get_close
      call blacs_barrier(icontxt, 'All')
      end subroutine read_distribution

*     ==================================================================
*     Data of the conductivity kernels: geometry, species, Z table
*     ==================================================================
      subroutine setup_waves
      real :: nue(nxmx, nymx), nued(nxmx, nymx)
      logical :: in_plasma, table, oldi, fastd
      integer :: i, j, is

      if (nboundary .ne. 0 .and. nboundary .ne. 1)
     &   stop 'nboundary has to be 0 or 1'

*     orbits (z2_electron = 2) at all points
      psiorb = psilim * 10.0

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
            call wave_point(i, j, urot(i,j,:,:), durot(i,j,:,:,:),
     &         capr(i), xkphi(i), gradprlb(i,j) / bmod(i,j),
     &         (urot(i,j,3,1) * dbdx + urot(i,j,3,2) * dbdy)
     &         / bmod(i,j), b_grad_b(i, j), in_plasma,
     &         .not. e_is_zero(i, j))
         end do
      end do

*     collisions of electrons: only outside of the last closed flux
*     surface in a tokamak
      nue = xnuomea
      nued = merge(xnuomea, 0.0, rho .gt. 1.0)
      if (eqtype .ne. 'mirror' .and. isigma .ne. 0) nue = nued

      table = use_new_z2 .and. (nzfun .eq. 1 .or. sym_grad)
      if (table) call wave_table(nmax, mmax, zetai_table, dKdL_table,
     &   ntable, z0_table1, z1_table1, z2_table1)

*     options that only the old routines have
      oldi = isigma .eq. 1 .and. (nzfun .gt. 1 .or. odd_order .ne. 0)

*     Distributions from CQL3D have their own kernel. It is not used
*     together with old routines, which pass k_par on (see old_sigma)
      fastd = .not. (oldi .or. use_fourier_z2)
     &   .and. eta_sp(7) < eps100
      if (fastd) fastd = dist_can_do(nupar, nkperp, upara)

      call wave_species(0, lmaxe, xme, qe, points(xkt_sp(:,:,0)),
     &   points(omgc_sp(:,:,0)), points(omgp2_sp(:,:,0)), points(nue),
     &   points(nued),
     &   table, oldi .or. isigma .eq. 1 .and. (use_fourier_z2 .or.
     &   ndist_sp(0) .ne. 0 .and. .not. fastd), ndist_sp(0) .ne. 0)
      if (fastd .and. ndist_sp(0) .ne. 0 .and. isigma .eq. 1)
     &   call distribution(0)
      do is = 1, 6
*        ion 1 is always there
         if (is .gt. 1 .and. eta_sp(is) < eps100) cycle
         call wave_species(is, lmax, xm_sp(is), q_sp(is),
     &      points(xkt_sp(:,:,is)), points(omgc_sp(:,:,is)),
     &      points(omgp2_sp(:,:,is)), points(xnuomia), points(xnuomia),
     &      .false., oldi .or. isigma .eq. 1 .and. ndist_sp(is) .ne. 0
     &      .and. .not. fastd,
     &      isigma .eq. 1 .and. ndist_sp(is) .ne. 0)
         if (fastd .and. ndist_sp(is) .ne. 0 .and. isigma .eq. 1)
     &      call distribution(is)
      end do
*     slowing-down ions have the temperature of ion 1
      if (eta_sp(7) >= eps100) call wave_species(7, lmax, xm_sp(7),
     &   q_sp(7), points(xkt_sp(:,:,1)), points(omgc_sp(:,:,7)),
     &   points(omgp2_sp(:,:,7)), points(xnuomia), points(xnuomia),
     &   .false., .true., .false.)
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
      complex, allocatable :: d(:, :, :), sg(:, :)
      integer, allocatable :: ks(:)
      integer :: i, j, k, ip, n, m

*     all locals here are SAVEd (-fno-automatic)
      if (allocated(d)) deallocate(dr, di, d)
      allocate(dr(nmodes, 3, 3), di(nmodes, 3, 3), d(nmodes, 3, 3))
      ip = (idiag - 1) * nnodey + jdiag
      if (psi(idiag, jdiag) .le. psilim .or. nboundary .eq. 0) then
         call old_or_none(ip, nmodes, all_modes, sg)
         call wave_operator(ip, nmodes, all_modes, sg, dr, di)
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
         call old_or_none(ip, size(ks), ks, sg)
         call wave_operator(ip, size(ks), ks, sg, dr, di)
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
      complex, allocatable :: cur(:, :, :), ntil(:), sg(:, :)
      real :: kz(nmodes)
      integer, allocatable :: ips(:)
      integer :: i, j, k, ip, is, ierr
      real :: c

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

      if (any(old)) then
         call profstart('currents with old routines')
         allocate(sg(nmodes, 9))
         do is = 0, nspecies
            if (.not. old(is)) cycle
            do k = 1, size(ips)
               call old_sigma(is, ips(k), nmodes, all_modes, .true.,
     &                        kz, sg)
               call wave_add_current(ips(k), emode, sg,
     &                               cur(1, ips(k), is))
            end do
         end do
         call profend('currents with old routines')
      end if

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
            c = 0.0
            if (psi(i,j) .le. psilim .or. nboundary .eq. 0)
     &         c = ehst_efficiency(i, j)
            xjpx_ehst(i,j) = xjp_sp(i,j, 1, 0) * c
            xjpy_ehst(i,j) = xjp_sp(i,j, 2, 0) * c
            xjpz_ehst(i,j) = xjp_sp(i,j, 3, 0) * c
            ntilda_e(i,j) = ntil(ip)
         end do
      end do

*     density fluctuation with an option that only delta_ has
      if (old(0))
     & call old_ntilda
      deallocate(cur, ntil)
      if (allocated(sg)) deallocate(sg)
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
      a = sqrt(x(i)**2 + y(j)**2)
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

*     ==================================================================
*     Matrix in Fourier space, scaled, with the source and the solution,
*     as text files (write_for_azzam, one process only)
*     ==================================================================
      subroutine write_full_matrix
      complex, allocatable :: a(:, :), rhs(:), sol(:), res(:), sg(:, :)
      real, allocatable, dimension(:, :, :) :: dr, di
      complex :: ph
      real :: scale
      integer :: i, j, k, c, x, n, ip, ir, ic(nmodes)

      n = 3 * nmodes
      allocate(a(n, n), rhs(n), sol(n), dr(nmodes, 3, 3),
     &         di(nmodes, 3, 3))
      ic = (mode_n - nkx1) * 3 * nmodesy + (mode_m - nky1) * 3
      a = 0.0
      do i = 1, nnodex
         do j = 1, nnodey
            ip = (i-1) * nnodey + j
            if (e_is_zero(i, j)) then
               dr = 0.0
               di = 0.0
               do c = 1, 3
                  dr(:, c, c) = 1.0
               end do
            else
               call old_or_none(ip, nmodes, all_modes, sg)
               call wave_operator(ip, nmodes, all_modes, sg, dr, di)
            end if
            do x = 1, 3
               ir = 3 * (ip-1) + x
               do c = 1, 3
                  do k = 1, nmodes
                     ph = xx(mode_n(k), i) * yy(mode_m(k), j)
                     a(ir, ic(k) + c) = cmplx(dr(k,c,x), di(k,c,x)) * ph
                     sol(ic(k) + c) = emode(k, c)
                  end do
               end do
               scale = 1.0 / sqrt(sum(abs(a(ir, :))**2))
               rhs(ir) = esrc(ip, x) * scale
               a(ir, :) = a(ir, :) * scale
            end do
         end do
      end do
      res = matmul(a, sol) - rhs
      write(6, *) 'full matrix: residual = ',
     &   sqrt(sum(abs(res)**2)), ', source = ', sqrt(sum(abs(rhs)**2))

      write(rowfmt,'(A,i10,A)') '(',n,
     &   '(1X,"(",e18.10,",",e18.10,")"))'
      open(unit=12, file="p_mat_for_azzam.txt",
     &     action="write", status="replace", recl=(40*n+10))
      write(12,'(i6)') n
      do i = 1, n
         write(12, fmt=rowfmt) a(i, :)
      end do
      close(unit=12)
      call write_vector("p_brhs_for_azzam.txt", rhs)
      call write_vector("p_solution_for_azzam.txt", sol)
      call write_vector("p_solution2_for_azzam.txt", sol)
      deallocate(a, rhs, sol, dr, di)
      end subroutine write_full_matrix

      subroutine write_vector(name, v)
      character(*), intent(in) :: name
      complex, intent(in) :: v(:)
      open(unit=12, file=name, action="write", status="replace",
     &     recl=40)
      write(12,'(i6)') size(v)
      write(12,'(1X,"(",e18.10,",",e18.10,")")') v
      close(unit=12)
      end subroutine write_vector

*     ==================================================================
*     Conductivity from the old routines, one mode at a time, for the
*     options that sigma_kernel.f90 does not have
*     ==================================================================

*     sum over the species that need them, or size zero if there are none
      subroutine old_or_none(ip, nk, ks, sg)
      integer, intent(in) :: ip, nk, ks(nk)
      complex, allocatable, intent(out) :: sg(:, :)
      if (any(old)) then
         allocate(sg(nk, 9))
         call old_species(ip, nk, ks, sg)
      else
         allocate(sg(0, 0))
      end if
      end subroutine old_or_none

      subroutine old_species(ip, nk, ks, sg)
      integer, intent(in) :: ip, nk, ks(nk)
      complex, intent(out) :: sg(nk, 9)
      complex :: s1(nk, 9)
      real :: kz(nk)
      integer :: is
      sg = 0.0
      do is = 0, nspecies
         if (.not. old(is)) cycle
*        the cold plasma model has no slowing-down ions
         if (isigma .eq. 0) cycle
         call old_sigma(is, ip, nk, ks, .false., kz, s1)
         sg = sg + s1
      end do
      end subroutine old_species

*     sigma of species is for the modes ks at grid point ip
*     kz: k_par that is left by species is. (sic) In the matrix, but not in
*     the currents, the next old species starts from it (see wave_operator)
      subroutine old_sigma(is, ip, nk, ks, for_current, kz, sg)
      integer, intent(in) :: is, ip, nk, ks(nk)
      logical, intent(in) :: for_current
      real, intent(inout) :: kz(nk)
      complex, intent(out) :: sg(nk, 9)
      complex :: s(3,3), sige3_new
      real :: xkalp, xkbet, xkprl, xkperp, dKdL_giv
      integer :: i, j, k, n, m, nde
      logical :: along_b

      i = (ip-1) / nnodey + 1
      j = mod(ip-1, nnodey) + 1
      xnuome = xnuomea(i,j)
      xnuomi = xnuomia(i,j)
*     the current of electrons is always that of a Maxwellian
      nde = ndist_sp(0)
      if (for_current) nde = 0

*     z2_electron = 2: s(3,3) of the electrons from an expansion along the
*     field line
      along_b = is .eq. 0 .and. use_fourier_z2 .and.
     &          psi(i,j) .lt. psiorb
      if (along_b .and. (psi(i,j) .le. psilim .and. nboundary .eq. 1
     &    .or. nboundary .eq. 0)) call trace_field_line(i, j)

      do k = 1, nk
         n = mode_n(ks(k))
         m = mode_m(ks(k))
         call local_wave_vector(urot(i,j,:,:), xkxsav(n), xkysav(m),
     &      xkphi(i), upshift, xk_cutoff, kperp_max,
     &      xkalp, xkbet, xkprl, xkperp)
         if (.not. for_current .and. is .gt. 0) then
            if (any(old(0:is-1))) xkprl = kz(k)
         end if

         s = 0.0
         if (is .eq. 0) then
            dKdL_giv = dKdL(i, j, n, m)
            sige3_new = 0.0
            if (along_b) sige3_new = szz_along_b(i, j, n, m,
     &         k .eq. 1, nde, xkperp, xkalp, xkbet, dKdL_giv)
            call electron_sigma(i, j, k .eq. 1, nde, lmaxe,
     &         xkprl, xkperp, xkalp, xkbet, dKdL_giv,
     &         use_new_z2 .or. use_fourier_z2 .and. .not. along_b,
     &         sige3_new, s)
            if (odd_order .ne. 0) call odd_order_terms(i, j, n, m,
     &         0, lmaxe, xnuome, xkalp, xkbet, s)
         else if (is .le. 6) then
            call ion_sigma(i, j, n, m, k .eq. 1, is,
     &         xkprl, xkperp, xkalp, xkbet, s)
         else
            call sigmah_slow(xm_sp(7), q_sp(7), eslow, omgc_sp(i,j, 7),
     &         omgp2_sp(i,j, 7), lmax, xkxsav(n), xkysav(m),
     &         nphi / capr(i), urot(i,j,:,:), xkt_sp(i,j, 0), zeffcd,
     &         omgrf, s)
         end if

         kz(k) = xkprl
         sg(k, :) = reshape(transpose(s), [9])
      end do
      end subroutine old_sigma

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

      subroutine electron_sigma(i, j, first, nd, lmx, xkprl, xkperp,
     &   xkalp, xkbet, dKdL_giv, new_z2, sige3_new, s)
      integer, intent(in) :: i, j, nd, lmx
      logical, intent(in) :: first, new_z2
      real, intent(inout) :: xkprl
      real, intent(in) :: xkperp, xkalp, xkbet, dKdL_giv
      complex, intent(in) :: sige3_new
      complex, intent(out) :: s(3,3)
      call sigmad_cql3d(first, rho(i,j), rho_a, gradprlb(i,j),
     &   bmod(i,j), bmod_mid(i,j), xme, qe, xn_sp(i,j, 0), xnuome,
     &   xkt_sp(i,j, 0), omgc_sp(i,j, 0), omgp2_sp(i,j, 0), lmx, nzfun,
     &   nphi, capr(i),
     &   s, delta0, nd, nupar, nuper, n_psi, n_psi_dim,
     &   UminPara, UmaxPara, UPERP, UPARA, vc_mks_sp(0),
     &   df_cql_uprp_sp(:,:,:,0), df_cql_uprl_sp(:,:,:,0), nbessj,
     &   nkperp, eps0, omgrf, xk0,
     &   kperp_max, upshift, damping, xk_cutoff,
     &   xkprl, xkperp, xkalp, xkbet,
     &   ntable, mtable, nmax, mmax, z0_table1, z1_table1, z2_table1,
     &   zetai_table, dKdL_table, dKdL_giv, new_z2, sige3_new)
      end subroutine electron_sigma

      subroutine ion_sigma(i, j, n, m, first, is, xkprl, xkperp,
     &   xkalp, xkbet, s)
      integer, intent(in) :: i, j, n, m, is
      logical, intent(in) :: first
      real, intent(in) :: xkperp, xkalp, xkbet
      real, intent(inout) :: xkprl
      complex, intent(out) :: s(3,3)
      call sigmad_cql3d(first, rho(i,j), rho_a, gradprlb(i,j),
     &   bmod(i,j), bmod_mid(i,j), xm_sp(is), q_sp(is), xn_sp(i,j,is),
     &   xnuomi, xkt_sp(i,j,is), omgc_sp(i,j,is), omgp2_sp(i,j,is),
     &   lmax, nzfun, nphi, capr(i), s, delta0, ndist_sp(is), nupar,
     &   nuper, n_psi, n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(is), df_cql_uprp_sp(:,:,:,is),
     &   df_cql_uprl_sp(:,:,:,is), nbessj, nkperp, eps0, omgrf, xk0,
     &   kperp_max, upshift, damping, xk_cutoff,
     &   xkprl, xkperp, xkalp, xkbet, ntable, mtable)
      if (odd_order .ne. 0) call odd_order_terms(i, j, n, m,
     &   is, lmax, xnuomi, xkalp, xkbet, s)
      end subroutine ion_sigma

*     ==================================================================
*     Terms of odd order in the derivatives of the plasma (odd_order = 1)
*     ==================================================================
      subroutine odd_order_terms(i, j, n, m, is, lmx, xnu, xkalp,
     &   xkbet, s)
      integer, intent(in) :: i, j, n, m, is, lmx
      real, intent(in) :: xnu, xkalp, xkbet
      complex, intent(inout) :: s(3,3)
      complex, dimension(3,3) :: dkp, dkm, dxdk, dydk, w, r
      real :: xkperp, cosa, sina, cosa2, sina2

*     no derivatives across the edge of the grid
      dxdk = 0.0
      dydk = 0.0
      if (i .ne. 1 .and. i .ne. nnodex) then
         call dk_at(i+1, j, n, m, is, lmx, xnu, dkp)
         call dk_at(i-1, j, n, m, is, lmx, xnu, dkm)
         dxdk = (dkp - dkm) / (2. * dx)
      end if
      if (j .ne. 1 .and. j .ne. nnodey) then
         call dk_at(i, j+1, n, m, is, lmx, xnu, dkp)
         call dk_at(i, j-1, n, m, is, lmx, xnu, dkm)
         dydk = (dkp - dkm) / (2. * dy)
      end if
      w = urot(i,j,1,1) * dxdk + urot(i,j,1,2) * dydk

*     rotation for k_beta .ne. 0 (Swanson)
      xkperp = sqrt(xkalp**2 + xkbet**2)
      cosa = xkalp / xkperp
      sina = xkbet / xkperp
      cosa2 = cosa**2
      sina2 = sina**2

      r(1,1) = cosa2 * w(1,1) + sina2 * w(2,2)
     &       - cosa * sina * (w(1,2) + w(2,1))
      r(1,2) = cosa2 * w(1,2) - sina2 * w(2,1)
     &       + cosa * sina * (w(1,1) - w(2,2))
      r(1,3) = cosa * w(1,3) - sina * w(2,3)

      r(2,1) = cosa2 * w(2,1) - sina2 * w(1,2)
     &       + cosa * sina * (w(1,1) - w(2,2))
      r(2,2) = cosa2 * w(2,2) + sina2 * w(1,1)
     &       + cosa * sina * (w(1,2) + w(2,1))
      r(2,3) = w(1,3) * sina + w(2,3) * cosa

      r(3,1) = w(3,1) * cosa - w(3,2) * sina
      r(3,2) = w(3,1) * sina + w(3,2) * cosa
      r(3,3) = w(3,3)

      s = s - zi * r
      end subroutine odd_order_terms

*     derivative of sigma with respect to k_perp at grid point i, j
      subroutine dk_at(i, j, n, m, is, lmx, xnu, dk)
      integer, intent(in) :: i, j, n, m, is, lmx
      real, intent(in) :: xnu
      complex, intent(out) :: dk(3,3)
      call dkw(rho(i,j), gradprlb(i,j), bmod(i,j),
     &   xm_sp(is), xnu, xkt_sp(i,j,is), omgc_sp(i,j,is),
     &   omgp2_sp(i,j,is), lmx, nzfun, xkxsav(n), xkysav(m), nphi,
     &   capr(i), urot(i,j,:,:), eps0, omgrf, kperp_max, upshift,
     &   xk_cutoff, dk)
      end subroutine dk_at

*     ==================================================================
*     Density fluctuation of the electrons, for an option that only
*     delta_ has
*     ==================================================================
      subroutine old_ntilda
      complex :: delta(3)
      real :: xkalp, xkbet, xkprl, xkperp
      integer :: i, j, n, m

      ntilda_e = 0.0
      do i = 1, nnodex
         do j = 1, nnodey
            if (mod((i-1) * nnodey + j, nproc) .ne. myid) cycle
            if (.not. (psi(i,j) .le. psilim .and. nboundary .eq. 1
     &                 .or. nboundary .eq. 0)) cycle
            do n = nkx1, nkx2
               do m = nky1, nky2
                  call local_wave_vector(urot(i,j,:,:), xkxsav(n),
     &               xkysav(m), xkphi(i), upshift, xk_cutoff, kperp_max,
     &               xkalp, xkbet, xkprl, xkperp)
                  call delta_(delta, rho(i,j), gradprlb(i,j), bmod(i,j),
     &               xme, qe, xnuomea(i,j), xkt_sp(i,j,0),
     &               omgc_sp(i,j,0),
     &               omgp2_sp(i,j, 0), lmaxe, nzfun, eps0, omgrf, xkprl,
     &               xkperp, z0_table1, z1_table1, z2_table1,
     &               zetai_table, dKdL_table, dKdL(i, j, n, m),
     &               nmax, mmax, use_new_z2, ntable, mtable)
                  ntilda_e(i,j) = ntilda_e(i,j)
     &               + (delta(1) * ealphak(n,m)
     &               +  delta(2) * ebetak(n,m)
     &               +  delta(3) * ebk(n,m)) * (xx(n, i) * yy(m, j))
               end do
            end do
         end do
      end do
      call blacs_barrier(icontxt, 'All')
      call zgsum2d(icontxt, 'All', ' ', nnodex, nnodey, ntilda_e,
     &   nxmx, -1, -1)
      end subroutine old_ntilda

*     ==================================================================
*     z2_electron = 2: basis functions of AORSA along the field line
*     through grid point i, j, on a mesh from -lbmax / 2 to lbmax / 2
*     ==================================================================
      subroutine trace_field_line(i, j)
      integer, intent(in) :: i, j

       lbmax = twopi * rt * qsafety(i, j)

      dlb = lbmax / nnodelb

      do nl = 1, nnodelb
         lbprime(nl) = (nl - 1) * dlb
         lb(nl) = lbprime(nl) - lbmax / 2.0
      end do

      do nkl = nkl1, nkl2
         xklsav(nkl) = twopi * nkl / lbmax
         if (nkl .eq. 0) xklsav(nkl) = 1.0e-05
      end do

      call trace(+1.0, i, j, len_xp, phin_xp, capr_xp, capz_xp,
     &                 nlen_exitp)
      call trace(-1.0, i, j, len_xm, phin_xm, capr_xm, capz_xm,
     &                 nlen_exitm)

      do norbit = 1, nlen_exitm
         len_x(norbit)  = len_xm(nlen_exitm - norbit + 1)
         capr_x(norbit)  = capr_xm(nlen_exitm - norbit + 1)
         capz_x(norbit)  = capz_xm(nlen_exitm - norbit + 1)
         phin_x(norbit)  = phin_xm(nlen_exitm - norbit + 1)
      end do

      do norbit = nlen_exitm + 1, nlen_exitm + nlen_exitp
         len_x(norbit) = len_xp(norbit - nlen_exitm)
         capr_x(norbit) = capr_xp(norbit - nlen_exitm)
         capz_x(norbit) = capz_xp(norbit - nlen_exitm)
         phin_x(norbit) = phin_xp(norbit - nlen_exitm)
      end do

      nlen_exit = nlen_exitm + nlen_exitp

*              Calculate spline coeficients
      call spline (len_x, capr_x,
     &                    b_capr, c_capr, d_capr, nlen_exit)
      call spline (len_x, capz_x,
     &                    b_capz, c_capz, d_capz, nlen_exit)
      call spline (len_x, phin_x,
     &                    b_phin, c_phin, d_phin, nlen_exit)

      do nl = 1, nnodelb
         capr_lb(nl) = ispline(lb(nl), len_x, capr_x,
     &                        b_capr, c_capr, d_capr, nlen_exit)
         capz_lb(nl) = ispline(lb(nl), len_x, capz_x,
     &                        b_capz, c_capz, d_capz, nlen_exit)
         phin_lb(nl) = ispline(lb(nl), len_x, phin_x,
     &                        b_phin, c_phin, d_phin, nlen_exit)
      end do
      end subroutine trace_field_line

      subroutine trace(sgn_vprl, i, j, len_o, phin_o, capr_o, capz_o,
     &   nlen)
      real, intent(in) :: sgn_vprl
      integer, intent(in) :: i, j
      real, intent(inout), dimension(norb_dim) :: len_o, phin_o, capr_o,
     &   capz_o
      integer, intent(inout) :: nlen
      call field_line_trace(sgn_vprl, i, j,
     &   nmodesx, nmodesy,
     &   rwleft, rwright, ytop, ybottom, xprime, yprime,
     &   rmaxis, zmaxis, b0, psio, psimag, psi_tor_max,
     &   bxn, byn, bzn, bmod, capr, y, psi_pol2d, rho_pol2d,
     &   qsafety, dx, dy,
     &   bmod_mid,  capr_bpol_mid2, capr_bpol_mid, rho_tor2d,
     &   i_psi_eq, dldb_tot12, dldbavg,
     &   n_prof_flux, rhomax, norb_dim, lbmax,
     &   len_o, phin_o, capr_o, capz_o, nlen)
      end subroutine trace

*     s(3,3) of the electrons for l = 0: current along B from the
*     expansion of the basis function n, m in Fourier modes along the line
      complex function szz_along_b(i, j, n, m, first, nd, xkperp, xkalp,
     &   xkbet, dKdL_giv)
      integer, intent(in) :: i, j, n, m, nd
      logical, intent(in) :: first
      real, intent(in) :: xkperp, xkalp, xkbet, dKdL_giv
      complex :: s(3,3), ekl
      integer :: nl, nkl

      do nl = 1, nnodelb
         psil = xkxsav(n) * capr_lb(nl)
     &        + xkysav(m) * capz_lb(nl)
     &        + nphi      * phin_lb(nl)
         El(nl) = exp(zi * psil)
      end do
      call fftn2(El, workl, nnodelb, nlmx, nkldim1, nkldim2, Eln)

      Esum = 0.0
      Jzzsum = 0.0
      do nkl = nkl1, nkl2
         call electron_sigma(i, j, first, nd, 0, xklsav(nkl), xkperp,
     &      xkalp, xkbet, dKdL_giv, use_new_z2, (0.0, 0.0), s)
         ekl = cexp(zi * xklsav(nkl) * lbprime(nnodelb0))
         Esum   = Esum   + Eln(nkl) * ekl
         Jzzsum = Jzzsum + Eln(nkl) * s(3,3) * ekl
      end do
      szz_along_b = Jzzsum / Esum
      end function szz_along_b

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

      subroutine dgrate(x, f, nx1, nx2, ans, nxmax)

      implicit none

      integer:: n, nx1, nx2, nxmax
      real:: f(nxmax), x(nxmax), ans

      ans=0.0

      do n=nx1,nx2-1
         ans=ans+(f(n)+f(n+1))/2.*(x(n+1)-x(n))
      end do

      return
      end subroutine dgrate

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
