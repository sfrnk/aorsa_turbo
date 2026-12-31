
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


      integer :: ieer ! fft error flag
      integer :: n_theta_max, n_theta, n_psi_max, nt, k, nbessj
      integer :: n_upper, n_lower, m_upper, m_lower, n1
      integer :: jdisp, mdisp, norbit
      integer :: pgopen, pgbeg, ier, np
      integer :: npoints, nlen_exitp, nlen_exitm, nlen_exit, n_len

      integer :: nphi1 =   0 !should be namelist JCW
      integer :: nphi2 =  50

      complex xjpxh, xjpyh, xjpzh

      CHARACTER(LEN=60) :: rowfmt

      real :: zetai_max, zetai_min, zetai_step,zetai,phil,
     &     dKdL_max, dKdL_min, dKdL_step, modEln, modEln2,
     &     cosarg, sinarg

*     computed Z table: target grid spacings and cap on dKdL points
      real, parameter :: dzeta_tab = 0.01, ddKdL_tab = 0.002
      integer, parameter :: mtable_max = 101
      real :: zt_span, zt_lo, zt_hi, dk_span, dk_lo, dk_hi
      real :: zetai_max_table, zetai_min_table,
     &    dKdL_max_table, dKdL_min_table, psiorb, sin_antang, cos_antang
      real :: antang_rad

      real :: i_ant, z_load, ranval, nmin1, nmin2, nmin3, nmin4, nmin5
      real :: caprh,fn, fm, nperp, nperp_max, fnmax, fmmax, drho1, nmin6
      real :: Tmini, Tmini2, Tmini3, Tmini4, Tmini5, Tmini6, rho0, rhod1
      real :: Tmin1, Tmin2, Tmin3, Tmin4, Tmin5, Tmin6, Temin0
      real :: nminslo, ans, spa_cold, spa_slow, spa_fast, c_ehst, bmaxa
      real :: xmut2,eta0, ceta, damp, r1, xm1, c1, afit, yt, cfit, xnexp
      real :: xjtild, signkz
      real :: ydiff, ydiff_min, xkprl
      real :: dKdL_giv, abs_dKdL, sgn_dKdL, sgn_vprl, dKdL_giv_1
      real :: d2KdL2_giv
      real :: dupara, duperp, dvperp, dvpara, vpara_in
      real :: vperp_in, ntilda_e_max
      real :: vce_mks_cql3d, vc1_mks_cql3d, vc2_mks_cql3d
      real :: bqlavg_i2_out, cqlavg_i2_out, eqlavg_i2_out, fqlavg_i2_out
      real :: diff_coef
      real :: xkalp, xkbet
      real :: kz_range(4)
      real :: sgn_kprl, akprl
      real :: xk_cutoff, term2, rmaxis, zmaxis, z0, ptot_wdot, xj
      real :: term1_coef, term2_coef, akprl_min

      integer :: jmid, nxdim, nydim, l, lmaxdim, n_ono, m_ono
      integer :: nnodex_loc, nx_overlap, nnodex_eff
      integer :: nnodey_loc, ny_overlap, nnodey_eff
      integer :: istart, ifinish, jstart, jfinish
     &  i_seg, j_seg, iseg1, iseg2, jseg1, jseg2, i0, j0, loc(2)

      integer :: nxmx,nymx,ieq, nlmx, nkldim1, nkldim2, nkl, nkl1, nkl2
      integer nmax, mmax
      real :: zeta_max, zeta_min, dzeta, dkprldl, d2kprldl2
      real :: a0, a1, b1, psil, c0, xkprl_phi, xkprl_perp, psil0
      real :: rt_init, b0_init

      complex z0n, z1n, z2n
      integer :: ndfmax, ninteg, nd, izoom1, izoom2, jzoom1, jzoom2, ndf
      integer :: nrow

      integer :: mkdim1, mkdim2

      integer :: nkdim1, nkdim2, nkx1, nkx2, nldim, nldim3,
     &   nky1, nky2, iant, jant

      real :: kperp_max, valfven, kalfven, xky_ant
      real ::  kperp_max_actual

      real :: eslow, xmi_sl, yant_max, xn_slo, a, epsa, epsa_potato,
     &   rmaxa, rmina

      real :: flimiter, parabola, dfdx, dfdy, caprmax, caprmin, rmax
      real :: caprl, xprimel, yprimel, zprimel

      real :: time, tsolve

      real :: gflops, gflopsp, ops, teev, t1ev, t2ev, t3ev
      real :: t4ev, t5ev, t6ev

      real :: sqx, signb, gausspsi, dpsiant, theta_antr

      real :: dxsqx, dxxsqx, dxysqx, dysqx, dyysqx, UminPara, UmaxPara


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

      real :: rhod(ndim), xneavg(ndim), tekev(ndim), tikev(ndim),
     &     omega(ndim), zeffavg(ndim), xn_beam(ndim), e_beam(ndim),
     &     drho_data, rhot, ti2kev(ndim), xn_maj(ndim), xn_min(ndim),
     &     xn_min_cgs(ndim), xn_maj_cgs(ndim), xneavg_cgs(ndim),
     &     xn_beam_cgs(ndim)

      real :: rhod2(ndim), xneavg2(ndim), tekev2(ndim), tikev2(ndim),
     &    xn_beam2(ndim), e_beam2(ndim), zeffavg2(ndim)

      !JCW Fix number of flux surfaces for quantities
      integer, parameter :: n_psi_dim = 64

      integer :: n_psi

      real :: dens(n_psi_dim), rho_a(n_psi_dim)

      real, dimension(:),     allocatable :: UPERP, UPARA
      real, dimension(:),     allocatable :: VPERP, VPARA
      real, dimension(:),     allocatable :: UPERP_work, UPARA_work





      real, dimension(:,:),   allocatable :: f















      real, dimension(:,:,:), allocatable :: bqlavg_work
      real, dimension(:,:,:), allocatable :: cqlavg_work
      real, dimension(:,:,:), allocatable :: eqlavg_work
      real, dimension(:,:,:), allocatable :: fqlavg_work

      integer :: i_uperp, i_upara, i_psi, i_psi_eq

      real :: factl_sav(0:lmaxdim), factrl

      character(1):: trans

      integer :: info
      complex :: b

      real :: norm2_max, alphae, alpha1


      real :: xkxsav(nkdim1 : nkdim2), xkysav(mkdim1 : mkdim2), xkperp,
     &   xketa, xkperp2, cs, xkperp2_eicw, diff, ptot, ptot_core,
     &   ptot_edge, pcito2, pcrto2, powtot, pscale, cosalp, sinalp,
     &   gaussian, fedge, fcore, xnprl, rhoant, gaussantx, shapey,
     &   dthetant, gaussantth, gaussiant, gaussthetap, constantth,
     &   abstheta0, xnustar, thetamax, dtheta

      real :: wdot_edge, wdot_core, f_wdot_edge, f_wdot_core


      real :: gaussian_ne,  gaussian_te,  gaussian_ti1, gaussian_ti2,
     &     gaussian_ti3, gaussian_ti4, gaussian_ti5, gaussian_ti6


      real :: shape, shapen,  shapen2,  shapen3, shapen_slo,
     &   shapen4, shapen5, shapen6,
     &   shapete, shapeti, shapeti2, shapeti3,
     &   shapeti4, shapeti5, shapeti6

      real :: frho, dxfrho, dxxfrho, dxyfrho, dyfrho, dyyfrho


      complex, dimension(:,:), allocatable :: xx, yy

      real :: dldb_tot12(nxmx, nymx)

      real :: theta_(n_theta_max, n_psi_max)
      integer :: n_theta_(n_psi_max)

      integer :: ilayer,nlayer
      integer :: mask(nxmx, nymx), mask2(nxmx,nymx)

*     ------------------------------------------------------------------
*     By species: 0 electrons, 1 to 6 ions, 7 slowing-down ions
*     ------------------------------------------------------------------
      real :: xm_sp(0:7), q_sp(0:7), t0_sp(0:6), tlimj_sp(0:6),
     &   xn0_sp(0:7), eta_sp(0:7), z_sp(0:7)
      integer :: ndist_sp(0:6), is
      real, dimension(5) :: rhoi0_sp, vthi0_sp, omgci0_sp, kperprhoi_sp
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
*     CQL3D distribution and its derivatives (u_perp, u_par, rho, species),
*     velocity for u = 1
      real, dimension(:,:,:,:), allocatable :: f_cql_cart_sp,
     &   df_cql_uprp_sp, df_cql_uprl_sp
      real, dimension(0:6) :: vc_mks_sp, vc_cgs_sp, vc_cgs_cql3d_sp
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

      integer :: nnodex, nnodey, i, j,
     &    jequat, iflag, liw, lw, nrhs, icenter
      integer :: nnodelb, nnodelb0, nl
      real :: lbmax, dlb, xl, yl, zl

      integer :: nnodexm1, nnodeym1
      integer :: nnodex_p, nnodey_p
      integer :: nnoderho, mnodetheta
      integer :: n, m, nphi, ndata, ndata2
      real :: xant, delta, xnurf, psio, psimag, psi_tor_max

      real :: reomg1, reomg2, reomg3, reomg4, reomg5, reomg6, r0,
     &   xiota0, rholim, deltay, abs_deltay, delta_theta, xwleft,
     &   xwright, psi_lim, psi1
      real :: xkphi(nxmx), xktau, xkrho, xkphi0, xkphia, xnphi, rlim
      real :: xkthrho, wphase, vsound, domgk, xkthdx, omgestar, v0i,
     &   vthe, vthi, vphase, rhoi1overl, rnz, xk0, shearedge, xn1, xmh,
     &   xme, teedge, omgrf, xmax, xlnlam, costh, sinth, radius
      real :: ymaxp, yminp, xminp, xmaxp
      complex ::  omgrfc
      real :: xjantx, xjanty, xjantz, xjant
      complex :: djxdx, djydy

      real :: xprimec(nxmx), caprc(nxmx), xcourse(nxmx), capr(nxmx),
     &     xprime(nxmx), x(nxmx), dx, dxc, drdx(nxmx), d2rdx2(nxmx)

      real :: dbxdx, dbxdy, dbydx, dbydy, dbphidx, dbphidy,
     &   d2bxdx2, d2bydx2, d2bzdx2,
     &   d2bxdxy, d2bydxy, d2bzdxy,
     &   d2bxdy2, d2bydy2, d2bzdy2,
     &   d2bphirdx2, d2bphirdxy, dbphirdx,
     &   bhatgradbx, bhatgradby, bhatgradbz,
     &   bhatgrad2bx, bhatgrad2by, bhatgrad2bz

      complex :: dxdkwxx, dxdkwxy, dxdkwxz,
     &        dxdkwyx, dxdkwyy, dxdkwyz,
     &        dxdkwzx, dxdkwzy, dxdkwzz

      complex :: dydkwxx, dydkwxy, dydkwxz,
     &        dydkwyx, dydkwyy, dydkwyz,
     &        dydkwzx, dydkwzy, dydkwzz

      complex :: dxdkwxxp, dxdkwxyp, dxdkwxzp,
     &        dxdkwyxp, dxdkwyyp, dxdkwyzp,
     &        dxdkwzxp, dxdkwzyp, dxdkwzzp

      complex :: dydkwxxp, dydkwxyp, dydkwxzp,
     &        dydkwyxp, dydkwyyp, dydkwyzp,
     &        dydkwzxp, dydkwzyp, dydkwzzp

      real :: capr_flux(nrhomax, nthetamax),
     &   capz_flux(nrhomax, nthetamax),xgiv, ygiv
      complex :: eplus_flux(nrhomax, nthetamax), fout
      complex :: eminus_flux(nrhomax, nthetamax)
      real :: bmod_flux(nrhomax, nthetamax)

      real :: rhon(nrhomax), thetam(nthetamax), rho_in, theta_in,
     &   capr_out, capz_out, dvol(nrhomax), darea(nrhomax), rn(nrhomax),
     &   rh(nrhomax), dn(nrhomax), dh(nrhomax), dr, an(nrhomax),
     &   bn(nrhomax), cn(nrhomax), yn(nrhomax), epsn(nrhomax),
     &   wdotavg(nrhomax), drho, dpsi, capr_bpol_mid(nrhomax),
     &   capr_bpol_midavg(nrhomax), bmod_midavg(nrhomax), fvol(nrhomax),
     &   dvolp(nrhomax), volume(nrhomax)
      real :: zeffavg1(nrhomax)

      real :: ank(nrhomax), bnk(nrhomax), cnk(nrhomax), ynk(nrhomax)






      real :: dldbavg(nrhomax)

      !collisional quantities
      real :: fyavg(nrhomax), qhat, omgte, omgti,
     &     vthe0, vthi0, xnuee, xnuii, xnu7omg

      real :: redotjtavg(nrhomax), xjprlavg(nrhomax)

      real :: xjprl_int(nrhomax), fyp_int(nrhomax), fz0_int(nrhomax)





      real :: fypavg(nrhomax)



      real :: fz0avg(nrhomax)



      real :: capr_fzeta_avg(nrhomax), capr2_avg(nrhomax)
      real :: gpsi_avg(nrhomax), xjhat(nrhomax), dgdpsi_avg(nrhomax)
      real :: kpsi_avg(nrhomax), xkhat(nrhomax)

      real :: dpdpsi(nrhomax)
      real :: epsi_avg(nrhomax), dedpsi_avg(nrhomax)
      real :: epsig_avg(nrhomax), epsip_avg(nrhomax), epsir_avg(nrhomax)

      real :: dgdpsi(nxmx, nymx), dedpsi(nxmx, nymx)
      real :: kimag_slow(nxmx), kimag_fast(nxmx), kimag_cold(nxmx)
      real :: vyavg(nrhomax),  vyi1avg(nrhomax),  vyi2avg(nrhomax)
      real :: muhat_avg(nrhomax), nu_star_avg(nrhomax),
     &     pressiavg(nrhomax),
     &     rhom1avg(nrhomax), qsafety_avg(nrhomax), ipsi_avg(nrhomax),
     &     gamma_avg(nrhomax), beta_avg(nrhomax), pitch_avg(nrhomax)

      real :: taup_b, taup_pl, taup_ps, taup, tauii, taup_inv, angle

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

      real :: reomgpi, reomglh

      real :: dxbx, dxxbx, dxybx, dybx, dyybx
      real :: dxby, dxxby, dxyby, dyby, dyyby
      real :: dxbz, dxxbz, dxybz, dybz, dyybz
      real :: dxbmod, dxxbmod, dxybmod, dybmod, dyybmod
      real :: rhome, rhomi1, rhomi2, rhomi3, rhomslo, prod
      real :: rhomi4, rhomi5, rhomi6, omglh2i
      real :: presse, pressi1, pressi2, pressi3,
     &                                 pressi4, pressi5, pressi6
      real :: dbdx, dbdy, d2bdx2, d2bdy2
      real :: dpsidx, dpsidy, d2psidx2, d2psidy2, gradpsi, Ix, Iy, Iz
      real :: dxbxn, dybxn, dxxbxn, dyybxn, dxybxn
      real :: dxbyn, dybyn, dxxbyn, dyybyn, dxybyn
      real :: dxbzn, dybzn, dxxbzn, dyybzn, dxybzn
      complex :: dezdx, dezdy, deydx, dexdy
      real :: re_acold, rho_giv, the_giv, isq2

      real, dimension(:,:), allocatable :: dxuxx, dxuxy, dxuxz, dxuyx,
     &   dxuyy, dxuyz, dxuzx, dxuzy, dxuzz, dyuxx, dyuxy, dyuxz, dyuyx,
     &   dyuyy, dyuyz, dyuzx, dyuzy, dyuzz, dyyuxx, dyyuxy, dyyuxz,
     &   dyyuyx, dyyuyy, dyyuyz, dyyuzx, dyyuzy, dyyuzz, dxyuxx, dxyuxy,
     &   dxyuxz, dxyuyx, dxyuyy, dxyuyz, dxyuzx, dxyuzy, dxyuzz, dxxuxx,
     &   dxxuxy, dxxuxz, dxxuyx, dxxuyy, dxxuyz, dxxuzx, dxxuzy, dxxuzz,
     &   spx, spy, spz, uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz,
     &   bmod2, rhom1, bxn, byn, bzn, pressi, muhat, nu_star, ipsi,
     &   gradprlb, zeff, rho_pol2d, psi_pol2d, drhodr, drhodz, dthedr,
     &   dthedz, reomg1a, reomg2a, reomg3a, ntilda_e_real, reomglha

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

c      complex :: uxxk(nkdim1 : nkdim2, mkdim1 : mkdim2),
c     &        uxyk(nkdim1 : nkdim2, mkdim1 : mkdim2),
c     &        uxzk(nkdim1 : nkdim2, mkdim1 : mkdim2),
c     &        uyxk(nkdim1 : nkdim2, mkdim1 : mkdim2),
c     &        uyyk(nkdim1 : nkdim2, mkdim1 : mkdim2),
c     &        uyzk(nkdim1 : nkdim2, mkdim1 : mkdim2),
c     &        uzxk(nkdim1 : nkdim2, mkdim1 : mkdim2),
c     &        uzyk(nkdim1 : nkdim2, mkdim1 : mkdim2),
c     &        uzzk(nkdim1 : nkdim2, mkdim1 : mkdim2)

      complex, dimension(:,:), allocatable :: uxxk, uxyk,
     &  uxzk, uyxk, uyyk, uyzk, uzxk, uzyk, uzzk




      complex, dimension(:,:), allocatable :: xjpx_ehst, xjpy_ehst,
     &   xjpz_ehst, xjpx, xjpy, xjpz, xjpx_lab, xjpy_lab, xjpz_lab, pc

      complex, dimension(:,:), allocatable ::  xjpxe_lab, xjpye_lab,
     &      xjpze_lab

      real :: fye, fyi1, fyi2, fyi3, fy, fyi4, fyi5, fyi6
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

      real :: p, pit, pt

      real :: p_ql, pit_ql, pt_ql

      real :: pctt

      real :: pctt_ql

      complex :: ekl, xintc


      complex :: sige0, sige1, sige2,
     &        sige3, sige4, sige5

      complex :: sige0_new, sige1_new, sige2_new,
     &        sige3_new, sige4_new, sige5_new

      complex :: sigexx_new, sigexy_new, sigexz_new,
     &        sigeyx_new, sigeyy_new, sigeyz_new,
     &        sigezx_new, sigezy_new, sigezz_new









      complex :: scap, capk_perp, capk_x, left, right

      complex :: xk1xx, xk1xy, xk1xz,
     &        xk1yx, xk1yy, xk1yz,
     &        xk1zx, xk1zy, xk1zz

      complex :: xk2xx, xk2xy, xk2xz,
     &        xk2yx, xk2yy, xk2yz,
     &        xk2zx, xk2zy, xk2zz



      complex
     &     bxx, bxy, bxz,
     &     byx, byy, byz,
     &     bzx, bzy, bzz


      real :: yprimec(nymx), ycourse(nymx),
     &     yprime(nymx), y(nymx), dy, dyc

      real :: lb(nlmx), lbprime(nlmx), capr_lb(nlmx), capz_lb(nlmx),
     &                                              phin_lb(nlmx)
      complex :: El(nlmx), workl(nlmx), Eln(nkldim1:nkldim2)
      complex :: Eln_chk(nkldim1 : nkldim2)
      complex :: Esum

      complex :: Jxxsum, Jxysum, Jxzsum,
     &        Jyxsum, Jyysum, Jyzsum,
     &        Jzxsum, Jzysum, Jzzsum

      complex :: J0sum, J1sum, J2sum,
     &        J3sum, J4sum, J5sum

      real :: xklsav(nkldim1 : nkldim2)
      real :: xklsavp(nlmx), Elnp(nlmx)
      real :: arg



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


      real :: err_max,err,b_nrm2,err_nrm2

      integer, external :: numroc


      character(4):: suffix

      integer :: myid, nproc, wantnproc, myrow, mycol
      integer :: icontxt, wantnprocs
      integer :: ii, jj
      integer :: desc_amat(dlen_)


!efd-begin
      integer :: ia,ja, iastart,iaend, jastart,jaend
      integer :: ia_first,ja_first,   iproc
c      integer, allocatable, dimension(:) ::
c     &         itable,jtable,ntable,mtable
      integer :: lrindx_base,lcindx_base
      integer :: lrindx1,lcindx1
      logical :: isok, found
      integer, parameter :: undefined=-987654321

*       ---------------------------------------------------
*       local variables for transformation to real :: space
*       ---------------------------------------------------
        integer :: ib,jb
        integer :: Locp, Locq, irow, icol, nia,nja
        integer :: niastart, niaend
        integer :: num_org, num_new, niasize
        integer :: org_nrow, org_ncol, mmb, nnb
        integer :: new_nrow, new_ncol
        integer :: num_inside, mm, ni, nn, iia, jja, niu, miu

        logical, dimension(:,:), allocatable :: is_inside
        integer, dimension(DLEN_) :: descbrhs

        real :: rho_thresh


!        complex :: aij, beta
        real,    dimension(:,:), allocatable :: work

        complex, dimension(ndfmax) :: row,rowk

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
        integer :: ip, nrow3,ilen
        real, allocatable, dimension(:) :: dtemp2
        integer, allocatable, dimension(:) :: itemp2, iperm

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

      allocate(dxuxx(nxmx, nymx), dxuxy(nxmx, nymx), dxuxz(nxmx, nymx),
     &   dxuyx(nxmx, nymx), dxuyy(nxmx, nymx), dxuyz(nxmx, nymx),
     &   dxuzx(nxmx, nymx), dxuzy(nxmx, nymx), dxuzz(nxmx, nymx),
     &   dyuxx(nxmx, nymx), dyuxy(nxmx, nymx), dyuxz(nxmx, nymx),
     &   dyuyx(nxmx, nymx), dyuyy(nxmx, nymx), dyuyz(nxmx, nymx),
     &   dyuzx(nxmx, nymx), dyuzy(nxmx, nymx), dyuzz(nxmx, nymx),
     &   dyyuxx(nxmx, nymx), dyyuxy(nxmx, nymx), dyyuxz(nxmx, nymx),
     &   dyyuyx(nxmx, nymx), dyyuyy(nxmx, nymx), dyyuyz(nxmx, nymx),
     &   dyyuzx(nxmx, nymx), dyyuzy(nxmx, nymx), dyyuzz(nxmx, nymx),
     &   dxyuxx(nxmx, nymx), dxyuxy(nxmx, nymx), dxyuxz(nxmx, nymx),
     &   dxyuyx(nxmx, nymx), dxyuyy(nxmx, nymx), dxyuyz(nxmx, nymx),
     &   dxyuzx(nxmx, nymx), dxyuzy(nxmx, nymx), dxyuzz(nxmx, nymx),
     &   dxxuxx(nxmx, nymx), dxxuxy(nxmx, nymx), dxxuxz(nxmx, nymx),
     &   dxxuyx(nxmx, nymx), dxxuyy(nxmx, nymx), dxxuyz(nxmx, nymx),
     &   dxxuzx(nxmx, nymx), dxxuzy(nxmx, nymx), dxxuzz(nxmx, nymx),
     &   spx(nxmx, nymx), spy(nxmx, nymx), spz(nxmx, nymx),
     &   uxx(nxmx, nymx), uxy(nxmx, nymx), uxz(nxmx, nymx),
     &   uyx(nxmx, nymx), uyy(nxmx, nymx), uyz(nxmx, nymx),
     &   uzx(nxmx, nymx), uzy(nxmx, nymx), uzz(nxmx, nymx),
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

      allocate ( uxxk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &         uxyk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &         uxzk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &         uyxk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &         uyyk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &         uyzk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &         uzxk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &         uzyk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &         uzzk(nkdim1 : nkdim2, mkdim1 : mkdim2) )


      allocate(xjp_sp(nxmx, nymx, 3, 0:7))


      allocate(xjpx_ehst(nxmx, nymx), xjpy_ehst(nxmx, nymx),
     &   xjpz_ehst(nxmx, nymx), xjpx(nxmx, nymx), xjpy(nxmx, nymx),
     &   xjpz(nxmx, nymx), xjpx_lab(nxmx, nymx), xjpy_lab(nxmx, nymx),
     &   xjpz_lab(nxmx, nymx), pc(nxmx, nymx))

c     zero what is only set for species that are present or calculated
      xjp_sp(:,:,1,1) = 0.0 ; xjp_sp(:,:,2,1) = 0.0 ; xjp_sp(:,:,3,
     &   1) = 0.0
      xjp_sp(:,:,1,2) = 0.0 ; xjp_sp(:,:,2,2) = 0.0 ; xjp_sp(:,:,3,
     &   2) = 0.0
      xjp_sp(:,:,1,3) = 0.0 ; xjp_sp(:,:,2,3) = 0.0 ; xjp_sp(:,:,3,
     &   3) = 0.0
      xjp_sp(:,:,1,4) = 0.0 ; xjp_sp(:,:,2,4) = 0.0 ; xjp_sp(:,:,3,
     &   4) = 0.0
      xjp_sp(:,:,1,5) = 0.0 ; xjp_sp(:,:,2,5) = 0.0 ; xjp_sp(:,:,3,
     &   5) = 0.0
      xjp_sp(:,:,1,6) = 0.0 ; xjp_sp(:,:,2,6) = 0.0 ; xjp_sp(:,:,3,
     &   6) = 0.0
      xjp_sp(:,:,1,7) = 0.0 ; xjp_sp(:,:,2,7) = 0.0 ; xjp_sp(:,:,3,
     &   7) = 0.0
      xjpx_ehst = 0.0 ; xjpy_ehst = 0.0 ; xjpz_ehst = 0.0
      redotj_sp(:,:,1) = 0.0 ; redotj_sp(:,:,2) = 0.0 ; redotj_sp(:,:,
     &   3) = 0.0
      redotj_sp(:,:,4) = 0.0 ; redotj_sp(:,:,5) = 0.0 ; redotj_sp(:,:,
     &   6) = 0.0
      redotj_sp(:,:,7) = 0.0
      wdot_sp(:,:,0)  = 0.0 ; wdot_sp(:,:,1) = 0.0 ; wdot_sp(:,:,
     &   2) = 0.0 ; wdot_sp(:,:,3) = 0.0
      wdot_sp(:,:,4) = 0.0 ; wdot_sp(:,:,5) = 0.0 ; wdot_sp(:,:,
     &   6) = 0.0 ; wdot = 0.0
c     forces: only set when nzeta_wdote or nzeta_wdoti > 0
      fx0_sp(:,:,0)  = 0.0 ; fx0_sp(:,:,1) = 0.0 ; fx0_sp(:,:,
     &   2) = 0.0 ; fx0_sp(:,:,3) = 0.0
      fx0_sp(:,:,4) = 0.0 ; fx0_sp(:,:,5) = 0.0 ; fx0_sp(:,:,6) = 0.0
      fy0_sp(:,:,0)  = 0.0 ; fy0_sp(:,:,1) = 0.0 ; fy0_sp(:,:,
     &   2) = 0.0 ; fy0_sp(:,:,3) = 0.0
      fy0_sp(:,:,4) = 0.0 ; fy0_sp(:,:,5) = 0.0 ; fy0_sp(:,:,6) = 0.0
      fz0_sp(:,:,0)  = 0.0 ; fz0_sp(:,:,1) = 0.0 ; fz0_sp(:,:,
     &   2) = 0.0 ; fz0_sp(:,:,3) = 0.0
      fz0_sp(:,:,4) = 0.0 ; fz0_sp(:,:,5) = 0.0 ; fz0_sp(:,:,6) = 0.0
c     Poynting flux: only set at interior points
      spx = 0.0 ; spy = 0.0 ; spz = 0.0
      ntilda_e = 0.0 ; ntilda_e_real = 0.0
c     fpsi1 is only set with a second ion species, fyp never
      fyp_sp(:,:,0)  = 0.0 ; fyp_sp(:,:,1) = 0.0 ; fyp_sp(:,:,
     &   2) = 0.0 ; fyp_sp(:,:,3) = 0.0
      fyp_sp(:,:,4) = 0.0 ; fyp_sp(:,:,5) = 0.0 ; fyp_sp(:,:,
     &   6) = 0.0 ; fyp = 0.0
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

      ndist_sp = [ndiste, ndisti1, ndisti2, ndisti3, ndisti4, ndisti5,
     &            ndisti6]
      z_sp = [-1.0, z1, z2, z3, z4, z5, z6, z_slo]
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

         if (ndist_sp(0) .eq. 1)  open(unit=40, file='out_cql3d.coefe',
     &                            status='unknown', form='formatted')
         if (ndist_sp(1) .eq. 1) open(unit=41, file='out_cql3d.coef1',
     &                            status='unknown', form='formatted')
         if (ndist_sp(2) .eq. 1) open(unit=42, file='out_cql3d.coef2',
     &                            status='unknown', form='formatted')
         if (ndist_sp(3) .eq. 1) open(unit=43, file='out_cql3d.coef3',
     &                            status='unknown', form='formatted')
         if (ndist_sp(4) .eq. 1) open(unit=44, file='out_cql3d.coef4',
     &                            status='unknown', form='formatted')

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

      t0_sp(0) = te0
      t0_sp(1) = ti0
      t0_sp(2) = ti02
      t0_sp(3) = ti03
      t0_sp(4) = ti04
      t0_sp(5) = ti05
      t0_sp(6) = ti06

      teedge = 400.0

      qhat = qavg0

      eslow = eslowev * q
      t0_sp(0) = t0_sp(0)   * q
      t0_sp(1) = t0_sp(1)   * q
      t0_sp(2) = t0_sp(2) * q
      t0_sp(3) = t0_sp(3) * q
      t0_sp(4) = t0_sp(4) * q
      t0_sp(5) = t0_sp(5) * q
      t0_sp(6) = t0_sp(6) * q

      teedge = teedge * q

      xme = 9.11e-31
      xmh = 1.67e-27
      xm_sp(1) = amu1 * xmh
      xm_sp(2) = amu2 * xmh
      xm_sp(3) = amu3 * xmh
      xm_sp(4) = amu4 * xmh
      xm_sp(5) = amu5 * xmh
      xm_sp(6) = amu6 * xmh
      xm_sp(7) = amu_slo * xmh

      q_sp(1) = z_sp(1) * q
      q_sp(2) = z_sp(2) * q
      q_sp(3) = z_sp(3) * q
      q_sp(4) = z_sp(4) * q
      q_sp(5) = z_sp(5) * q
      q_sp(6) = z_sp(6) * q
      q_sp(7) = z_sp(7) * q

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

         write(15, *) "AORSA2D: version_number = ", version_number
         write(15, *) "AORSA2D: GIT hash  = "//trim(git_version())
         write(15, *) "z2_electron = ", z2_electron
         write(15, *) "use_new_Z2 = ", use_new_Z2
         write(15, *) "use_fourier_Z2 = ", use_fourier_Z2

         write(15, *) "nphi_number = ", nphi_number
         write(15, *) "nphi_array = ", nphi_array(1:nphi_number)


         write(6, *) "AORSA2D: version_number = ", version_number
         write(6, *) "AORSA2D: GIT hash  = "//trim(git_version())
         write(6, *) "z2_electron = ", z2_electron
         write(6, *) "use_new_Z2 = ", use_new_Z2
         write(6, *) "use_fourier_Z2 = ", use_fourier_Z2

         write(6, *) "nphi_number = ", nphi_number
         write(6, *) "nphi_array = ", nphi_array(1:nphi_number)


         write (6, *)
         write (6, *) "xkperp_cutoff = ", xkperp_cutoff
         write (6, *) "damping       = ", damping
         write (6, *) "upshift = ", upshift
         write (6, *)
         write (6, *) "n_prof_flux = ", n_prof_flux
         write (6, *) "eqdsk       = ", eqdsk
         write (6, *) "netcdf_file1 = ", netcdf_file1
         write (6, *) "netcdf_file2 = ", netcdf_file2
         write (6, *)
         write (6, *) "nnodex  = ", nnodex
         write (6, *) "nnodey  = ", nnodey
         write (6, *) "nnodelb  = ", nnodelb
         write (6, *)


         write (6, *)
         write (6, *) "nprow   = ", nprow
         write (6, *) "npcol   = ", npcol
         write (6, *)
         write (6, *) "i_antenna = ", i_antenna
         write (6, *) "prfin   = ", prfin
         write (6, *) "freqcy  = ", freqcy
         write (6, *) "nphi    = ", nphi
         write (6, *) "antlen  = ", antlen
         write (6, *) "antlc   = ", antlc
         write (6, *) "rant    = ", rant
         write (6, *) "antang    = ", antang

         write (6, *) "yant    = ", yant(1:nant)
         write (6, *)
         write (6, *) "delta0  = ", delta0
         write (6, *) "xnuome  = ", xnuome
         write (6, *) "xnuomi  = ", xnuomi
         write (6, *)
         write (6, *) "lmax    = ", lmax
         write (6, *) "lmaxe    = ", lmaxe
         write (6, *) "zeffcd  = ", zeffcd
         write (6, *)
         write (6, *) "xn0     = ", xn0
         write (6, *) "xnlim   = ", xnlim
         write (6, *) "alphan  = ", alphan
         write (6, *) "betan   = ", betan
         write (6, *) "te0     = ", te0
         write (6, *) "telim   = ", telim
         write (6, *) "alphate = ", alphate
         write (6, *) "betate  = ", betate
         write (6, *)
         write (6, *) "ndisti1 = ", ndist_sp(1)
         write (6, *) "amu1    = ", amu1
         write (6, *) "z1      = ", z_sp(1)
         write (6, *) "ti0     = ", ti0
         write (6, *) "tilim   = ", tilim
         write (6, *) "alphati = ", alphati
         write (6, *) "betati  = ", betati
         write (6, *)
         write (6, *) "ndisti2 = ", ndist_sp(2)
         write (6, *) "amu2    = ", amu2
         write (6, *) "z2      = ", z_sp(2)
         write (6, *) "xn2     = ", xn2
         write (6, *) "xn2lim  = ", xn2lim
         write (6, *) "alphan2 = ", alphan2
         write (6, *) "betan2  = ", betan2
         write (6, *) "ti02    = ", ti02
         write (6, *) "ti2lim  = ", ti2lim
         write (6, *) "alphati2= ", alphati2
         write (6, *) "betati2 = ", betati2
         write (6, *)
         write (6, *) "ndisti3 = ", ndist_sp(3)
         write (6, *) "amu3    = ", amu3
         write (6, *) "z3      = ", z_sp(3)
         write (6, *) "xn3     = ", xn3
         write (6, *) "xn3lim  = ", xn3lim
         write (6, *) "alphan3 = ", alphan3
         write (6, *) "betan3  = ", betan3
         write (6, *) "ti03    = ", ti03
         write (6, *) "ti3lim  = ", ti3lim
         write (6, *) "alphati3= ", alphati3
         write (6, *) "betati3 = ", betati3
         write (6, *)
         write (6, *) "ndisti4 = ", ndist_sp(4)
         write (6, *) "amu4    = ", amu4
         write (6, *) "z4      = ", z_sp(4)
         write (6, *) "xn4     = ", xn4
         write (6, *) "xn4lim  = ", xn4lim
         write (6, *) "alphan4 = ", alphan4
         write (6, *) "betan4  = ", betan4
         write (6, *) "ti04    = ", ti04
         write (6, *) "ti4lim  = ", ti4lim
         write (6, *) "alphati4= ", alphati4
         write (6, *) "betati4 = ", betati4
         write (6, *)
         write (6, *) "ndisti5 = ", ndist_sp(5)
         write (6, *) "amu5    = ", amu5
         write (6, *) "z5      = ", z_sp(5)
         write (6, *) "xn5     = ", xn5
         write (6, *) "xn5lim  = ", xn5lim
         write (6, *) "alphan5 = ", alphan5
         write (6, *) "betan5  = ", betan5
         write (6, *) "ti05    = ", ti05
         write (6, *) "ti5lim  = ", ti5lim
         write (6, *) "alphati5= ", alphati5
         write (6, *) "betati5 = ", betati5
         write (6, *)


         write (15, *)
         write (15, *) "xkperp_cutoff = ", xkperp_cutoff
         write (15, *) "damping       = ", damping
         write (15, *) "upshift = ", upshift
         write (15, *)
         write (15, *) "n_prof_flux = ", n_prof_flux
         write (15, *) "eqdsk       = ", eqdsk
         write (15, *) "netcdf_file1 = ", netcdf_file1
         write (15, *) "netcdf_file2 = ", netcdf_file2
         write (15, *)
         write (15, *) "nnodex  = ", nnodex
         write (15, *) "nnodey  = ", nnodey
         write (15, *) "nnodelb  = ", nnodelb

         write (15, *)
         write (15, *) "nprow   = ", nprow
         write (15, *) "npcol   = ", npcol
         write (15, *)
         write (15, *) "i_antenna = ", i_antenna
         write (15, *) "prfin     = ", prfin
         write (15, *) "freqcy    = ", freqcy
         write (15, *) "nphi      = ", nphi
         write (15, *) "antlen    = ", antlen
         write (15, *) "rant      = ", rant
         write (15, *) "yant      = ", yant
         write (15, *) "antang    = ", antang
         write (15, *)
         write (15, *) "delta0  = ", delta0
         write (15, *) "xnuome  = ", xnuome
         write (15, *) "xnuomi  = ", xnuomi
         write (15, *)
         write (15, *) "lmax    = ", lmax
         write (15, *) "lmaxe    = ", lmaxe

         write (15, *) "zeffcd  = ", zeffcd
         write (15, *)
         write (15, *) "xn0     = ", xn0
         write (15, *) "xnlim   = ", xnlim
         write (15, *) "alphan  = ", alphan
         write (15, *) "betan   = ", betan
         write (15, *) "te0     = ", te0
         write (15, *) "telim   = ", telim
         write (15, *) "alphate = ", alphate
         write (15, *) "betate  = ", betate
         write (15, *)
         write (15, *) "ndisti1 = ", ndist_sp(1)
         write (15, *) "amu1    = ", amu1
         write (15, *) "z1      = ", z_sp(1)
         write (15, *) "ti0     = ", ti0
         write (15, *) "tilim   = ", tilim
         write (15, *) "alphati = ", alphati
         write (15, *) "betati  = ", betati
         write (15, *)
         write (15, *) "ndisti2 = ", ndist_sp(2)
         write (15, *) "amu2    = ", amu2
         write (15, *) "z2      = ", z_sp(2)
         write (15, *) "xn2     = ", xn2
         write (15, *) "xn2lim  = ", xn2lim
         write (15, *) "alphan2 = ", alphan2
         write (15, *) "betan2  = ", betan2
         write (15, *) "ti02    = ", ti02
         write (15, *) "ti2lim  = ", ti2lim
         write (15, *) "alphati2= ", alphati2
         write (15, *) "betati2 = ", betati2
         write (15, *)
         write (15, *) "ndisti3 = ", ndist_sp(3)
         write (15, *) "amu3    = ", amu3
         write (15, *) "z3      = ", z_sp(3)
         write (15, *) "xn3     = ", xn3
         write (15, *) "xn3lim  = ", xn3lim
         write (15, *) "alphan3 = ", alphan3
         write (15, *) "betan3  = ", betan3
         write (15, *) "ti03    = ", ti03
         write (15, *) "ti3lim  = ", ti3lim
         write (15, *) "alphati3= ", alphati3
         write (15, *) "betati3 = ", betati3
         write (15, *)
         write (15, *) "ndisti4 = ", ndist_sp(4)
         write (15, *) "amu4    = ", amu4
         write (15, *) "z4      = ", z_sp(4)
         write (15, *) "xn4     = ", xn4
         write (15, *) "xn4lim  = ", xn4lim
         write (15, *) "alphan4 = ", alphan4
         write (15, *) "betan4  = ", betan4
         write (15, *) "ti04    = ", ti04
         write (15, *) "ti4lim  = ", ti4lim
         write (15, *) "alphati4= ", alphati4
         write (15, *) "betati4 = ", betati4
         write (15, *)
         write (15, *) "ndisti5 = ", ndist_sp(5)
         write (15, *) "amu5    = ", amu5
         write (15, *) "z5      = ", z_sp(5)
         write (15, *) "xn5     = ", xn5
         write (15, *) "xn5lim  = ", xn5lim
         write (15, *) "alphan5 = ", alphan5
         write (15, *) "betan5  = ", betan5
         write (15, *) "ti05    = ", ti05
         write (15, *) "ti5lim  = ", ti5lim
         write (15, *) "alphati5= ", alphati5
         write (15, *) "betati5 = ", betati5
         write (15, *)



c         write(6, 7013)nmodesx, nmodesy
c         write(6, 7113)nwdot


c        write(6, *)"nprow = ", nprow
c        write(6, *)"npcol = ", npcol
c        write(6, *)"n_bin = ", n_bin

c         write(6, *) "i_write = ", i_write
c        write(15, *)"i_write = ", i_write


         write(6, 1815)te0
         write(6, 1821)ti0

         write(6, 7217)qavg0
         write(6, 7014)lmax
         write(6,17014)lmaxe

         write(6, 7015)ibessel
         write(6, 7115)nzfun
         write(6, 71160)xnuome
         write(6, 71161)xnuomi
c         write(6, 7016)rhoi1overl
c         write(6, 7017)rhoi10
         write(6, 7217)qavg0
         write(6, 1013)nphi
         write(6, 1321)wphase
         write(6, 1323)vthe
         write(6, 1021)rnz
         write(6, 1882)rt_init
         write(6, 1822)aplasm
         write(6, 1823)rant
         write(6, 1889)b0_init
         write(6, 6813)xn0
         write(6, 1813)xn1
         write(6, 1814)xn2
         write(6, 1834)xn3

         write(6, 2222) 'omgrf',    omgrf,'hertz' !1012
         write(6, 2222) 'frequency',xnurf,'hertz' !1009
         write(6, 2223) 'nphi',     nphi, ' '     !1013
         write(6, 1321)wphase
         write(6, 1322)vphase
         write(6, 1323)vthe
         write(6, 1714)xk0
         write(6, 1016)xnuead
         write(6, 1017)xnu1ad
         write(6, 1018)xnu2ad
         write(6, 1020)nnodex, nnodey

         write(6, *) "iprofile = ", iprofile
         write(6, *) "psilim = ", psilim


         write(15, 162)
c         write(15, 7013)nmodesx, nmodesy
         write(15, 7113)nwdot


c         write(15,*)"nprow = ", nprow
c         write(15,*)"npcol = ", npcol

         write(15, 1815)te0
         write(15, 1821)ti0

         write(15, 7217)qavg0
         write(15, 7014)lmax
         write(15,17014)lmaxe

         write(15, 7015)ibessel
         write(15, 7115)nzfun
         write(15, 71160)xnuome
         write(15, 71161)xnuomi
c         write(15, 7016)rhoi1overl
c         write(15, 7017)rhoi10
         write(15, 7217)qavg0
         write(15, 1013)nphi
         write(15, 1321)wphase
         write(15, 1323)vthe
         write(15, 1021)rnz
         write(15, 1882)rt_init
         write(15, 1822)aplasm
         write(15, 1823)rant
         write(15, 1889)b0_init
         write(15, 6813)xn0
         write(15, 1813)xn1
         write(15, 1814)xn2
         write(15, 1834)xn3

         write(15, 1012)omgrf
         write(15, 1009)xnurf
         write(15, 1013)nphi
         write(15, 1321)wphase
         write(15, 1322)vphase
         write(15, 1323)vthe
         write(15, 1714)xk0
         write(15, 1016)xnuead
         write(15, 1017)xnu1ad
         write(15, 1018)xnu2ad
         write(15, 1020)nnodex, nnodey

         write(15, *) "iprofile = ", iprofile
         write(15, *) "psilim = ", psilim
      endif

      tlimj_sp(0)   = telim  * q
      tlimj_sp(1)   = tilim  * q
      tlimj_sp(2)  = ti2lim * q
      tlimj_sp(3)  = ti3lim * q
      tlimj_sp(4)  = ti4lim * q
      tlimj_sp(5)  = ti5lim * q
      tlimj_sp(6)  = ti6lim * q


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

 9318    format(a128)
         rt = rmaxis

         r0 = rmaxis
         z0 = zmaxis

         if (myid==0)then
            write (6, *) "rwleft  = ", rwleft
            write (6, *) "rwright = ", rwright
            write (6, *) "ybottom = ", ybottom
            write (6, *) "ytop    = ", ytop

            write (15, *)
            write (15, *) "rwleft  = ", rwleft
            write (15, *) "rwright = ", rwright
            write (15, *) "ybottom = ", ybottom
            write (15, *) "ytop    = ", ytop

            write (6, *) "eqdsk       = ", eqdsk
            write (15, *) "eqdsk       = ", eqdsk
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
            if(n_prof_flux .eq. 0)write(6, *)'use sqrt(poloidal flux)'
            if(n_prof_flux .ne. 0)write(6, *)'use sqrt(toroidal flux)'

            write(15, 1321)wphase
            write(15, 1323)vthe
c            write(15, 1022)rnz

            write(6, 1321)wphase
            write(6, 1323)vthe
c            write(6, 1022)rnz

            write(6, 1812)rt
            write(6, 1809)b0
            write(6, *) "rmaxis = ", rmaxis
            write(6, *) "zmaxis = ", zmaxis

            if(n_prof_flux .eq. 0)write(15,*)'use sqrt(poloidal flux)'
            if(n_prof_flux .ne. 0)write(15,*)'use sqrt(toroidal flux)'
            write(15, 1812)rt
            write(15, 1809)b0
         end if


         omgci0_sp(1) = q_sp(1) * b0 / xm_sp(1)
         vthi0_sp(1) = sqrt(2.0 * t0_sp(1) / xm_sp(1))
         rhoi0_sp(1) = vthi0_sp(1) / omgci0_sp(1)
         if(myid==0)write(15, *)"rhoi10 = ", rhoi0_sp(1), t0_sp(1),
     &      xm_sp(1)

         omgci0_sp(2) = q_sp(2) * b0 / xm_sp(2)
         vthi0_sp(2) = sqrt(2.0 * t0_sp(2) / xm_sp(2))
         rhoi0_sp(2) = vthi0_sp(2) / omgci0_sp(2)
         if(myid==0)write(15, *)"rhoi20 = ", rhoi0_sp(2),b0

         omgci0_sp(3) = q_sp(3) * b0 / xm_sp(3)
         vthi0_sp(3) = sqrt(2.0 * t0_sp(3) / xm_sp(3))
         rhoi0_sp(3) = vthi0_sp(3) / omgci0_sp(3)
         if(myid==0)write(15, *)"rhoi30 = ", rhoi0_sp(3)

         omgci0_sp(4) = q_sp(4) * b0 / xm_sp(4)
         vthi0_sp(4) = sqrt(2.0 * t0_sp(4) / xm_sp(4))
         rhoi0_sp(4) = vthi0_sp(4) / omgci0_sp(4)
         if(myid==0)write(15, *)"rhoi40 = ", rhoi0_sp(4)

         omgci0_sp(5) = q_sp(5) * b0 / xm_sp(5)
         vthi0_sp(5) = sqrt(2.0 * t0_sp(5) / xm_sp(5))
         rhoi0_sp(5) = vthi0_sp(5) / omgci0_sp(5)
         if (myid==0) write(15, *) "rhoi50 = ", rhoi0_sp(5)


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

               sqx = sqrt(1.0 - bxn(i,j)**2)

               uxx(i, j) =   sqx
               uxy(i, j) = - bxn(i, j) * byn(i, j) / sqx
               uxz(i, j) = - bxn(i, j) * bzn(i, j) / sqx
               uyx(i, j) =   0.0
               uyy(i, j) =   bzn(i, j) / sqx
               uyz(i, j) = - byn(i, j) / sqx
               uzx(i, j) =   bxn(i, j)
               uzy(i, j) =   byn(i, j)
               uzz(i, j) =   bzn(i, j)
!     Urot = reshape((/
!    &       sqx, -bxn(i,j)*byn(i,j)/sqx, -bxn(i,j)*bzn(i,j)/sqx,
!    &       0.0,  bzn(i,j)/sqx,          -byn(i,j)/sqx
!    &  bxn(i,j),  byn(i,j),               bzn(i,j)
!               /), shape(Urot))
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

               dxbx = bx(i,j) * (1. / capr(i) + dxfrho / frho)

               dybx = - b0 * xiota0 * capr(i)
     &             / rt**2 / ekappa**2 * frho + bx(i,j) / frho * dyfrho

               dxxbx = dxbx**2 / bx(i,j) + bx(i,j) * (-1.0 / capr(i)**2
     &            - (dxfrho / frho)**2 + dxxfrho / frho)

               dyybx = - b0 * xiota0 * capr(i)
     &             / rt**2 / ekappa**2 * dyfrho + dybx * dyfrho / frho
     &             + bx(i,j) * (- dyfrho**2 / frho**2 + dyyfrho / frho)

               dxybx = dxbx * dybx / bx(i,j) + bx(i,j) * (
     &            - dxfrho * dyfrho / frho**2 + dxyfrho / frho)



               dxby = xiota0 * b0 * capr(i) / rt**2 * frho
     &                                       + by(i,j) / frho * dxfrho
               dyby = xiota0 * b0 * 2.0 * y(j) / rt**2
     &                    / ekappa**2 * frho + by(i,j) / frho * dyfrho

               dxxby =  xiota0 * b0 / rt**2 * (frho + capr(i) * dxfrho)
     &            + dxby * dxfrho / frho  + by(i,j) *
     &                        ( - (dxfrho / frho)**2  + dxxfrho / frho)
               dyyby =  xiota0 * b0 * 2.0 / rt**2 / ekappa**2
     &                * (frho + y(j) * dyfrho) + dyby * dyfrho / frho
     &            + by(i,j) * (- (dyfrho / frho)**2  + dyyfrho / frho)
               dxyby =  xiota0 * b0 * capr(i) / rt**2 * dyfrho +
     &             dyby * dxfrho / frho + by(i,j) *
     &                (- dxfrho * dyfrho / frho**2  + dxyfrho / frho)


               dxbz = - bz(i,j) / capr(i)
               dxxbz = - dxbz / capr(i) + bz(i,j) / capr(i)**2
               dybz = 0.0
               dyybz = 0.0
               dxybz = 0.0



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

               dxbmod = bxn(i,j) * dxbx
     &                + byn(i,j) * dxby
     &                + bzn(i,j) * dxbz
               dybmod = bxn(i,j) * dybx
     &                + byn(i,j) * dyby
     &                + bzn(i,j) * dybz

               dxbxn = bxn(i,j) * (dxbx / bx(i,j) - dxbmod / bmod(i,j))
               dybxn = bxn(i,j) * (dybx / bx(i,j) - dybmod / bmod(i,j))

               dxbyn = byn(i,j) * (dxby / by(i,j) - dxbmod / bmod(i,j))
               dybyn = byn(i,j) * (dyby / by(i,j) - dybmod / bmod(i,j))

               dxbzn = bzn(i,j) * (dxbz / bz(i,j) - dxbmod / bmod(i,j))
               dybzn = bzn(i,j) * (dybz / bz(i,j) - dybmod / bmod(i,j))



               dxxbmod = dxbxn * dxbx
     &                 + dxbyn * dxby
     &                 + dxbzn * dxbz
     &                 + bxn(i,j) * dxxbx
     &                 + byn(i,j) * dxxby
     &                 + bzn(i,j) * dxxbz
               dyybmod = dybxn * dybx
     &                 + dybyn * dyby
     &                 + dybzn * dybz
     &                 + bxn(i,j) * dyybx
     &                 + byn(i,j) * dyyby
     &                 + bzn(i,j) * dyybz
               dxybmod = dybxn * dxbx
     &                 + dybyn * dxby
     &                 + dybzn * dxbz
     &                 + bxn(i,j) * dxybx
     &                 + byn(i,j) * dxyby
     &                 + bzn(i,j) * dxybz




               dxxbxn = dxbxn**2 / bxn(i,j)
     &             + bxn(i,j) * (-dxbx**2 / bx(i,j)**2 + dxxbx / bx(i,j)
     &             + (dxbmod / bmod(i,j))**2  - dxxbmod / bmod(i,j))
               dyybxn = dybxn**2 / bxn(i,j)
     &             + bxn(i,j) * (-dybx**2 / bx(i,j)**2 + dyybx / bx(i,j)
     &             + (dybmod / bmod(i,j))**2  - dyybmod / bmod(i,j))
               dxybxn = dxbxn * dybxn / bxn(i,j)
     &             + bxn(i,j) * (- dxbx * dybx / bx(i,j)**2
     &             + dxybx / bx(i,j)
     &             + dxbmod * dybmod / bmod(i,j)**2
     &             - dxybmod / bmod(i,j))


               dxxbyn = dxbyn**2 / byn(i,j)
     &             + byn(i,j) * (-dxby**2 / by(i,j)**2 + dxxby / by(i,j)
     &             + (dxbmod / bmod(i,j))**2  - dxxbmod / bmod(i,j))
               dyybyn = dybyn**2 / byn(i,j)
     &             + byn(i,j) * (-dyby**2 / by(i,j)**2 + dyyby / by(i,j)
     &             + (dybmod / bmod(i,j))**2  - dyybmod / bmod(i,j))
               dxybyn = dxbyn * dybyn / byn(i,j)
     &             + byn(i,j) * (- dxby * dyby / by(i,j)**2
     &             + dxyby / by(i,j)
     &             + dxbmod * dybmod / bmod(i,j)**2
     &             - dxybmod / bmod(i,j))


               dxxbzn = dxbzn**2 / bzn(i,j)
     &             + bzn(i,j) * (-dxbz**2 / bz(i,j)**2 + dxxbz / bz(i,j)
     &             + (dxbmod / bmod(i,j))**2  - dxxbmod / bmod(i,j))
               dyybzn = dybzn**2 / bzn(i,j)
     &             + bzn(i,j) * (-dybz**2 / bz(i,j)**2 + dyybz / bz(i,j)
     &             + (dybmod / bmod(i,j))**2  - dyybmod / bmod(i,j))
               dxybzn = dxbzn * dybzn / bzn(i,j)
     &             + bzn(i,j) * (- dxbz * dybz / bz(i,j)**2
     &             + dxybz / bz(i,j)
     &             + dxbmod * dybmod / bmod(i,j)**2
     &             - dxybmod / bmod(i,j))


               xiota(i,j) = btau(i,j)/ bzeta(i,j) * capr(i) / xntau(i,j)
               if(xiota(i,j) .eq. 0.0) xiota(i,j) = 1.0e-06
               qsafety(i,j) = 1.0 / xiota(i,j)

c               if(j .eq. jequat)write(6, 1312) i, capr(i), btau(i,j),
c     1             bzeta(i,j)

               sqx = sqrt(1.0 - bxn(i,j)**2)

               dxsqx = - bxn(i,j) / sqx * dxbxn
               dysqx = - bxn(i,j) / sqx * dybxn
               dxxsqx =  dxsqx * (dxbxn / bxn(i,j) - dxsqx / sqx)
     &                  - bxn(i,j) / sqx * dxxbxn
               dyysqx =  dysqx * (dybxn / bxn(i,j) - dysqx / sqx)
     &                  - bxn(i,j) / sqx * dyybxn
               dxysqx =  dxsqx * (dybxn / bxn(i,j) - dysqx / sqx)
     &                  - bxn(i,j) / sqx * dxybxn


               uxx(i, j) =   sqx
               uxy(i, j) = - bxn(i, j) * byn(i, j) / sqx
               uxz(i, j) = - bxn(i, j) * bzn(i, j) / sqx
               uyx(i, j) =   0.0
               uyy(i, j) =   bzn(i, j) / sqx
               uyz(i, j) = - byn(i, j) / sqx
               uzx(i, j) =   bxn(i, j)
               uzy(i, j) =   byn(i, j)
               uzz(i, j) =   bzn(i, j)

!     Rotation matrix
!
!       1-bxn^2
!   U =
!        bxn         byn         bzn
!

               dxuxx(i,j)  = dxsqx
               dxxuxx(i,j) = dxxsqx
               dyuxx(i,j)  = dysqx
               dyyuxx(i,j) = dyysqx
               dxyuxx(i,j) = dxysqx


               dxuxy(i,j)  = uxy(i,j) * (dxbxn / bxn(i,j)
     &                                 + dxbyn / byn(i,j) - dxsqx / sqx)
               dyuxy(i,j)  = uxy(i,j) * (dybxn / bxn(i,j)
     &                                 + dybyn / byn(i,j) - dysqx / sqx)
               dxxuxy(i,j) = dxuxy(i,j)**2 / uxy(i,j)
     &               + uxy(i,j) * (dxxbxn / bxn(i,j)
     &                           + dxxbyn / byn(i,j)
     &                           - dxxsqx / sqx  )
     &               - uxy(i,j) * (dxbxn**2 / bxn(i,j)**2
     &                           + dxbyn**2 / byn(i,j)**2
     &                           - dxsqx**2 / sqx**2 )
               dyyuxy(i,j) = dyuxy(i,j)**2 / uxy(i,j)
     &               + uxy(i,j) * (dyybxn / bxn(i,j)
     &                           + dyybyn / byn(i,j)
     &                           - dyysqx / sqx  )
     &               - uxy(i,j) * (dybxn**2 / bxn(i,j)**2
     &                           + dybyn**2 / byn(i,j)**2
     &                           - dysqx**2 / sqx**2 )
               dxyuxy(i,j) = dxuxy(i,j) * dyuxy(i,j) / uxy(i,j)
     &               + uxy(i,j) * (dxybxn / bxn(i,j)
     &                           + dxybyn / byn(i,j)
     &                           - dxysqx / sqx  )
     &               - uxy(i,j) * (dxbxn * dybxn / bxn(i,j)**2
     &                          +  dxbyn * dybyn / byn(i,j)**2
     &                          -  dxsqx * dysqx / sqx**2   )


               dxuxz(i,j)  = uxz(i,j) * (dxbxn / bxn(i,j)
     &                                 + dxbzn / bzn(i,j) - dxsqx / sqx)
               dyuxz(i,j)  = uxz(i,j) * (dybxn / bxn(i,j)
     &                                 + dybzn / bzn(i,j) - dysqx / sqx)
               dxxuxz(i,j) = dxuxz(i,j)**2 / uxz(i,j)
     &               + uxz(i,j) * (dxxbxn / bxn(i,j)
     &                           + dxxbzn / bzn(i,j)
     &                           - dxxsqx / sqx  )
     &               - uxz(i,j) * (dxbxn**2 / bxn(i,j)**2
     &                           + dxbzn**2 / bzn(i,j)**2
     &                           - dxsqx**2 / sqx**2 )
               dyyuxz(i,j) = dyuxz(i,j)**2 / uxz(i,j)
     &               + uxz(i,j) * (dyybxn / bxn(i,j)
     &                           + dyybzn / bzn(i,j)
     &                           - dyysqx / sqx  )
     &               - uxz(i,j) * (dybxn**2 / bxn(i,j)**2
     &                           + dybzn**2 / bzn(i,j)**2
     &                           - dysqx**2 / sqx**2 )
               dxyuxz(i,j) = dxuxz(i,j) * dyuxz(i,j) / uxz(i,j)
     &               + uxz(i,j) * (dxybxn / bxn(i,j)
     &                           + dxybzn / bzn(i,j)
     &                           - dxysqx / sqx  )
     &               - uxz(i,j) * (dxbxn * dybxn / bxn(i,j)**2
     &                          +  dxbzn * dybzn / bzn(i,j)**2
     &                          -  dxsqx * dysqx / sqx**2   )


               dxuyx(i,j)  = 0.0
               dxxuyx(i,j) = 0.0
               dyuyx(i,j)  = 0.0
               dyyuyx(i,j) = 0.0
               dxyuyx(i,j) = 0.0
!JCW uyy,uzz = 0 for mirror
               dxuyy(i,j) = uyy(i,j) * (dxbzn / bzn(i,j) - dxsqx / sqx)
               dyuyy(i,j) = uyy(i,j) * (dybzn / bzn(i,j) - dysqx / sqx)
               dxxuyy(i,j) = dxuyy(i,j)**2 / uyy(i,j)
     &            + uyy(i,j) * (dxxbzn / bzn(i,j) - dxxsqx / sqx)
     &            - uyy(i,j) * (dxbzn**2 / bzn(i,j)**2
     &                        - dxsqx**2 / sqx**2        )
               dyyuyy(i,j) = dyuyy(i,j)**2 / uyy(i,j)
     &            + uyy(i,j) * (dyybzn / bzn(i,j) - dyysqx / sqx)
     &            - uyy(i,j) * (dybzn**2 / bzn(i,j)**2
     &                        - dysqx**2 / sqx**2        )
               dxyuyy(i,j) = dyuyy(i,j) * dxuyy(i,j) / uyy(i,j)
     &            + uyy(i,j) * (dxybzn / bzn(i,j) - dxysqx / sqx)
     &            - uyy(i,j) * (dxbzn * dybzn / bzn(i,j)**2
     &                        - dxsqx * dysqx / sqx**2        )


               dxuyz(i,j) = uyz(i,j) * (dxbyn / byn(i,j) - dxsqx / sqx)
               dyuyz(i,j) = uyz(i,j) * (dybyn / byn(i,j) - dysqx / sqx)
               dxxuyz(i,j) = dxuyz(i,j)**2 / uyz(i,j)
     &            + uyz(i,j) * (dxxbyn / byn(i,j) - dxxsqx / sqx)
     &            - uyz(i,j) * (dxbyn**2 / byn(i,j)**2
     &                        - dxsqx**2 / sqx**2        )
               dyyuyz(i,j) = dyuyz(i,j)**2 / uyz(i,j)
     &            + uyz(i,j) * (dyybyn / byn(i,j) - dyysqx / sqx)
     &            - uyz(i,j) * (dybyn**2 / byn(i,j)**2
     &                        - dysqx**2 / sqx**2        )
               dxyuyz(i,j) = dxuyz(i,j) * dyuyz(i,j) / uyz(i,j)
     &            + uyz(i,j) * (dxybyn / byn(i,j) - dxysqx / sqx)
     &            - uyz(i,j) * (dxbyn * dybyn / byn(i,j)**2
     &                        - dxsqx * dysqx / sqx**2        )


               dxuzx(i,j)  = dxbxn
               dxxuzx(i,j) = dxxbxn
               dyuzx(i,j)  = dybxn
               dyyuzx(i,j) = dyybxn
               dxyuzx(i,j) = dxybxn


               dxuzy(i,j)  = dxbyn
               dxxuzy(i,j) = dxxbyn
               dyuzy(i,j)  = dybyn
               dyyuzy(i,j) = dyybyn
               dxyuzy(i,j) = dxybyn


               dxuzz(i,j)  = dxbzn
               dxxuzz(i,j) = dxxbzn
               dyuzz(i,j)  = dybzn
               dyyuzz(i,j) = dyybzn
               dxyuzz(i,j) = dxybzn

*              -----
*              Exact:
*              -----
c               gradprlb(i,j) = uzx(i,j) * dxbmod + uzy(i,j) * dybmod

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
     &   UPERP_work(nuper), UPARA_work(nupar), f(nuper, nupar),
     &   dfduper(nuper, nupar), dfdupar(nuper, nupar), fperp(nuper))
      UPERP = 0.0
      UPARA = 0.0
      UPERP_work = 0.0
      UPARA_work = 0.0
      f = 0.0
      dfduper = 0.0
      dfdupar = 0.0

      if (any(ndist_sp .ne. 0)) then
         allocate(f_cql_cart_sp(nuper, nupar, n_psi_dim, 0:6),
     &      df_cql_uprp_sp(nuper, nupar, n_psi_dim, 0:6),
     &      df_cql_uprl_sp(nuper, nupar, n_psi_dim, 0:6))
         f_cql_cart_sp = 0.0
         df_cql_uprp_sp = 0.0
         df_cql_uprl_sp = 0.0

         call profstart('CQL3D distributions')
         call blacs_barrier(icontxt, 'All')



         if (ndist_sp(1) .eq. 1) call read_distribution(1, netcdf_file1,
     &      xm_sp(1), vc1_mks_cql3d, vc_cgs_cql3d_sp(1), vc_mks_sp(1),
     &      f_cql_cart_sp(:,:,:,1), df_cql_uprp_sp(:,:,:,1),
     &      df_cql_uprl_sp(:,:,:,1))
         if (ndist_sp(2) .eq. 1) call read_distribution(2, netcdf_file2,
     &      xm_sp(2), vc2_mks_cql3d, vc_cgs_cql3d_sp(2), vc_mks_sp(2),
     &      f_cql_cart_sp(:,:,:,2), df_cql_uprp_sp(:,:,:,2),
     &      df_cql_uprl_sp(:,:,:,2))

         call profend('CQL3D distributions')

         if(myid==0)then
            WRITE (6,*)
            WRITE (6,*) "nuper = ",  nuper
            WRITE (6,*) "nupar = ",  nupar
            WRITE (6,*) "n_psi = ",  n_psi

            WRITE (6,*)
            WRITE (6,*) "vce_mks = ", vc_mks_sp(0)
            WRITE (6,*) "vc1_mks = ", vc_mks_sp(1), vc1_mks_cql3d
            WRITE (6,*) "vc2_mks = ", vc_mks_sp(2)
            WRITE (6,*) "vc3_mks = ", vc_mks_sp(3)
            WRITE (6,*) "vc4_mks = ", vc_mks_sp(4)
            WRITE (6,*) "vc5_mks = ", vc_mks_sp(5)
            WRITE (6,*) "vc6_mks = ", vc_mks_sp(6)

            write(6, *)
            write(6, *) "rho/a(i_psi)"
            write(6, 310) (rho_a(i_psi), i_psi = 1, n_psi)

            write(6, *)
            write(6, *) "uperp ="
            write(6, 310) (uperp(i_uperp), i_uperp = 1, nuper)

            write(6, *)
            write(6, *) "upara ="
            write(6, 310) (upara(i_upara), i_upara = 1, nupar)



            WRITE (15,*)
            WRITE (15,*) "nuper = ",  nuper
            WRITE (15,*) "nupar = ",  nupar
            WRITE (15,*) "n_psi = ",  n_psi

            WRITE (15,*)
            WRITE (15,*) "vce_mks = ", vc_mks_sp(0)
            WRITE (15,*) "vc1_mks = ", vc_mks_sp(1)
            WRITE (15,*) "vc2_mks = ", vc_mks_sp(2)
            WRITE (15,*) "vc3_mks = ", vc_mks_sp(3)
            WRITE (15,*) "vc4_mks = ", vc_mks_sp(4)
            WRITE (15,*) "vc5_mks = ", vc_mks_sp(5)
            WRITE (15,*) "vc6_mks = ", vc_mks_sp(6)

            write(15, *)
            write(15, *) "rho/a(i_psi)"
            write(15, 310) (rho_a(i_psi), i_psi = 1, n_psi)

            write(15, *)
            write(15, *) "uperp ="
            write(15, 310) (uperp(i_uperp), i_uperp = 1, nuper)

            write(15, *)
            write(15, *) "upara ="
            write(15, 310) (upara(i_upara), i_upara = 1, nupar)
         end if
      else

c        not used, but passed as arguments
         allocate(df_cql_uprp_sp(1, 1, 1, 0:6),
     &            df_cql_uprl_sp(1, 1, 1, 0:6))
      end if

      xmax = rwright - rwleft  !JCW check inputs
      ymax = ytop - ybottom

      if (allocated(f_cql_cart_sp)) deallocate(f_cql_cart_sp)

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

         write(6, *) "jmid = ", jmid
         write(15, *) "jmid = ", jmid

         write(6, *)  "psio = ", psio
         write(15, *) "psio = ", psio
         write(6, *)  "psi_tor_max = ", psi_tor_max
         write(15, *) "psi_tor_max = ", psi_tor_max

         write(15, *)"rt = ", rt
         write(15, *)"b0 = ", b0
         write(15, *)"dx = ", dx
         write(15, *)"dy = ", dy
         write(15, *)"drho = ", drho

         write(15, *)
         write(15, *) "     i    capr  rhoij  capr_bpol  capr_bpol_mid2"
         write(15, *)

         write(6, *)
         write(6, *)  "     i    capr  rhoij  capr_bpol  capr_bpol_mid2"
         write(6, *)

         do i = 1, nnodex
            write(6,  1312)i, capr(i), rho(i, jequat),
     &                   capr_bpol(i, jequat), capr_bpol_mid2(i, jequat)
            write(15, 1312)i, capr(i), rho(i, jequat),
     &                   capr_bpol(i, jequat), capr_bpol_mid2(i, jequat)
         end do

         write(15, *)
         write(15, *) "     n   capr_bpol_mid"

         write(6, *)
         write(6, *)  "     n   capr_bpol_mid"

         do n = 1, nnoderho
            write(6,  1312)n, capr_bpol_mid(n)
            write(15, 1312)n, capr_bpol_mid(n)
         end do

      end if




*     -----------------------
*     Calculate bmod_mid(i,j)
*     -----------------------
      do i = 1, nnodex
         do j = 1, nnodey
            call midplane(i, j, bmod, bmod_mid(i,j), rho,
     &                nxmx, nymx, nnodex, nnodey, capr, rt, b0, jmid)
!         if(myid==0) write(*,*)'bratio',i,j,rho(i,j),
!     &          bmod_mid(i,j),bmod(i,j),rt,b0,jmid
         end do
      end do

      call polavg(bmod_mid, bmod_midavg, rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvolp, fvol)


      if (myid==0)then

         write(6, *)
         write(15, *)

         do i = 1, nnodex
            do j = 1, nnodey
              if(j .eq. jequat) then
                 write(6,  1312)i, x(i), bmod(i, j), bmod_mid(i, j)
                 write(15, 1312)i, x(i), bmod(i, j), bmod_mid(i, j)
              end if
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

      xjx = 0 ; xjy = 0 ; xjz = 0
      nant_loop: do k = 1, nant

      iant=int((rant - rwleft) / dx) + 1
      if (iant > nnodex .or. iant < 1) stop 'iant out of bounds'
      jant=int((yant(k) - ybottom) / dy) + 1
      if (jant > nnodey .or. jant < 1) stop 'jant out of bounds'      
      if(rant .ne. 0.0 .and. k==1 .and. curved_ant) then
         psiant = psi(iant, jant) !change jequat to jant
      end if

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

*           ------------------------
*           Curved antenna (default)
*           ------------------------
            if(curved_ant) then
               gausspsi = exp(-( psi(i,j) - psiant)**2 / dpsiant**2)
            end if

*           ----------------
*           Straight antenna
*           -----------------
            if(.not.curved_ant) then
               gausspsi   = exp(-(capr(i) -   rant)**2 / dpsiant**2)
            end if

            shapey = 0.0
            deltay = y(j) - yant(k)

            if(i_antenna .eq. 0 .or. i_antenna .eq. 1) then

               if (capr(i) .gt. rt) then !select lfs in tokamak

*                 ------------------------------------------------
*                 if(i_antenna .eq. 0) antenna current is Gaussian
*                 ------------------------------------------------

                  if (i_antenna .eq. 0) then
                     shapey = exp(- deltay**2 / yant_max**2)
                  end if


*                 ---------------------------------------------------
*                 if(i_antenna .eq. 1) antenna current is cos(ky * y)  (DEFAULT)
*                 ---------------------------------------------------
c                  antlc = pi / (xk0 * antlen)
                  if (i_antenna.eq.1 .and. abs(deltay).lt.yant_max)then
                     shapey = cos(xk0 * antlc * abs(deltay))
                  end if


               end if

               Ix = - dpsidy / gradpsi * cos_antang
               Iy =   dpsidx / gradpsi * cos_antang
               Iz =   sin_antang

               xjx(i,j) = xjx(i,j)+xjantx * shapey  * gausspsi *
     &             Ix * exp(zi*phaseant(k))*ampant(k)
               xjy(i,j) = xjy(i,j)+xjanty * shapey  * gausspsi * 
     &             Iy * exp(zi*phaseant(k))*ampant(k)
               xjz(i,j) = xjz(i,j)+xjantz * shapey  * gausspsi * 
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

               shapen = 0.0
               shapen2 = 0.0
               shapen3 = 0.0
               shapen4 = 0.0
               shapen5 = 0.0
               shapen6 = 0.0
               shapen_slo = 0.0

               shapete = 0.0
               shapeti = 0.0
               shapeti2 = 0.0
               shapeti3 = 0.0
               shapeti4 = 0.0
               shapeti5 = 0.0
               shapeti6 = 0.0


               if(rho(i,j) .le. rholim)then

                  shapen  = 1.0 - rho(i,j)**betan
                  shapen2 = 1.0 - rho(i,j)**betan2
                  shapen3 = 1.0 - rho(i,j)**betan3
                  shapen4 = 1.0 - rho(i,j)**betan4
                  shapen5 = 1.0 - rho(i,j)**betan5
                  shapen6 = 1.0 - rho(i,j)**betan6
                  shapen_slo =  1.0 - rho(i,j)**betan_slo

                  shapete  = 1.0 - rho(i,j)**betate
                  shapeti  = 1.0 - rho(i,j)**betati
                  shapeti2 = 1.0 - rho(i,j)**betati2
                  shapeti3 = 1.0 - rho(i,j)**betati3
                  shapeti4 = 1.0 - rho(i,j)**betati4
                  shapeti5 = 1.0 - rho(i,j)**betati5
                  shapeti6 = 1.0 - rho(i,j)**betati6

               end if


               xn_sp(i,j, 0) =
     &            xnlim  + (xn0 - xnlim)  * shapen**alphan   * flimiter
               xn_sp(i,j, 2) =
     &            xn2lim + (xn2 - xn2lim) * shapen2**alphan2 * flimiter
               xn_sp(i,j, 3) =
     &            xn3lim + (xn3 - xn3lim) * shapen3**alphan3 * flimiter
               xn_sp(i,j, 4) =
     &            xn4lim + (xn4 - xn4lim) * shapen4**alphan4 * flimiter
               xn_sp(i,j, 5) =
     &            xn5lim + (xn5 - xn5lim) * shapen5**alphan5 * flimiter
               xn_sp(i,j, 6) =
     &            xn6lim + (xn6 - xn6lim) * shapen6**alphan6 * flimiter
               xn_sp(i,j, 7) =
     &            xnslolim + (xnslo - xnslolim) * shapen_slo**alphan_slo
     &                                                        * flimiter

               nmin2 = xn2lim / xnlim * nmin
               nmin3 = xn3lim / xnlim * nmin
               nmin4 = xn4lim / xnlim * nmin
               nmin5 = xn5lim / xnlim * nmin
               nmin6 = xn6lim / xnlim * nmin
               nminslo = xnslolim / xnlim * nmin


               if(rho(i,j) .gt. rholim) then
                  drho1 = rho(i,j) - rholim
                  xn_sp(i,j, 0) = nmin +
     &                  (xnlim - nmin) * exp(- drho1 / scrape)
                  xn_sp(i,j, 2) = nmin2 +
     &                  (xn2lim - nmin2) * exp(- drho1 / scrape)
                  xn_sp(i,j, 3) = nmin3 +
     &                  (xn3lim - nmin3) * exp(- drho1 / scrape)
                  xn_sp(i,j, 4) = nmin4 +
     &                  (xn4lim - nmin4) * exp(- drho1 / scrape)
                  xn_sp(i,j, 5) = nmin5 +
     &                  (xn5lim - nmin6) * exp(- drho1 / scrape)
                  xn_sp(i,j, 6) = nmin6 +
     &                  (xn6lim - nmin6) * exp(- drho1 / scrape)
                  xn_sp(i,j, 7) = nminslo +
     &                  (xnslolim - nminslo) * exp(- drho1 / scrape)
              end if


               xn_sp(i, j, 1) = (xn_sp(i, j, 0) - z_sp(2) * xn_sp(i, j,
     &            2)
     &                                  - z_sp(3) * xn_sp(i, j, 3)
     &                                  - z_sp(4) * xn_sp(i, j, 4)
     &                                  - z_sp(5) * xn_sp(i, j, 5)
     &                                  - z_sp(6) * xn_sp(i, j, 6)
     &                               - z_sp(7) * xn_sp(i, j,
     &                               7)   ) / z_sp(1)

               if (xn_sp(i, j, 1) .le. 0.0) then
                  xn_sp(i, j, 1) = 1.0e-10
                  if(myid .eq.0) write(6, *) xn_sp(i,j, 0), xn_sp(i,j,
     &               1),
     &               xn_sp(i,j, 2), xn_sp(i,j, 3), xn_sp(i,j, 4),
     &               xn_sp(i,j, 5),
     &               xn_sp(i,j, 6), xn_sp(i,j, 7)
                  stop 3
               end if



               eta_sp(2) = xn2 / xn0
               eta_sp(3) = xn3 / xn0
               eta_sp(4) = xn4 / xn0
               eta_sp(5) = xn5 / xn0
               eta_sp(6) = xn6 / xn0
               eta_sp(7) = xnslo / xn0

               eta_sp(1) = 1.0 / z_sp(1) * (1.0 - z_sp(2) * eta_sp(2) -
     &            z_sp(3) * eta_sp(3)
     &                    - z_sp(4) * eta_sp(4) - z_sp(5) * eta_sp(5) -
     &                    z_sp(6) * eta_sp(6)
     &                                            - z_sp(7) * eta_sp(7))
               xn1 = eta_sp(1) * xn0

               xkt_sp(i,j, 0) =
     &            tlimj_sp(0) + (t0_sp(0) - tlimj_sp(0)) *
     &            shapete**alphate * flimiter
               xkt_sp(i,j, 1) =
     &            tlimj_sp(1) + (t0_sp(1) - tlimj_sp(1)) *
     &            shapeti**alphati * flimiter
               xkt_sp(i,j, 2) =
     &            tlimj_sp(2) + (t0_sp(2) - tlimj_sp(2)) *
     &            shapeti2**alphati2
     &                                                      * flimiter
               xkt_sp(i,j, 3) =
     &            tlimj_sp(3) + (t0_sp(3) - tlimj_sp(3)) *
     &            shapeti3**alphati3
     &                                                      * flimiter
               xkt_sp(i,j, 4) =
     &            tlimj_sp(4) + (t0_sp(4) - tlimj_sp(4)) *
     &            shapeti4**alphati4
     &                                                      * flimiter
               xkt_sp(i,j, 5) =
     &            tlimj_sp(5) + (t0_sp(5) - tlimj_sp(5)) *
     &            shapeti5**alphati5
     &                                                      * flimiter
               xkt_sp(i,j, 6) =
     &            tlimj_sp(6) + (t0_sp(6) - tlimj_sp(6)) *
     &            shapeti6**alphati6
     &                                                      * flimiter

               Temin0 = Temin * q * 1.0e+3
               Tmini =  tlimj_sp(1)  / tlimj_sp(0) * Temin0
               Tmini2 = tlimj_sp(2) / tlimj_sp(0) * Temin0
               Tmini3 = tlimj_sp(3) / tlimj_sp(0) * Temin0
               Tmini4 = tlimj_sp(4) / tlimj_sp(0) * Temin0
               Tmini5 = tlimj_sp(5) / tlimj_sp(0) * Temin0
               Tmini6 = tlimj_sp(6) / tlimj_sp(0) * Temin0

               if(rho(i,j) .gt. rholim) then
                  xkt_sp(i,j, 0)  = tlimj_sp(0)
                  xkt_sp(i,j, 1)  = tlimj_sp(1)
                  xkt_sp(i,j, 2) = tlimj_sp(2)
                  xkt_sp(i,j, 3) = tlimj_sp(3)
                  xkt_sp(i,j, 4) = tlimj_sp(4)
                  xkt_sp(i,j, 5) = tlimj_sp(5)
                  xkt_sp(i,j, 6) = tlimj_sp(6)
                  drho1 = rho(i,j) - rholim
c                  xkte(i,j) = Temin0 +
c     &                  (telimj - Temin0) * exp(- drho1 / scrape)
c                 xkti(i,j) = Tmini +
c     &                  (tilimj - Tmini) * exp(- drho1 / scrape)
c                 xkti2(i,j) = Tmini2 +
c     &                  (ti2limj - Tmini2) * exp(- drho1 / scrape)
c                 xkti3(i,j) = Tmini3 +
c     &                  (ti3limj - Tmini3) * exp(- drho1 / scrape)
c                 xkti4(i,j) = Tmini4 +
c     &                  (ti4limj - Tmini4) * exp(- drho1 / scrape)
c                 xkti5(i,j) = Tmini5 +
c     &                  (ti5limj - Tmini5) * exp(- drho1 / scrape)
c                 xkti6(i,j) = Tmini6 +
c     &                  (ti6limj - Tmini6) * exp(- drho1 / scrape)
               end if

            end if
*          --------------------
*           end iprofile .eq. 3:
*          --------------------


            if (iprofile .eq. 1 .or. iprofile .eq. 2) then


               xn1 = xn0 / z_sp(1) * (1.0 - z_sp(2) * eta  - z_sp(3) *
     &            eta_sp(3)
     &                   - z_sp(4) * eta_sp(4) - z_sp(5) * eta_sp(5) -
     &                   z_sp(6) * eta_sp(6)
     &                                             - z_sp(7) *
     &                                             eta_sp(7))
               eta_sp(1) = xn1 / xn0
               xn0_sp(2) = xn0 * eta
               eta_sp(2) = xn0_sp(2) / xn0
               xn3 = xn0 * eta_sp(3)
               xn4 = xn0 * eta_sp(4)
               xn5 = xn0 * eta_sp(5)
               xn6 = xn0 * eta_sp(6)

               xn_slo = xn0 * eta_sp(7)

               gaussian_ne  = exp(-psi(i,j) / psipne)
               gaussian_te  = exp(-psi(i,j) / psipte)
               gaussian_ti1 = exp(-psi(i,j) / psipti1)
               gaussian_ti2 = exp(-psi(i,j) / psipti2)
               gaussian_ti3 = exp(-psi(i,j) / psipti3)
               gaussian_ti4 = exp(-psi(i,j) / psipti4)
               gaussian_ti5 = exp(-psi(i,j) / psipti5)
               gaussian_ti6 = exp(-psi(i,j) / psipti6)

               parabola = (1. - psi(i,j) / psilim)
               if (parabola .le. 0.0) parabola = 0.0


               if(iprofile .eq. 1) shape = gaussian_ne
               if(iprofile .eq. 2) shape = parabola * flimiter


               xn_sp(i,j, 0)  = xnlim +  (xn0 - xnlim) * shape**alphan
               xn_sp(i, j, 2) = xn_sp(i, j, 0) * eta_sp(2)
               xn_sp(i, j, 3) = xn_sp(i, j, 0) * eta_sp(3)
               xn_sp(i, j, 4) = xn_sp(i, j, 0) * eta_sp(4)
               xn_sp(i, j, 5) = xn_sp(i, j, 0) * eta_sp(5)
               xn_sp(i, j, 6) = xn_sp(i, j, 0) * eta_sp(6)
               xn_sp(i, j, 7) = xn_sp(i,j, 0) * eta_sp(7)

               xn_sp(i, j, 1) = (xn_sp(i, j, 0) - z_sp(2) * xn_sp(i, j,
     &            2)
     &                                  - z_sp(3) * xn_sp(i, j, 3)
     &                                  - z_sp(4) * xn_sp(i, j, 4)
     &                                  - z_sp(5) * xn_sp(i, j, 5)
     &                                  - z_sp(6) * xn_sp(i, j, 6)
     &                               - z_sp(7) * xn_sp(i, j,
     &                               7)   ) / z_sp(1)

               if (xn_sp(i, j, 1) .le. 0.0) xn_sp(i, j, 1) = 1.0e-10


               xkt_sp(i,j, 0)  = tlimj_sp(0) +  (t0_sp(0) -
     &            tlimj_sp(0)) * shape**alphate
               xkt_sp(i,j, 1)  = tlimj_sp(1) +  (t0_sp(1) -
     &            tlimj_sp(1)) * shape**alphati
               xkt_sp(i,j, 2) = tlimj_sp(2) + (t0_sp(2) - tlimj_sp(2))
     &            * shape**alphati
               xkt_sp(i,j, 3) = tlimj_sp(3) + (t0_sp(3) - tlimj_sp(3))
     &            * shape**alphati
               xkt_sp(i,j, 4) = tlimj_sp(4) + (t0_sp(4) - tlimj_sp(4))
     &            * shape**alphati
               xkt_sp(i,j, 5) = tlimj_sp(5) + (t0_sp(5) - tlimj_sp(5))
     &            * shape**alphati
               xkt_sp(i,j, 6) = tlimj_sp(6) + (t0_sp(6) - tlimj_sp(6))
     &            * shape**alphati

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

*        ------------------------------------------------------------
*        Optional: change from stored energy to equivalent kT/e (keV)
*        ------------------------------------------------------------
c        do n = 1, ndata
c            s_t_s(n,2) = (s_t_s(n,2) + s_t_s(n,3)) * 1.0 e+06
c     &                         / q / s_n_s(n,2) * 2./ 3./ 1.e+03
c            s_t_s(n,3) = s_t_s(n,3) / q / s_n_s(n,3) * 2./ 3./ 1.e+03
c            s_t_s(n,4) = s_t_s(n,4) / q / s_n_s(n,4) * 2./ 3./ 1.e+03
c            s_t_s(n,0) = s_t_s(n,0) * 2.5
c        end do



*        -------------------------
*        Optional: modify profiles
*        -------------------------

         go to 5009
         rho0 = 0.90
         n1 = 14
         do n = 1, ndata
            rhod(n) = s_rho_n_grid(n)

c           s_n_s(n,0) = s_n_s(n,0) / (1. + (rhod(n) / rho0)**n1)
c           s_n_s(n,1) = s_n_s(n,1) / (1. + (rhod(n) / rho0)**n1)
c           s_n_s(n,2) = s_n_s(n,2) / (1. + (rhod(n) / rho0)**n1)
c           s_n_s(n,3) = s_n_s(n,3) / (1. + (rhod(n) / rho0)**n1)
c           s_n_s(n,4) = s_n_s(n,4) / (1. + (rhod(n) / rho0)**n1)

            s_n_s(n,0) = s_n_s(n,0) * 0.54112554
            s_n_s(n,1) = s_n_s(n,1) * 0.54112554


c           s_t_s(n,0) = s_t_s(n,0) / (1. + (rhod(n) / rho0)**n1)
c           s_t_s(n,1) = s_t_s(n,1) / (1. + (rhod(n) / rho0)**n1)
c           s_t_s(n,2) = s_t_s(n,2) / (1. + (rhod(n) / rho0)**n1)
c           s_t_s(n,3) = s_t_s(n,3) / (1. + (rhod(n) / rho0)**n1)
c           s_t_s(n,4) = s_t_s(n,4) / (1. + (rhod(n) / rho0)**n1)

            s_t_s(n,0) = s_t_s(n,0) * 0.45801527
            s_t_s(n,1) = s_t_s(n,1) * 0.45801527
         end do
 5009    continue


         if(myid==0)then
            write(6, *)
            write(6, *) "ndata = ", s_nrho_n
            write(6, 66164)
66164       format(" " ,5x,"   n  ",3x," rhod ",
     &                 6x,"  ne  ",6x,"  te  ",6x,"  ti1 ",6x," ti2  ",
     &                 6x,"  ti3 ",6x," zeff ",6x,"  n1  ",6x,"  n2  ",
     &                 6x,"  n3  ")
            write(6, *)


            write(15, *)
            write(15, *) "ndata = ", s_nrho_n
            write(15, 66164)
            write(15, *)

            do n = 1, s_nrho_n
               write(6, 1312)n, s_rho_n_grid(n),
     &             s_n_s(n,0), s_t_s(n,0), s_t_s(n,1), s_t_s(n,2),
     &             s_t_s(n,3), s_zeff(n),  s_n_s(n,1), s_n_s(n,2),
     &             s_n_s(n,3)
               write(15, 1312)n, s_rho_n_grid(n),
     &             s_n_s(n,0), s_t_s(n,0), s_t_s(n,1), s_t_s(n,2),
     &             s_t_s(n,3), s_zeff(n),  s_n_s(n,1), s_n_s(n,2),
     &             s_n_s(n,3)
            end do

            ndata = s_nrho_n

            do n = 1, ndata

               rhod(n) = s_rho_n_grid(n)

               tekev(n)  = s_t_s(n,0)
               tikev(n)  = s_t_s(n,1)
               ti2kev(n) = s_t_s(n,2)
               e_beam(n) = s_t_s(n,3)

               xneavg(n) = s_n_s(n,0)
               xn_min(n) = s_n_s(n,2)
               xn_maj(n) = s_n_s(n,1)
               xn_beam(n)= s_n_s(n,3)


               if(eta .gt. 0.0)then
                  xn_min(n) = eta * xneavg(n)
               end if

               if(eta_sp(3) .gt. 0.0)then
                  xn_beam(n) = eta_sp(3) * xneavg(n)
               end if

               xn_maj(n) = (xneavg(n) - z_sp(2) * xn_min(n)
     &                                - z_sp(3) * s_n_s(n,3)
     &                                - z_sp(4) * s_n_s(n,4)
     &                                - z_sp(5) * s_n_s(n,5)
     &                                - z_sp(6) * s_n_s(n,6) ) / z_sp(1)

               xneavg_cgs(n) = xneavg(n) * 1.0e-06
               xn_min_cgs(n) = xn_min(n) * 1.0e-06
               xn_maj_cgs(n) = xn_maj(n) * 1.0e-06
               xn_beam_cgs(n) = xn_beam(n) * 1.0e-06

               zeffavg(n) = s_zeff(n)

c              rhod(n) = sqrt(rhod(n))
            end do


            write(6, *)
            write(6, *) "rhod = "
            write(6, 100) (rhod(n), n = 1, ndata)
            write(6, *)

            write(6, *) "xneavg = "
            write(6, 100) (xneavg(n), n = 1, ndata)
            write(6, *)

            write(6, *) "xn_majority = "
            write(6, 100) (xn_maj(n), n = 1, ndata)
            write(6, *)

            write(6, *) "xn_minority = "
            write(6, 100) (xn_min(n), n = 1, ndata)
            write(6, *)

            write(6, *) "xn_beam = "
            write(6, 100) (xn_beam(n), n = 1, ndata)
            write(6, *)

            write(6, *) "xn_ion4 = "
            write(6, 100) (s_n_s(n,4), n = 1, ndata)
            write(6, *)

            write(6, *) "xn_ion5 = "
            write(6, 100) (s_n_s(n,5), n = 1, ndata)
            write(6, *)

            write(6, *) "xn_ion6 = "
            write(6, 100) (s_n_s(n,6), n = 1, ndata)
            write(6, *)

            write(6, *) "zeffavg = "
            write(6, 100) (zeffavg(n), n = 1, ndata)
            write(6, *)

            write(6, *) "tekev = "
            write(6, 100) (tekev(n), n = 1, ndata)
            write(6, *)

            write(6, *) "tikev = "
            write(6, 100) (tikev(n), n = 1, ndata)
            write(6, *)

            write(6, *) "T_ion2 (keV) = "
            write(6, 100) (s_t_s(n,2), n = 1, ndata)
            write(6, *)

            write(6, *) "T_ion3 (keV) = "
            write(6, 100) (s_t_s(n,3), n = 1, ndata)
            write(6, *)

            write(6, *) "T_ion4 (keV) = "
            write(6, 100) (s_t_s(n,4), n = 1, ndata)
            write(6, *)

            write(6, *) "T_ion5 (keV) = "
            write(6, 100) (s_t_s(n,5), n = 1, ndata)
            write(6, *)

            write(6, *) "T_ion6 (keV) = "
            write(6, 100) (s_t_s(n,6), n = 1, ndata)
            write(6, *)

            write(6, *) "xn_majority_cgs = "
            write(6, 100) (xn_maj_cgs(n), n = 1, ndata)
            write(6, *)

            write(6, *) "xn_minority_cgs = "
            write(6, 100) (xn_min_cgs(n), n = 1, ndata)
            write(6, *)

            write(6, *) "xneavg_cgs = "
            write(6, 100) (xneavg_cgs(n), n = 1, ndata)
            write(6, *)


            write(6, *) "ti2kev = "
            write(6, 100) (ti2kev(n), n = 1, ndata)
            write(6, *)

            write(6, *) "xme = ", xme
            write(6, *) "xmi1 = ", xm_sp(1)
            write(6, *) "xmi2 = ", xm_sp(2)
            write(6, *) "xmi3 = ", xm_sp(3)
            write(6, *) "xmi4 = ", xm_sp(4)
            write(6, *) "xmi5 = ", xm_sp(5)
            write(6, *) "xmi6 = ", xm_sp(6)

            write(6, *) "qe = ", qe
            write(6, *) "qi1 = ", q_sp(1)
            write(6, *) "qi2 = ", q_sp(2)
            write(6, *) "qi3 = ", q_sp(3)
            write(6, *) "qi4 = ", q_sp(4)
            write(6, *) "qi5 = ", q_sp(5)
            write(6, *) "qi6 = ", q_sp(6)

            write(15, *)
            write(15, *) "rhod = "
            write(15, 100) (rhod(n), n = 1, ndata)
            write(15, *)

            write(15, *) "xneavg = "
            write(15, 100) (xneavg(n), n = 1, ndata)
            write(15, *)

            write(15, *) "xn_majority = "
            write(15, 100) (xn_maj(n), n = 1, ndata)
            write(15, *)

            write(15, *) "xn_minority = "
            write(15, 100) (xn_min(n), n = 1, ndata)
            write(15, *)

            write(15, *) "xn_beam = "
            write(15, 100) (xn_beam(n), n = 1, ndata)
            write(15, *)

            write(15, *) "zeffavg = "
            write(15, 100) (zeffavg(n), n = 1, ndata)
            write(15, *)

            write(15, *) "tekev = "
            write(15, 100) (tekev(n), n = 1, ndata)
            write(15, *)

            write(15, *) "tikev = "
            write(15, 100) (tikev(n), n = 1, ndata)
            write(15, *)

            write(15, *) "e_beam = "
            write(15, 100) (e_beam(n), n = 1, ndata)
            write(15, *)

            write(15, *) "xn_majority_cgs = "
            write(15, 100) (xn_maj_cgs(n), n = 1, ndata)
            write(15, *)

            write(15, *) "xn_minority_cgs = "
            write(15, 100) (xn_min_cgs(n), n = 1, ndata)
            write(15, *)

            write(15, *) "xneavg_cgs = "
            write(15, 100) (xneavg_cgs(n), n = 1, ndata)
            write(15, *)


            write(15, *) "ti2kev = "
            write(15, 100) (ti2kev(n), n = 1, ndata)
            write(15, *)

            write(15, *) "xme = ", xme
            write(15, *) "xmi1 = ", xm_sp(1)
            write(15, *) "xmi2 = ", xm_sp(2)
            write(15, *) "xmi3 = ", xm_sp(3)
            write(15, *) "xmi4 = ", xm_sp(4)
            write(15, *) "xmi5 = ", xm_sp(5)
            write(15, *) "xmi6 = ", xm_sp(6)

            write(15, *) "qe = ", qe
            write(15, *) "qi1 = ", q_sp(1)
            write(15, *) "qi2 = ", q_sp(2)
            write(15, *) "qi3 = ", q_sp(3)
            write(15, *) "qi4 = ", q_sp(4)
            write(15, *) "qi5 = ", q_sp(5)
            write(15, *) "qi6 = ", q_sp(6)



         end if
  100    format(1p,6e12.3)


         s_t_s  = q * s_t_s * 1.0e3    !input is kev TEMPS IN JOULES
         Temin0 = q * Temin * 1.0e3    !input is kev TEMPS IN JOULES

         nmin1 = s_n_s(ndata, 1) / s_n_s(ndata, 0) * nmin
         nmin2 = s_n_s(ndata, 2) / s_n_s(ndata, 0) * nmin
         nmin3 = s_n_s(ndata, 3) / s_n_s(ndata, 0) * nmin
         nmin4 = s_n_s(ndata, 4) / s_n_s(ndata, 0) * nmin
         nmin5 = s_n_s(ndata, 5) / s_n_s(ndata, 0) * nmin
         nmin6 = s_n_s(ndata, 6) / s_n_s(ndata, 0) * nmin

         Tmin1 = s_t_s(ndata, 1) / s_t_s(ndata, 0) * Temin0
         Tmin2 = s_t_s(ndata, 2) / s_t_s(ndata, 0) * Temin0
         Tmin3 = s_t_s(ndata, 3) / s_t_s(ndata, 0) * Temin0
         Tmin4 = s_t_s(ndata, 4) / s_t_s(ndata, 0) * Temin0
         Tmin5 = s_t_s(ndata, 5) / s_t_s(ndata, 0) * Temin0
         Tmin6 = s_t_s(ndata, 6) / s_t_s(ndata, 0) * Temin0



*        -----------------------------
*        deposit data on 2D flux grid:
*        -----------------------------

         xn_sp(1:nnodex, 1:nnodey, 0) = 1.0e-10
c        if(nboundary .eq. 0)xnea = s_n_s(ndata,0)

         call flux_to_rz(nnodex,nnodey,s_n_s(1:s_nrho_n,0),
     &        xn_sp(1:nnodex,1:nnodey, 0),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xkt_sp(1:nnodex, 1:nnodey, 0) = 1.0e-10 * q
c        if(nboundary .eq. 0)xkte = s_t_s(ndata,0)

         call flux_to_rz(nnodex,nnodey,s_t_s(1:s_nrho_n,0),
     &        xkt_sp(1:nnodex,1:nnodey, 0),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xn_sp(1:nnodex, 1:nnodey, 1) = 1.0e-10
c        if(nboundary .eq. 0)xn1a = s_n_s(ndata,1)

         call flux_to_rz(nnodex,nnodey,s_n_s(1:s_nrho_n,1),
     &        xn_sp(1:nnodex,1:nnodey, 1),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xkt_sp(1:nnodex, 1:nnodey, 1) = 1.0e-10 * q
c        if(nboundary .eq. 0)xkti = s_t_s(ndata,1)


         call flux_to_rz(nnodex,nnodey,s_t_s(1:s_nrho_n,1),
     &        xkt_sp(1:nnodex,1:nnodey, 1),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xn_sp(1:nnodex, 1:nnodey, 2) = 1.0e-10
c        if(nboundary .eq. 0)xn2a = s_n_s(ndata,2)

         call flux_to_rz(nnodex,nnodey,s_n_s(1:s_nrho_n,2),
     &        xn_sp(1:nnodex,1:nnodey, 2),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xkt_sp(1:nnodex, 1:nnodey, 2) = 1.0e-10 * q
c        if(nboundary .eq. 0)xkti2 = s_t_s(ndata,2)

         call flux_to_rz(nnodex,nnodey,s_t_s(1:s_nrho_n,2),
     &        xkt_sp(1:nnodex,1:nnodey, 2),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xn_sp(1:nnodex, 1:nnodey, 3) = 1.0e-10
c        if(nboundary .eq. 0)xn3a = s_n_s(ndata,3)

         call flux_to_rz(nnodex,nnodey,s_n_s(1:s_nrho_n,3),
     &        xn_sp(1:nnodex,1:nnodey, 3),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xkt_sp(1:nnodex, 1:nnodey, 3) = 1.0e-10 * q
c        if(nboundary .eq. 0)xkti3 = s_t_s(ndata,3)

         call flux_to_rz(nnodex,nnodey,s_t_s(1:s_nrho_n,3),
     &        xkt_sp(1:nnodex,1:nnodey, 3),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xn_sp(1:nnodex, 1:nnodey, 4) = 1.0e-10
c        if(nboundary .eq. 0)xn4a = s_n_s(ndata,4)

         call flux_to_rz(nnodex,nnodey,s_n_s(1:s_nrho_n,4),
     &        xn_sp(1:nnodex,1:nnodey, 4),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xkt_sp(1:nnodex, 1:nnodey, 4) = 1.0e-10 * q
c        if(nboundary .eq. 0)xkti4 = s_t_s(ndata,4)

         call flux_to_rz(nnodex,nnodey,s_t_s(1:s_nrho_n,4),
     &        xkt_sp(1:nnodex,1:nnodey, 4),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xn_sp(1:nnodex, 1:nnodey, 5) = 1.0e-10
c        if(nboundary .eq. 0)xn5a = s_n_s(ndata,5)

         call flux_to_rz(nnodex,nnodey,s_n_s(1:s_nrho_n,5),
     &        xn_sp(1:nnodex,1:nnodey, 5),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xkt_sp(1:nnodex, 1:nnodey, 5) = 1.0e-10 * q
c        if(nboundary .eq. 0)xkti5 = s_t_s(ndata,5)

         call flux_to_rz(nnodex,nnodey,s_t_s(1:s_nrho_n,5),
     &        xkt_sp(1:nnodex,1:nnodey, 5),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xn_sp(1:nnodex, 1:nnodey, 6) = 1.0e-10
c        if(nboundary .eq. 0)xn6a = s_n_s(ndata,6)

         call flux_to_rz(nnodex,nnodey,s_n_s(1:s_nrho_n,6),
     &        xn_sp(1:nnodex,1:nnodey, 6),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))

         xkt_sp(1:nnodex, 1:nnodey, 6) = 1.0e-10 * q
c        if(nboundary .eq. 0)xkti6 = s_t_s(ndata,6)

         call flux_to_rz(nnodex,nnodey,s_t_s(1:s_nrho_n,6),
     &        xkt_sp(1:nnodex,1:nnodey, 6),s_rho_n_grid(1:s_nrho_n),
     &        s_nrho_n, rho(1:nnodex,1:nnodey))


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

                     xn_sp(i,j, 0) = nmin +
     &                  (s_n_s(ndata, 0) - nmin) * exp(- drho1 / scrape)
                     xn_sp(i,j, 1) = nmin1 +
     &                  (s_n_s(ndata, 1) - nmin1) * exp(- drho1/ scrape)
                     xn_sp(i,j, 2) = nmin2 +
     &                  (s_n_s(ndata, 2) - nmin2) * exp(- drho1/ scrape)
                     xn_sp(i,j, 3) = nmin3 +
     &                  (s_n_s(ndata, 3) - nmin3) * exp(- drho1/ scrape)
                     xn_sp(i,j, 4) = nmin4 +
     &                  (s_n_s(ndata, 4) - nmin4) * exp(- drho1/ scrape)
                     xn_sp(i,j, 5) = nmin5 +
     &                  (s_n_s(ndata, 5) - nmin5) * exp(- drho1/ scrape)
                     xn_sp(i,j, 6) = nmin6 +
     &                  (s_n_s(ndata, 6) - nmin6) * exp(- drho1/ scrape)

c                    xnuomea(i,j) = xnuome * exp(+ drho1/ scrape)
c                    xnuomia(i,j) = xnuomi * exp(+ drho1/ scrape)

                     xnuomea(i,j) = xnuome
                     xnuomia(i,j) = xnuomi

                     xkt_sp(i,j, 0) = Temin0 +
     &                  (s_t_s(ndata, 0) -Temin0) * exp(- drho1/ scrape)
                     xkt_sp(i,j, 1) = Tmin1 +
     &                  (s_t_s(ndata, 1) - Tmin1) * exp(- drho1/ scrape)
                     xkt_sp(i,j, 2) = Tmin2 +
     &                  (s_t_s(ndata, 2) - Tmin2) * exp(- drho1/ scrape)
                     xkt_sp(i,j, 3) = Tmin3 +
     &                  (s_t_s(ndata, 3) - Tmin3) * exp(- drho1/ scrape)
                     xkt_sp(i,j, 4) = Tmin4 +
     &                  (s_t_s(ndata, 4) - Tmin4) * exp(- drho1/ scrape)
                     xkt_sp(i,j, 5) = Tmin5 +
     &                  (s_t_s(ndata, 5) - Tmin5) * exp(- drho1/ scrape)
                     xkt_sp(i,j, 6) = Tmin6 +
     &                  (s_t_s(ndata, 6) - Tmin6) * exp(- drho1/ scrape)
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
                     xn_sp(i,j, 0) = 1.0e-10
                     zeff(i,j) = 1.0e-10
                     xn_sp(i,j, 3) = 1.0e-10
                     xn_sp(i,j, 7) = 0.0e-10
                     xkt_sp(i,j, 0) = 1.0e-10 * q
                     xkt_sp(i,j, 1) = 1.0e-10 * q
                     xkt_sp(i,j, 3) = 1.0e-10 * q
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

         if(eta .ge. 1.0e-6) then
            do i = 1, nnodex
               do j = 1, nnodey
                  xn_sp(i,j, 2) = eta * xn_sp(i,j, 0)

*                 ----------------
*                 Cold minority H:
*                 ----------------
*                  xkti2(i,j) = xkti(i,j)

*                 ----------------
*                 Hot minority H:
*                 ----------------
c                 xkti2(i,j) = xkti3(i,j)

               end do
            end do

            do i = 1, nnodex
               do j = 1, nnodey
                  xn_sp(i, j, 1) = (xn_sp(i, j, 0) - z_sp(2) * xn_sp(i,
     &               j, 2)
     &                                  - z_sp(3) * xn_sp(i, j, 3)
     &                                  - z_sp(4) * xn_sp(i, j, 4)
     &                                  - z_sp(5) * xn_sp(i, j, 5)
     &                                  - z_sp(6) * xn_sp(i, j, 6)
     &                               - z_sp(7) * xn_sp(i, j,
     &                               7)   ) / z_sp(1)

                  if (xn_sp(i, j, 1) .le. 0.0) xn_sp(i, j, 1) = 1.0e-10
               end do
            end do

         end if

*        --------------------------------------------------
*        Adjust ni1a for charge neutrality on all processors:
*        --------------------------------------------------
         do i = 1, nnodex
            do j = 1, nnodey
               xn_sp(i, j, 1) = (xn_sp(i, j, 0) - z_sp(2) * xn_sp(i, j,
     &            2)
     &                                  - z_sp(3) * xn_sp(i, j, 3)
     &                                  - z_sp(4) * xn_sp(i, j, 4)
     &                                  - z_sp(5) * xn_sp(i, j, 5)
     &                                  - z_sp(6) * xn_sp(i, j, 6)
     &                               - z_sp(7) * xn_sp(i, j,
     &                               7)   ) / z_sp(1)

               if (xn_sp(i, j, 1) .le. 0.0) xn_sp(i, j, 1) = 1.0e-10
            end do
         end do



         xn0_sp(0) = xn_sp(i0, j0, 0)
         xn0_sp(1) = xn_sp(i0, j0, 1)
         xn0_sp(2) = xn_sp(i0, j0, 2)
         xn0_sp(3) = xn_sp(i0, j0, 3)
         xn0_sp(7) = xn_sp(i0, j0, 7)
         eta_sp(1) = xn0_sp(1) / xn0_sp(0)
         eta_sp(2) = xn0_sp(2) / xn0_sp(0)
         eta_sp(3) = xn0_sp(3) / xn0_sp(0)
         eta_sp(7) = xn0_sp(7) / xn0_sp(0)

         if(myid==0)then
            write(6, 6834)eta_sp(1)
            write(6, 6835)eta_sp(2)
            write(6, 6836)eta_sp(3)

            write(15, 6834)eta_sp(1)
            write(15, 6835)eta_sp(2)
            write(15, 6836)eta_sp(3)
         end if


         call fluxavg3(xn_sp(:,:,0), xnavg_sp(:,0), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(zeff, zeffavg1, rho, nxmx, nymx, nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(xn_sp(:,:,1), xnavg_sp(:,1), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(xn_sp(:,:,2), xnavg_sp(:,2), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(xn_sp(:,:,3), xnavg_sp(:,3), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(xn_sp(:,:,7), xnavg_sp(:,7), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(xkt_sp(:,:,0), xktavg_sp(:,0), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(xkt_sp(:,:,1), xktavg_sp(:,1), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(xkt_sp(:,:,2), xktavg_sp(:,2), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)

         call fluxavg3(xkt_sp(:,:,3), xktavg_sp(:,3), rho, nxmx, nymx,
     &      nrhomax,
     &      nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol)


         xn0_sp(0) = xn_sp(i0, j0, 0)
         xn0_sp(1) = xn_sp(i0, j0, 1)
         xn0_sp(2) = xn_sp(i0, j0, 2)
         xn0_sp(3) = xn_sp(i0, j0, 3)
         xn0_sp(4) = xn_sp(i0, j0, 4)
         xn0_sp(5) = xn_sp(i0, j0, 5)
         xn0_sp(6) = xn_sp(i0, j0, 6)
         xn0_sp(7) = xn_sp(i0, j0, 7)

         eta_sp(1) = xn0_sp(1) / xn0_sp(0)
         eta_sp(2) = xn0_sp(2) / xn0_sp(0)
         eta_sp(3) = xn0_sp(3) / xn0_sp(0)
         eta_sp(4) = xn0_sp(4) / xn0_sp(0)
         eta_sp(5) = xn0_sp(5) / xn0_sp(0)
         eta_sp(6) = xn0_sp(6) / xn0_sp(0)
         eta_sp(7) = xn0_sp(7) / xn0_sp(0)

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

      kperprhoi_sp(1) = 0.0
      kperprhoi_sp(2) = 0.0
      kperprhoi_sp(3) = 0.0
      kperprhoi_sp(4) = 0.0
      kperprhoi_sp(5) = 0.0

      if (eta_sp(1) >= 100.*epsilon(eta_sp(1))) kperprhoi_sp(1) =
     &   kalfven * rhoi0_sp(1)
      if (eta_sp(2) >= 100.*epsilon(eta_sp(1))) kperprhoi_sp(2) =
     &   kalfven * rhoi0_sp(2)
      if (eta_sp(3) >= 100.*epsilon(eta_sp(1))) kperprhoi_sp(3) =
     &   kalfven * rhoi0_sp(3)
      if (eta_sp(4) >= 100.*epsilon(eta_sp(1))) kperprhoi_sp(4) =
     &   kalfven * rhoi0_sp(4)
      if (eta_sp(5) >= 100.*epsilon(eta_sp(1))) kperprhoi_sp(5) =
     &   kalfven * rhoi0_sp(5)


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

      call fluxavg(xn_sp(:,:,0), xnavg_sp(:,0), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xn_sp(:,:,1), xnavg_sp(:,1), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xn_sp(:,:,2), xnavg_sp(:,2), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xn_sp(:,:,3), xnavg_sp(:,3), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xn_sp(:,:,4), xnavg_sp(:,4), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xn_sp(:,:,5), xnavg_sp(:,5), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xn_sp(:,:,6), xnavg_sp(:,6), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xn_sp(:,:,7), xnavg_sp(:,7), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)


      call fluxavg(xkt_sp(:,:,0), xktavg_sp(:,0), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xkt_sp(:,:,1), xktavg_sp(:,1), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xkt_sp(:,:,2), xktavg_sp(:,2), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xkt_sp(:,:,3), xktavg_sp(:,3), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xkt_sp(:,:,4), xktavg_sp(:,4), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xkt_sp(:,:,5), xktavg_sp(:,5), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(xkt_sp(:,:,6), xktavg_sp(:,6), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)


c      call polavg(dldb_tot12, dldbavg, rho, nxmx, nymx, nrhomax,
c     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvolp, fvol)


      if(myid==0) then
         write(6, *)
         write(6, *)"        i    taup        tauii        nustar",
     &                "     epsa         xnea        xkti"
         write(6, *)

         write(15,*)
         write(15,*)"        i    taup        tauii        nustar",
     &                "     epsa         xnea        xkti"
         write(15,*)
      end if

      do i = 1, nnodex
         do j = 1, nnodey

            rhome  = xn_sp(i, j, 0) * xme
            rhomi1 = xn_sp(i, j, 1) * xm_sp(1)
            rhomi2 = xn_sp(i, j, 2) * xm_sp(2)
            rhomi3 = xn_sp(i, j, 3) * xm_sp(3)
            rhomi4 = xn_sp(i, j, 4) * xm_sp(4)
            rhomi5 = xn_sp(i, j, 5) * xm_sp(5)
            rhomi6 = xn_sp(i, j, 6) * xm_sp(6)

            rhom1(i,j) = xn_sp(i, j, 1) * xm_sp(1)


            presse  = xn_sp(i, j, 0) * xkt_sp(i, j, 0)
            pressi1 = xn_sp(i, j, 1) * xkt_sp(i, j, 1)
            pressi2 = xn_sp(i, j, 2) * xkt_sp(i, j, 2)
            pressi3 = xn_sp(i, j, 3) * xkt_sp(i, j, 3)
            pressi4 = xn_sp(i, j, 4) * xkt_sp(i, j, 4)
            pressi5 = xn_sp(i, j, 5) * xkt_sp(i, j, 5)
            pressi6 = xn_sp(i, j, 6) * xkt_sp(i, j, 6)

c           pressi(i, j) = presse + pressi1 pressi2 + pressi3
c     &                             + pressi4 pressi5 + pressi6
            pressi(i, j) = pressi1

            xnuee = 2.859e-27 * xn_sp(i,j, 0) * xlnlam /
     &                      (sqrt(xme) * (xkt_sp(i,j, 0)/q)**1.5)

            xnuii = 2.859e-27 * xn_sp(i,j, 1) * xlnlam /
     &                      (sqrt(xm_sp(1)) * (xkt_sp(i,j, 1)/q)**1.5)

            if(xnuii >= 100.*epsilon(eta_sp(1)))then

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

               if(myid==0) then
                  if(j .eq. 16) then
                     write(6, 1312) i, taup, tauii, xnustar, epsa,
     &                  xn_sp(i,j, 0), xkt_sp(i,j, 1)
                     write(15,1312) i, taup, tauii, xnustar, epsa,
     &                  xn_sp(i,j, 0), xkt_sp(i,j, 1)
                  end if
               end if

*              ---------------------
*              poloidal viscosities:
*              ---------------------
               muhat(i, j) = epsa**2 / taup

            end if



            signb = b0 / abs(b0)

            omgc_sp(i, j, 0)  = qe  * bmod(i, j) / xme  * signb
            omgc_sp(i, j, 1) = q_sp(1) * bmod(i, j) / xm_sp(1) * signb
            omgc_sp(i, j, 2) = q_sp(2) * bmod(i, j) / xm_sp(2) * signb
            omgc_sp(i, j, 3) = q_sp(3) * bmod(i, j) / xm_sp(3) * signb
            omgc_sp(i, j, 4) = q_sp(4) * bmod(i, j) / xm_sp(4) * signb
            omgc_sp(i, j, 5) = q_sp(5) * bmod(i, j) / xm_sp(5) * signb
            omgc_sp(i, j, 6) = q_sp(6) * bmod(i, j) / xm_sp(6) * signb
            omgc_sp(i, j, 7) = q_sp(7) * bmod(i, j) / xm_sp(7) * signb

            omgp2_sp(i, j, 0) = xn_sp(i ,j, 0) * qe**2  / (eps0 * xme)
            omgp2_sp(i, j, 1) = xn_sp(i, j, 1) * q_sp(1)**2 / (eps0 *
     &         xm_sp(1))
            omgp2_sp(i, j, 2) = xn_sp(i, j, 2) * q_sp(2)**2 / (eps0 *
     &         xm_sp(2))
            omgp2_sp(i, j, 3) = xn_sp(i, j, 3) * q_sp(3)**2 / (eps0 *
     &         xm_sp(3))
            omgp2_sp(i, j, 4) = xn_sp(i, j, 4) * q_sp(4)**2 / (eps0 *
     &         xm_sp(4))
            omgp2_sp(i, j, 5) = xn_sp(i, j, 5) * q_sp(5)**2 / (eps0 *
     &         xm_sp(5))
            omgp2_sp(i, j, 6) = xn_sp(i, j, 6) * q_sp(6)**2 / (eps0 *
     &         xm_sp(6))
            omgp2_sp(i, j, 7) = xn_sp(i, j, 7) * q_sp(7)**2
     &                                         / (eps0 * xm_sp(7))

            omglh2i = 1.0 / (omgc_sp(i,j, 1)**2 + omgp2_sp(i,j, 1))
     &           + 1.0 / abs(omgc_sp(i,j, 1) * omgc_sp(i,j, 0))


            omglh(i,j) =  sqrt(1.0 / omglh2i)

!XJrf = -zi/(omgrf*eps0)*XJ ; RHS of matrix equation ~ Jrf
            xb(i,j) = -zi / omgrfc / eps0 * xjx(i,j)
            xc(i,j) = -zi / omgrfc / eps0 * xjy(i,j)
            xd(i,j) = -zi / omgrfc / eps0 * xjz(i,j)

            capk_perp = 1.0 - omgp2_sp(i,j, 0) / (omgrfc**2 - omgc_sp(i,
     &         j, 0)**2)
     &                      - omgp2_sp(i,j, 1) / (omgrfc**2 - omgc_sp(i,
     &                      j, 1)**2)
     &                      - omgp2_sp(i,j, 2) / (omgrfc**2 - omgc_sp(i,
     &                      j, 2)**2)
     &                      - omgp2_sp(i,j, 3) / (omgrfc**2 - omgc_sp(i,
     &                      j, 3)**2)
     &                      - omgp2_sp(i,j, 4) / (omgrfc**2 - omgc_sp(i,
     &                      j, 4)**2)
     &                      - omgp2_sp(i,j, 5) / (omgrfc**2 - omgc_sp(i,
     &                      j, 5)**2)
     &                      - omgp2_sp(i,j, 6) / (omgrfc**2 - omgc_sp(i,
     &                      j, 6)**2)

            capk_x =(omgc_sp(i,j, 0) * omgp2_sp(i,j,
     &         0)/(omgrfc**2-omgc_sp(i,j, 0)**2)
     &            + omgc_sp(i,j, 1) * omgp2_sp(i,j,
     &            1)/(omgrfc**2-omgc_sp(i,j, 1)**2)
     &            + omgc_sp(i,j, 2) * omgp2_sp(i,j,
     &            2)/(omgrfc**2-omgc_sp(i,j, 2)**2)
     &            + omgc_sp(i,j, 3) * omgp2_sp(i,j,
     &            3)/(omgrfc**2-omgc_sp(i,j, 3)**2)
     &            + omgc_sp(i,j, 4) * omgp2_sp(i,j,
     &            4)/(omgrfc**2-omgc_sp(i,j, 4)**2)
     &            + omgc_sp(i,j, 5) * omgp2_sp(i,j,
     &            5)/(omgrfc**2-omgc_sp(i,j, 5)**2)
     &           + omgc_sp(i,j, 6) * omgp2_sp(i,j,
     &           6)/(omgrfc**2-omgc_sp(i,j, 6)**2))
     &             / omgrf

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

         write(15, *) "spa_cold = ", spa_cold
         write(6,  *) "spa_cold = ", spa_cold

         write (15, *) 'valfven = ', valfven, 'm/s'
         write (6,  *) 'valfven = ', valfven, 'm/s'

         write (15, *) 'kalfven = ', kalfven, 'm-1'
         write (6,  *) 'kalfven = ', kalfven, 'm-1'

         write (15, *) 'kperprhoi1 = ', kperprhoi_sp(1)
         write (15, *) 'kperprhoi2 = ', kperprhoi_sp(2)
         write (15, *) 'kperprhoi3 = ', kperprhoi_sp(3)
         write (15, *) 'kperprhoi4 = ', kperprhoi_sp(4)
         write (15, *) 'kperprhoi5 = ', kperprhoi_sp(5)

         write (6, *) 'kperprhoi1 = ', kperprhoi_sp(1)
         write (6, *) 'kperprhoi2 = ', kperprhoi_sp(2)
         write (6, *) 'kperprhoi3 = ', kperprhoi_sp(3)
         write (6, *) 'kperprhoi4 = ', kperprhoi_sp(4)
         write (6, *) 'kperprhoi5 = ', kperprhoi_sp(5)

         write (15, *) 'eta1 = ', eta_sp(1)
         write (15, *) 'eta2 = ', eta_sp(2)
         write (15, *) 'eta3 = ', eta_sp(3)
         write (15, *) 'eta4 = ', eta_sp(4)
         write (15, *) 'eta5 = ', eta_sp(5)
         write (15, *) 'eta6 = ', eta_sp(6)

         write (6, *) 'eta1 = ', eta_sp(1)
         write (6, *) 'eta2 = ', eta_sp(2)
         write (6, *) 'eta3 = ', eta_sp(3)
         write (6, *) 'eta4 = ', eta_sp(4)
         write (6, *) 'eta5 = ', eta_sp(5)
         write (6, *) 'eta6 = ', eta_sp(6)

         write(15, 920)
         write(15, 164)
         write(15, 920)

         write(6, 920)
         write(6, 164)
         write(6, 920)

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
         reomg1 = omgrf / omgc_sp(i, j, 1)
         reomg2 = omgrf / omgc_sp(i, j, 2)
         reomg3 = omgrf / omgc_sp(i, j, 3)
         reomg4 = omgrf / omgc_sp(i, j, 4)
         reomg5 = omgrf / omgc_sp(i, j, 5)
         reomg6 = omgrf / omgc_sp(i, j, 6)

         reomgpi = sqrt(omgp2_sp(i,j, 1))
         reomglh = reomglha(i,j)

         teev = xkt_sp(i,j, 0) / q
         re_acold = real(acold(i,j))

         if (myid==0) then
            write(6, 2163)i, capr(i), x(i), btau(i, j),
     &         bmod(i,j), reomg1, reomg2, reomg3, reomgpi, reomglh,
     &         xn_sp(i,j, 0), re_acold
            write(15, 2163)i, capr(i), x(i), btau(i, j),
     &         bmod(i,j), reomg1, reomg2, reomg3, reomgpi, reomglh,
     &         xn_sp(i,j, 0), re_acold
         end if
      end do

      if (myid==0) then
         write(15, 920)
         write(15, 9164)
         write(15, 920)

         write(6, 920)
         write(6, 9164)
         write(6, 920)
      endif

      i = icenter
      do j = 1, nnodey
         reomg1 = omgrf / omgc_sp(i, j, 1)
         reomg2 = omgrf / omgc_sp(i, j, 2)
         reomg3 = omgrf / omgc_sp(i, j, 3)
         reomg4 = omgrf / omgc_sp(i, j, 4)
         reomg5 = omgrf / omgc_sp(i, j, 5)
         reomg6 = omgrf / omgc_sp(i, j, 6)

         reomgpi = sqrt(omgp2_sp(i,j, 1))
         reomglh = reomglha(i,j)

         teev = xkt_sp(i,j, 0) / q

         if (myid==0) then
c            write(6, 2163)j, capr(i), y(j), btau(i, j),
c     &         bmod(i,j), reomg1, reomg2, reomg3, reomg4, reomg5,
c     &         xnea(i,j), re_acold
c            write(15, 2163)j, capr(i), y(j), btau(i, j),
c     &         bmod(i,j), reomg1, reomg2, reomg3, reomg4, reomg5,
c     &         xnea(i,j), re_acold

            write(6, 2163)j, capr(i), y(j), btau(i, j),
     &         bmod(i,j), reomg1, reomg2, reomg3, reomgpi, reomglh,
     &         xn_sp(i,j, 0), re_acold
            write(15, 2163)j, capr(i), y(j), btau(i, j),
     &         bmod(i,j), reomg1, reomg2, reomg3, reomgpi, reomglh,
     &         xn_sp(i,j, 0), re_acold
         endif
      end do



      if (myid==0) then
         write(15, 920)
         write(15, 8164)
         write(15, 920)

         write(6, 920)
         write(6, 8164)
         write(6, 920)
      endif

 8164 format(" ",1x," i  ",  3x," R(x) ",
     &           6x,"  x   ",6x," bmod ",6x,"   n1 ",6x,"  T1  ",
     &           6x,"  n2  ",6x,"  T2  ",6x,"   n3 ",6x,"  T3  ",
     &           6x,"  ne  ",6x,"  n4  ")

      j = jequat
      do i = 1, nnodex
         t1ev = xkt_sp(i,j, 1)  / q
         t2ev = xkt_sp(i,j, 2) / q
         t3ev = xkt_sp(i,j, 3) / q
         t4ev = xkt_sp(i,j, 4) / q
         t5ev = xkt_sp(i,j, 5) / q
         t6ev = xkt_sp(i,j, 6) / q

         if (myid==0) then
            write(6, 2163) i, capr(i), x(i), bmod(i,j),
     &           xn_sp(i,j, 1), t1ev, xn_sp(i,j, 2), t2ev, xn_sp(i,j,
     &           3), t3ev,
     &           xn_sp(i,j, 0), xn_sp(i,j, 4)
            write(15, 2163)i, capr(i), x(i), bmod(i,j),
     &           xn_sp(i,j, 1), t1ev, xn_sp(i,j, 2), t2ev, xn_sp(i,j,
     &           3), t3ev,
     &           xn_sp(i,j, 0), xn_sp(i,j, 4)
         endif
      end do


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
         write (6,  *) "xk_cutoff = ", xk_cutoff
         write (15, *) "xk_cutoff = ", xk_cutoff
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
     &         abs(uzx(i,j) * dbdx + uzy(i,j) * dbdy)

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


            call deriv_x(uxx, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuxx(i,j), dxxuxx(i,j))
            call deriv_x(uxy, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuxy(i,j), dxxuxy(i,j))
            call deriv_x(uxz, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuxz(i,j), dxxuxz(i,j))

            call deriv_x(uyx, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuyx(i,j), dxxuyx(i,j))
            call deriv_x(uyy, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuyy(i,j), dxxuyy(i,j))
            call deriv_x(uyz, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuyz(i,j), dxxuyz(i,j))

            call deriv_x(uzx, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuzx(i,j), dxxuzx(i,j))
            call deriv_x(uzy, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuzy(i,j), dxxuzy(i,j))
            call deriv_x(uzz, nxmx, nymx, i, j, nnodex, nnodey, dx,
     &         dxuzz(i,j), dxxuzz(i,j))



            call deriv_y(uxx, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuxx(i,j), dyyuxx(i,j))
            call deriv_y(uxy, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuxy(i,j), dyyuxy(i,j))
            call deriv_y(uxz, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuxz(i,j), dyyuxz(i,j))

            call deriv_y(uyx, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuyx(i,j), dyyuyx(i,j))
            call deriv_y(uyy, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuyy(i,j), dyyuyy(i,j))
            call deriv_y(uyz, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuyz(i,j), dyyuyz(i,j))

            call deriv_y(uzx, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuzx(i,j), dyyuzx(i,j))
            call deriv_y(uzy, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuzy(i,j), dyyuzy(i,j))
            call deriv_y(uzz, nxmx, nymx, i, j, nnodex, nnodey, dy,
     &         dyuzz(i,j), dyyuzz(i,j))



            call deriv_xy(uxx, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &         dxyuxx(i,j))
            call deriv_xy(uxy, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &         dxyuxy(i,j))
            call deriv_xy(uxz, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &         dxyuxz(i,j))

            call deriv_xy(uyx, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &         dxyuyx(i,j))
            call deriv_xy(uyy, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &         dxyuyy(i,j))
            call deriv_xy(uyz, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &         dxyuyz(i,j))

            call deriv_xy(uzx, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &         dxyuzx(i,j))
            call deriv_xy(uzy, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &         dxyuzy(i,j))
            call deriv_xy(uzz, nxmx, nymx, i, j, nnodex, nnodey, dx, dy,
     &           dxyuzz(i,j))


         end do
      end do



      call smooth2d_(nsmooth, gradprlb, nxmx, nymx, nnodex, nnodey,work)
      call smooth2d_(nsmooth, rhohatx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, rhohaty, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dxuxx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxuxy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxuxz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dxuyx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxuyy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxuyz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dxuzx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxuzy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxuzz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dxxuxx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxxuxy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxxuxz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dxxuyx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxxuyy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxxuyz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dxxuzx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxxuzy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxxuzz, nxmx, nymx, nnodex, nnodey, work)


      call smooth2d_(nsmooth, dyyuxx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyyuxy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyyuxz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dyyuyx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyyuyy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyyuyz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dyyuzx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyyuzy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyyuzz, nxmx, nymx, nnodex, nnodey, work)


      call smooth2d_(nsmooth, dyuxx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyuxy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyuxz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dyuyx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyuyy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyuyz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dyuzx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyuzy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dyuzz, nxmx, nymx, nnodex, nnodey, work)


      call smooth2d_(nsmooth, dxyuxx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxyuxy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxyuxz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dxyuyx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxyuyy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxyuyz, nxmx, nymx, nnodex, nnodey, work)

      call smooth2d_(nsmooth, dxyuzx, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxyuzy, nxmx, nymx, nnodex, nnodey, work)
      call smooth2d_(nsmooth, dxyuzz, nxmx, nymx, nnodex, nnodey, work)

      do i = 1, nnodex
         do j = 1, nnodey

            dbxdx = dxuzx(i,j)
            dbxdy = dyuzx(i,j)
            dbydx = dxuzy(i,j)
            dbydy = dyuzy(i,j)
            dbphidx = dxuzz(i,j)
            dbphidy = dyuzz(i,j)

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
                  zetai = (uzx(i, j) * xkxsav(n) + uzy(i, j) * xkysav(m)
     &                   + uzz(i, j) * xkphi(i)) * alphae / omgrf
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

         write(15, *) "xjx_max = ", xjx_max
         write(15, *) "xjy_max = ", xjy_max
         write(15, *) "xjz_max = ", xjz_max

         write( 6, *) "xjx_max = ", xjx_max
         write( 6, *) "xjy_max = ", xjy_max
         write( 6, *) "xjz_max = ", xjz_max

         write(15, *) "xjx_min = ", xjx_min
         write(15, *) "xjy_min = ", xjy_min
         write(15, *) "xjz_min = ", xjz_min

         write(15, *) "dKdL_min = ", dKdL_min
         write(15, *) "dKdL_max = ", dKdL_max

         write(6,  *) "dKdL_min = ", dKdL_min
         write(6,  *) "dKdL_max = ", dKdL_max

         write(15, *) "zetai_min = ", zetai_min
         write(15, *) "zetai_max = ", zetai_max

         write(6, *) "zetai_min = ", zetai_min
         write(6, *) "zetai_max = ", zetai_max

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
 3410 format(1p,8e22.14)

      if (nmax .gt. 0 .and. mmax .gt. 0) then

         zetai_max_table = zetai_table(nmax)
         zetai_min_table = zetai_table(1)

         dKdL_max_table = dKdL_table(mmax)
         dKdL_min_table = dKdL_table(1)

         if (myid==0) then
            write(15, *) "read_ztable = ", read_ztable
            write(6 , *) "read_ztable = ", read_ztable

            write(15, *) "dKdL_min_table = ", dKdL_min_table
            write(15, *) "dKdL_max_table = ", dKdL_max_table

            write(6,  *) "dKdL_min_table = ", dKdL_min_table
            write(6,  *) "dKdL_max_table = ", dKdL_max_table

            write(15, *) "zetai_min_table = ", zetai_min_table
            write(15, *) "zetai_max_table = ", zetai_max_table

            write(6, *) "zetai_min_table = ", zetai_min_table
            write(6, *) "zetai_max_table = ", zetai_max_table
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
         do k = 6, 15, 9
            write (k, 6839) 3 * nmodes, nrow,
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
         do k = 6, 15, 9
            write(k, *) 'Condition number is ', rcond, anorm
            write(k, 839) nrow, nproc
            write(k, 837) gflops
            write(k, 838) gflopsp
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
      call sftinv_filter(root, xprime, yprime, xkxsav, xkysav,
     &   ealpha,
     &   ealphak, nxmx, nymx,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   nnodex, nnodey, nkx1, nkx2, nky1, nky2, xx, yy,
     &   myid, nproc, icontxt,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz,
     &   z_sp(1), xkt_sp(:,:,0), xkt_sp(:,:,1), xm_sp(1), omgrf,
     &   omgc_sp(:,:,1), omgc_sp(:,:,0), xkphi,
     &   omgp2_sp(:,:,0), omgp2_sp(:,:,1), xme, upshift, nphi, rt, 0,
     &   capr, y, jmid,
     &   n_ono, m_ono, xkperp2_slow, xkperp2_fast, xkprl_a, P_a,
     &   xk_cutoff)

      call sftinv_filter(root, xprime, yprime, xkxsav, xkysav,
     &   ebeta,
     &   ebetak, nxmx, nymx,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   nnodex, nnodey, nkx1, nkx2, nky1, nky2, xx, yy,
     &   myid, nproc, icontxt,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz,
     &   z_sp(1), xkt_sp(:,:,0), xkt_sp(:,:,1), xm_sp(1), omgrf,
     &   omgc_sp(:,:,1), omgc_sp(:,:,0), xkphi,
     &   omgp2_sp(:,:,0), omgp2_sp(:,:,1), xme, upshift, nphi, rt, 0,
     &   capr, y, jmid,
     &   n_ono, m_ono, xkperp2_slow, xkperp2_fast, xkprl_a, P_a,
     &   xk_cutoff)

      end if

*     for root = 'none', only the dispersion relation of one mode
      call sftinv_filter(root, xprime, yprime, xkxsav, xkysav,
     &   eb,
     &   ebk, nxmx, nymx,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   nnodex, nnodey, nkx1, nkx2, nky1, nky2, xx, yy,
     &   myid, nproc, icontxt,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz,
     &   z_sp(1), xkt_sp(:,:,0), xkt_sp(:,:,1), xm_sp(1), omgrf,
     &   omgc_sp(:,:,1), omgc_sp(:,:,0), xkphi,
     &   omgp2_sp(:,:,0), omgp2_sp(:,:,1), xme, upshift, nphi, rt, 1,
     &   capr, y, jmid,
     &   n_ono, m_ono, xkperp2_slow, xkperp2_fast, xkprl_a, P_a,
     &   xk_cutoff)




      do i = 1, nnodex
         kimag_slow(i) = aimag(sqrt(xkperp2_slow(i,jmid)))
         kimag_fast(i) = aimag(sqrt(xkperp2_fast(i,jmid)))
      end do

      call dgrate(xprime, kimag_slow, 1, nnodex, ans, nxmx)
      spa_slow = 1.0 - exp(-2.0 * ans)

      call dgrate(xprime, kimag_fast, 1, nnodex, ans, nxmx)
      spa_fast = 1.0 - exp(-2.0 * ans)


      if (myid==0) then
         write(15, *) "spa_slow = ", spa_slow
         write(6,  *) "spa_slow = ", spa_slow
         write(15, *) "spa_fast = ", spa_fast
         write(6,  *) "spa_fast = ", spa_fast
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




      if (myid==0) then
         write(15, 910)
         write(15, 930)
         write(15, 920)
         write(15, 940)
         write(15, 920)

         write(6, 910)
         write(6, 930)
         write(6, 920)
         write(6, 940)
         write(6, 920)


         i = idiag
         do j = 1, nnodey
            write(6,  900)i, j, capr(i), y(j),
     &                                 ealpha(i,j), ebeta(i,j), eb(i,j)
            write(15, 900)i, j, capr(i), y(j),
     &                                 ealpha(i,j), ebeta(i,j), eb(i,j)
         end do

         write(15, 910)
         write(15, 930)
         write(15, 920)
         write(15, 940)
         write(15, 920)

         write(6, 910)
         write(6, 930)
         write(6, 920)
         write(6, 940)
         write(6, 920)

         j = jdiag
         do i = 1, nnodex
            write(6,  900)i, j, capr(i), y(j),
     &                                 ealpha(i,j), ebeta(i,j), eb(i,j)
            write(15, 900)i, j, capr(i), y(j),
     &                                 ealpha(i,j), ebeta(i,j), eb(i,j)
         end do
      endif


  900 format(i5, i5, 1p,9e12.3)
  940 format(" " , "   i", "    j",
     &                    5x, "  R(i) ", 5x, "  Z(j) ",
     &                    3x, "re ealp", 5x, "im ealp",
     &                    5x, "re ebet", 5x, "im ebet",
     &                    5x, " re eb ", 5x, " im eb ")
  910 format ("1")
  920 format ("0")
  930 format(3x, 'rf electric field in Stix frame')


*     ----------------------------------------------
*     Calculate E in the Lab frame and eplus, eminus
*     ----------------------------------------------
      isq2 = SQRT(0.5)
      do i = 1, nnodex
         do j = 1, nnodey

            ex(i,j)   = uxx(i,j) * ealpha(i,j)
     &                + uyx(i,j) * ebeta(i,j)
     &                + uzx(i,j) * eb(i,j)

            ey(i,j)   = uxy(i,j) * ealpha(i,j)
     &                + uyy(i,j) * ebeta(i,j)
     &                + uzy(i,j) * eb(i,j)

            ez(i,j)   = uxz(i,j) * ealpha(i,j)
     &                + uyz(i,j) * ebeta(i,j)
     &                + uzz(i,j) * eb(i,j)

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


      if (myid==0) then
         write(15, 910)
         write(15, 1930)
         write(15, 920)
         write(15, 1940)
         write(15, 920)

         write(6, 910)
         write(6, 1930)
         write(6, 920)
         write(6, 1940)
         write(6, 920)

         i = idiag
         do j = 1, nnodey
            write(6,  900)i, j, capr(i), y(j), ex(i,j), ey(i,j), ez(i,j)
            write(15, 900)i, j, capr(i), y(j), ex(i,j), ey(i,j), ez(i,j)
         end do

         write(15, 910)
         write(15, 1930)
         write(15, 920)
         write(15, 1940)
         write(15, 920)

         write(6, 910)
         write(6, 1930)
         write(6, 920)
         write(6, 1940)
         write(6, 920)

         j = jdiag
         do i = 1, nnodex
            write(6,  900)i, j, capr(i), y(j), ex(i,j), ey(i,j), ez(i,j)
            write(15, 900)i, j, capr(i), y(j), ex(i,j), ey(i,j), ez(i,j)
         end do
      endif


 1940 format(" " , "   i", "    j",
     &                    5x, "  R(i) ", 5x, "  Z(j) ",
     &                    4x, " re ex", 6x, " im ex",
     &                    6x, " re ey", 6x, " im ey",
     &                    6x, " re ez", 6x, " im ez")

 1930 format(3x, 'rf electric field in Lab frame')


      call profend('lab frame fields')

*     -----------------------------------
*     Calculate minimum and maximum xkprl
*     -----------------------------------
      call profstart('range of k_parallel')
      kz_range = wave_kz_range(points(omgc_sp(:,:,
     &   2) / (2.0 * vthi0_sp(2))), myid,
     &                         nproc)
      call profend('range of k_parallel', .true.)

      if (myid==0) then

!         write(15, *) "xjx_max = ", xjx_max
!         write(15, *) "xjy_max = ", xjy_max
!         write(15, *) "xjz_max = ", xjz_max

         write(15, *) "xkprl_max = ", kz_range(1)
         write(15, *) "xkprl_pos_min = ", kz_range(2)
         write(15, *) "xkprl_neg_max = ", kz_range(3)
         write(15, *) "xkprl_min = ", kz_range(4)

!         write(6, *) "xjx_max = ", xjx_max
!         write(6, *) "xjy_max = ", xjy_max
!         write(6, *) "xjz_max = ", xjz_max

         write(6, *) "xkprl_max = ", kz_range(1)
         write(6, *) "xkprl_pos_min = ", kz_range(2)
         write(6, *) "xkprl_neg_max = ", kz_range(3)
         write(6, *) "xkprl_min = ", kz_range(4)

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


!*     --------------------------------------------
!*     calculate total plasma current in Stix frame:
!*     --------------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey
            xjpx(i,j) = xjp_sp(i,j, 1, 0) + xjp_sp(i,j, 1,
     &         1) + xjp_sp(i,j, 1, 2)+ xjp_sp(i,j, 1, 3)
     &                + xjp_sp(i,j, 1, 4) + xjp_sp(i,j, 1,
     &                5) + xjp_sp(i,j, 1, 6)
     &                + xjp_sp(i, j, 1, 7)
            xjpy(i,j) = xjp_sp(i,j, 2, 0) + xjp_sp(i,j, 2,
     &         1) + xjp_sp(i,j, 2, 2)+ xjp_sp(i,j, 2, 3)
     &                + xjp_sp(i,j, 2, 4) + xjp_sp(i,j, 2,
     &                5) + xjp_sp(i,j, 2, 6)
     &                + xjp_sp(i, j, 2, 7)
            xjpz(i,j) = xjp_sp(i,j, 3, 0) + xjp_sp(i,j, 3,
     &         1) + xjp_sp(i,j, 3, 2)+ xjp_sp(i,j, 3, 3)
     &                + xjp_sp(i,j, 3, 4) + xjp_sp(i,j, 3,
     &                5) + xjp_sp(i,j, 3, 6)
     &                + xjp_sp(i, j, 3, 7)

         end do
      end do
!      write(*,*) '*********** Checkpt 0'
!*     -------------------------------------------
!*     Calculate total plasma current in Lab frame
!*     -------------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey

            xjpx_lab(i,j)   = uxx(i,j) * xjpx(i,j)
     &                      + uyx(i,j) * xjpy(i,j)
     &                      + uzx(i,j) * xjpz(i,j)

            xjpy_lab(i,j)   = uxy(i,j) * xjpx(i,j)
     &                      + uyy(i,j) * xjpy(i,j)
     &                      + uzy(i,j) * xjpz(i,j)

            xjpz_lab(i,j)   = uxz(i,j) * xjpx(i,j)
     &                      + uyz(i,j) * xjpy(i,j)
     &                      + uzz(i,j) * xjpz(i,j)


            xjpxe_lab(i,j)   = uxx(i,j) * xjp_sp(i,j, 1, 0)
     &                       + uyx(i,j) * xjp_sp(i,j, 2, 0)
     &                       + uzx(i,j) * xjp_sp(i,j, 3, 0)

            xjpye_lab(i,j)   = uxy(i,j) * xjp_sp(i,j, 1, 0)
     &                       + uyy(i,j) * xjp_sp(i,j, 2, 0)
     &                       + uzy(i,j) * xjp_sp(i,j, 3, 0)

            xjpze_lab(i,j)   = uxz(i,j) * xjp_sp(i,j, 1, 0)
     &                       + uyz(i,j) * xjp_sp(i,j, 2, 0)
     &                       + uzz(i,j) * xjp_sp(i,j, 3, 0)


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
!      write(*,*) '*********** Checkpt 1'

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

!      write(*,*) '*********** Checkpt 2'

      call profend('total currents and charge')

      call profstart('QL operator')

!*     --------------------------------
!*     Distribution function from CQL3D
!*     --------------------------------

!     -----------------
!     allocate arrays
!     -----------------

      do is = 0, 6
         if (is .gt. 1 .and. eta_sp(is) < 100.*epsilon(1.0)) cycle
         allocate(ql(is)%c(nuper, nupar, nnoderho, 4))
         ql(is)%c = 0.0
      end do

      allocate( bqlavg_work(nuper, nupar, nnoderho) )
      allocate( cqlavg_work(nuper, nupar, nnoderho) )
      allocate( eqlavg_work(nuper, nupar, nnoderho) )
      allocate( fqlavg_work(nuper, nupar, nnoderho) )
      bqlavg_work = 0.0
      cqlavg_work = 0.0
      eqlavg_work = 0.0
      fqlavg_work = 0.0


      if (nzeta_wdote .gt. 0) then

      ! ------------------ !
      ! --  Electrons   -- !
      ! ------------------ !

      call profstart('QL e')


      call ql_myra_write(ql(0)%c(:,:,:,1), ql(0)%c(:,:,:,2),
     &   ql(0)%c(:,:,:,3), ql(0)%c(:,:,:,4), wdot_sp(:,:,0), fx0_sp(:,:,
     &   0), fy0_sp(:,:,0), fz0_sp(:,:,0),
     &   dvol, nrhomax, nnoderho, drho, dx, dy,
     &   nxmx, nymx, nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   xme, qe, xkt_sp(:,:,0), omgc_sp(:,:,0), omgp2_sp(:,:,0), lmaxe,
     &   xkxsav, xkysav,
     &   ealphak, ebetak, ebk, nphi, capr,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz, icontxt,
     &   xx, yy, xnuomea, psi, psilim, nboundary, myid, nproc,
     &   gradprlb, bmod, 0, bmod_mid, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(0), df_cql_uprp_sp(:,:,:,0), df_cql_uprl_sp(:,:,:,0),
     &   rho, rho_a, omgrf,
     &   nzeta_wdote, dldbavg, upshift, xk_cutoff, akprl_min,
     &   use_new_wdot)
!      write(*,*) '*********** Checkpt 3'


!      write(*,*) '*********** Checkpt 4'


      call profend('QL e', .true.)

      endif

      if (nzeta_wdoti .gt. 0) then


      ! ------------------ !
      ! --Majority ions -- !
      ! ------------------ !
      call profstart('QL 1')

      call ql_myra_write(ql(1)%c(:,:,:,1), ql(1)%c(:,:,:,2),
     &   ql(1)%c(:,:,:,3), ql(1)%c(:,:,:,4), wdot_sp(:,:,1), fx0_sp(:,:,
     &   1), fy0_sp(:,:,1), fz0_sp(:,:,1),
     &   dvol, nrhomax, nnoderho, drho, dx, dy,
     &   nxmx, nymx, nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   xm_sp(1), q_sp(1), xkt_sp(:,:,1), omgc_sp(:,:,1), omgp2_sp(:,:,
     &   1), lmax, xkxsav, xkysav,
     &   ealphak, ebetak, ebk, nphi, capr,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz, icontxt,
     &   xx, yy, xnuomia, psi, psilim, nboundary, myid, nproc,
     &   gradprlb, bmod, ndist_sp(1), bmod_mid, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(1), df_cql_uprp_sp(:,:,:,1), df_cql_uprl_sp(:,:,:,1),
     &   rho, rho_a, omgrf,
     &   nzeta_wdoti, dldbavg, upshift, xk_cutoff, akprl_min,
     &   use_new_wdot)



      call profend('QL 1', .true.)


      ! ------------------ !
      ! --Minority ions -- !
      ! ------------------ !

      if(eta_sp(2) >= 100.*epsilon(eta_sp(1)))then
      call profstart('QL 2')
      call ql_myra_write(ql(2)%c(:,:,:,1), ql(2)%c(:,:,:,2),
     &   ql(2)%c(:,:,:,3), ql(2)%c(:,:,:,4), wdot_sp(:,:,2), fx0_sp(:,:,
     &   2), fy0_sp(:,:,2), fz0_sp(:,:,2),
     &   dvol, nrhomax, nnoderho, drho, dx, dy,
     &   nxmx, nymx, nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   xm_sp(2), q_sp(2), xkt_sp(:,:,2), omgc_sp(:,:,2), omgp2_sp(:,:,
     &   2), lmax, xkxsav, xkysav,
     &   ealphak, ebetak, ebk, nphi, capr,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz, icontxt,
     &   xx, yy, xnuomia, psi, psilim, nboundary, myid, nproc,
     &   gradprlb, bmod, ndist_sp(2), bmod_mid, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(2), df_cql_uprp_sp(:,:,:,2), df_cql_uprl_sp(:,:,:,2),
     &   rho, rho_a, omgrf,
     &   nzeta_wdoti, dldbavg, upshift, xk_cutoff, akprl_min,
     &   use_new_wdot)


      call profend('QL 2', .true.)

      end if

      ! --------------------- !
      ! --Third ion species-- !
      ! --------------------- !

      if(eta_sp(3) >= 100.*epsilon(eta_sp(1)))then
      call profstart('QL 3')
      call ql_myra_write(ql(3)%c(:,:,:,1), ql(3)%c(:,:,:,2),
     &   ql(3)%c(:,:,:,3), ql(3)%c(:,:,:,4), wdot_sp(:,:,3), fx0_sp(:,:,
     &   3), fy0_sp(:,:,3), fz0_sp(:,:,3),
     &   dvol, nrhomax, nnoderho, drho, dx, dy,
     &   nxmx, nymx, nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   xm_sp(3), q_sp(3), xkt_sp(:,:,3), omgc_sp(:,:,3), omgp2_sp(:,:,
     &   3), lmax, xkxsav, xkysav,
     &   ealphak, ebetak, ebk, nphi, capr,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz, icontxt,
     &   xx, yy, xnuomia, psi, psilim, nboundary, myid, nproc,
     &   gradprlb, bmod, ndist_sp(3), bmod_mid, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(3), df_cql_uprp_sp(:,:,:,3), df_cql_uprl_sp(:,:,:,3),
     &   rho, rho_a, omgrf,
     &   nzeta_wdoti, dldbavg, upshift, xk_cutoff, akprl_min,
     &   use_new_wdot)


      call profend('QL 3', .true.)
      end if




      ! ---------------------- !
      ! --Fourth ion species-- !
      ! ---------------------- !

      if(eta_sp(4) >= 100.*epsilon(eta_sp(1)))then
      call profstart('QL 4')
      call ql_myra_write(ql(4)%c(:,:,:,1), ql(4)%c(:,:,:,2),
     &   ql(4)%c(:,:,:,3), ql(4)%c(:,:,:,4), wdot_sp(:,:,4), fx0_sp(:,:,
     &   4), fy0_sp(:,:,4), fz0_sp(:,:,4),
     &   dvol, nrhomax, nnoderho, drho, dx, dy,
     &   nxmx, nymx, nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   xm_sp(4), q_sp(4), xkt_sp(:,:,4), omgc_sp(:,:,4), omgp2_sp(:,:,
     &   4), lmax, xkxsav, xkysav,
     &   ealphak, ebetak, ebk, nphi, capr,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz, icontxt,
     &   xx, yy, xnuomia, psi, psilim, nboundary, myid, nproc,
     &   gradprlb, bmod, ndist_sp(4), bmod_mid, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(4), df_cql_uprp_sp(:,:,:,4), df_cql_uprl_sp(:,:,:,4),
     &   rho, rho_a, omgrf,
     &   nzeta_wdoti, dldbavg, upshift, xk_cutoff, akprl_min,
     &   use_new_wdot)


      call profend('QL 4', .true.)
      end if


      ! --------------------- !
      ! --Fifth ion species-- !
      ! --------------------- !

      if(eta_sp(5) >= 100.*epsilon(eta_sp(1)))then
      call profstart('QL 5')
      call ql_myra_write(ql(5)%c(:,:,:,1), ql(5)%c(:,:,:,2),
     &   ql(5)%c(:,:,:,3), ql(5)%c(:,:,:,4), wdot_sp(:,:,5), fx0_sp(:,:,
     &   5), fy0_sp(:,:,5), fz0_sp(:,:,5),
     &   dvol, nrhomax, nnoderho, drho, dx, dy,
     &   nxmx, nymx, nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   xm_sp(5), q_sp(5), xkt_sp(:,:,5), omgc_sp(:,:,5), omgp2_sp(:,:,
     &   5), lmax, xkxsav, xkysav,
     &   ealphak, ebetak, ebk, nphi, capr,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz, icontxt,
     &   xx, yy, xnuomia, psi, psilim, nboundary, myid, nproc,
     &   gradprlb, bmod, ndist_sp(5), bmod_mid, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(5), df_cql_uprp_sp(:,:,:,5), df_cql_uprl_sp(:,:,:,5),
     &   rho, rho_a, omgrf,
     &   nzeta_wdoti, dldbavg, upshift, xk_cutoff, akprl_min,
     &   use_new_wdot)


      call profend('QL 5', .true.)

      end if


      ! --------------------- !
      ! --Sixth ion species-- !
      ! --------------------- !

      if(eta_sp(6) >= 100.*epsilon(eta_sp(1)))then
      call profstart('QL 6')
      call ql_myra_write(ql(6)%c(:,:,:,1), ql(6)%c(:,:,:,2),
     &   ql(6)%c(:,:,:,3), ql(6)%c(:,:,:,4), wdot_sp(:,:,6), fx0_sp(:,:,
     &   6), fy0_sp(:,:,6), fz0_sp(:,:,6),
     &   dvol, nrhomax, nnoderho, drho, dx, dy,
     &   nxmx, nymx, nnodex, nnodey, nkx1, nkx2, nky1, nky2,
     &   nkdim1, nkdim2, mkdim1, mkdim2,
     &   xm_sp(6), q_sp(6), xkt_sp(:,:,6), omgc_sp(:,:,6), omgp2_sp(:,:,
     &   6), lmax, xkxsav, xkysav,
     &   ealphak, ebetak, ebk, nphi, capr,
     &   uxx, uxy, uxz, uyx, uyy, uyz, uzx, uzy, uzz, icontxt,
     &   xx, yy, xnuomia, psi, psilim, nboundary, myid, nproc,
     &   gradprlb, bmod, ndist_sp(6), bmod_mid, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks_sp(6), df_cql_uprp_sp(:,:,:,6), df_cql_uprl_sp(:,:,:,6),
     &   rho, rho_a, omgrf,
     &   nzeta_wdoti, dldbavg, upshift, xk_cutoff, akprl_min,
     &   use_new_wdot)



      call profend('QL 6', .true.)

      end if

      end if


      call profend('QL operator', .true.)





#include "dump_ql.inc"

      call profstart('QL check')

      ! ------------------ !
      ! --  Electrons   -- !
      ! ------------------ !


      call wdot_qlcheck(wdot_ql_sp(:,0),
     &   nnoderho, nrhomax,
     &   ql(0)%c(:,:,:,1), ql(0)%c(:,:,:,2), xme, omgrf, xktavg_sp(:,0),
     &   0,
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar, fperp,
     &   UminPara, UmaxPara, UPERP, UPARA, UPERP_work, UPARA_work,
     &   vc_mks_sp(0), df_cql_uprp_sp(:,:,:,0), df_cql_uprl_sp(:,:,:,0),
     &   rhon, rho_a, myid,
     &   dldbavg)



      ! ------------------ !
      ! --Majority ions -- !
      ! ------------------ !

      call wdot_qlcheck(wdot_ql_sp(:,1),
     &   nnoderho, nrhomax,
     &   ql(1)%c(:,:,:,1), ql(1)%c(:,:,:,2), xm_sp(1), omgrf,
     &   xktavg_sp(:,1), ndist_sp(1),
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar, fperp,
     &   UminPara, UmaxPara, UPERP, UPARA, UPERP_work, UPARA_work,
     &   vc_mks_sp(1), df_cql_uprp_sp(:,:,:,1), df_cql_uprl_sp(:,:,:,1),
     &   rhon, rho_a, myid,
     &   dldbavg)



      ! ------------------ !
      ! --Minority ions -- !
      ! ------------------ !

      if(eta_sp(2) >= 100.*epsilon(eta_sp(1)))then

      call wdot_qlcheck(wdot_ql_sp(:,2),
     &   nnoderho, nrhomax,
     &   ql(2)%c(:,:,:,1), ql(2)%c(:,:,:,2), xm_sp(2), omgrf,
     &   xktavg_sp(:,2), ndist_sp(2),
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar, fperp,
     &   UminPara, UmaxPara, UPERP, UPARA, UPERP_work, UPARA_work,
     &   vc_mks_sp(2), df_cql_uprp_sp(:,:,:,2), df_cql_uprl_sp(:,:,:,2),
     &   rhon, rho_a, myid,
     &   dldbavg)

      end if



      ! --------------------- !
      ! --Third ion species-- !
      ! --------------------- !

      if(eta_sp(3) >= 100.*epsilon(eta_sp(1)))then

      call wdot_qlcheck(wdot_ql_sp(:,3),
     &   nnoderho, nrhomax,
     &   ql(3)%c(:,:,:,1), ql(3)%c(:,:,:,2), xm_sp(3), omgrf,
     &   xktavg_sp(:,3), ndist_sp(3),
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar, fperp,
     &   UminPara, UmaxPara, UPERP, UPARA, UPERP_work, UPARA_work,
     &   vc_mks_sp(3), df_cql_uprp_sp(:,:,:,3), df_cql_uprl_sp(:,:,:,3),
     &   rhon, rho_a, myid,
     &   dldbavg)

      end if

      ! --------------------- !
      ! --Fourth ion species-- !
      ! --------------------- !

      if(eta_sp(4) >= 100.*epsilon(eta_sp(1)))then

      call wdot_qlcheck(wdot_ql_sp(:,4),
     &   nnoderho, nrhomax,
     &   ql(4)%c(:,:,:,1), ql(4)%c(:,:,:,2), xm_sp(4), omgrf,
     &   xktavg_sp(:,4), ndist_sp(4),
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar, fperp,
     &   UminPara, UmaxPara, UPERP, UPARA, UPERP_work, UPARA_work,
     &   vc_mks_sp(4), df_cql_uprp_sp(:,:,:,4), df_cql_uprl_sp(:,:,:,4),
     &   rhon, rho_a, myid,
     &   dldbavg)

      end if

      ! --------------------- !
      ! --Fifth ion species-- !
      ! --------------------- !

      if(eta_sp(5) >= 100.*epsilon(eta_sp(1)))then

      call wdot_qlcheck(wdot_ql_sp(:,5),
     &   nnoderho, nrhomax,
     &   ql(5)%c(:,:,:,1), ql(5)%c(:,:,:,2), xm_sp(5), omgrf,
     &   xktavg_sp(:,5), ndist_sp(5),
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar, fperp,
     &   UminPara, UmaxPara, UPERP, UPARA, UPERP_work, UPARA_work,
     &   vc_mks_sp(5), df_cql_uprp_sp(:,:,:,5), df_cql_uprl_sp(:,:,:,5),
     &   rhon, rho_a, myid,
     &   dldbavg)

      end if

      ! --------------------- !
      ! --Sixth ion species-- !
      ! --------------------- !

      if(eta_sp(6) >= 100.*epsilon(eta_sp(1)))then

      call wdot_qlcheck(wdot_ql_sp(:,6),
     &   nnoderho, nrhomax,
     &   ql(6)%c(:,:,:,1), ql(6)%c(:,:,:,2), xm_sp(6), omgrf,
     &   xktavg_sp(:,6), ndist_sp(6),
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar, fperp,
     &   UminPara, UmaxPara, UPERP, UPARA, UPERP_work, UPARA_work,
     &   vc_mks_sp(6), df_cql_uprp_sp(:,:,:,6), df_cql_uprl_sp(:,:,:,6),
     &   rhon, rho_a, myid,
     &   dldbavg)

      end if

c      end if


      call profend('QL check', .true.)

      call profstart('E* dot J and Poynting flux')

!*     -------------------------------------------------------
!*     Calculate E* dot J, Poynting flux (sp), and zero order
!*     poloidal force (fz0) in real space:
!*     -------------------------------------------------------

      do i = 1, nnodex
         do j = 1, nnodey

            fx0(i,j) = fx0_sp(i,j, 0) + fx0_sp(i,j, 1) + fx0_sp(i,j,
     &         2) + fx0_sp(i,j, 3)
     &                           + fx0_sp(i,j, 4) + fx0_sp(i,j,
     &                           5) + fx0_sp(i,j, 6)
            fy0(i,j) = fy0_sp(i,j, 0) + fy0_sp(i,j, 1) + fy0_sp(i,j,
     &         2) + fy0_sp(i,j, 3)
     &                           + fy0_sp(i,j, 4) + fy0_sp(i,j,
     &                           5) + fy0_sp(i,j, 6)
            fz0(i,j) = fz0_sp(i,j, 0) + fz0_sp(i,j, 1) + fz0_sp(i,j,
     &         2) + fz0_sp(i,j, 3)
     &                           + fz0_sp(i,j, 4) + fz0_sp(i,j,
     &                           5) + fz0_sp(i,j, 6)


            bdotf(i,j) = bmod(i,j) * (bxn(i,j) * fx0(i,j)
     &                             +  byn(i,j) * fy0(i,j)
     &                             +  bzn(i,j) * fz0(i,j))

            bmod2(i,j) = bmod(i,j)**2

            capr_fzeta(i,j) = capr(i) * fz0(i,j)
            capr2(i,j) = capr(i)**2

            wdot(i,j) = wdot_sp(i,j, 0)
     &                + wdot_sp(i,j, 1) + wdot_sp(i,j, 2) + wdot_sp(i,j,
     &                3)
     &                + wdot_sp(i,j, 4) + wdot_sp(i,j, 5) + wdot_sp(i,j,
     &                6)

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

c            rhohatx(i,j) = 0.0
c            rhohaty(i,j) = 0.0

!            write(*,*) '*********** Checkpt 0'
            if (i .ne. 1 .and. i .ne. nnodex) then !assumes values at 1,1 are zero.
               if (j .ne. 1 .and. j .ne. nnodey) then

c                   drhodx = (rho(i+1, j) - rho(i-1, j)) / (2.0 * dx)
c                   drhody = (rho(i, j+1) - rho(i, j-1)) / (2.0 * dy)

c                   gradrho = sqrt(drhodx**2 + drhody**2)
c                   if (gradrho .eq. 0.0) gradrho = 1.0e-08

c                   rhohatx(i,j) = drhodx / gradrho
c                   rhohaty(i,j) = drhody / gradrho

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

c                  dspxdx(i) = 1. / (2. * xmu0 * omgrf) * imag(
c    1                conjg(deydx(i)) * (deydx(i) - zi * xky * ex(i))
c    1              + conjg(ey(i)) * (d2eydx(i) - zi * xky * dexdx(i))
c    1              + conjg(dezdx(i)) * (dezdx(i) - zi * xkz * ex(i))
c    1              + conjg(ez(i)) * (d2ezdx(i) - zi * xkz * dexdx(i)))

c                  divsp(i) = dspxdx(i)
c     1               + zi * xky * spy(i) + zi * xkz * spz(i)
               end if
            end if
            if (1==0) then !comment out for now , axis behavior
            if (i==1 .and. j/=1 .and. j/=nnodex) then
                   dezdx = (ez(i+1, j) - ez(i-1, j)) / (2.0 * dx)
                   dezdy = (ez(i, j+1) - ez(i, j-1)) / (2.0 * dy)
                   deydx = 0.0 !(ey(i+1, j) - ey(i-1, j)) / (2.0 * dx) ! indep of R
                   dexdy = 0.0 !(ex(i, j+1) - ex(i, j-1)) / (2.0 * dy) ! eR ->0

                   bxwave(i, j) = 1. / (zi * omgrf)
     &                * (zi * xkphi(i) * ey(i,j) - dezdy)
                   bzwave(i, j) = 1. / (zi * omgrf)
     &                * (dexdy - deydx) !Bphi->0 as R->0
                   bywave(i, j) = 1. / (zi * omgrf) * (ez(i,j) / capr(i)
     &                + dezdx - zi * xkphi(i) * ex(i,j))


                   spx(i, j) = 1. / (2. * xmu0) * real(
     &                         conjg(ez(i,j)) * bywave(i,j)
     &                       - conjg(ey(i,j)) * bzwave(i,j)  )
                   spz(i, j) = 1. / (2. * xmu0) * real(
     &                         conjg(ey(i,j)) * bxwave(i,j)
     &                       - conjg(ex(i,j)) * bywave(i,j)  )
                   spy(i, j) = 1. / (2. * xmu0) * real(
     &                         conjg(ex(i,j)) * bzwave(i,j)
     &                       - conjg(ez(i,j)) * bxwave(i,j)  )
               
            end if
                
            if (j==1)      then
            end if
            if (i==nnodex) then
            end if
            if (j==nnodey) then
            end if
            end if
!*           ---------------------------------
!*           Calculate radial and theta force:
!*           ---------------------------------
!            write(*,*) '*********** Checkpt 1'
            fpsi0(i, j)  = fx0_sp(i, j, 2) * rhohatx(i, j)
     &                   + fy0_sp(i, j, 2) * rhohaty(i, j)

            ftheta0(i,j) = fy0_sp(i, j, 2) * rhohatx(i, j)
     &                   - fx0_sp(i, j, 2) * rhohaty(i, j)
!            write(*,*) '*********** Checkpt 2'
!            write(*,*) 'eta2',eta2,qi2,xn2a(i,j),fpsi0(i,j),capr(i),
!     &        bpol(i,j)
            if (eta_sp(2) .gt. 0) then
            fpsi1(i,j) = 1.0 / (q_sp(2) * xn_sp(i, j, 2) )
     &                 * fpsi0(i, j) / (capr(i) * bpol(i, j))
            end if

            ftheta1(i,j) = ftheta0(i,j) * bpol(i,j)
!            write(*,*) '*********** Checkpt 3'
!*           --------------------------------------------------------------
!*           Calculate driven current from wdote(i,j) for xkprl = nphi / R:
!*           First calculate C_ehst
!*           --------------------------------------------------------------

c           xkprl = uzx(i, j) * xkxsav(n)
c     &                    + uzy(i, j) * xkysav(m)
c     &                    + uzz(i, j) * xkphi(i)

            xkprl = uzz(i, j) * xkphi(i)
            akprl = abs(xkprl)
!            write(*,*) '*********** Checkpt 4',akprl
            if(akprl .lt. 1.0e-05)akprl = 1.0e-05

            vphase = omgrf / akprl
            if (vphase .ge. clight) vphase = clight

            c_ehst = 0.0

            if(xkt_sp(i, j, 0) >= 100.*epsilon(eta_sp(1))) then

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
!            write(*,*) '*********** Checkpt 3'

            if (vphase .ge. clight .or. akprl .lt. 1.e-05) c_ehst = 0.0

            xjprl(i,j) = c_ehst * wdot_sp(i,j, 0)

         end do !nnodey
      end do    !nnodex

      call profend('E* dot J and Poynting flux', .true.)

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


      call rhograte(rhon, wdot_ql_sp(:,0),  1, nnoderho,
     &   wdot_ql_int_sp(:,0),
     &   nrhomax, dvol)
      call rhograte(rhon, wdot_ql_sp(:,1), 1, nnoderho,
     &   wdot_ql_int_sp(:,1),
     &   nrhomax, dvol)
      call rhograte(rhon, wdot_ql_sp(:,2), 1, nnoderho,
     &   wdot_ql_int_sp(:,2),
     &   nrhomax, dvol)
      call rhograte(rhon, wdot_ql_sp(:,3), 1, nnoderho,
     &   wdot_ql_int_sp(:,3),
     &   nrhomax, dvol)
      call rhograte(rhon, wdot_ql_sp(:,4), 1, nnoderho,
     &   wdot_ql_int_sp(:,4),
     &   nrhomax, dvol)
      call rhograte(rhon, wdot_ql_sp(:,5), 1, nnoderho,
     &   wdot_ql_int_sp(:,5),
     &   nrhomax, dvol)
      call rhograte(rhon, wdot_ql_sp(:,6), 1, nnoderho,
     &   wdot_ql_int_sp(:,6),
     &   nrhomax, dvol)


      p_ql_sp(0)  =  wdot_ql_int_sp(nnoderho, 0)
      p_ql_sp(1) = wdot_ql_int_sp(nnoderho, 1)
      p_ql_sp(2) = wdot_ql_int_sp(nnoderho, 2)
      p_ql_sp(3) = wdot_ql_int_sp(nnoderho, 3)
      p_ql_sp(4) = wdot_ql_int_sp(nnoderho, 4)
      p_ql_sp(5) = wdot_ql_int_sp(nnoderho, 5)
      p_ql_sp(6) = wdot_ql_int_sp(nnoderho, 6)
      pt_ql  = p_ql_sp(0) + p_ql_sp(1) + p_ql_sp(2) + p_ql_sp(3)
     &                   + p_ql_sp(4) +p_ql_sp(5) + p_ql_sp(6)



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


      if (powtot >= 100.*epsilon(eta_sp(1))) pscale = prfin / powtot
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

      p_ql_sp(0)  = p_ql_sp(0)  * pscale
      p_ql_sp(1) = p_ql_sp(1) * pscale
      p_ql_sp(2) = p_ql_sp(2) * pscale
      p_ql_sp(3) = p_ql_sp(3) * pscale
      p_ql_sp(4) = p_ql_sp(4) * pscale
      p_ql_sp(5) = p_ql_sp(5) * pscale
      p_ql_sp(6) = p_ql_sp(6) * pscale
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

            xjp_sp(i,j, 1, 0) = xjp_sp(i,j, 1, 0) * sqrt(pscale)
            xjp_sp(i,j, 2, 0) = xjp_sp(i,j, 2, 0) * sqrt(pscale)
            xjp_sp(i,j, 3, 0) = xjp_sp(i,j, 3, 0) * sqrt(pscale)

            xjpxe_lab(i,j) = xjpxe_lab(i,j) * sqrt(pscale)
            xjpye_lab(i,j) = xjpye_lab(i,j) * sqrt(pscale)
            xjpze_lab(i,j) = xjpze_lab(i,j) * sqrt(pscale)

            xjpx_ehst(i,j) = xjpx_ehst(i,j) * sqrt(pscale)
            xjpy_ehst(i,j) = xjpy_ehst(i,j) * sqrt(pscale)
            xjpz_ehst(i,j) = xjpz_ehst(i,j) * sqrt(pscale)

            xjp_sp(i,j, 1, 1) = xjp_sp(i,j, 1, 1) * sqrt(pscale)
            xjp_sp(i,j, 2, 1) = xjp_sp(i,j, 2, 1) * sqrt(pscale)
            xjp_sp(i,j, 3, 1) = xjp_sp(i,j, 3, 1) * sqrt(pscale)

            xjp_sp(i,j, 1, 2) = xjp_sp(i,j, 1, 2) * sqrt(pscale)
            xjp_sp(i,j, 2, 2) = xjp_sp(i,j, 2, 2) * sqrt(pscale)
            xjp_sp(i,j, 3, 2) = xjp_sp(i,j, 3, 2) * sqrt(pscale)

            xjp_sp(i,j, 1, 3) = xjp_sp(i,j, 1, 3) * sqrt(pscale)
            xjp_sp(i,j, 2, 3) = xjp_sp(i,j, 2, 3) * sqrt(pscale)
            xjp_sp(i,j, 3, 3) = xjp_sp(i,j, 3, 3) * sqrt(pscale)

            xjp_sp(i,j, 1, 4) = xjp_sp(i,j, 1, 4) * sqrt(pscale)
            xjp_sp(i,j, 2, 4) = xjp_sp(i,j, 2, 4) * sqrt(pscale)
            xjp_sp(i,j, 3, 4) = xjp_sp(i,j, 3, 4) * sqrt(pscale)

            xjp_sp(i,j, 1, 5) = xjp_sp(i,j, 1, 5) * sqrt(pscale)
            xjp_sp(i,j, 2, 5) = xjp_sp(i,j, 2, 5) * sqrt(pscale)
            xjp_sp(i,j, 3, 5) = xjp_sp(i,j, 3, 5) * sqrt(pscale)

            xjp_sp(i,j, 1, 6) = xjp_sp(i,j, 1, 6) * sqrt(pscale)
            xjp_sp(i,j, 2, 6) = xjp_sp(i,j, 2, 6) * sqrt(pscale)
            xjp_sp(i,j, 3, 6) = xjp_sp(i,j, 3, 6) * sqrt(pscale)

            xjp_sp(i,j, 1, 7) = xjp_sp(i,j, 1, 7) * sqrt(pscale)
            xjp_sp(i,j, 2, 7) = xjp_sp(i,j, 2, 7) * sqrt(pscale)
            xjp_sp(i,j, 3, 7) = xjp_sp(i,j, 3, 7) * sqrt(pscale)


            redotj(i,j) = redotj(i,j) * pscale
            divq(i,j) = divq(i,j) * pscale

            pc(i,j) = pc(i,j) * pscale
            pcre(i,j) = pcre(i,j) * pscale
            pcim(i,j) = pcim(i,j) * pscale

            wdot_sp(i,j, 0)  = wdot_sp(i,j, 0)  * pscale
            wdot_sp(i,j, 1) = wdot_sp(i,j, 1) * pscale
            wdot_sp(i,j, 2) = wdot_sp(i,j, 2) * pscale
            wdot_sp(i,j, 3) = wdot_sp(i,j, 3) * pscale
            wdot_sp(i,j, 4) = wdot_sp(i,j, 4) * pscale
            wdot_sp(i,j, 5) = wdot_sp(i,j, 5) * pscale
            wdot_sp(i,j, 6) = wdot_sp(i,j, 6) * pscale

            wdot(i,j)   = wdot(i,j)  * pscale

            xjprl(i,j)  = xjprl(i,j)  * pscale

            fyp_sp(i,j, 0)  = fyp_sp(i,j, 0)  * pscale
            fyp_sp(i,j, 1) = fyp_sp(i,j, 1) * pscale
            fyp_sp(i,j, 2) = fyp_sp(i,j, 2) * pscale
            fyp_sp(i,j, 3) = fyp_sp(i,j, 3) * pscale
            fyp_sp(i,j, 4) = fyp_sp(i,j, 4) * pscale
            fyp_sp(i,j, 5) = fyp_sp(i,j, 5) * pscale
            fyp_sp(i,j, 6) = fyp_sp(i,j, 6) * pscale
            fyp(i,j)   = fyp(i,j)   * pscale


            fz0_sp(i,j, 0)  = fz0_sp(i,j, 0)  * pscale
            fz0_sp(i,j, 1) = fz0_sp(i,j, 1) * pscale
            fz0_sp(i,j, 2) = fz0_sp(i,j, 2) * pscale
            fz0_sp(i,j, 3) = fz0_sp(i,j, 3) * pscale
            fz0_sp(i,j, 4) = fz0_sp(i,j, 4) * pscale
            fz0_sp(i,j, 5) = fz0_sp(i,j, 5) * pscale
            fz0_sp(i,j, 6) = fz0_sp(i,j, 6) * pscale
            fz0(i,j)   = fz0(i,j)   * pscale

            capr_fzeta(i,j) = capr_fzeta(i,j) * pscale

            fpsi0(i, j)  = fpsi0(i, j)  * pscale
            ftheta0(i,j) = ftheta0(i,j) * pscale
            bdotf(i,j) = bdotf(i,j) * pscale

            fpsi1(i,j)= fpsi1(i,j) * pscale
            ftheta1(i,j) = ftheta1(i,j) * pscale

         end do
      end do

      do n = 1, nnoderho
         wdot_ql_sp(n, 0)  = wdot_ql_sp(n, 0)  * pscale
         wdot_ql_sp(n, 1) = wdot_ql_sp(n, 1) * pscale
         wdot_ql_sp(n, 2) = wdot_ql_sp(n, 2) * pscale
         wdot_ql_sp(n, 3) = wdot_ql_sp(n, 3) * pscale
         wdot_ql_sp(n, 4) = wdot_ql_sp(n, 4) * pscale
         wdot_ql_sp(n, 5) = wdot_ql_sp(n, 5) * pscale
         wdot_ql_sp(n, 6) = wdot_ql_sp(n, 6) * pscale

         do niu = 1, nuper
            do miu = 1, nupar

               ql(0)%c(niu, miu, n, 1) = ql(0)%c(niu, miu, n,
     &            1) * pscale
               ql(0)%c(niu, miu, n, 2) = ql(0)%c(niu, miu, n,
     &            2) * pscale
               ql(0)%c(niu, miu, n, 3) = ql(0)%c(niu, miu, n,
     &            3) * pscale
               ql(0)%c(niu, miu, n, 4) = ql(0)%c(niu, miu, n,
     &            4) * pscale


               ql(1)%c(niu, miu, n, 1) = ql(1)%c(niu, miu, n,
     &            1) * pscale
               ql(1)%c(niu, miu, n, 2) = ql(1)%c(niu, miu, n,
     &            2) * pscale
               ql(1)%c(niu, miu, n, 3) = ql(1)%c(niu, miu, n,
     &            3) * pscale
               ql(1)%c(niu, miu, n, 4) = ql(1)%c(niu, miu, n,
     &            4) * pscale

               if(eta_sp(2) >= 100.*epsilon(eta_sp(1)))then
               ql(2)%c(niu, miu, n, 1) = ql(2)%c(niu, miu, n,
     &            1) * pscale
               ql(2)%c(niu, miu, n, 2) = ql(2)%c(niu, miu, n,
     &            2) * pscale
               ql(2)%c(niu, miu, n, 3) = ql(2)%c(niu, miu, n,
     &            3) * pscale
               ql(2)%c(niu, miu, n, 4) = ql(2)%c(niu, miu, n,
     &            4) * pscale
               end if

               if(eta_sp(3) >= 100.*epsilon(eta_sp(1)))then
               ql(3)%c(niu, miu, n, 1) = ql(3)%c(niu, miu, n,
     &            1) * pscale
               ql(3)%c(niu, miu, n, 2) = ql(3)%c(niu, miu, n,
     &            2) * pscale
               ql(3)%c(niu, miu, n, 3) = ql(3)%c(niu, miu, n,
     &            3) * pscale
               ql(3)%c(niu, miu, n, 4) = ql(3)%c(niu, miu, n,
     &            4) * pscale
               end if

               if(eta_sp(4) >= 100.*epsilon(eta_sp(1)))then
               ql(4)%c(niu, miu, n, 1) = ql(4)%c(niu, miu, n,
     &            1) * pscale
               ql(4)%c(niu, miu, n, 2) = ql(4)%c(niu, miu, n,
     &            2) * pscale
               ql(4)%c(niu, miu, n, 3) = ql(4)%c(niu, miu, n,
     &            3) * pscale
               ql(4)%c(niu, miu, n, 4) = ql(4)%c(niu, miu, n,
     &            4) * pscale
               end if

               if(eta_sp(5) >= 100.*epsilon(eta_sp(1)))then
               ql(5)%c(niu, miu, n, 1) = ql(5)%c(niu, miu, n,
     &            1) * pscale
               ql(5)%c(niu, miu, n, 2) = ql(5)%c(niu, miu, n,
     &            2) * pscale
               ql(5)%c(niu, miu, n, 3) = ql(5)%c(niu, miu, n,
     &            3) * pscale
               ql(5)%c(niu, miu, n, 4) = ql(5)%c(niu, miu, n,
     &            4) * pscale
               end if

               if(eta_sp(6) >= 100.*epsilon(eta_sp(1)))then
               ql(6)%c(niu, miu, n, 1) = ql(6)%c(niu, miu, n,
     &            1) * pscale
               ql(6)%c(niu, miu, n, 2) = ql(6)%c(niu, miu, n,
     &            2) * pscale
               ql(6)%c(niu, miu, n, 3) = ql(6)%c(niu, miu, n,
     &            3) * pscale
               ql(6)%c(niu, miu, n, 4) = ql(6)%c(niu, miu, n,
     &            4) * pscale
               end if


            end do
         end do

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

      vc_cgs_sp(0) = vc_mks_sp(0) * 100.
      vc_cgs_sp(1) = vc_mks_sp(1) * 100.
      vc_cgs_sp(2) = vc_mks_sp(2) * 100.
      vc_cgs_sp(3) = vc_mks_sp(3) * 100.
      vc_cgs_sp(4) = vc_mks_sp(4) * 100.
      vc_cgs_sp(5) = vc_mks_sp(5) * 100.
      vc_cgs_sp(6) = vc_mks_sp(6) * 100.

      do n = 1, nnoderho
         do niu = 1, nuper
            do miu = 1, nupar

               if(xnavg_sp(n, 0) >= 100.*epsilon(eta_sp(1)))then
               ql(0)%c(niu, miu, n, 1) = ql(0)%c(niu, miu, n,
     &            1) / xnavg_sp(n, 0)
     &            * vc_cgs_sp(0)**4 * 100.
               ql(0)%c(niu, miu, n, 2) = ql(0)%c(niu, miu, n,
     &            2) / xnavg_sp(n, 0)
     &            * vc_cgs_sp(0)**3 * 100.
               ql(0)%c(niu, miu, n, 3) = ql(0)%c(niu, miu, n,
     &            3) / xnavg_sp(n, 0)
     &            * vc_cgs_sp(0)**3 * 100.
               ql(0)%c(niu, miu, n, 4) = ql(0)%c(niu, miu, n,
     &            4) / xnavg_sp(n, 0)
     &            * vc_cgs_sp(0)**2 * 100.

               else
                  ql(0)%c(niu, miu, n, 1) = 0.
                  ql(0)%c(niu, miu, n, 2) = 0.
                  ql(0)%c(niu, miu, n, 3) = 0.
                  ql(0)%c(niu, miu, n, 4) = 0.
               end if

               if(xnavg_sp(n, 1) >= 100.*epsilon(eta_sp(1)))then
               ql(1)%c(niu, miu, n, 1)= ql(1)%c(niu, miu, n,
     &            1)/ xnavg_sp(n, 1)
     &            * vc_cgs_sp(1)**4 * 100.
               ql(1)%c(niu, miu, n, 2)= ql(1)%c(niu, miu, n,
     &            2)/ xnavg_sp(n, 1)
     &            * vc_cgs_sp(1)**3 * 100.
               ql(1)%c(niu, miu, n, 3)= ql(1)%c(niu, miu, n,
     &            3)/ xnavg_sp(n, 1)
     &            * vc_cgs_sp(1)**3 * 100.
               ql(1)%c(niu, miu, n, 4)= ql(1)%c(niu, miu, n,
     &            4)/ xnavg_sp(n, 1)
     &            * vc_cgs_sp(1)**2 * 100.

               else
                  ql(1)%c(niu, miu, n, 1)= 0.
                  ql(1)%c(niu, miu, n, 2)= 0.
                  ql(1)%c(niu, miu, n, 3)= 0.
                  ql(1)%c(niu, miu, n, 4)= 0.
               end if

               if(eta_sp(2) >= 100.*epsilon(eta_sp(1)))then
               if(xnavg_sp(n, 2) >= 100.*epsilon(eta_sp(1)))then
               ql(2)%c(niu, miu, n, 1)= ql(2)%c(niu, miu, n,
     &            1)/ xnavg_sp(n, 2)
     &            * vc_cgs_sp(2)**4 * 100.
               ql(2)%c(niu, miu, n, 2)= ql(2)%c(niu, miu, n,
     &            2)/ xnavg_sp(n, 2)
     &            * vc_cgs_sp(2)**3 * 100.
               ql(2)%c(niu, miu, n, 3)= ql(2)%c(niu, miu, n,
     &            3)/ xnavg_sp(n, 2)
     &            * vc_cgs_sp(2)**3 * 100.
               ql(2)%c(niu, miu, n, 4)= ql(2)%c(niu, miu, n,
     &            4)/ xnavg_sp(n, 2)
     &            * vc_cgs_sp(2)**2 * 100.

               else
                  ql(2)%c(niu, miu, n, 1)= 0.
                  ql(2)%c(niu, miu, n, 2)= 0.
                  ql(2)%c(niu, miu, n, 3)= 0.
                  ql(2)%c(niu, miu, n, 4)= 0.
               end if
               end if


               if(eta_sp(3) >= 100.*epsilon(eta_sp(1)))then
               if(xnavg_sp(n, 3) >= 100.*epsilon(eta_sp(1)))then
               ql(3)%c(niu, miu, n, 1)= ql(3)%c(niu, miu, n,
     &            1)/ xnavg_sp(n, 3)
     &            * vc_cgs_sp(3)**4 * 100.
               ql(3)%c(niu, miu, n, 2)= ql(3)%c(niu, miu, n,
     &            2)/ xnavg_sp(n, 3)
     &            * vc_cgs_sp(3)**3 * 100.
               ql(3)%c(niu, miu, n, 3)= ql(3)%c(niu, miu, n,
     &            3)/ xnavg_sp(n, 3)
     &            * vc_cgs_sp(3)**3 * 100.
               ql(3)%c(niu, miu, n, 4)= ql(3)%c(niu, miu, n,
     &            4)/ xnavg_sp(n, 3)
     &            * vc_cgs_sp(3)**2 * 100.

               else
                  ql(3)%c(niu, miu, n, 1)= 0.
                  ql(3)%c(niu, miu, n, 2)= 0.
                  ql(3)%c(niu, miu, n, 3)= 0.
                  ql(3)%c(niu, miu, n, 4)= 0.
               end if
               end if


               if(eta_sp(4) >= 100.*epsilon(eta_sp(1)))then
               if(xnavg_sp(n, 4) >= 100.*epsilon(eta_sp(1)))then
               ql(4)%c(niu, miu, n, 1)= ql(4)%c(niu, miu, n,
     &            1)/ xnavg_sp(n, 4)
     &            * vc_cgs_sp(4)**4 * 100.
               ql(4)%c(niu, miu, n, 2)= ql(4)%c(niu, miu, n,
     &            2)/ xnavg_sp(n, 4)
     &            * vc_cgs_sp(4)**3 * 100.
               ql(4)%c(niu, miu, n, 3)= ql(4)%c(niu, miu, n,
     &            3)/ xnavg_sp(n, 4)
     &            * vc_cgs_sp(4)**3 * 100.
               ql(4)%c(niu, miu, n, 4)= ql(4)%c(niu, miu, n,
     &            4)/ xnavg_sp(n, 4)
     &            * vc_cgs_sp(4)**2 * 100.

               else
                  ql(4)%c(niu, miu, n, 1)= 0.
                  ql(4)%c(niu, miu, n, 2)= 0.
                  ql(4)%c(niu, miu, n, 3)= 0.
                  ql(4)%c(niu, miu, n, 4)= 0.
               end if
               end if

               if(eta_sp(5) >= 100.*epsilon(eta_sp(1)))then
               if(xnavg_sp(n, 5) >= 100.*epsilon(eta_sp(1)))then
               ql(5)%c(niu, miu, n, 1)= ql(5)%c(niu, miu, n,
     &            1)/ xnavg_sp(n, 5)
     &            * vc_cgs_sp(5)**4 * 100.
               ql(5)%c(niu, miu, n, 2)= ql(5)%c(niu, miu, n,
     &            2)/ xnavg_sp(n, 5)
     &            * vc_cgs_sp(5)**3 * 100.
               ql(5)%c(niu, miu, n, 3)= ql(5)%c(niu, miu, n,
     &            3)/ xnavg_sp(n, 5)
     &            * vc_cgs_sp(5)**3 * 100.
               ql(5)%c(niu, miu, n, 4)= ql(5)%c(niu, miu, n,
     &            4)/ xnavg_sp(n, 5)
     &            * vc_cgs_sp(5)**2 * 100.

               else
                  ql(5)%c(niu, miu, n, 1)= 0.
                  ql(5)%c(niu, miu, n, 2)= 0.
                  ql(5)%c(niu, miu, n, 3)= 0.
                  ql(5)%c(niu, miu, n, 4)= 0.
               end if
               end if

               if(eta_sp(6) >= 100.*epsilon(eta_sp(1)))then
               if(xnavg_sp(n, 6) >= 100.*epsilon(eta_sp(1)))then
               ql(6)%c(niu, miu, n, 1)= ql(6)%c(niu, miu, n,
     &            1)/ xnavg_sp(n, 6)
     &            * vc_cgs_sp(6)**4 * 100.
               ql(6)%c(niu, miu, n, 2)= ql(6)%c(niu, miu, n,
     &            2)/ xnavg_sp(n, 6)
     &            * vc_cgs_sp(6)**3 * 100.
               ql(6)%c(niu, miu, n, 3)= ql(6)%c(niu, miu, n,
     &            3)/ xnavg_sp(n, 6)
     &            * vc_cgs_sp(6)**3 * 100.
               ql(6)%c(niu, miu, n, 4)= ql(6)%c(niu, miu, n,
     &            4)/ xnavg_sp(n, 6)
     &            * vc_cgs_sp(6)**2 * 100.

               else
                  ql(6)%c(niu, miu, n, 1)= 0.
                  ql(6)%c(niu, miu, n, 2)= 0.
                  ql(6)%c(niu, miu, n, 3)= 0.
                  ql(6)%c(niu, miu, n, 4)= 0.
               end if
               end if


            end do
         end do
      end do

*     --------------------------------------------------------
*     Interpolate quasilinear coefficients onto the CQL3D grid
*     --------------------------------------------------------

      if(enorm_factor >= -100.*epsilon(1.0) .and. eqtype/='mirror') then
!     JCW disable, we want to output on aorsa grid now for better resolution, cql will properly interpolate
         !Have to interpolate if enorm_factor is used
         if(eta_sp(1) >= 100.*epsilon(eta_sp(1)) .and. ndist_sp(1) .eq.
     &      1)then

            vperp = uperp * vc_mks_sp(1)
            vpara = upara * vc_mks_sp(1)

            do n = 1, nnoderho
               do i_upara = 1, nupar
                  do i_uperp = 1, nuper
                     vperp_in = uperp(i_uperp) * vc1_mks_cql3d
                     vpara_in = upara(i_upara) * vc1_mks_cql3d

                     call intplt_to_cql3d(vperp_in, vpara_in,
     &                        bqlavg_work(i_uperp, i_upara, n),
     &                        nuper, nupar, nnoderho, ql(1)%c(:,:,:,1),
     &                        nuper, nupar, nnoderho, vperp, vpara, n)

                     call intplt_to_cql3d(vperp_in, vpara_in,
     &                        cqlavg_work(i_uperp, i_upara, n),
     &                        nuper, nupar, nnoderho, ql(1)%c(:,:,:,2),
     &                        nuper, nupar, nnoderho, vperp, vpara, n)

                     call intplt_to_cql3d(vperp_in, vpara_in,
     &                        eqlavg_work(i_uperp, i_upara, n),
     &                        nuper, nupar, nnoderho, ql(1)%c(:,:,:,3),
     &                        nuper, nupar, nnoderho, vperp, vpara, n)

                     call intplt_to_cql3d(vperp_in, vpara_in,
     &                        fqlavg_work(i_uperp, i_upara, n),
     &                        nuper, nupar, nnoderho, ql(1)%c(:,:,:,4),
     &                        nuper, nupar, nnoderho, vperp, vpara, n)
                  end do
               end do
            end do

            ql(1)%c(:,:,:,1) = bqlavg_work
            ql(1)%c(:,:,:,2) = cqlavg_work
            ql(1)%c(:,:,:,3) = eqlavg_work
            ql(1)%c(:,:,:,4) = fqlavg_work

         end if



         if(eta_sp(2) >= 100.*epsilon(eta_sp(1)) .and. ndist_sp(2) .eq.
     &      1) then

            vperp = uperp * vc_mks_sp(2)
            vpara = upara * vc_mks_sp(2)

            do n = 1, nnoderho
               do i_uperp = 1, nuper
                  do i_upara = 1, nupar
                     vperp_in = uperp(i_uperp) * vc2_mks_cql3d
                     vpara_in = upara(i_upara) * vc2_mks_cql3d

                     call intplt_to_cql3d(vperp_in, vpara_in,
     &                        bqlavg_work(i_uperp, i_upara, n),
     &                        nuper, nupar, nnoderho, ql(2)%c(:,:,:,1),
     &                        nuper, nupar, nnoderho, vperp, vpara, n)

                     call intplt_to_cql3d(vperp_in, vpara_in,
     &                        cqlavg_work(i_uperp, i_upara, n),
     &                        nuper, nupar, nnoderho, ql(2)%c(:,:,:,2),
     &                        nuper, nupar, nnoderho, vperp, vpara, n)

                     call intplt_to_cql3d(vperp_in, vpara_in,
     &                        eqlavg_work(i_uperp, i_upara, n),
     &                        nuper, nupar, nnoderho, ql(2)%c(:,:,:,3),
     &                        nuper, nupar, nnoderho, vperp, vpara, n)

                     call intplt_to_cql3d(vperp_in, vpara_in,
     &                        fqlavg_work(i_uperp, i_upara, n),
     &                        nuper, nupar, nnoderho, ql(2)%c(:,:,:,4),
     &                        nuper, nupar, nnoderho, vperp, vpara, n)
                  end do
               end do
            end do

            ql(2)%c(:,:,:,1) = bqlavg_work
            ql(2)%c(:,:,:,2) = cqlavg_work
            ql(2)%c(:,:,:,3) = eqlavg_work
            ql(2)%c(:,:,:,4) = fqlavg_work

         end if


      end if





      if (myid==0) then

*        -------------------------------------------------------------------------
*        Write electron quasilinear diffusion coefficients to file out_cql3d.coefe
*        -------------------------------------------------------------------------
         if(ndist_sp(0) .eq. 1)then

            write (40, 309) nuper
            write (40, 309) nupar
            write (40, 309) nnoderho

            write (40, 3310) vc_cgs_sp(0)
            write (40, 3310) UminPara, UmaxPara

            call put_reals(40, rhon(1:nnoderho), 10)
            call put_reals(40, uperp(1:nuper), 10)
            call put_reals(40, upara(1:nupar), 10)


            call put_reals(40, ql(0)%c(1:nuper, 1:nupar, 1:nnoderho, 1),
     &         10)

            call put_reals(40, ql(0)%c(1:nuper, 1:nupar, 1:nnoderho, 2),
     &         10)

            call put_reals(40, ql(0)%c(1:nuper, 1:nupar, 1:nnoderho, 3),
     &         10)

            call put_reals(40, ql(0)%c(1:nuper, 1:nupar, 1:nnoderho, 4),
     &         10)

            write (40, 3310) xme

            close (40)
            call dql_write_nc('out_cql3d.coefe') !,'out_cql3d.coefe.nc')

         end if

*        ----------------------------------------------------------------
*        Write quasilinear diffusion coefficients to file out_cql3d.coef1
*        ----------------------------------------------------------------
         if(ndist_sp(1) .eq. 1)then

            write (41, 309) nuper
            write (41, 309) nupar
            write (41, 309) nnoderho

            write (41, 3310) vc_cgs_sp(1)  !jcw account for possible enorm_scaling _cql3d
            write (41, 3310) UminPara, UmaxPara

            call put_reals(41, rhon(1:nnoderho), 10)
            call put_reals(41, uperp(1:nuper), 10)
            call put_reals(41, upara(1:nupar), 10)


            call put_reals(41, ql(1)%c(1:nuper, 1:nupar, 1:nnoderho, 1),
     &         10)

            call put_reals(41, ql(1)%c(1:nuper, 1:nupar, 1:nnoderho, 2),
     &         10)

            call put_reals(41, ql(1)%c(1:nuper, 1:nupar, 1:nnoderho, 3),
     &         10)

            call put_reals(41, ql(1)%c(1:nuper, 1:nupar, 1:nnoderho, 4),
     &         10)

            write (41, 3310) xm_sp(1)

            close (41)
            call dql_write_nc('out_cql3d.coef1') !,'out_cql3d.coef1.nc')

         end if


*        ----------------------------------------------------------------
*        Write quasilinear diffusion coefficients to file out_cql3d.coef2
*        ----------------------------------------------------------------
         if(eta_sp(2) >= 100.*epsilon(eta_sp(2)) .and. ndist_sp(2) .eq.
     &      1)then

            write (42, 309) nuper
            write (42, 309) nupar
            write (42, 309) nnoderho

            write (42, 3310) vc_cgs_cql3d_sp(2)
            write (42, 3310) UminPara, UmaxPara

            call put_reals(42, rhon(1:nnoderho), 10)
            call put_reals(42, uperp(1:nuper), 10)
            call put_reals(42, upara(1:nupar), 10)

            call put_reals(42, ql(2)%c(1:nuper, 1:nupar, 1:nnoderho, 1),
     &         10)

            call put_reals(42, ql(2)%c(1:nuper, 1:nupar, 1:nnoderho, 2),
     &         10)

            call put_reals(42, ql(2)%c(1:nuper, 1:nupar, 1:nnoderho, 3),
     &         10)

            call put_reals(42, ql(2)%c(1:nuper, 1:nupar, 1:nnoderho, 4),
     &         10)

            write (42, 3310) xm_sp(2)

            close (42)
            call dql_write_nc('out_cql3d.coef2') !,'out_cql3d.coef2.nc')

         end if

*        ----------------------------------------------------------------
*        Write quasilinear diffusion coefficients to file out_cql3d.coef3
*        ----------------------------------------------------------------
         if(eta_sp(3) >= 100.*epsilon(eta_sp(1)) .and. ndist_sp(3) .eq.
     &      1)then

            write (43, 309) nuper
            write (43, 309) nupar
            write (43, 309) nnoderho

            write (43, 3310) vc_cgs_cql3d_sp(3)
            write (43, 3310) UminPara, UmaxPara

            call put_reals(43, rhon(1:nnoderho), 10)
            call put_reals(43, uperp(1:nuper), 10)
            call put_reals(43, upara(1:nupar), 10)

            call put_reals(43, ql(3)%c(1:nuper, 1:nupar, 1:nnoderho, 1),
     &         10)

            call put_reals(43, ql(3)%c(1:nuper, 1:nupar, 1:nnoderho, 2),
     &         10)

            call put_reals(43, ql(3)%c(1:nuper, 1:nupar, 1:nnoderho, 3),
     &         10)

            call put_reals(43, ql(3)%c(1:nuper, 1:nupar, 1:nnoderho, 4),
     &         10)

            write (43, 3310) xm_sp(3)

            close (43)
            call dql_write_nc('out_cql3d.coef3') !,'out_cql3d.coef3.nc')

         end if


*        ----------------------------------------------------------------
*        Write quasilinear diffusion coefficients to file out_cql3d.coef4
*        ----------------------------------------------------------------
         if(eta_sp(4) >= 100.*epsilon(eta_sp(1)) .and. ndist_sp(4) .eq.
     &      1)then

            write (44, 309) nuper
            write (44, 309) nupar
            write (44, 309) nnoderho

            write (44, 3310) vc_cgs_cql3d_sp(4)
            write (44, 3310) UminPara, UmaxPara

            call put_reals(44, rhon(1:nnoderho), 10)
            call put_reals(44, uperp(1:nuper), 10)
            call put_reals(44, upara(1:nupar), 10)

            call put_reals(44, ql(4)%c(1:nuper, 1:nupar, 1:nnoderho, 1),
     &         10)

            call put_reals(44, ql(4)%c(1:nuper, 1:nupar, 1:nnoderho, 2),
     &         10)

            call put_reals(44, ql(4)%c(1:nuper, 1:nupar, 1:nnoderho, 3),
     &         10)

            call put_reals(44, ql(4)%c(1:nuper, 1:nupar, 1:nnoderho, 4),
     &         10)

            write (44, 3310) xm_sp(4)

            close (44)
            call dql_write_nc('out_cql3d.coef4') !,'out_cql3d.coef4.nc')


         end if


      end if


      call profend('QL operator in cgs units', .true.)

      call profstart('flux averages')
*     ------------------------------------------------------------------------
*     calculate individual species edotjs and driven current on solution mesh
*     ------------------------------------------------------------------------

      do i = 1, nnodex
         do j = 1, nnodey
            redotj_sp(i, j, 0) = 0.5 * real(conjg(ealpha(i,
     &         j)) * xjp_sp(i, j, 1, 0)
     &                               + conjg(ebeta(i, j)) * xjp_sp(i, j,
     &                               2, 0)
     &                               + conjg(eb(i, j)) * xjp_sp(i, j, 3,
     &                               0) )
            redotj_ehst(i, j) =
     &                 0.5 * real(conjg(ealpha(i, j)) * xjpx_ehst(i, j)
     &                           + conjg(ebeta(i, j)) * xjpy_ehst(i, j)
     &                            + conjg(eb(i, j)) * xjpz_ehst(i, j) )

            redotj_sp(i, j, 1) = 0.5 * real(conjg(ealpha(i,
     &         j)) * xjp_sp(i, j, 1, 1)
     &                               + conjg(ebeta(i, j)) * xjp_sp(i, j,
     &                               2, 1)
     &                               + conjg(eb(i, j)) * xjp_sp(i, j, 3,
     &                               1) )

            redotj_sp(i, j, 2) = 0.5 * real(conjg(ealpha(i,
     &         j)) * xjp_sp(i, j, 1, 2)
     &                               + conjg(ebeta(i, j)) * xjp_sp(i, j,
     &                               2, 2)
     &                               + conjg(eb(i, j)) * xjp_sp(i, j, 3,
     &                               2) )

            redotj_sp(i, j, 3) = 0.5 * real(conjg(ealpha(i,
     &         j)) * xjp_sp(i, j, 1, 3)
     &                               + conjg(ebeta(i, j)) * xjp_sp(i, j,
     &                               2, 3)
     &                               + conjg(eb(i, j)) * xjp_sp(i, j, 3,
     &                               3) )

            redotj_sp(i, j, 4) = 0.5 * real(conjg(ealpha(i,
     &         j)) * xjp_sp(i, j, 1, 4)
     &                               + conjg(ebeta(i, j)) * xjp_sp(i, j,
     &                               2, 4)
     &                               + conjg(eb(i, j)) * xjp_sp(i, j, 3,
     &                               4) )

            redotj_sp(i, j, 5) = 0.5 * real(conjg(ealpha(i,
     &         j)) * xjp_sp(i, j, 1, 5)
     &                               + conjg(ebeta(i, j)) * xjp_sp(i, j,
     &                               2, 5)
     &                               + conjg(eb(i, j)) * xjp_sp(i, j, 3,
     &                               5) )

            redotj_sp(i, j, 6) = 0.5 * real(conjg(ealpha(i,
     &         j)) * xjp_sp(i, j, 1, 6)
     &                               + conjg(ebeta(i, j)) * xjp_sp(i, j,
     &                               2, 6)
     &                               + conjg(eb(i, j)) * xjp_sp(i, j, 3,
     &                               6) )

            redotj_sp(i, j, 7) = 0.5 *
     &                          real(conjg(ealpha(i, j)) * xjp_sp(i, j,
     &                          1, 7)
     &                              + conjg(ebeta(i, j)) * xjp_sp(i, j,
     &                              2, 7)
     &                              + conjg(eb(i, j)) * xjp_sp(i, j, 3,
     &                              7) )

            redotjt(i, j) = redotj_sp(i, j, 0) + redotj_sp(i, j, 1)
     &                    + redotj_sp(i, j, 2) + redotj_sp(i, j, 3)
     &                    + redotj_sp(i, j, 4) + redotj_sp(i, j, 5)
     &                    + redotj_sp(i, j, 6) + redotj_sp(i, j, 7)

            redotji(i, j) = redotj_sp(i, j, 1)
     &                    + redotj_sp(i, j, 2) + redotj_sp(i, j, 3)
     &                    + redotj_sp(i, j, 4) + redotj_sp(i, j, 5)
     &                    + redotj_sp(i, j, 6)



c           if(nnode_local .le. 0)xjprl(i,j) = redotj_ehst(i,j)

         end do
      end do


*     ----------------------------------------------------------
*     Integrate individual species Estar dot J on solution mesh:
*     ----------------------------------------------------------

      pedotj_sp(0) = total(redotj_sp(:,:,0))
      pedotj_sp(1) = total(redotj_sp(:,:,1))
      pedotj_sp(2) = total(redotj_sp(:,:,2))
      pedotj_sp(3) = total(redotj_sp(:,:,3))
      pedotj_sp(4) = total(redotj_sp(:,:,4))
      pedotj_sp(5) = total(redotj_sp(:,:,5))
      pedotj_sp(6) = total(redotj_sp(:,:,6))


      pedotj_sp(7) = total(redotj_sp(:,:,7))
      pedotjt = total(redotjt)

      if (eqtype=='mirror') then !JCW mirror
         call sgrator1(x, y, abs(xjz), 1, nnodex, 1, nnodey, i_ant,
     &        capr, rt, nxmx, nymx , j_cur_max)
      else
         call sgrator1(x, y, abs(xjy), 1, nnodex, 1, nnodey, i_ant,
     &        capr, rt, nxmx, nymx , j_cur_max)
      end if

      xjtot = total(xjprl)

      p_sp(0) = total(wdot_sp(:,:,0))
      p_sp(1) = total(wdot_sp(:,:,1))
      p_sp(2) = total(wdot_sp(:,:,2))
      p_sp(3) = total(wdot_sp(:,:,3))
      p_sp(4) = total(wdot_sp(:,:,4))
      p_sp(5) = total(wdot_sp(:,:,5))
      p_sp(6) = total(wdot_sp(:,:,6))



      pt = total(wdot)

      fyptot = total(fyp)

      fz0tot = total(fz0)

*     -------------------------
*     Do flux surface averages:
*     -------------------------

      call fluxavg(redotj_sp(:,:,0), redotjavg_sp(:,0), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(redotj_sp(:,:,1), redotjavg_sp(:,1), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(redotj_sp(:,:,2), redotjavg_sp(:,2), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(redotj_sp(:,:,3), redotjavg_sp(:,3), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(redotj_sp(:,:,4), redotjavg_sp(:,4), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(redotj_sp(:,:,5), redotjavg_sp(:,5), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(redotj_sp(:,:,6), redotjavg_sp(:,6), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(redotj_sp(:,:,7), redotjavg_sp(:,7), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(redotjt, redotjtavg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(xjprl, xjprlavg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(wdot_sp(:,:,0), wdotavg_sp(:,0), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(wdot_sp(:,:,1), wdotavg_sp(:,1), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(wdot_sp(:,:,2), wdotavg_sp(:,2), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(wdot_sp(:,:,3), wdotavg_sp(:,3), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(wdot_sp(:,:,4), wdotavg_sp(:,4), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(wdot_sp(:,:,5), wdotavg_sp(:,5), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(wdot_sp(:,:,6), wdotavg_sp(:,6), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(wdot, wdotavg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)





*     --------------------------------------------
*     Integrate flux averaged quantities over rhon:
*     --------------------------------------------

      call rhograte(rhon, wdotavg_sp(:,0),  1, nnoderho,
     &   wdotavg_int_sp(:,0),
     &   nrhomax, dvol)
      call rhograte(rhon, wdotavg_sp(:,1), 1, nnoderho,
     &   wdotavg_int_sp(:,1),
     &   nrhomax, dvol)
      call rhograte(rhon, wdotavg_sp(:,2), 1, nnoderho,
     &   wdotavg_int_sp(:,2),
     &   nrhomax, dvol)
      call rhograte(rhon, wdotavg_sp(:,3), 1, nnoderho,
     &   wdotavg_int_sp(:,3),
     &   nrhomax, dvol)
      call rhograte(rhon, wdotavg_sp(:,4), 1, nnoderho,
     &   wdotavg_int_sp(:,4),
     &   nrhomax, dvol)
      call rhograte(rhon, wdotavg_sp(:,5), 1, nnoderho,
     &   wdotavg_int_sp(:,5),
     &   nrhomax, dvol)
      call rhograte(rhon, wdotavg_sp(:,6), 1, nnoderho,
     &   wdotavg_int_sp(:,6),
     &   nrhomax, dvol)


      call rhograte(rhon, redotjavg_sp(:,0), 1, nnoderho,
     &   redotjavg_int_sp(:,0),
     &   nrhomax, dvol)
      call rhograte(rhon, redotjavg_sp(:,1), 1, nnoderho,
     &   redotjavg_int_sp(:,1),
     &   nrhomax, dvol)
      call rhograte(rhon, redotjavg_sp(:,2), 1, nnoderho,
     &   redotjavg_int_sp(:,2),
     &   nrhomax, dvol)
      call rhograte(rhon, redotjavg_sp(:,3), 1, nnoderho,
     &   redotjavg_int_sp(:,3),
     &   nrhomax, dvol)
      call rhograte(rhon, redotjavg_sp(:,4), 1, nnoderho,
     &   redotjavg_int_sp(:,4),
     &   nrhomax, dvol)
      call rhograte(rhon, redotjavg_sp(:,5), 1, nnoderho,
     &   redotjavg_int_sp(:,5),
     &   nrhomax, dvol)
      call rhograte(rhon, redotjavg_sp(:,6), 1, nnoderho,
     &   redotjavg_int_sp(:,6),
     &   nrhomax, dvol)






31109    format(3x, "wdoteavg_int = ", 1p,e12.5, 1x, "Watts")
31110    format(3x, "wdote_ql_int = ", 1p,e12.5, 1x, "Watts")



41109    format(3x, "wdoti1avg_int = ", 1p,e12.5, 1x, "Watts")
41110    format(3x, "wdoti1_ql_int = ", 1p,e12.5, 1x, "Watts")


51109    format(3x, "wdoti2avg_int = ", 1p,e12.5, 1x, "Watts")
51110    format(3x, "wdoti2_ql_int = ", 1p,e12.5, 1x, "Watts")



61109    format(3x, "wdoti3avg_int = ", 1p,e12.5, 1x, "Watts")
61110    format(3x, "wdoti3_ql_int = ", 1p,e12.5, 1x, "Watts")



91109    format(3x, "wdoti4avg_int = ", 1p,e12.5, 1x, "Watts")
91110    format(3x, "fwdoti4_ql_int = ", 1p,e12.5, 1x, "Watts")




      call fluxavg(fyp, fypavg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fyp_sp(:,:,0), fypavg_sp(:,0), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fyp_sp(:,:,1), fypavg_sp(:,1), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fyp_sp(:,:,2), fypavg_sp(:,2), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fyp_sp(:,:,3), fypavg_sp(:,3), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fyp_sp(:,:,4), fypavg_sp(:,4), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fyp_sp(:,:,5), fypavg_sp(:,5), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fyp_sp(:,:,6), fypavg_sp(:,6), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)




      call fluxavg(fz0, fz0avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fz0_sp(:,:,0), fz0avg_sp(:,0), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fz0_sp(:,:,1), fz0avg_sp(:,1), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fz0_sp(:,:,2), fz0avg_sp(:,2), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fz0_sp(:,:,3), fz0avg_sp(:,3), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fz0_sp(:,:,4), fz0avg_sp(:,4), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fz0_sp(:,:,5), fz0avg_sp(:,5), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(fz0_sp(:,:,6), fz0avg_sp(:,6), rho, nxmx, nymx,
     &   nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)


      call fluxavg(capr_fzeta, capr_fzeta_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
      call fluxavg(capr2, capr2_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)


      call fluxavg(rhom1, rhom1avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)


      call fluxavg(muhat, muhat_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(nu_star, nu_star_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(qsafety, qsafety_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(pitch, pitch_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(ipsi, ipsi_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)



      call fluxavg(pressi, pressiavg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(psi_dim, psi_dim_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(fpsi1, fpsi1_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(ftheta1, ftheta1_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)


      call fluxavg(bdotf, bdotf_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(gradprlb, gradprlb_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

      call fluxavg(bmod2, bmod2_avg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)

c      if (myid==0) then
c          write(6,*) "gradprlb_avg = ", gradprlb_avg
c      end if


      dpdpsi(1) = 0.0
      do n = 2, nnoderho - 1
         dpdpsi(n) = (pressiavg(n+1) - pressiavg(n-1))
     &              / (psi_dim_avg(n+1) - psi_dim_avg(n-1))
      end do

  300 format (1p,8e11.3)

*     --------------------------------------------
*     Integrate flux averaged quantities over rhon:
*     --------------------------------------------

      call rhograte(rhon, xjprlavg, 1, nnoderho, xjprl_int,
     &   nrhomax, darea)

      call rhograte(rhon, fypavg, 1, nnoderho, fyp_int,
     &   nrhomax, darea)

      call rhograte(rhon, fz0avg, 1, nnoderho, fz0_int,
     &   nrhomax, darea)

c      write(6, 300) (xjprl_int(n), n = 1, nnoderho)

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


      if(myid==0) write(6,  *)
      if(myid==0) write(15,  *)

      if(myid==0)write(6, 76164)
      if(myid==0)write(15, 76164)
76164 format(" ",5x,"   n  ",3x," rhon ",
     &             6x," pitch",4x,"angle(deg)",4x,"betaavg",6x,"qavg  ",
     &             6x,"epsn  ")
      if(myid==0) write(6,  *)
      if(myid==0) write(15,  *)

      do n = 1, nnoderho - 1
         angle = atan2(pitch_avg(n), 1.0)
         angle = angle / pi * 180.0  !JCW some inf here
         if(myid==0)write(6, 1312)n, rhon(n), pitch_avg(n), angle,
     &                       beta_avg(n), qsafety_avg(n), epsn(n)
         if(myid==0)write(15,1312)n, rhon(n), pitch_avg(n), angle,
     &                       beta_avg(n), qsafety_avg(n), epsn(n)
      end do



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
      if(myid==0) write(6,  *)
      if(myid==0) write(15,  *)
      if(myid==0) write(6,  *)  "        n    xjhat      yn"
      if(myid==0) write(15, *)  "        n    xjhat      yn"

      do n = 1, nnoderho
         gpsi_avg(n) = 0.0
         epsi_avg(n) = 0.0

         if (rhom1avg(n) .gt. 1.0e-10)then

            gpsi_avg(n) = (xjhat(n) - rhom1avg(n) * kpsi_avg(n) * b0)
     &         / (rhom1avg(n)  * (1. + 1.5 * epsn(n)**2)) !/rt

            !jcw not used ! term2 = rhom1avg(n) * kpsi_avg(n) * b0

            if(myid==0) then
               write(6,  1312)n, xjhat(n), yn(n)
               write(15, 1312)n, xjhat(n), yn(n)
            end if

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
            n = int(rho(i,j) / drho) + 1

            gpsi(i,j) = 0.0
            kpsi(i,j) = 0.0
            epsi(i,j) = 0.0
            dedpsi(i,j) = 0.0
            jhat(i,j) = 0.0

            if(n .lt. nnoderho .and. rho(i,j) .le. rholim)then

               gpsi(i,j) = gpsi_avg(n) + (gpsi_avg(n + 1) - gpsi_avg(n))
     &             / drho * (rho(i,j) - rhon(n))
               kpsi(i,j) = kpsi_avg(n) + (kpsi_avg(n + 1) - kpsi_avg(n))
     &             / drho * (rho(i,j) - rhon(n))

               epsi(i,j) = epsi_avg(n) + (epsi_avg(n + 1) - epsi_avg(n))
     &             / drho * (rho(i,j) - rhon(n))
               dedpsi(i,j) = dedpsi_avg(n) + (dedpsi_avg(n + 1)
     &             - dedpsi_avg(n)) / drho * (rho(i,j) - rhon(n))
               jhat(i,j) = xjhat(n) + (xjhat(n + 1)
     &             - xjhat(n)) / drho * (rho(i,j) - rhon(n))

            end if

            if(n .eq. nnoderho .and. rho(i,j) .le. rholim)then

               gpsi(i,j) = gpsi_avg(n)
               kpsi(i,j) = kpsi_avg(n)
               epsi(i,j) = epsi_avg(n)
               dedpsi(i,j) = dedpsi_avg(n)
               jhat(i,j) = xjhat(n)

            end if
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
         write(6,  1309) ptot
         write(15, 1309) ptot

         fedge = ptot_edge / ptot * 100.0
         fcore = ptot_core / ptot * 100.0

         f_wdot_edge = 0.0
         f_wdot_core = 0.0
         if (ptot_wdot >= 100.*epsilon(eta_sp(1))) then
            f_wdot_edge = wdot_edge / ptot_wdot * 100.0
            f_wdot_core = wdot_core / ptot_wdot * 100.0
         end if


         write(6,  1110) pcrto2, pcito2
         write(15, 1110) pcrto2, pcito2

         write(6, *) "fraction absorbed in edge = ", fedge, " %"
         write(6, *) "fraction absorbed in core = ", fcore, " %"
         write(15, *) "fraction absorbed in edge = ", fedge, " %"
         write(15, *) "fraction absorbed in core = ", fcore, " %"

         write(6, *) "wdot fraction in edge = ", f_wdot_edge, " %"
         write(6, *) "wdot fraction in core = ", f_wdot_core, " %"
         write(15, *) "wdot fraction in edge = ", f_wdot_edge, " %"
         write(15, *) "wdot fraction in core = ", f_wdot_core, " %"


         write(6,  1216)powtot
         write(15, 1216)powtot

         write(6,  1217) xjtot
         write(15, 1217) xjtot

         ntilda_e_max = maxval(ntilda_e_real)
         write(6, *)  "ntilda_e_max = ", ntilda_e_max, "m-3"
         write(15, *) "ntilda_e_max = ", ntilda_e_max, "m-3"

         write(6, 169)
         write(6, 1120) fxtot_ant, fxtot_plasma
         write(6, 1121) fytot_ant, fytot_plasma
         write(6, 1122) fztot_ant, fztot_plasma

         write(6, 1123) fz0tot

         write(15, 169)
         write(15, 1120) fxtot_ant, fxtot_plasma
         write(15, 1121) fytot_ant, fytot_plasma
         write(15, 1122) fztot_ant, fztot_plasma

         write(15, 1123) fz0tot

      endif

*     ---------------------------------------------
*     Calculate species fractions from Estar dot J:
*     ---------------------------------------------
      pcedotj_sp(0) = pedotj_sp(0) / pedotjt * 100.
      pcedotj_sp(1) = pedotj_sp(1) / pedotjt * 100.
      pcedotj_sp(2) = pedotj_sp(2) / pedotjt * 100.
      pcedotj_sp(3) = pedotj_sp(3) / pedotjt * 100.
      pcedotj_sp(4) = pedotj_sp(4) / pedotjt * 100.
      pcedotj_sp(5) = pedotj_sp(5) / pedotjt * 100.
      pcedotj_sp(6) = pedotj_sp(6) / pedotjt * 100.
      pcedotj_sp(7) = pedotj_sp(7) / pedotjt * 100.

      pcedotjt = pcedotj_sp(0) + pcedotj_sp(1) + pcedotj_sp(2) +
     &   pcedotj_sp(3)
     &         + pcedotj_sp(4) + pcedotj_sp(5) + pcedotj_sp(6) +
     &         pcedotj_sp(7)


      pedotj_sp(0) = pedotj_sp(0) * twopi !* rt
      pedotj_sp(1) = pedotj_sp(1) * twopi !* rt
      pedotj_sp(2) = pedotj_sp(2) * twopi !* rt
      pedotj_sp(3) = pedotj_sp(3) * twopi !* rt
      pedotj_sp(4) = pedotj_sp(4) * twopi !* rt
      pedotj_sp(5) = pedotj_sp(5) * twopi !* rt
      pedotj_sp(6) = pedotj_sp(6) * twopi !* rt
      pedotj_sp(7) = pedotj_sp(7) * twopi !* rt
      pedotjt = pedotjt * twopi !* rt

      i_ant = i_ant * twopi !* rt


71667 format(' Species absorption from Estar dot J:')
      if (myid==0) then
         write(15, 169)
         write(15, 71667)
         write(15, 1109)  pedotj_sp(0), pcedotj_sp(0),
     &                    pedotj_sp(1), pcedotj_sp(1),
     &                    pedotj_sp(2), pcedotj_sp(2),
     &                    pedotj_sp(3), pcedotj_sp(3),
     &                    pedotj_sp(4), pcedotj_sp(4),
     &                    pedotj_sp(5), pcedotj_sp(5),
     &                    pedotj_sp(6), pcedotj_sp(6),
     &                    pedotj_sp(7), pcedotj_sp(7),
     &                    pedotjt, pcedotjt

        z_load = pedotjt / (i_ant**2)
         write(15, 169)
         write(15, 1148) i_ant
 1148 format(3x, "                  antenna current = ",1e12.5," Amps")
         write(15, 1149) z_load
 1149 format(3x, "                  antenna loading = ",1e12.5," Ohms")


 1109 format(
     &   3x, "      power absorbed by electrons = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "  power absorbed by majority ions = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "  power absorbed by minority ions = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by 3rd ion species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by 4th ion species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by 5th ion species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by 6th ion species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by slowing species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "             total power absorbed = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       ")

         write(6, 169)
         write(6, 71667)
         write(6, 1109)   pedotj_sp(0), pcedotj_sp(0),
     &                    pedotj_sp(1), pcedotj_sp(1),
     &                    pedotj_sp(2), pcedotj_sp(2),
     &                    pedotj_sp(3), pcedotj_sp(3),
     &                    pedotj_sp(4), pcedotj_sp(4),
     &                    pedotj_sp(5), pcedotj_sp(5),
     &                    pedotj_sp(6), pcedotj_sp(6),
     &                    pedotj_sp(7), pcedotj_sp(7),
     &                    pedotjt, pcedotjt

         write(6, 169)
         write(6, 1149) z_load


c--      Calculate species fractions from Wdot:
         if (pt >= 100.*epsilon(eta_sp(1))) then
            pct_sp(0) =   p_sp(0) / pt  * 100.
            pct_sp(1) =  p_sp(1) / pt * 100.
            pct_sp(2) =  p_sp(2) / pt * 100.
            pct_sp(3) =  p_sp(3) / pt * 100.
            pct_sp(4) =  p_sp(4) / pt * 100.
            pct_sp(5) =  p_sp(5) / pt * 100.
            pct_sp(6) =  p_sp(6) / pt * 100.
         end if

         pctt = pct_sp(0) + pct_sp(1) + pct_sp(2) + pct_sp(3)
     &               + pct_sp(4) + pct_sp(5) + pct_sp(6)


81667 format(' Species absorption from Wdot:')

         p_sp(0)  = p_sp(0)  * twopi !* rt
         p_sp(1) = p_sp(1) * twopi !* rt
         p_sp(2) = p_sp(2) * twopi !* rt
         p_sp(3) = p_sp(3) * twopi !* rt
         p_sp(4) = p_sp(4) * twopi !* rt
         p_sp(5) = p_sp(5) * twopi !* rt
         p_sp(6) = p_sp(6) * twopi !* rt
         pt  = pt  * twopi !* rt

         write(15, 169)
         write(15, 81667)
         write(15, 71109)  p_sp(0), pct_sp(0),
     &                    p_sp(1), pct_sp(1),
     &                    p_sp(2), pct_sp(2),
     &                    p_sp(3), pct_sp(3),
     &                    p_sp(4), pct_sp(4),
     &                    p_sp(5), pct_sp(5),
     &                    p_sp(6), pct_sp(6),
     &                    pt,  pctt
         write(6, 169)
         write(6, 81667)
         write(6, 71109)  p_sp(0),  pct_sp(0),
     &                    p_sp(1), pct_sp(1),
     &                    p_sp(2), pct_sp(2),
     &                    p_sp(3), pct_sp(3),
     &                    p_sp(4), pct_sp(4),
     &                    p_sp(5), pct_sp(5),
     &                    p_sp(6), pct_sp(6),
     &                    pt,  pctt

         z_load = pt / (i_ant**2)
         write(15, 169)
         write(15, 1149) z_load


81668 format('Species absorption from quasilinear Wdot:')


         if (pt_ql >= 100.*epsilon(eta_sp(1))) then
            pct_ql_sp(0) =   p_ql_sp(0) / pt_ql  * 100.
            pct_ql_sp(1) =  p_ql_sp(1) / pt_ql * 100.
            pct_ql_sp(2) =  p_ql_sp(2) / pt_ql * 100.
            pct_ql_sp(3) =  p_ql_sp(3) / pt_ql * 100.
            pct_ql_sp(4) =  p_ql_sp(4) / pt_ql * 100.
            pct_ql_sp(5) =  p_ql_sp(5) / pt_ql * 100.
            pct_ql_sp(6) =  p_ql_sp(6) / pt_ql * 100.
         end if

         pctt_ql = pct_ql_sp(0) + pct_ql_sp(1) + pct_ql_sp(2) +
     &      pct_ql_sp(3)
     &                     + pct_ql_sp(4) + pct_ql_sp(5) + pct_ql_sp(6)

         write(15, 169)
         z_load = pt_ql / (i_ant**2)
         write(15, 1149) z_load
         
         write(15, 81668)
         write(15, 71109)  p_ql_sp(0), pct_ql_sp(0),
     &                    p_ql_sp(1), pct_ql_sp(1),
     &                    p_ql_sp(2), pct_ql_sp(2),
     &                    p_ql_sp(3), pct_ql_sp(3),
     &                    p_ql_sp(4), pct_ql_sp(4),
     &                    p_ql_sp(5), pct_ql_sp(5),
     &                    p_ql_sp(6), pct_ql_sp(6),
     &                    pt_ql,  pctt_ql
         write(6, 169)
         write(6, 81668)
         write(6, 71109)  p_ql_sp(0),  pct_ql_sp(0),
     &                    p_ql_sp(1), pct_ql_sp(1),
     &                    p_ql_sp(2), pct_ql_sp(2),
     &                    p_ql_sp(3), pct_ql_sp(3),
     &                    p_ql_sp(4), pct_ql_sp(4),
     &                    p_ql_sp(5), pct_ql_sp(5),
     &                    p_ql_sp(6), pct_ql_sp(6),
     &                    pt_ql,  pctt_ql


71109 format(
     &   3x, "      power absorbed by electrons = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "  power absorbed by majority ions = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "  power absorbed by minority ions = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by 3rd ion species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by 4th ion species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by 5th ion species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "power absorbed by 6th ion species = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       "/
     &   3x, "             total power absorbed = ",1e12.5,
     &   " Watts ", " = ", f10.4, " %       ")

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
         call put_reals(38, xkt_sp(1:nnodex, 1:nnodey, 0))
         call put_reals(38, xkt_sp(1:nnodex, 1:nnodey, 1))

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

         call put_reals(38, xjp_sp(1:nnodex, 1:nnodey, 1, 0))
         call put_reals(38, xjp_sp(1:nnodex, 1:nnodey, 2, 0))
         call put_reals(38, xjp_sp(1:nnodex, 1:nnodey, 3, 0))

         write(38, 309) nkx1, nkx2
         write(38, 309) nky1, nky2

         call put_reals(38, xkxsav(nkx1:nkx2))
         call put_reals(38, xkysav(nky1:nky2))

         call put_reals(38, ealphakmod(nkx1:nkx2, nky1:nky2))
         call put_reals(38, ebetakmod(nkx1:nkx2, nky1:nky2))
         call put_reals(38, ebkmod(nkx1:nkx2, nky1:nky2))

         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 0))
         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 1))
         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 2))
         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 3))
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

         call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, 0))
         call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, 1))
         call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, 2))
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
         call put_reals(38, wdotavg_sp(1:nnoderho, 0))
         call put_reals(38, wdotavg_sp(1:nnoderho, 1))
         call put_reals(38, wdotavg_sp(1:nnoderho, 2))
         call put_reals(38, vyavg(1:nnoderho))
         call put_reals(38, dvydrho(1:nnoderho))

         call put_reals(38, redotjavg_sp(1:nnoderho, 0))
         call put_reals(38, redotjavg_sp(1:nnoderho, 1))
         call put_reals(38, redotjavg_sp(1:nnoderho, 2))
         call put_reals(38, redotjavg_sp(1:nnoderho, 3))
         call put_reals(38, redotjtavg(1:nnoderho))

         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 7))
         call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, 3))
         call put_reals(38, wdotavg_sp(1:nnoderho, 3))

         call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, 0))
         call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, 1))
         call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, 2))
         call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, 3))
         call put_reals(38, fz0(1:nnodex, 1:nnodey))

         call put_reals(38, fz0avg_sp(1:nnoderho, 0))
         call put_reals(38, fz0avg_sp(1:nnoderho, 1))
         call put_reals(38, fz0avg_sp(1:nnoderho, 2))
         call put_reals(38, fz0avg_sp(1:nnoderho, 3))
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

         call put_reals(38, xnavg_sp(1:nnoderho, 1))
         call put_reals(38, xnavg_sp(1:nnoderho, 2))
         call put_reals(38, xnavg_sp(1:nnoderho, 3))
         call put_reals(38, xnavg_sp(1:nnoderho, 7))
         call put_reals(38, xktavg_sp(1:nnoderho, 0))
         call put_reals(38, xktavg_sp(1:nnoderho, 1))
         call put_reals(38, xktavg_sp(1:nnoderho, 2))
         call put_reals(38, xktavg_sp(1:nnoderho, 3))

         call put_reals(38, redotjavg_sp(1:nnoderho, 7))

         call put_reals(38, bmod_mid(1:nnodex, 1:nnodey))
         call put_reals(38, bmod_midavg(1:nnoderho))

         call put_reals(38, capr_bpol_mid2(1:nnodex, 1:nnodey))
         call put_reals(38, capr_bpol_mid(1:nnoderho))

         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 4))
         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 5))
         call put_reals(38, redotj_sp(1:nnodex, 1:nnodey, 6))

         call put_reals(38, redotjavg_sp(1:nnoderho, 4))
         call put_reals(38, redotjavg_sp(1:nnoderho, 5))
         call put_reals(38, redotjavg_sp(1:nnoderho, 6))

         call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, 4))
         call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, 5))
         call put_reals(38, wdot_sp(1:nnodex, 1:nnodey, 6))

         call put_reals(38, wdotavg_sp(1:nnoderho, 4))
         call put_reals(38, wdotavg_sp(1:nnoderho, 5))
         call put_reals(38, wdotavg_sp(1:nnoderho, 6))

         call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, 4))
         call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, 5))
         call put_reals(38, fz0_sp(1:nnodex, 1:nnodey, 6))

         call put_reals(38, fz0avg_sp(1:nnoderho, 4))
         call put_reals(38, fz0avg_sp(1:nnoderho, 5))
         call put_reals(38, fz0avg_sp(1:nnoderho, 6))

         call put_reals(38, xnavg_sp(1:nnoderho, 4))
         call put_reals(38, xnavg_sp(1:nnoderho, 5))
         call put_reals(38, xnavg_sp(1:nnoderho, 6))

         call put_reals(38, xktavg_sp(1:nnoderho, 4))
         call put_reals(38, xktavg_sp(1:nnoderho, 5))
         call put_reals(38, xktavg_sp(1:nnoderho, 6))

         call put_reals(38, wdotavg_int_sp(1:nnoderho, 0))
         call put_reals(38, wdotavg_int_sp(1:nnoderho, 1))
         call put_reals(38, wdotavg_int_sp(1:nnoderho, 2))
         call put_reals(38, wdotavg_int_sp(1:nnoderho, 3))
         call put_reals(38, wdotavg_int_sp(1:nnoderho, 4))
         call put_reals(38, wdotavg_int_sp(1:nnoderho, 5))
         call put_reals(38, wdotavg_int_sp(1:nnoderho, 6))

         call put_reals(38, wdot_ql_int_sp(1:nnoderho, 0))
         call put_reals(38, wdot_ql_int_sp(1:nnoderho, 1))
         call put_reals(38, wdot_ql_int_sp(1:nnoderho, 2))
         call put_reals(38, wdot_ql_int_sp(1:nnoderho, 3))
         call put_reals(38, wdot_ql_int_sp(1:nnoderho, 4))
         call put_reals(38, wdot_ql_int_sp(1:nnoderho, 5))
         call put_reals(38, wdot_ql_int_sp(1:nnoderho, 6))

         call put_reals(38, redotjavg_int_sp(1:nnoderho, 0))
         call put_reals(38, redotjavg_int_sp(1:nnoderho, 1))
         call put_reals(38, redotjavg_int_sp(1:nnoderho, 2))
         call put_reals(38, redotjavg_int_sp(1:nnoderho, 3))
         call put_reals(38, redotjavg_int_sp(1:nnoderho, 4))
         call put_reals(38, redotjavg_int_sp(1:nnoderho, 5))
         call put_reals(38, redotjavg_int_sp(1:nnoderho, 6))


         write(59,309) nnodex, nnodey
         call put_reals(59, eb(1:nnodex, 1:nnodey))

         write(60,309) nnodex, nnodey
         call put_reals(60, ealpha(1:nnodex, 1:nnodey))

         write(51,309) nnodex, nnodey
         write(51,310) psilim
         call put_reals(51, rho(1:nnodex, 1:nnodey))

         write(69,309) nnodex, nnodey
         call put_reals(69, wdot_sp(1:nnodex, 1:nnodey, 0))
         call put_reals(69, wdot_sp(1:nnodex, 1:nnodey, 1))
         call put_reals(69, wdot_sp(1:nnodex, 1:nnodey, 2))
         call put_reals(69, wdot_sp(1:nnodex, 1:nnodey, 3))


!        -------------------------------
!        write edotj data to edotj.out
!        -------------------------------

         open(unit=39, file='out_edotj', status='unknown',
     &      form='formatted')
         rewind(39)

         write(39, 1314) nnodex, nnodey
         call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, 0))
         call put_reals(39, redotji(1:nnodex, 1:nnodey))

         call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, 1))
         call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, 2))
         call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, 3))
         call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, 4))
         call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, 5))
         call put_reals(39, redotj_sp(1:nnodex, 1:nnodey, 6))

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


      call put_reals(46, xjp_sp(1:nnodex, 1:nnodey, 1, 0))
      call put_reals(46, xjp_sp(1:nnodex, 1:nnodey, 2, 0))
      call put_reals(46, xjp_sp(1:nnodex, 1:nnodey, 3, 0))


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
     &   redotj_sp(:,:,0), redotji,
     &   redotj_sp(:,:,1), redotj_sp(:,:,2),
     &   redotj_sp(:,:,3), redotj_sp(:,:,4),
     &   redotj_sp(:,:,5), redotj_sp(:,:,6),
     &   xjprl, wdot_sp(:,:,0),
     &   wdot_sp(:,:,1), wdot_sp(:,:,2),
     &   wdot_sp(:,:,3), wdot_sp(:,:,4),
     &   wdot_sp(:,:,5), wdot_sp(:,:,6), rhomax)

      call profend('run_rf2x', .true.)

      call profstart('output')
      if (myid.eq.0) then

         call put_reals(38, wdot_ql_sp(1:nnoderho, 0))
         call put_reals(38, wdot_ql_sp(1:nnoderho, 1))
         call put_reals(38, wdot_ql_sp(1:nnoderho, 2))
         call put_reals(38, wdot_ql_sp(1:nnoderho, 3))
         call put_reals(38, wdot_ql_sp(1:nnoderho, 4))
         call put_reals(38, wdot_ql_sp(1:nnoderho, 5))
         call put_reals(38, wdot_ql_sp(1:nnoderho, 6))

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

         call put_reals(38, dxxuyy(1:nnodex, 1:nnodey))
         call put_reals(38, dyyuzz(1:nnodex, 1:nnodey))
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

            write (34, 309) nuper
            write (34, 309) nupar
            write (34, 309) nnoderho

            if(ndist_sp(1) .eq. 1)write (34, 3310) vc_cgs_sp(1)
            if(ndist_sp(2) .eq. 1)write (34, 3310) vc_cgs_sp(2)

            write (34, 3310) UminPara, UmaxPara

            call put_reals(34, rhon(1:nnoderho), 10)
            call put_reals(34, uperp(1:nuper), 10)
            call put_reals(34, upara(1:nupar), 10)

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

         call put_reals(34, redotjavg_sp(1:nnoderho, 0))
         call put_reals(34, redotjavg_sp(1:nnoderho, 1))
         call put_reals(34, redotjavg_sp(1:nnoderho, 2))
         call put_reals(34, redotjavg_sp(1:nnoderho, 3))
         call put_reals(34, redotjavg_sp(1:nnoderho, 4))
         call put_reals(34, redotjavg_sp(1:nnoderho, 5))
         call put_reals(34, redotjavg_sp(1:nnoderho, 6))

         call put_reals(34, wdotavg_sp(1:nnoderho, 0))
         call put_reals(34, wdotavg_sp(1:nnoderho, 1))
         call put_reals(34, wdotavg_sp(1:nnoderho, 2))
         call put_reals(34, wdotavg_sp(1:nnoderho, 3))
         call put_reals(34, wdotavg_sp(1:nnoderho, 4))
         call put_reals(34, wdotavg_sp(1:nnoderho, 5))
         call put_reals(34, wdotavg_sp(1:nnoderho, 6))

         call put_reals(34, wdot_ql_sp(1:nnoderho, 0))
         call put_reals(34, wdot_ql_sp(1:nnoderho, 1))
         call put_reals(34, wdot_ql_sp(1:nnoderho, 2))
         call put_reals(34, wdot_ql_sp(1:nnoderho, 3))
         call put_reals(34, wdot_ql_sp(1:nnoderho, 4))
         call put_reals(34, wdot_ql_sp(1:nnoderho, 5))

         call put_reals(34, xjprlavg(1:nnoderho))



         if(ndist_sp(1) .eq. 1)then
            call put_reals(34, ql(1)%c(1:nuper, 1:nupar, 1:nnoderho, 1),
     &         10)
            call put_reals(34, ql(1)%c(1:nuper, 1:nupar, 1:nnoderho, 2),
     &         10)
            call put_reals(34, ql(1)%c(1:nuper, 1:nupar, 1:nnoderho, 3),
     &         10)
            call put_reals(34, ql(1)%c(1:nuper, 1:nupar, 1:nnoderho, 4),
     &         10)
            write (34, 3310) xm_sp(1)
         end if


         if(ndist_sp(2) .eq. 1)then
            call put_reals(34, ql(2)%c(1:nuper, 1:nupar, 1:nnoderho, 1),
     &         10)
            call put_reals(34, ql(2)%c(1:nuper, 1:nupar, 1:nnoderho, 2),
     &         10)
            call put_reals(34, ql(2)%c(1:nuper, 1:nupar, 1:nnoderho, 3),
     &         10)
            call put_reals(34, ql(2)%c(1:nuper, 1:nupar, 1:nnoderho, 4),
     &         10)
            write (34, 3310) xm_sp(2)
         end if

         write(6,*) "finished writing fpm; starting plots"

      end if

      call profend('output')

      call profstart('cleanup')
!     -----------------
!     deallocate arrays
!     -----------------

      deallocate(UPERP, UPARA, VPERP, VPARA, UPERP_work, UPARA_work, f,
     &   dfduper, dfdupar, fperp, df_cql_uprp_sp, df_cql_uprl_sp,
     &   bqlavg_work, cqlavg_work, eqlavg_work, fqlavg_work)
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
 3310 format(1p,6e18.10)
 8310 format(1p,6e14.6)
  309 format(10i10)
 9310 format(1p,7e12.4)
  311 format(1p,10e12.4)
 3117 format(1p,11e12.4)
 1312 format(i10, 1p,10e12.4)
 1314 format (2i10, 1p,11e12.4)
13149 format (4i10, 1p,8e12.4)
 1313 format(10i10)
 1311 format(1p,9e12.4)
   10 format(i10,1p,4e10.3,i10,1p,e10.3)
 1010 format(1f4.0,4f8.3,3f7.3,1f8.3,1f9.3,2f8.3)
 1009 format(3x,"        frequency  = ",1p,e12.4," hertz ")
 1012 format(3x,"             omgrf = ",1p,e12.4," hertz ")
 2012 format(3x,"2*pi*rt/Ly * real part of impedance (resistance) = ",
     1   1p,e12.4," ohms     ")
 2013 format(3x,
     1   "2*pi*rt/Ly * imaginary part of impedance (reactance) = ",
     1   1p,e12.4," ohms     ")
 2222 format(3x,A18," = ",1pe12.4,1X,A)
 2223 format(3x,A18," = ",i12,1X,A)
 1014 format(3x,"               xkz = ",1p,e12.4," m-1   ")
 1321 format(3x,"         vph / vth = ",1p,e12.4,"       ")
 1391 format(3x," critical shear(0) = ",1p,e12.4," s-1   ")
 1392 format(3x," critical shear(a) = ",1p,e12.4," s-1   ")
 1393 format(3x,"         mu neo(a) = ",1p,e12.4," s-1   ")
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
 7013 format(3x,"           nmodesx = ",i12,"       "/
     1       3x,"           nmodesy = ",i12,"       ")

 7113 format(3x,"             nwdot = ",i12,"       ")

 7014 format(3x,"              lmax = ",i12,"       ")
17014 format(3x,"             lmaxe = ",i12,"       ")
 7015 format(3x,"           ibessel = ",i12,"       ")
 7115 format(3x,"             nzfun = ",i12,"       ")
 7016 format(3x,"         rhoi1 / L = ",1p,e12.4,"       ")
 7017 format(3x,"             rhoi1 = ",1p,e12.4," m     ")
 7217 format(3x,"             qavg0 = ",1p,e12.4,"       ")
 1020 format(3x,"            nnodex = ",i12, "       "/
     &       3x,"            nnodey = ",i12, "       ")

 3013 format(3x,"                i0 = ",i12,"       ")
30131 format(3x,"             ileft = ",i12,"       ")
30132 format(3x,"            iright = ",i12,"       ")
 3014 format(3x," xnuii(0)/omgti(0) = ",1p,e12.4," s-1   ")
 3015 format(3x,"           vthi(0) = ",1p,e12.4," m/s   ")
 3016 format(3x,"          omgti(0) = ",1p,e12.4," s-1   ")
 3017 format(3x,"           xnup(0) = ",1p,e12.4," s-1   ")
 3018 format(3x,"          eps**1.5 = ",1p,e12.4,"       ")
71160 format(3x,"        xnue / omg = ",1p,e12.4,"       ")
71161 format(3x,"        xnui / omg = ",1p,e12.4,"       ")

 1309 format(3x,
     &   "             total power absorbed = ",1p,e12.4," watts/m ")
11091 format(3x,
     &   "       total power absorbed (old) = ",1p,e12.4," watts/m ")



81109 format(
     &   3x, "      power absorbed by electrons = ",1e12.5,
     &   " watts/m "/
     &   3x, "  power absorbed by majority ions = ",1e12.5,
     &   " watts/m "/
     &   3x, "  power absorbed by minority ions = ",1e12.5,
     &   " watts/m ")

 1112 format(
     &   3x,"      power absorbed by electrons = ",1f12.4," %      " /
     &   3x,"  power absorbed by majority ions = ",1f12.4," %      " /
     &   3x,"  power absorbed by minority ions = ",1f12.4," %      " /
     &   3x,"power absorbed by 3rd ion species = ",1f12.4," %      " /
     &   3x,"             total power absorbed = ",1f12.4," %      " )
 1189 format(
     &   3x,"                             ref1 = ",f12.3," %"/
     &   3x,"                            trans = ",f12.3," %"/
     &   3x,"                           trans2 = ",f12.3," %"/
     &   3x,"                             conv = ",f12.3," %"/
     &   3x,"                            conv2 = ",f12.3," %"/
     &   3x,"  power absorbed by minority ions = ",f12.3," %"/
     &   3x,"  power absorbed by majority ions = ",f12.3," %"/
     &   3x,"power absorbed by 3rd ion species = ",f12.3," %"/
     &   3x,"      power absorbed by electrons = ",f12.3," %"/
     &   3x,"             total power absorbed = ",f12.3," %"/
     &   3x,"                        total sum = ",f12.3," %")
 1289 format(
     &   3x,"                         x(iedge) = ",1p,e12.4," m"/
     &   3x,"                               bz = ",1p,e12.4," T"/
     &   3x,"              real(eps parallel)  = ",1p,e12.4,"  "/
     &   3x,"    estimate: real(eps parallel)  = ",1p,e12.4,"  "/
     &   3x,"                 real :: (eps left)  = ",1p,e12.4,"  "/
     &   3x,"     estimate:   real :: (eps left)  = ",1p,e12.4,"  "/
     &   3x,"                real :: (eps right)  = ",1p,e12.4,"  "/
     &   3x,"    estimate:   real :: (eps right)  = ",1p,e12.4,"  "/
     &   3x,"                               xn = ",1p,e12.4," m-3"/
     &   3x,"                               LN = ",1p,e12.4," m"/
     &   3x,"                        mod2 (ez) = ",1p,e12.4," (V/m)**2"/
     &   3x,"                            L rf  = ",1p,e12.4," m"/
     &   3x,"                x=omgrf/omgci(i)  = ",1p,e12.4,"    "/
     &   3x,"                             xkti = ",1p,e12.4," deg"/
     &   3x,"                             xkte = ",1p,e12.4," deg")
 1389 format(
     &   3x,"                           dlnndr = ",1p,e12.4," m-1"/
     &   3x,"                            deprl = ",1p,e12.4,
     &   " (V/m)**2/m"/
     &   3x,"                           deleft = ",1p,e12.4,
     &   " (V/m)**2/m"/
     &   3x,"                           derght = ",1p,e12.4,
     &   " (V/m)**2/m"/
     &   3x,"                        real :: (ez) = ",1p,e12.4," V/m"/
     &   3x,"                         imag(ez) = ",1p,e12.4," V/m")
 1290 format(
     &   3x,"             alpha rf parallel    = ",1p,e12.4,"  "/
     &   3x," estimate of alpha rf parallel    = ",1p,e12.4,"  "/
     &   3x,"                 alpha rf left    = ",1p,e12.4,"  "/
     &   3x,"     estimate of alpha rf left    = ",1p,e12.4,"  "/
     &   3x,"                 alpha rf right   = ",1p,e12.4,"  "/
     &   3x,"     estimate of alpha rf right   = ",1p,e12.4,"  "/
     &   3x,"                 alpha rf total   = ",1p,e12.4,"  "/
     &   3x," electron ponderomotive potential = ",1p,e12.4," eV"/
     &   3x,"      ion ponderomotive potential = ",1p,e12.4," eV")
 1110 format(
     &   3x,"               real power emitted = ",1p,e12.4," watts/m "/
     &   3x,"          imaginary power emitted = ",1p,e12.4," watts/m ")
 1113 format(3x,'driven current per meter = ',1p,e12.4,' Amps/m')
 1114 format(3x,'current driven per watt = ',1p,e12.4,' A/W')
 1215 format(3x,'current drive efficiency = ',1p,e12.4,' A/W/m**2')
 1216 format(3x,'total RF power = ',1p,e12.4,' Watts')
 1217 format(3x,'total driven current = ',1p,e12.4,' Amps')

 1220 format(3x,'total x force on antenna = ',1p,e12.4,' Nt/m'/
     &       3x,'total y force on antenna = ',1p,e12.4,' Nt/m'/
     &       3x,'total z force on antenna = ',1p,e12.4,' Nt/m')


 1120 format(3x,'total x force on antenna = ',1p,e12.4,' Nt/m'/
     &       3x,'total x force on  plasma = ',1p,e12.4,' Nt/m'/)

 1121 format(3x,'total y force on antenna = ',1p,e12.4,' Nt/m'/
     &       3x,'total y force on  plasma = ',1p,e12.4,' Nt/m'/)

 1122 format(3x,'total z force on antenna = ',1p,e12.4,' Nt/m'/
     &       3x,'total z force on  plasma = ',1p,e12.4,' Nt/m'/)

 1123 format(3x,'total toroidal force on plasma = ',1p,e12.4,' Nt/m'/)


  163 format("0")

 2213 format(1i10, 1p,5e12.4)
 1218 format(3x,'pscale = ',1p,e12.4,' ')
 1219 format(3x,'gamma = ',1p,e12.4,' ')
 1111 format(3x," At x = ",1p,e12.4," m",
     &       3x," ifail = ",i5)
  162 format("1")
  169 format(" ")

 2162 format(1p,8e12.4)
 2163 format(i5, 1p,11e12.3)
 2165 format(3i10,5e10.3)
 1002 format(2i10,7e10.3)
11313 format(2i10, 1p,8e12.4)
 1000 format(1i10,7e10.3)

 1001 format(8e10.3)


  164 format(1x ,1x," i  ",  3x," R(x) ",
     &           6x,"  x   ",6x," btau ",6x," bmod ",6x,"re om1",
     &           6x,"re om2",6x,"re om3",6x,"re omgpi",4x,"re omglh",
     &           4x," xne  ",6x," Acold")


 9164 format(" ",1x," j  ",  3x," R(x) ",
     &           6x,"  y   ",6x," btau ",6x," bmod ",6x,"re om1",
     &           6x,"re om2",6x,"re om3",6x,"re omgpi",4x,"re omglh",
     &           4x," xne  ",6x," Acold")



 1164 format(" ",3x," R(x) ",
     &           6x,"  x   ", 6x,"vymean",6x,"mu*vyx",
     &           5x,"mu*vzxx",6x,"mu*vzx",
     &           6x,"      ",6x,"      ",6x,"      ",
     &           6x,"      ")

 4000 format(" ",3x,"  x    ",5x,"re k**2",5x,"re k**2",
     &           5x,"re k**2",5x,"re k**2",5x,"re k**2",
     &           5x,"re k**2",5x,"re k**2",5x,"re k**2")

 7000 format(" ",3x,"  x   ",6x," amp1 ",6x," amp2 ",
     &           6x," amp3 ",6x," amp4 ",6x," amp5 ",
     &           6x," amp6 ",6x," amp7 ",6x," amp8 ")

 7100 format(" ",3x,"  x   ",6x,"  sx1 ",6x,"  sx2 ",
     &           6x,"  sx3 ",6x,"  sx4 ",6x,"  sx5 ",
     &           6x,"  sx6 ",6x,"  sx7 ",6x,"  sx8 ",
     &           6x,"sx sum")
 4002 format(" ",3x,"  x   ",6x,"re dt1",6x,"re dt2",
     &           6x,"re dt3",6x,"re dt4",6x,"re dt5",
     &           6x,"re dt6",6x,"re dt7",6x,"re dt8")

 4001 format(" ",3x,"  x   ", 5x,"im k**2",5x,"im k**2",
     &           5x,"im k**2",5x,"im k**2",5x,"im k**2",
     &           5x,"im k**2",5x,"im k**2",5x,"im k**2")

 4003 format(" ",3x,"  x   ",6x,"im dt1",6x,"im dt2",
     &           6x,"im dt3",6x,"im dt4",6x,"im dt5",
     &           6x,"im dt6",6x,"im dt7",6x,"im dt8")


 1650 format(3x,"dispersion relation             ")
 7650 format(3x,"amplitude of modes              ")
 7750 format(3x,"flux of power carried by modes  ")
 1651 format(3x,"dispersion relation check       ")
 1115 format(3x,"        kh = ",1p,e12.4," m-1   ")
 1116 format(3x,"        lp = ",1p,e12.4," m     ")
 1117 format(3x,"      eps2 = ",1p,e12.4," tesla ")
 1118 format(3x,"avg iotabr = ",1p,e12.4,"       ")
 1119 format(2x,"ellipticity = ",1p,e12.4,"      ")






 9930 format(3x, 'electron power and flow')
 1213 format(9x, 'i', 6x, 'R', 9x, 'wdote', 7x, 'fye')
  933 format(3x, 'species #3 ion power and flow')
 1315 format(9x, 'i', 6x, 'R', 9x, 'wdoti3', 7x, 'fyi3')
  932 format(3x, 'minority ion power and flow')
 1214 format(9x, 'i', 6x, 'R', 9x, 'wdoti2', 7x, 'fyi2')
  931 format(3x, 'majority ion power and flow')
 1319 format(9x, 'i', 6x, 'R', 9x, 'wdoti1', 7x, 'fyi1')

 9321 format(3x, 'Electric field:')
 1394 format(9x, 'i', 6x, 'R', 9x, 'Re Ex', 7x, 'Im Ex',
     &                         7x, 'Re Ey', 7x, 'Im Ey',
     &                         7x, 'Re Ez', 7x, 'Im Ez')

 2313 format(1p,8e12.4)
 6834 format(3x,"              eta1 = ",1p,e12.4,"       ")
 6835 format(3x,"              eta2 = ",1p,e12.4,"       ")
 6836 format(3x,"              eta3 = ",1p,e12.4,"       ")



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

      deallocate ( uxxk, uxyk,
     &  uxzk, uyxk, uyyk, uyzk, uzxk, uzyk, uzzk )

      deallocate(dxuxx, dxuxy, dxuxz, dxuyx, dxuyy, dxuyz, dxuzx, dxuzy,
     &   dxuzz, dyuxx, dyuxy, dyuxz, dyuyx, dyuyy, dyuyz, dyuzx, dyuzy,
     &   dyuzz, dyyuxx, dyyuxy, dyyuxz, dyyuyx, dyyuyy, dyyuyz, dyyuzx,
     &   dyyuzy, dyyuzz, dxyuxx, dxyuxy, dxyuxz, dxyuyx, dxyuyy, dxyuyz,
     &   dxyuzx, dxyuzy, dxyuzz, dxxuxx, dxxuxy, dxxuxz, dxxuyx, dxxuyy,
     &   dxxuyz, dxxuzx, dxxuzy, dxxuzz, spx, spy, spz, uxx, uxy, uxz,
     &   uyx, uyy, uyz, uzx, uzy, uzz, bmod2, rhom1, bxn, byn, bzn,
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

         call aorsa2dSum(myid)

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
      subroutine read_distribution(isp, ncfile, xm, vc_mks_cql3d,
     &   vc_cgs_cql3d, vc_mks, f, dfduprp, dfduprl)
      integer, intent(in) :: isp
      character(*), intent(in) :: ncfile
      real, intent(in) :: xm
      real, intent(inout) :: vc_mks_cql3d, vc_cgs_cql3d, vc_mks
      real, intent(inout), dimension(:,:,:) :: f, dfduprp, dfduprl

      if (myid == 0) call cql3d_setup(isp, ncfile, nuper, nupar, xm,
     &   enorm_factor, vc_mks_cql3d)
      vc_cgs_cql3d = vc_mks_cql3d * 100.
      call blacs_barrier(icontxt, 'All')

      if (isp == 1) call get_open('cql3d.out')
      if (isp == 2) call get_open('cql3d_f2.out')
      call get_integers(nuper)
      call get_integers(nupar)
      call get_integers(n_psi)
      call get_reals(vc_mks, digits=10)
      call get_reals(UminPara, UmaxPara, digits=10)
      call get_reals(rho_a(1:n_psi), 10)
      call get_reals(uperp(1:nuper), 10)
      call get_reals(upara(1:nupar), 10)
      call get_reals(f(1:nuper, 1:nupar, 1:n_psi), 10)
      call get_reals(dfduprp(1:nuper, 1:nupar, 1:n_psi), 10)
      call get_reals(dfduprl(1:nuper, 1:nupar, 1:n_psi), 10)
      call get_close
      call blacs_barrier(icontxt, 'All')
      end subroutine read_distribution

*     ==================================================================
*     Data of the conductivity kernels: geometry, species, Z table
*     ==================================================================
      subroutine setup_waves
      real :: u(3, 3), du(3, 3, 5), dbdl(3), nue(nxmx, nymx),
     &   nued(nxmx, nymx)
      logical :: in_plasma, table, oldi, fastd
      integer :: i, j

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
            u(1, :) = [uxx(i,j), uxy(i,j), uxz(i,j)]
            u(2, :) = [uyx(i,j), uyy(i,j), uyz(i,j)]
            u(3, :) = [uzx(i,j), uzy(i,j), uzz(i,j)]
            du(1, :, 1) = [dxuxx(i,j), dxuxy(i,j), dxuxz(i,j)]
            du(2, :, 1) = [dxuyx(i,j), dxuyy(i,j), dxuyz(i,j)]
            du(3, :, 1) = [dxuzx(i,j), dxuzy(i,j), dxuzz(i,j)]
            du(1, :, 2) = [dyuxx(i,j), dyuxy(i,j), dyuxz(i,j)]
            du(2, :, 2) = [dyuyx(i,j), dyuyy(i,j), dyuyz(i,j)]
            du(3, :, 2) = [dyuzx(i,j), dyuzy(i,j), dyuzz(i,j)]
            du(1, :, 3) = [dxxuxx(i,j), dxxuxy(i,j), dxxuxz(i,j)]
            du(2, :, 3) = [dxxuyx(i,j), dxxuyy(i,j), dxxuyz(i,j)]
            du(3, :, 3) = [dxxuzx(i,j), dxxuzy(i,j), dxxuzz(i,j)]
            du(1, :, 4) = [dyyuxx(i,j), dyyuxy(i,j), dyyuxz(i,j)]
            du(2, :, 4) = [dyyuyx(i,j), dyyuyy(i,j), dyyuyz(i,j)]
            du(3, :, 4) = [dyyuzx(i,j), dyyuzy(i,j), dyyuzz(i,j)]
            du(1, :, 5) = [dxyuxx(i,j), dxyuxy(i,j), dxyuxz(i,j)]
            du(2, :, 5) = [dxyuyx(i,j), dxyuyy(i,j), dxyuyz(i,j)]
            du(3, :, 5) = [dxyuzx(i,j), dxyuzy(i,j), dxyuzz(i,j)]
*           b.grad(b)
            dbdl(1) = bxn(i,j) * dxuzx(i,j) + byn(i,j) * dyuzx(i,j)
            dbdl(2) = bxn(i,j) * dxuzy(i,j) + byn(i,j) * dyuzy(i,j)
            dbdl(3) = bxn(i,j) * (dxuzz(i,j)
     &                            - bzn(i,j) / capr(i) * drdx(i))
     &              + byn(i,j) * dyuzz(i,j)
            in_plasma = psi(i,j) .le. psilim .or. nboundary .eq. 0
            call wave_point(i, j, u, du, capr(i), xkphi(i),
     &         gradprlb(i,j) / bmod(i,j), dbdl, in_plasma,
     &         .not. e_is_zero(i, j))
         end do
      end do

*     collisions of electrons: only outside of the last closed flux
*     surface in a tokamak
      nue = xnuomea
      nued = merge(xnuomea, 0.0, rho .gt. 1.0)
      if (eqtype .ne. 'mirror' .and. isigma .ne. 0) nue = nued

      table = use_new_z2 .and. nzfun .eq. 1
      if (table) call wave_table(nmax, mmax, zetai_table, dKdL_table,
     &   ntable, z0_table1, z1_table1, z2_table1)

*     options that only the old routines have
      oldi = isigma .eq. 1 .and. (nzfun .gt. 1 .or. odd_order .ne. 0)

*     Distributions from CQL3D have their own kernel. It is not used
*     together with old routines, which pass k_par on (see old_sigma)
      fastd = .not. (oldi .or. use_fourier_z2)
     &   .and. eta_sp(7) < 100.*epsilon(eta_sp(1))
      if (fastd) fastd = dist_can_do(nupar, nkperp, upara)

      call wave_species(0, lmaxe, xme, qe, points(xkt_sp(:,:,0)),
     &   points(omgc_sp(:,:,0)), points(omgp2_sp(:,:,0)), points(nue),
     &   points(nued),
     &   table, oldi .or. isigma .eq. 1 .and. (use_fourier_z2 .or.
     &   ndist_sp(0) .ne. 0 .and. .not. fastd), ndist_sp(0) .ne. 0)
      if (fastd .and. ndist_sp(0) .ne. 0 .and. isigma .eq. 1)
     &   call distribution(0, xme, vc_mks_sp(0), xn_sp(:,:,0),
     &   df_cql_uprp_sp(:,:,:,0),
     &      df_cql_uprl_sp(:,:,:,0))
      call ions(1, eta_sp(1) + 1.0, xm_sp(1), q_sp(1), xkt_sp(:,:,1),
     &   omgc_sp(:,:,1), omgp2_sp(:,:,1), ndist_sp(1),
     &   fastd, xn_sp(:,:,1), vc_mks_sp(1), df_cql_uprp_sp(:,:,:,1),
     &   df_cql_uprl_sp(:,:,:,1))
      call ions(2, eta_sp(2), xm_sp(2), q_sp(2), xkt_sp(:,:,2),
     &   omgc_sp(:,:,2), omgp2_sp(:,:,2), ndist_sp(2),
     &   fastd, xn_sp(:,:,2), vc_mks_sp(2), df_cql_uprp_sp(:,:,:,2),
     &   df_cql_uprl_sp(:,:,:,2))
      call ions(3, eta_sp(3), xm_sp(3), q_sp(3), xkt_sp(:,:,3),
     &   omgc_sp(:,:,3), omgp2_sp(:,:,3), ndist_sp(3),
     &   fastd, xn_sp(:,:,3), vc_mks_sp(3), df_cql_uprp_sp(:,:,:,3),
     &   df_cql_uprl_sp(:,:,:,3))
      call ions(4, eta_sp(4), xm_sp(4), q_sp(4), xkt_sp(:,:,4),
     &   omgc_sp(:,:,4), omgp2_sp(:,:,4), ndist_sp(4),
     &   fastd, xn_sp(:,:,4), vc_mks_sp(4), df_cql_uprp_sp(:,:,:,4),
     &   df_cql_uprl_sp(:,:,:,4))
      call ions(5, eta_sp(5), xm_sp(5), q_sp(5), xkt_sp(:,:,5),
     &   omgc_sp(:,:,5), omgp2_sp(:,:,5), ndist_sp(5),
     &   fastd, xn_sp(:,:,5), vc_mks_sp(5), df_cql_uprp_sp(:,:,:,5),
     &   df_cql_uprl_sp(:,:,:,5))
      call ions(6, eta_sp(6), xm_sp(6), q_sp(6), xkt_sp(:,:,6),
     &   omgc_sp(:,:,6), omgp2_sp(:,:,6), ndist_sp(6),
     &   fastd, xn_sp(:,:,6), vc_mks_sp(6), df_cql_uprp_sp(:,:,:,6),
     &   df_cql_uprl_sp(:,:,:,6))
      if (eta_sp(7) >= 100.*epsilon(eta_sp(1)))
     &   call wave_species(7, lmax, xm_sp(7), q_sp(7), points(xkt_sp(:,
     &   :,1)),
     &      points(omgc_sp(:,:,7)), points(omgp2_sp(:,:,7)),
     &      points(xnuomia),
     &      points(xnuomia), .false., .true., .false.)
      end subroutine setup_waves


      subroutine ions(is, eta, xm, qi, xkt, omgc, omgp2, ndist, fastd,
     &   xn, vc, fper, fpar)
      integer, intent(in) :: is, ndist
      logical, intent(in) :: fastd
      real, intent(in) :: eta, xm, qi, vc
      real, intent(in), dimension(nxmx, nymx) :: xkt, omgc, omgp2, xn
      real, intent(in), dimension(:, :, :) :: fper, fpar
      if (eta < 100.*epsilon(eta_sp(1))) return
      call wave_species(is, lmax, xm, qi, points(xkt), points(omgc),
     &   points(omgp2), points(xnuomia), points(xnuomia), .false.,
     &   isigma .eq. 1 .and. (nzfun .gt. 1 .or. odd_order .ne. 0
     &   .or. ndist .ne. 0 .and. .not. fastd),
     &   isigma .eq. 1 .and. ndist .ne. 0)
      if (fastd .and. ndist .ne. 0 .and. isigma .eq. 1)
     &   call distribution(is, xm, vc, xn, fper, fpar)
      end subroutine ions


      subroutine distribution(is, xm, vc, xn, fper, fpar)
      integer, intent(in) :: is
      real, intent(in) :: xm, vc, xn(nxmx, nymx)
      real, intent(in), dimension(:, :, :) :: fper, fpar
      call wave_dist(is, nuper, nupar, n_psi, nkperp, kperp_max, xm,
     &   vc, uperp, upara, rho_a, fper(:, :, 1:n_psi),
     &   fpar(:, :, 1:n_psi), points(rho), points(xn),
     &   points(bmod_mid) / points(bmod))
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
            xkb(i, n) = uzx(i, j) * xkxsav(n)
     &                + uzy(i, j) * xkysav(mdisp)
     &                + uzz(i, j) * xkphi(i)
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
            call get(xjp_sp(i,j, 1, 0), xjp_sp(i,j, 2, 0), xjp_sp(i,j,
     &         3, 0), cur(:, ip, 0))
            call get(xjp_sp(i,j, 1, 1), xjp_sp(i,j, 2, 1), xjp_sp(i,j,
     &         3, 1), cur(:, ip, 1))
            call get(xjp_sp(i,j, 1, 2), xjp_sp(i,j, 2, 2), xjp_sp(i,j,
     &         3, 2), cur(:, ip, 2))
            call get(xjp_sp(i,j, 1, 3), xjp_sp(i,j, 2, 3), xjp_sp(i,j,
     &         3, 3), cur(:, ip, 3))
            call get(xjp_sp(i,j, 1, 4), xjp_sp(i,j, 2, 4), xjp_sp(i,j,
     &         3, 4), cur(:, ip, 4))
            call get(xjp_sp(i,j, 1, 5), xjp_sp(i,j, 2, 5), xjp_sp(i,j,
     &         3, 5), cur(:, ip, 5))
            call get(xjp_sp(i,j, 1, 6), xjp_sp(i,j, 2, 6), xjp_sp(i,j,
     &         3, 6), cur(:, ip, 6))
            call get(xjp_sp(i,j, 1, 7), xjp_sp(i,j, 2, 7), xjp_sp(i,j,
     &         3, 7),
     &               cur(:, ip, 7))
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


      subroutine get(a, b, c, v)
      complex, intent(out) :: a, b, c
      complex, intent(in) :: v(3)
      a = v(1)
      b = v(2)
      c = v(3)
      end subroutine get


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
      akprl = max(abs(uzz(i, j) * xkphi(i)), 1.0e-05)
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
         call local_wave_vector(rotation(i, j), xkxsav(n), xkysav(m),
     &      xkphi(i), upshift, xk_cutoff, kperp_max,
     &      xkalp, xkbet, xkprl, xkperp)
         if (.not. for_current .and. is .gt. 0) then
            if (any(old(0:is-1))) xkprl = kz(k)
         end if

         s = 0.0
         select case (is)
         case (0)
            dKdL_giv = dKdL(i, j, n, m)
            sige3_new = 0.0
            if (along_b) sige3_new = szz_along_b(i, j, n, m,
     &         k .eq. 1, nde, xkperp, xkalp, xkbet, dKdL_giv)
            call electron_sigma(i, j, k .eq. 1, nde, lmaxe,
     &         xkprl, xkperp, xkalp, xkbet, dKdL_giv,
     &         use_new_z2 .or. use_fourier_z2 .and. .not. along_b,
     &         sige3_new, s)
            if (odd_order .ne. 0) call odd_order_terms(i, j, n, m,
     &         xme, xkt_sp(:,:,0), omgc_sp(:,:,0), omgp2_sp(:,:,0),
     &         lmaxe, xnuome, xkalp, xkbet, s)
         case (1)
            call ion_sigma(i, j, n, m, k .eq. 1, xm_sp(1), q_sp(1),
     &         xn_sp(:,:,1),
     &         xkt_sp(:,:,1), omgc_sp(:,:,1), omgp2_sp(:,:,1),
     &         ndist_sp(1), vc_mks_sp(1),
     &         df_cql_uprp_sp(:,:,:,1), df_cql_uprl_sp(:,:,:,1),
     &         xkprl, xkperp, xkalp, xkbet, s)
         case (2)
            call ion_sigma(i, j, n, m, k .eq. 1, xm_sp(2), q_sp(2),
     &         xn_sp(:,:,2),
     &         xkt_sp(:,:,2), omgc_sp(:,:,2), omgp2_sp(:,:,2),
     &         ndist_sp(2), vc_mks_sp(2),
     &         df_cql_uprp_sp(:,:,:,2), df_cql_uprl_sp(:,:,:,2),
     &         xkprl, xkperp, xkalp, xkbet, s)
         case (3)
            call ion_sigma(i, j, n, m, k .eq. 1, xm_sp(3), q_sp(3),
     &         xn_sp(:,:,3),
     &         xkt_sp(:,:,3), omgc_sp(:,:,3), omgp2_sp(:,:,3),
     &         ndist_sp(3), vc_mks_sp(3),
     &         df_cql_uprp_sp(:,:,:,3), df_cql_uprl_sp(:,:,:,3),
     &         xkprl, xkperp, xkalp, xkbet, s)
         case (4)
            call ion_sigma(i, j, n, m, k .eq. 1, xm_sp(4), q_sp(4),
     &         xn_sp(:,:,4),
     &         xkt_sp(:,:,4), omgc_sp(:,:,4), omgp2_sp(:,:,4),
     &         ndist_sp(4), vc_mks_sp(4),
     &         df_cql_uprp_sp(:,:,:,4), df_cql_uprl_sp(:,:,:,4),
     &         xkprl, xkperp, xkalp, xkbet, s)
         case (5)
            call ion_sigma(i, j, n, m, k .eq. 1, xm_sp(5), q_sp(5),
     &         xn_sp(:,:,5),
     &         xkt_sp(:,:,5), omgc_sp(:,:,5), omgp2_sp(:,:,5),
     &         ndist_sp(5), vc_mks_sp(5),
     &         df_cql_uprp_sp(:,:,:,5), df_cql_uprl_sp(:,:,:,5),
     &         xkprl, xkperp, xkalp, xkbet, s)
         case (6)
            call ion_sigma(i, j, n, m, k .eq. 1, xm_sp(6), q_sp(6),
     &         xn_sp(:,:,6),
     &         xkt_sp(:,:,6), omgc_sp(:,:,6), omgp2_sp(:,:,6),
     &         ndist_sp(6), vc_mks_sp(6),
     &         df_cql_uprp_sp(:,:,:,6), df_cql_uprl_sp(:,:,:,6),
     &         xkprl, xkperp, xkalp, xkbet, s)
         case (7)
            call sigmah_slow(xm_sp(7), q_sp(7), eslow, omgc_sp(i,j, 7),
     &         omgp2_sp(i,j, 7), lmax, xkxsav(n), xkysav(m),
     &         nphi / capr(i), rotation(i, j), xkt_sp(i,j, 0), zeffcd,
     &         omgrf, s)
         end select

         kz(k) = xkprl
         sg(k, :) = reshape(transpose(s), [9])
      end do
      end subroutine old_sigma


*     rotation matrix from the lab frame (x, y, phi) to (alpha, beta, b)
      function rotation(i, j) result(u)
      integer, intent(in) :: i, j
      real :: u(3,3)
      u(1,:) = [uxx(i,j), uxy(i,j), uxz(i,j)]
      u(2,:) = [uyx(i,j), uyy(i,j), uyz(i,j)]
      u(3,:) = [uzx(i,j), uzy(i,j), uzz(i,j)]
      end function rotation


*     b.grad of the three components of b, which gives b.grad of k_par
      function b_grad_b(i, j) result(g)
      integer, intent(in) :: i, j
      real :: g(3)
      g(1) = bxn(i,j) * dxuzx(i,j) + byn(i,j) * dyuzx(i,j)
      g(2) = bxn(i,j) * dxuzy(i,j) + byn(i,j) * dyuzy(i,j)
      g(3) = bxn(i,j) * (dxuzz(i,j)
     &                   - bzn(i,j) / capr(i) * drdx(i))
     &     + byn(i,j) * dyuzz(i,j)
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


      subroutine ion_sigma(i, j, n, m, first, xm, q, xn, xkt, omgc,
     &   omgp2, nd, vc_mks, df_uprp, df_uprl,
     &   xkprl, xkperp, xkalp, xkbet, s)
      integer, intent(in) :: i, j, n, m, nd
      logical, intent(in) :: first
      real, intent(in) :: xm, q, vc_mks, xkperp, xkalp, xkbet
      real, intent(in), dimension(nxmx, nymx) :: xn, xkt, omgc, omgp2
      real, intent(in), dimension(nuper, nupar, n_psi_dim) ::
     &   df_uprp, df_uprl
      real, intent(inout) :: xkprl
      complex, intent(out) :: s(3,3)
      call sigmad_cql3d(first, rho(i,j), rho_a, gradprlb(i,j),
     &   bmod(i,j), bmod_mid(i,j), xm, q, xn(i,j), xnuomi,
     &   xkt(i,j), omgc(i,j), omgp2(i,j), lmax, nzfun, nphi, capr(i),
     &   s, delta0, nd, nupar, nuper, n_psi, n_psi_dim,
     &   UminPara, UmaxPara, UPERP, UPARA, vc_mks,
     &   df_uprp, df_uprl, nbessj, nkperp, eps0, omgrf, xk0,
     &   kperp_max, upshift, damping, xk_cutoff,
     &   xkprl, xkperp, xkalp, xkbet, ntable, mtable)
      if (odd_order .ne. 0) call odd_order_terms(i, j, n, m,
     &   xm, xkt, omgc, omgp2, lmax, xnuomi, xkalp, xkbet, s)
      end subroutine ion_sigma


*     ==================================================================
*     Terms of odd order in the derivatives of the plasma (odd_order = 1)
*     ==================================================================
      subroutine odd_order_terms(i, j, n, m, xm, xkt, omgc, omgp2, lmx,
     &   xnu, xkalp, xkbet, s)
      integer, intent(in) :: i, j, n, m, lmx
      real, intent(in) :: xm, xnu, xkalp, xkbet
      real, intent(in), dimension(nxmx, nymx) :: xkt, omgc, omgp2
      complex, intent(inout) :: s(3,3)
      complex, dimension(3,3) :: dkp, dkm, dxdk, dydk, w, r
      real :: xkperp, cosa, sina, cosa2, sina2

*     no derivatives across the edge of the grid
      dxdk = 0.0
      dydk = 0.0
      if (i .ne. 1 .and. i .ne. nnodex) then
         call dk_at(i+1, j, n, m, xm, xkt, omgc, omgp2, lmx, xnu, dkp)
         call dk_at(i-1, j, n, m, xm, xkt, omgc, omgp2, lmx, xnu, dkm)
         dxdk = (dkp - dkm) / (2. * dx)
      end if
      if (j .ne. 1 .and. j .ne. nnodey) then
         call dk_at(i, j+1, n, m, xm, xkt, omgc, omgp2, lmx, xnu, dkp)
         call dk_at(i, j-1, n, m, xm, xkt, omgc, omgp2, lmx, xnu, dkm)
         dydk = (dkp - dkm) / (2. * dy)
      end if
      w = uxx(i,j) * dxdk + uxy(i,j) * dydk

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
      subroutine dk_at(i, j, n, m, xm, xkt, omgc, omgp2, lmx, xnu, dk)
      integer, intent(in) :: i, j, n, m, lmx
      real, intent(in) :: xm, xnu
      real, intent(in), dimension(nxmx, nymx) :: xkt, omgc, omgp2
      complex, intent(out) :: dk(3,3)
      call dkw(rho(i,j), gradprlb(i,j), bmod(i,j), xm, xnu, xkt(i,j),
     &   omgc(i,j), omgp2(i,j), lmx, nzfun, xkxsav(n), xkysav(m), nphi,
     &   capr(i), rotation(i, j), eps0, omgrf, kperp_max, upshift,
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
                  call local_wave_vector(rotation(i, j), xkxsav(n),
     &               xkysav(m), xkphi(i), upshift, xk_cutoff, kperp_max,
     &               xkalp, xkbet, xkprl, xkperp)
                  call delta_(delta, rho(i,j), gradprlb(i,j), bmod(i,j),
     &               xme, qe, xnuomea(i,j), xkt_sp(i,j, 0), omgc_sp(i,j,
     &               0),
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


  100 format (1i10, 1p,8e12.4)
  102 format (2i10)
      return
      end


!**************************************************************************

      subroutine rhograte(x, f, nx1, nx2, ans, nxdim, dvol)
!     Integrate with trapezoidal rule on non-uniform mesh
      implicit none

      integer :: n, nx1, nx2, nxdim
      real :: f(nxdim), x(nxdim), ans(nxdim), dvol(nxdim)

      ans(nx1) = 0.0
!jcw assumes nx2<nxdim
      do n = nx1, nx2 - 1

         ans(n+1) = ans(n) + (f(n) * dvol(n) + f(n+1) * dvol(n+1)) / 2.
!        ans(n+1) = ans(n) + f(n) * dvol(n)  ! simple gaussian nt
      end do

  100 format (1i10, 1p,8e12.4)
  102 format (2i10)
      return
      end


!***************************************************************************
