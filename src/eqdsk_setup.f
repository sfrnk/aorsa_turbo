c     
c***************************************************************************
c

      subroutine eqdsk_setup(myid, eqdsk, nmodesx, nmodesy, 
     &   rwleft, rwright, ytop, ybottom,
     &   rmaxis, zmaxis, b0, psio, psimag, psi_tor_max,     
     &   bxn_eq, byn_eq, bzn_eq, bmod_eq, psi, rho_pol2d, qsafety, 
     &   bmod_mid, capr_bpol_mid2, capr_bpol_mid, rho_tor2d,
     &   i_psi, dldb_tot12, dldbavg, n_prof_flux, rhomax)
     
      use nc_out
      use size_mod
      use aorsa2din_mod, only:eqtype
      use prof_mod, only: profstart, profend
      
      implicit none

      external f, error

      common/fcom/ bxn, byn, bzn, bmod, bratio, 
     &   dx, dy, rt, xwleft, sgn_vprl, modb, bratio_phi, 
     &   dxdphi, dydphi, caprx, nxdim, nydim,fcount, nnodex, nnodey

      common/spline_com/sigma, zbxn, zbyn, zbzn, zbmod, zbratio, 
     &   xprime, yprime

      common/errcom/eps, s_err(100), y_phi(100), nmax
      
      integer jmid
      integer nmax, mmax, fcount, nxdim, nydim, n_phi, n_phi_max
      integer icell, jcell, icell_prev, jcell_prev, ncell, i_stop
      
      real, allocatable :: rho_ij(:,:), rho_in(:), profile_in(:),
     &   profile_out(:,:)
     
      integer i_box, i_sgn_vprl, i_err, i0, j0, i_max
      integer imaxis, jmaxis

      real s_err, y_phi, sgn_vprl, modb, bratio_phi, modb_init
      real phi, dy_phi(100), psi_tor_max
      real h0, eps, delta_b, caprx, drg, dzg, drg32, dzg32
      real x_extint, y_extint, xprimex, yprimex,  
     &   xprimex0, yprimex0
      integer norb_dim, nphi_enter, nphi_exit, nphii
      integer islpsw, ierr, nrho
      real sigma, psix, rmaxis, zmaxis, psix_prev
      
      integer n_prof_flux
      
      parameter (norb_dim = 6000)

      real capr_x(norb_dim), capz_x(norb_dim), phin_x(norb_dim),
     &   modb_x(norb_dim), dlen_x(norb_dim), dl_vprl(norb_dim),
     &   dl_bratio(norb_dim), len_x(norb_dim), length, length_prev
      real capr_x0, capz_x0
      real delta_x, delta_y, delta_z, delta_l, xprime_prev, delta_phi, 
     &   yprime_prev, phi_prev
      real yprime_want, dxdphi, dydphi, dxdphi_prev, dydphi_prev
      real xprime_want

      integer ma, ipsi

      integer nxmx, nymx

      integer nxeqdmax, nyeqdmax

      real dum
      real rmin, rmax, zmin, zmax, psio, ro, zo

c      integer nmodesmax, mmodesmax
      integer nrhomax

      integer n_theta_max, n_psi_max, n_theta_check

*-------------------------------------------------------------
*     450 x 450 modes:
*     IMPORTANT!! The following dimensions must exactly match 
*     those in subroutine f(x, y, dy) in orbit.f
*     To run on Carter, you need smaller arrays eg. 256x256
*-------------------------------------------------------------
c      parameter (nmodesmax = 450)
c      parameter (mmodesmax = 450)
     
      parameter (n_theta_max = 200)
      parameter (n_psi_max = 200)

      parameter (nxmx = nmodesmax)
      parameter (nymx = mmodesmax)
      parameter (nrhomax = nmodesmax * 2)

      parameter (nxeqdmax = 1025, nyeqdmax = 1025)

c      parameter (lenws = lxdata * (lxdata + 9)
c     &                  + lipwr * (lxdata + 1) + 2 * ndim)

c*** ceez.f arrays:

      real zx1(nymx), zxm(nymx), zy1(nxmx), zyn(nxmx)
      real zxy11, zxym1, zxy1n, zxymn
      real zbxn(nxmx, nymx, 3)
      real zbyn(nxmx, nymx, 3)
      real zbzn(nxmx, nymx, 3)
      real zbmod(nxmx, nymx, 3)
      real zbratio(nxmx, nymx, 3)
      real zpsi(nxmx, nymx, 3)

        real temp(2 *(nxmx + nymx) )
      real surf2

c***   CQL3D arrays:

c      real u(n_u_max)
      real theta_(n_theta_max, n_psi_max)
      real sinth2_init(n_theta_max, n_psi_max) 
      
c      real f_cql_2d(n_u_max, n_theta_max)
c      real f_cql_1d(n_u_max)

c      real f_cql(n_theta_max, n_u_max, n_psi_max)
c      real dfdu_cql(n_theta_max, n_u_max, n_psi_max)
c      real dfdtheta_cql(n_theta_max, n_u_max, n_psi_max)
c      real rho_a(n_psi_max)

      integer n_theta_(n_psi_max)

      real dtau(n_theta_max), dtau_tot(n_theta_max), 
     &   dtau_first(n_theta_max)
     
c      real dtau_ratio(nxmx, nymx, n_theta_max)
c      real tau_bounce(nxmx, nymx, n_theta_max)
      real dldb_tot12(nxmx, nymx)
     
      real dtau_tot1(n_theta_max), dtau_first1(n_theta_max)
      real dtau_tot2(n_theta_max), dtau_first2(n_theta_max)

      integer n_theta
      integer i_psi
      real argi, vprl, dtau_sum, dtau_tot_sum, dldb_tot_sum, dldb_tot1,
     &   dldb_tot2

c***  EQDSK arrays:

      real rhoeqdsk(nxeqdmax), psigrid(nxeqdmax), agrid(nxeqdmax),
     &   fpsi(nxeqdmax), dfpsida(nxeqdmax),
     &   qpsi(nxeqdmax), dqpsida(nxeqdmax)

      real rho_tors(nxeqdmax)

      real psis(nxeqdmax), fs(nxeqdmax), fs1(nxeqdmax)
      real qs(nxeqdmax), qs1(nxeqdmax)
      real rg(nxeqdmax), zg(nyeqdmax), psig(nxeqdmax, nyeqdmax)
      real psirg(nxeqdmax, nyeqdmax), psizg(nxeqdmax, nyeqdmax)
      real psirzg(nxeqdmax, nyeqdmax), psig2(nxeqdmax, nyeqdmax)

c      double precision ws(lenws)

      real psisep, psimag, z0
      integer nxeqd, nyeqd

      real diff, diffmin

      real rhomax

      integer nmodesx, nmodesy, nnodex, nnodey, i, j, jequat

      integer nnoderho

      integer nphi, n

      real b0, rt, ytop, ybottom, r0, ymax, psilim_, rwleft, rwright,
     &   xwleft, rwleft_auto, rwright_auto, ytop_auto, ybottom_auto
     
      real xmax, twopi

      real capr(nxmx), xprime(nxmx), x(nxmx), dx
     
      real drho, dvol(nrhomax), fvol(nrhomax), capr_bpol_mid(nrhomax),
     &   bmod_midavg(nrhomax), dldbavg(nrhomax)
      
      real, dimension(:,:), allocatable :: capr_bpol, rho, bx, by, bz,
     &   bpol, psi_tor2d, psi_pol2d

      real rho_tor2d(nxmx, nymx), rho_pol2d(nxmx, nymx)
      real capr_bpol_mid2(nxmx, nymx),  bmod_mid(nxmx, nymx)
      real bxn_eq(nxmx, nymx), byn_eq(nxmx, nymx), 
     &     bzn_eq(nxmx, nymx), bmod_eq(nxmx, nymx)
      real psi(nxmx, nymx), qsafety(nxmx, nymx) 
      real bxn(nxmx, nymx), byn(nxmx, nymx), 
     &   bzn(nxmx, nymx), bmod(nxmx, nymx), 
     &   bratio(nxmx, nymx)
     
      real :: yprime(nymx), y(nymx), dy

      CHARACTER(128) :: eqdsk

*     ------------------------------
*     storage for parallel scalapack
*     ------------------------------

c      integer numroc
c      external numroc

      integer myid

      nxdim = nxmx
      nydim = nymx

      allocate (capr_bpol(nxmx, nymx), rho(nxmx, nymx),
     &   bx(nxmx, nymx), by(nxmx, nymx), bz(nxmx, nymx),
     &   bpol(nxmx, nymx), psi_tor2d(nxmx, nymx),
     &   psi_pol2d(nxmx, nymx))

*     half of this element is added to the integral of B_mid/B dl. Most
*     likely the last one was meant (n_phi)
      nphi = 33
      psilim_= 0.99
      twopi = 2.0 * 3.141592654

      nnodex = nmodesx
      nnodey = nmodesy
      nnoderho = nnodex / 2

      allocate(rho_ij(nnodex,nnodey))     

      i_psi = 5

*     ------------------------------
*     Read in EQDSK information
*     ------------------------------

      call readeq_ga(nxeqdmax, nyeqdmax, rhoeqdsk,
     &   psigrid, agrid, psimag, psisep,
     &   rmin, rmax, zmin, zmax, rmaxis, zmaxis, b0,
     &   rg, zg, psig, nxeqd, nyeqd, fpsi,
     &   psio, ro, zo, qpsi, eqdsk, psi_tor_max, myid)
      psig2 = psig
      if(psig(nxeqd/2, nyeqd/2) .lt. 0.0) psig2 = -psig 
      
      drg = rg(2) - rg(1)
      dzg = zg(2) - zg(1)
      
      drg32 = (rg(nxeqd) - rg(1)) / 32.  !jcw magic number
      dzg32 = (zg(nyeqd) - zg(1)) / 32.
      
      imaxis = (rmaxis - rg(1)) / (drg) + 1  
      jmaxis = (zmaxis - zg(1)) / (dzg) + 1
          
*     ----------------------------------
*     Find  rwright_auto and rwleft_auto
*     ----------------------------------     
     
      j = jmaxis
      rwleft_auto = 0.0
      rwright_auto = 0.0     

      do i = 2, nxeqd
         if (psig2(i,j) .gt. 0. .and. psig2(i-1,j) .lt. 0.)
     &                                              rwleft_auto= rg(i)   
         if (psig2(i,j) .lt. 0. .and. psig2(i-1,j) .gt. 0.)
     &                                              rwright_auto=rg(i)   
      end do
      
*     ---------------------
*     Find ytop and ybottom
*     ---------------------          
      
      i = max(1,int(imaxis * .7))!for mirrors may be zero
      
      ytop_auto = 0.0                             
      do j = nyeqd/2, nyeqd
         if (psig2(i,j) .lt. 0. .and. psig2(i,j-1) .gt. 0.)
     &                                                ytop_auto = zg(j)  
      end do
           
      ybottom_auto = 0.0      
      do j = 2, nyeqd / 2
         if (psig2(i,j) .gt. 0. .and. psig2(i,j-1) .lt. 0.)
     &                                             ybottom_auto = zg(j)  
      end do
                                                                 
*     -------------------------
*     adjust boundaries outward
*     -------------------------                                  
      ytop_auto    = ytop_auto    + dzg32
      ybottom_auto = ybottom_auto - dzg32
      rwright_auto = rwright_auto + drg32 * 2.0
      rwleft_auto  = rwleft_auto  - drg32 * 2.0
      
      if(ytop .eq. 0.0)    ytop = ytop_auto
      if(ybottom .eq. 0.0) ybottom = ybottom_auto
      if (eqtype/='mirror') then
         if(rwleft .eq. 0.0)  rwleft = rwleft_auto
      end if
      if(rwright .eq. 0.0) rwright = rwright_auto    
      
      xmax = rwright - rwleft
      ymax = ytop - ybottom           
                
      do i = 1, nxeqd
         do j = 1, nyeqd
            call deriv_r(psig, nxeqdmax, nyeqdmax, i, j, nxeqd, nyeqd,
     &          rg, psirg(i,j), dum)
            call deriv_z(psig, nxeqdmax, nyeqdmax, i, j, nxeqd, nyeqd,
     &          zg, psizg(i,j), dum)
         end do
      end do

      do i = 1, nxeqd
         call deriv_x_eq(fpsi, agrid, nxeqdmax, i, nxeqd, dfpsida(i))
         call deriv_x_eq(qpsi, agrid, nxeqdmax, i, nxeqd, dqpsida(i))
      end do

*----------------------------------
*     Translate to DCON quantities:
*----------------------------------
      ma = nxeqd
      do ipsi = 1, ma
         psis(ipsi) = agrid(ipsi)
*        phi of a g-file is opposite to that of AORSA, where (R, Z, phi) is
*        right-handed
         fs(ipsi) = -fpsi(ipsi)
         fs1(ipsi) = -dfpsida(ipsi)

         qs(ipsi) = qpsi(ipsi)
         rho_tors(ipsi) = rhoeqdsk(ipsi)

         qs1(ipsi) = dqpsida(ipsi)
      end do

      r0 = rmaxis
      z0 = zmaxis
      rt = r0

      xwleft = rwleft - rt

*--------------------------------------------
*--   Define x mesh: x(i), xprime(i), capr(i)
*--------------------------------------------
c--   xprime: 0 to xmax
c--   x(i) : -xmax / 2.0   to   xmax / 2.0
      dx = xmax / nnodex
      
      diffmin = 1.0e+05         !start with large value and reduce at each step
      do i = 1, nnodex
         xprime(i) = (i - 1) * dx
     &      + dx / 2.0
c--   Note: the code gives slightly smoother results with dx/2.0 added
         x(i) = xprime(i) + xwleft
         capr(i) = rt + x(i)

         diff = abs(capr(i) - r0)
         if(diff .lt. diffmin) then  !find smallest diff at i0
            diffmin = diff
            i0 = i
         end if

      end do

      diffmin = 1.0e+05

*-----------------------------------
*     Define y mesh: y(j), yprime(j)
*-----------------------------------
c--   yprime: 0 to ymax
c--   y(j) : -ymax / 2.0   to   ymax / 2.0
      dy = ymax / nnodey

      do j = 1, nnodey
         yprime(j) = (j - 1) * dy 
     &      + dy / 2.0
c--      Note: the code gives slightly smoother results with dy/2.0 added
         y(j) = yprime(j) + ybottom
         
         diff = abs(y(j) - z0)   
         if(diff .lt. diffmin) then
            diffmin = diff
            j0 = j
         end if  

      end do
      
      jmid = j0
      jequat = jmid

      drho = rhomax / (nnoderho - 1)

!JCW rwleft has min of 1e-3

*------------------------------
*    Interpolate to AORSA grid:
*------------------------------

      call aorsa_grid(nnodex, nnodey, capr, y, nxmx, nymx,
     &    psisep, psimag, bx, by, bz, bxn, byn, bzn, bmod,
     &    psi_pol2d, rho_pol2d, rg, zg, psig, psirg, psizg, psirzg,
     &    psis, fs, fs1, nxeqdmax, nyeqdmax, nxeqd, nyeqd, ma, psio,
     &    qs, qs1, qsafety, r0, b0, 
     &    rho_tors, rho_tor2d)
     
      j = jequat
      if (abs(b0) .lt. 100.*epsilon(b0) ) then
         b0 =  sqrt(bx(1,j)**2 + by(1,j)**2  + bz(1,j)**2 )
      end if
     
      rho = 0.0
*        ----------------------------------------------------
*        Default:  if n_prof_flux equals 0, use poloidal flux     
*        ----------------------------------------------------   

      do i = 1, nnodex
         do j = 1, nnodey             
            rho(i,j) = rho_pol2d(i,j)
            psi(i,j) = psi_pol2d(i,j)
         end do
      end do

*        --------------------------------------------------------------
*        Alternate: if n_prof_flux does not equal 0, use toroidal flux
*        Note:  Here we use toroidal flux  inside rho_pol = 1.0  
*                       and poloidal flux outside rho_pol = 1.0!!        
*        --------------------------------------------------------------      
      if(n_prof_flux .ne. 0)then
         do i = 1, nnodex
            do j = 1, nnodey 
               psi_tor2d(i,j) = rho_tor2d(i,j)**2
                     
               if(rho(i,j) .lt. 1.0) then !JCW mirror
                  rho(i,j) = rho_tor2d(i,j)
                  psi(i,j) = psi_tor2d(i,j) 
               end if 
                      
            end do
         end do
      end if
    
      do i = 1, nnodex
         do j = 1, nnodey
            bpol(i,j) = sqrt(bxn(i,j)**2 + byn(i,j)**2) * bmod(i,j)
         end do
      end do

      n = count(rho(1:nnodex, 1:nnodey) .le. 1.0 .and.
     &          rho(1:nnodex, 1:nnodey) .ge. rho(nnodex, jmid))
      if (n .gt. 0 .and. myid .eq. 0) write(6, '(/a, f7.4, a/a, i0, a)')
     &   ' WARNING: the midplane ends at rho = ', rho(nnodex, jmid),
     &   ', inside the plasma.', '   Midplane values of ', n,
     &   ' grid points beyond it are extrapolated'

*     -------------------------------------
*     Calculate capr * bpol in the midplane
*     -------------------------------------
      do i = 1, nnodex
         do j = 1, nnodey
            capr_bpol(i,j) = capr(i) * bpol(i,j)
            
         end do
      end do

      do i = 1, nnodex
         do j = 1, nnodey
            call midplane(i, j, capr_bpol, capr_bpol_mid2(i,j),
     &          rho, nxmx, nymx, nnodex, nnodey, capr, rt, 0.0, jmid)
           end do
      end do

      call polavg(capr_bpol_mid2, capr_bpol_mid, rho, 
     &   nxmx, nymx, nrhomax, nnodex, nnodey, nnoderho, 
     &   drho, dx, dy, capr, rt, dvol, fvol)   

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
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
     
      do i = 1, nnodex
         do j = 1, nnodey
            bratio(i,j) = bmod_mid(i,j) / bmod(i,j)
         end do
      end do

      bxn_eq = bxn
      byn_eq = byn
      bzn_eq = bzn
      bmod_eq = bmod
      
*       --------------------------------------------------------
*     Set spline parameters and calculate spline coefficients:
*       sigma = 0.0 for tensor product cubic splines
*       sigma = 50 for bi-linear interpolation
*       documentation recommend sigma=1.0 as standard value
*       --------------------------------------------------------
      sigma = 1.0
      islpsw = 255

      call surf1 (nnodex, nnodey, xprime, yprime, bxn, nxmx,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            islpsw, zbxn, temp,
     &            sigma, ierr)
      call surf1 (nnodex, nnodey, xprime, yprime, byn, nxmx,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            islpsw, zbyn, temp,
     &            sigma, ierr)
      call surf1 (nnodex, nnodey, xprime, yprime, bzn, nxmx,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            islpsw, zbzn, temp,
     &            sigma, ierr)
      call surf1 (nnodex, nnodey, xprime, yprime, bmod, nxmx,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            islpsw, zbmod, temp,
     &            sigma, ierr)
     
      call surf1 (nnodex, nnodey, xprime, yprime, bratio, nxmx,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            islpsw, zbratio, temp,
     &            sigma, ierr)     
     
      call surf1 (nnodex, nnodey, xprime, yprime, psi, nxmx,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            islpsw, zpsi, temp,
     &            sigma, ierr)
     
      n_theta_check = 75
     
c     default: if the midplane scan never crosses psilim_ (grid ends
c     inside the separatrix), use the last scanned point.
      i_max = nnodex - 1

      call profstart('field line traces')
      do i = i0, nnodex - 1     !i0 is location of smallest diff
         do j = j0, j0          !search only midplane

*           B at the midplane is that of the grid point, where the line
*           starts
            capr_x0 = capr(i)
            capz_x0 = y(j)

            x_extint = capr_x0 - rt
            y_extint = capz_x0

            xprimex0 = x_extint - xwleft
            yprimex0 = y_extint - ybottom
            
            psix_prev = psix
            !check that this is working JCW
            psix =surf2(xprimex0, yprimex0, nnodex, nnodey, 
     &         xprime, yprime,
     &           psi, nxmx, zpsi, sigma)
            
            !outside
            if(psix .gt. psilim_ .and. psix_prev .le. psilim_)i_max =i-1
            
            !inside
            if(psix .le. psilim_)then
            
            i_psi = 1
        
            do i_sgn_vprl = 1, 2
            
            if(i_sgn_vprl .eq. 1) sgn_vprl = -1.0   
            if(i_sgn_vprl .eq. 2) sgn_vprl =  1.0     

*           ---------------------
*           Set extint parameters
*           ---------------------
            
            h0 = 1.0e-04
            nmax = 2 !could be a parameter 
      
            mmax = 4
            eps = 1.0e-06
      
            do i_err = 1, nmax
               s_err(i_err)=.1
            end do

*           -------------------------------------------
*           Set initial conditions for field line trace
*           -------------------------------------------

            phi = 0.0
            ncell = 0

            y_phi(1) = xprimex0
            y_phi(2) = yprimex0
            
            icell = int(xprimex0 / dx) + 1
            jcell = int(yprimex0 / dy) + 1

            length = 0.0
            dtau_tot_sum = 0.0
            dldb_tot_sum = 0.0
            
            call f(phi, y_phi, dy_phi)
            modb_init = modb

            !check this - jcw, doesnt look its used, theta_ not initialized
            do n_theta = 1, n_theta_(i_psi)
               dtau_tot(n_theta) = 0.0
               sinth2_init(n_theta, i_psi)=sin(theta_(n_theta,i_psi))**2
            end do
            
*           -------------------------------------
*           Do norb_dim phi steps of field line trace
*           -------------------------------------

            i_stop = 0
            i_box  = 1
        
            do n_phi = 1, norb_dim

               fcount = 0
               xprime_prev = y_phi(1)
               yprime_prev = y_phi(2)
               phi_prev    = phi
               length_prev = length

               dxdphi_prev = dxdphi
               dydphi_prev = dydphi

               icell_prev = icell
               jcell_prev = jcell

               if(ncell .eq. 0 .and. n_phi .eq. 1)nphi_enter = n_phi
               if(ncell .eq. 0 .and. n_phi .ne. 1)nphi_enter = n_phi - 1

               call extint(nmax, phi, y_phi, f, h0, mmax, error)
               ncell = ncell + 1

               xprimex = y_phi(1)
               yprimex = y_phi(2)

               icell = int(xprimex / dx) + 1
               jcell = int(yprimex / dy) + 1

               delta_x = xprimex - xprime_prev
               delta_y = yprimex - yprime_prev
               delta_phi = phi - phi_prev
               delta_z = caprx * delta_phi
               
               delta_l = sqrt(delta_x**2 + delta_y**2 + delta_z**2)
               length = length + delta_l

               x_extint = xprimex + xwleft
               y_extint = yprimex + ybottom

*              ----------------------------------------------
*              Save arrays of phi, R, Z, Bmod and l = length
*              ----------------------------------------------

               phin_x(n_phi) = phi
               capr_x(n_phi) = x_extint + rt
               capz_x(n_phi) = y_extint
               modb_x(n_phi) = modb
               dlen_x(n_phi) = delta_l
               len_x (n_phi) = length

*              -----------------------
*              Numerical dtau integral
*              -----------------------
               if (n_phi .ge. 2) then
                  dl_bratio(n_phi) = delta_l
     &               * bmod_mid(i, j0) / modb

                  argi = 1.0 - modb / modb_init 
     &                        * sinth2_init(n_theta_check, i_psi)

                  dl_vprl(n_phi) = 0.0

                  if(argi .ge. 0.0)then
                     vprl = sqrt(argi)
                     dl_vprl(n_phi) = delta_l / vprl
                  end if

               end if

c               h0 = twopi / 720.
                h0 = twopi / 360.
                
                go to 200

*              ---------------------------------------------------------
*              If cell changes in x, redo the step to land on x boundary
*              ---------------------------------------------------------

               if (icell .ne. icell_prev .and. ncell .ne. 1) then

                  fcount = 0
                  y_phi(1) = xprime_prev
                  y_phi(2) = yprime_prev
                  phi      = phi_prev
                  length = length_prev

                  if (icell .lt. icell_prev)xprime_want = icell * dx
                  if (icell .gt. icell_prev)xprime_want = (icell-1) * dx

                  icell = icell_prev
                  jcell = jcell_prev

                  delta_x = xprime_want - xprime_prev

                  h0 = abs(2.0 * delta_x / (dxdphi + dxdphi_prev))

                  call extint(nmax, phi, y_phi, f, h0, mmax, error)
                  
                  xprimex = y_phi(1)
                  yprimex = y_phi(2)

                  icell = int(xprimex / dx) + 1
                  jcell = int(yprimex / dy) + 1

                  delta_x = xprimex - xprime_prev
                  delta_y = yprimex - yprime_prev
                  delta_phi = phi - phi_prev
                  delta_z = caprx * delta_phi
               
                  delta_l = sqrt(delta_x**2 + delta_y**2 + delta_z**2)
                  
                  length = length + delta_l

                  x_extint = xprimex + xwleft
                  y_extint = yprimex + ybottom

                  phin_x(n_phi) = phi
                  capr_x(n_phi) = x_extint + rt
                  capz_x(n_phi) = y_extint
                  modb_x(n_phi) = modb
                  dlen_x(n_phi) = delta_l
                  len_x (n_phi) = length

*                -----------------------
*                Numerical dtau integral
*                -----------------------
                 if (n_phi .ge. 2) then
                    dl_bratio(n_phi) = delta_l
     &               * bmod_mid(i, j0) / modb

                    argi = 1.0 - modb / modb_init 
     &                        * sinth2_init(n_theta_check, i_psi)

                    dl_vprl(n_phi) = 0.0

                    if(argi .ge. 0.0)then
                       vprl = sqrt(argi)
                       dl_vprl(n_phi) = delta_l / vprl
                    end if

                 end if

                  ncell = 0

                  nphi_exit = n_phi

*                 ------------------------
*                 Analytic dtau integral:
*                 ------------------------
                  
                  call fdtau(dtau, nxmx, nymx, len_x, modb_x,
     &               n_theta_max, n_psi_max, norb_dim, sinth2_init, 
     &               modb_init, n_theta_,
     &               i_psi, i, j, nphi_enter, nphi_exit, sgn_vprl)

                  do n_theta = 1, n_theta_(i_psi)
                     dtau_tot(n_theta) = dtau_tot(n_theta)
     &                                           + dtau(n_theta)
                     if(i_box .eq. 1) dtau_first(n_theta) 
     &                                  =   dtau(n_theta)
                  end do

*                 -----------------------
*                 Numerical dtau integral:
*                 -----------------------
                  dtau_sum = 0.0

                  do nphii = nphi_enter + 1, nphi_exit - 1
                     dtau_sum = dtau_sum + dl_vprl(nphii)
                  end do
                  
                  dtau_sum = dtau_sum + 0.5 * dl_vprl(nphi_enter)
                  dtau_sum = dtau_sum + 0.5 * dl_vprl(nphi_exit)
                  
                  dtau_tot_sum = dtau_tot_sum + dtau_sum
                  
                  i_box = i_box + 1

                  go to 200

               end if

*              ---------------------------------------------------------
*              If cell changes in y, redo the step to land on y boundary
*              ---------------------------------------------------------

               if (jcell .ne. jcell_prev .and. ncell .ne. 1) then

                  fcount = 0
                  y_phi(1) = xprime_prev
                  y_phi(2) = yprime_prev
                  phi      = phi_prev
                  length = length_prev

                  if (jcell .lt. jcell_prev)yprime_want = jcell * dy
                  if (jcell .gt. jcell_prev)yprime_want = (jcell-1) * dy

                  icell = icell_prev
                  jcell = jcell_prev

                  delta_y = yprime_want - yprime_prev

                  h0 = abs(2.0 * delta_y / (dydphi + dydphi_prev))

                  call extint(nmax, phi, y_phi, f, h0, mmax, error)
                  
                  xprimex = y_phi(1)
                  yprimex = y_phi(2)

                  icell = int(xprimex / dx) + 1
                  jcell = int(yprimex / dy) + 1

                  delta_x = xprimex - xprime_prev
                  delta_y = yprimex - yprime_prev
                  delta_phi = phi - phi_prev
                  delta_z = caprx * delta_phi
               
                  delta_l = sqrt(delta_x**2 + delta_y**2 + delta_z**2)
                  
                  length = length + delta_l

                  x_extint = xprimex + xwleft
                  y_extint = yprimex + ybottom

                  phin_x(n_phi) = phi
                  capr_x(n_phi) = x_extint + rt
                  capz_x(n_phi) = y_extint
                  modb_x(n_phi) = modb
                  dlen_x(n_phi) = delta_l
                  len_x (n_phi) = length

*                -----------------------
*                Numerical dtau integral
*                -----------------------
                 if (n_phi .ge. 2) then
                    dl_bratio(n_phi) = delta_l
     &               * bmod_mid(i, j0) / modb

                    argi = 1.0 - modb / modb_init 
     &                        * sinth2_init(n_theta_check, i_psi)

                    dl_vprl(n_phi) = 0.0

                    if(argi .ge. 0.0)then
                       vprl = sqrt(argi)
                       dl_vprl(n_phi) = delta_l / vprl
                    end if

                  end if

                  ncell = 0

                  nphi_exit = n_phi

*                 ----------------------
*                 Analytic dtau integral:
*                 ----------------------
                  call fdtau(dtau, nxmx, nymx, len_x, modb_x,
     &               n_theta_max, n_psi_max, norb_dim, sinth2_init, 
     &               modb_init, n_theta_,
     &               i_psi, i, j, nphi_enter, nphi_exit, sgn_vprl)

                  do n_theta = 1, n_theta_(i_psi)
                     dtau_tot(n_theta) = dtau_tot(n_theta)
     &                                           + dtau(n_theta)
                     if(i_box .eq. 1) dtau_first(n_theta) 
     &                                  =   dtau(n_theta)
                  end do

*                 -----------------------
*                 Numerical dtau integral:
*                 -----------------------

                  dtau_sum = 0.0

                  do nphii = nphi_enter + 1, nphi_exit - 1
                     dtau_sum = dtau_sum + dl_vprl(nphii)
                  end do

                  dtau_sum = dtau_sum + 0.5 * dl_vprl(nphi_enter)
                  dtau_sum = dtau_sum + 0.5 * dl_vprl(nphi_exit)
                  
                  dtau_tot_sum = dtau_tot_sum + dtau_sum
                  
                  i_box = i_box + 1

                  go to 200

              end if

  200         continue
*             ------------------------------------------------
*             Wait until B increases at least once; then set 
*             i_stop = 1, and stop at the next B field maximum
*             (i.e. B decreases). Not in a mirror: B can have small
*             maxima in the central cell, so go on to the edge of the
*             grid, which must not be beyond the throat.
*             -----------------------------------------------
              if(n_phi .ge. 2 .and. eqtype .ne. 'mirror')then
                 delta_b = (modb_x(n_phi) - modb_x(n_phi -1))
                 if (delta_b .ge. 1.0e-05 .and. i_stop .eq. 0)i_stop = 1
                 if (delta_b .lt. -1.0e-05 .and. i_stop .eq. 1)go to 201
              end if
c             Stop at the edge of the grid (mirror cut off before the throat);
c             past it the splines extrapolate.
              if (xprimex .lt. 0.0 .or. xprimex .gt. xmax .or.
     &            yprimex .lt. 0.0 .or. yprimex .gt. ymax) go to 201
                
           end do       ! end of n_phi loop along orbit !
*          -----------------------
*          End of field line trace
*          -----------------------

  201      continue
           nphi_exit = n_phi
           if (n_phi > norb_dim) then
             if (myid .eq. 0) write(6, '(a, i0, a, f8.4)')
     &          ' WARNING: field line not followed to its end after ',
     &          norb_dim, ' steps, from R = ', capr(i)
             nphi_exit=norb_dim
           end if
  
*                 -----------------------
*                 Numerical dtau integral:
*                 -----------------------
                  dtau_sum = 0.0

                  do nphii = nphi_enter + 1, nphi_exit - 1
                     dtau_sum = dtau_sum + dl_vprl(nphii)
                  end do
                  
                  dtau_sum = dtau_sum + 0.5 * dl_vprl(nphi_enter)
                  dtau_sum = dtau_sum + 0.5 * dl_vprl(nphi_exit)

                  dtau_tot_sum = dtau_tot_sum + dtau_sum

           dldb_tot_sum = 0.0
           
           do nphii = 2, n_phi - 1
              dldb_tot_sum = dldb_tot_sum + dl_bratio(nphii)
           end do
            
           dldb_tot_sum = dldb_tot_sum + 0.5 * dl_bratio(1)
           dldb_tot_sum = dldb_tot_sum + 0.5 * dl_bratio(nphi)

           n_phi_max = n_phi - 1
           
           do n_theta = 1, n_theta_(i_psi)
           
              if (i_sgn_vprl .eq. 1) then
                 dtau_tot1(n_theta) = dtau_tot(n_theta)
                 dtau_first1(n_theta) = dtau_first(n_theta)
              end if
              
              if (i_sgn_vprl .eq. 2) then
                 dtau_tot2(n_theta) = dtau_tot(n_theta)
                 dtau_first2(n_theta) = dtau_first(n_theta)
              end if
              
           end do
           
           if(i_sgn_vprl .eq. 1)dldb_tot1 = dldb_tot_sum
           if(i_sgn_vprl .eq. 2)dldb_tot2 = dldb_tot_sum
           
           end do       ! end of i_sgn_vprl loop !
           
           dldb_tot12(i,j) = dldb_tot1 + dldb_tot2
           
           end if  !endif for psix .le. psilim_    

         end do  ! end do for y big loop
      end do     ! end do for x  big loop
      call profend('field line traces')
      
      nrho = i_max - i0 + 1
      if (nrho .eq. 0 .and. myid .eq. 0) write(6, '(a)')
     &   ' WARNING: no field line starts inside the plasma'
      rho_ij = rho(1:nnodex, 1:nnodey)
      allocate (rho_in(nrho), profile_in(nrho),
     &                                   profile_out(nnodex, nnodey))
      profile_out = 0.0 
      profile_in = dldb_tot12(i0:i_max, j0)
      rho_in =            rho(i0:i_max, j0)
      
*     -----------------------------
*     deposit dldb on 2D flux grid:
*     -----------------------------         
      call flux_to_rz(nnodex, nnodey, profile_in, 
     &   profile_out, rho_in, nrho, rho_ij) 
          
      dldb_tot12(1:nnodex, 1:nnodey) = profile_out 
                      
      call polavg(dldb_tot12, dldbavg, rho, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, rt, dvol, fvol)
     
      if(myid .eq. 0)then

      call put('psi_eqdsk', psigrid(1:nxeqd), 'eqdsk',
     &   'normalized poloidal flux of the g-file', ' ')
      call put('rho_tor_eqdsk', rhoeqdsk(1:nxeqd), 'eqdsk',
     &   'square root of the normalized toroidal flux', ' ')
      call put('q_eqdsk', qpsi(1:nxeqd), 'eqdsk', 'safety factor', ' ')
      call put('R_line', capr_x(1:n_phi_max), 'line',
     &   'R of the last field line that was followed', 'm')
      call put('Z_line', capz_x(1:n_phi_max), 'line',
     &   'Z of the last field line that was followed', 'm')

      end if
      
      deallocate (capr_bpol, rho, bx, by, bz, bpol, psi_tor2d,
     &   psi_pol2d)
      deallocate (rho_ij)
      deallocate (rho_in, profile_in, profile_out)
       
      return

      end

c
c***************************************************************************
c
      
      subroutine aorsa_grid(nnodex, nnodey, capr, capz, nxmx, nymx,
     &   psisep, psimag, bx0, by0, bz0, bxn, byn, bzn, bmod,
     &   psi, rho, rg, zg, psig, psirg, psizg, psirzg,
     &   psis, fs, fs1, nxeqdmax, nyeqdmax, mr, mz, ma, psio,
     &   qs, qs1, qsafety, r0, b0, 
     &   rho_tors, rho_tor2d)

      use aorsa2din_mod, only:eqtype
      implicit none

      integer i, j, nnodex, nnodey, nxmx, nymx, mr, mz, ma
      integer ihalf, jequat, nxeqdmax, nyeqdmax

      integer islpsw, islpsw1, ierr
      real sigma, slp1, slpn
      real zx1(nyeqdmax), zxm(nyeqdmax), zy1(nxeqdmax), zyn(nxeqdmax)
      real zxy11, zxym1, zxy1n, zxymn
      real zp(nxeqdmax, nyeqdmax, 3)
      real zpr(nxeqdmax, nyeqdmax, 3)
      real zpz(nxeqdmax, nyeqdmax, 3)
      real temp(2 *(nxeqdmax + nyeqdmax) )
      real surf2, curv2

      real capr(nxmx), capz(nymx), r, z, psio, r0, b0
      real bx0(nxmx, nymx), by0(nxmx, nymx), bz0(nxmx, nymx)
      real bxn(nxmx, nymx), byn(nxmx, nymx), bzn(nxmx, nymx)

      real psi(nxmx, nymx), rho(nxmx, nymx)
      real qsafety(nxmx, nymx)
      real rho_tor2d(nxmx, nymx)
      real bmod(nxmx, nymx)
      real ps, psr, psz, psz2, psr2
      real f, a
      real q
      real bphi, bpsi0, br, bz, psisep, psimag

      real psis(nxeqdmax), fs(nxeqdmax), fs1(nxeqdmax)
      real qs(nxeqdmax), qs1(nxeqdmax)
      real rho_tors(nxeqdmax)
      real rg(nxeqdmax), zg(nyeqdmax), psig(nxeqdmax, nyeqdmax)
      real psirg(nxeqdmax, nyeqdmax), psizg(nxeqdmax, nyeqdmax)
      real psirzg(nxeqdmax, nyeqdmax)

      real ypf(nxeqdmax), ypq(nxeqdmax), temp1(nxeqdmax)
      real yprho(nxeqdmax), rhot

      jequat = nnodey / 2
      ihalf = nnodex / 2

c       ----------------------------------
c       sigma = 0.0 for tensor product cubic splines
c       sigma = 50 for bi-linear interpolation
c       documentation recommend sigma=1.0 as standard value
c       ----------------------------------
      sigma = 1.0
      islpsw = 255
      islpsw1 = 3
      call surf1 (mr, mz, rg, zg, psig, nxeqdmax,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            islpsw, zp, temp,
     &            sigma, ierr)

      call surf1 (mr, mz, rg, zg, psirg, nxeqdmax,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            islpsw, zpr, temp,
     &            sigma, ierr)

      zx1 = 0.0
      call surf1 (mr, mz, rg, zg, psizg, nxeqdmax,
     &            zx1, zxm, zy1, zyn,
     &            zxy11, zxym1, zxy1n, zxymn,
     &            254, zpz, temp,
     &            sigma, ierr)

      call curv1 (ma, psis, fs, slp1, slpn, islpsw1,
     &       ypf, temp1, sigma, ierr)

      call curv1 (ma, psis, qs, slp1, slpn, islpsw1,
     &       ypq, temp1, sigma, ierr)

      call curv1 (ma, psis, rho_tors, slp1, slpn, islpsw1,
     &       yprho, temp1, sigma, ierr)

      do i = 1, nnodex
         do j = 1, nnodey
            r = capr(i)
            z = capz(j)

c           calculate fields:

            ps = surf2 (r, z, mr, mz, rg, zg, psig, nxeqdmax,
     &           zp, sigma)

            psr = surf2 (r, z, mr, mz, rg, zg, psirg, nxeqdmax,
     &           zpr, sigma)

            psz = surf2 (r, z, mr, mz, rg, zg, psizg, nxeqdmax,
     &           zpz, sigma)

            a = (ps - psio) / (0.0 - psio)
            psi(i, j) = a
            if(a .gt. .999) a = .999

            f = curv2(a, ma, psis, fs, ypf, sigma)
            q = curv2(a, ma, psis, qs, ypq, sigma)
            rhot = curv2(a, ma, psis, rho_tors, yprho, sigma)

            if (eqtype=='mirror') then
               bphi = 0
            else
               bphi = f / r     !jcw div r
            end if
            bpsi0 = 0.0

*           -------------------------------------------------
*           Minus sign because psig(i,j) = psilim - psig(i,j)
*           -------------------------------------------------
            if ( (r < 2.e-2) ) then !JCW mirror
!     assume dpsi/dr(R=0) = 0, then dpsi^2/dr^2 (R=0) = dpsi/dr(R=delta r) /delta r
!     get derivates of psi near axis, derivates on axis vanish, estimate 2nd derivatives
               psr2 = surf2(2.e-2, z, mr, mz, rg, zg, psirg, nxeqdmax,
     &           zpr, sigma)

!               psz2 = surf2(capr(2), z, mr, mz, rg, zg, psizg, nxeqdmax,
!     &              zpz, sigma)
               psz2 = surf2(2.e-2, z, mr, mz, rg, zg, psizg, nxeqdmax,
     &              zpz, sigma)
               !r=0 not on mesh , capr(1)=delta r. dpsi/dr(0)=0
!     br =  1./r * psz
!     br goes to zero linearly at R=0
               br =  1./2.e-2 * psz2 * r / 2.e-2
               !bz = -(psr2-psr)/(capr(2)-capr(1))
               bz = -1./2.e-2 * psr2

#ifdef DEBUG               
!               write(*,*) 'br,bz,axis',br,bz,r,psz,psr,ps,a
#endif
            else
               br =  1./r * psz
               bz = -1./r * psr
            end if

*           -----------------------------
*           To set poloidal field to zero
*           -----------------------------
c            br = 1.0e-07
c            bz = 1.0e-07

            qsafety(i, j) = q
            rho_tor2d(i,j) = rhot

            rho(i,j) = 0.0
            if(psi(i,j) .gt. 0.0)rho(i, j) = sqrt(psi(i,j))

            bx0(i, j) = br
            by0(i, j) = bz
            bz0(i, j) = bphi

            bmod(i, j) = sqrt(br**2 + bz**2 + bphi**2) !JCW bmod defined here

            bxn(i, j) = br / bmod(i, j)
            byn(i, j) = bz / bmod(i, j)
            bzn(i, j) = bphi / bmod(i, j)

         end do
      end do

*     --------
*     Find b0:  
*     --------
! JCW define b0 to be consistent with F=R*BPHI on axis regardless of what eqdsk
! head said. Rely on it for mirrors though, eventually replace with 
! d/dR grad psi
      if (r0>=1e-2) then !not mirror careful of magic number
         a = 1.e-03 !look close to magnetic axis
         f = curv2(a, ma, psis, fs, ypf, sigma)
         b0 = abs(f) / r0     ! B has its direction from fs
      else
         b0 = bmod(1,jequat)    ! get |B| at R=0, Z=0 assuming a mirror JCW review
      end if

 1312 format(i10, 1p,8e12.4)
  310 format(1p,6e12.4)

      return
      end

c
c***************************************************************************
c
      subroutine readeq_ga(nw, nh, rhoeqdskw,
     &   psigridw, agrid, psimag, psilim,
     &   rmin, rmax, zmin, zmax, rma, zma, beqd,
     &   rmhdgrid, zmhdgrid, psi, nxeqd, nyeqd, fpsiw,
     &   psio, ro, zo, qpsiw, eqdsk, psi_tor_max, myid)

      implicit none

      integer nw, nh, myid

      character(80):: ntitle(5)*8
      character(8) :: eqdsrce*40
      
      CHARACTER(128) :: eqdsk

      integer i, j
      integer nxeqd, nyeqd

      real psio, ro, zo, test
      real  zsep, rsep, sum, dpsii, qval, rhomax
      real dpsi, psisep, redeqd, reqd, ydimeqd
!reqd=rcentr
      real zax1, zax2, xax1, xax2, ymideqd, xdimeqd,
     &    toteqd, beqd, psimx2, psimx1, zma, rma, psi_tor_max

      real psigrid(nw), rhoeqdsk(nw), psi(nw,nh), qpsi(nw), qpsiw(nw)
      real psigridw(nw), rhoeqdskw(nw), agrid(nw)
      real fpsi(nw), presspsi(nw), ffppsi(nw), pppsi(nw)
      real fpsiw(nw)

      real psilim, psimag

      real dyneqd, dxneqd, rmhdgrid(nw), zmhdgrid(nh)
      real rmin, rmax, zmin, zmax

      call plasma_state_eq(nw, nh, ntitle, nxeqd ,nyeqd, eqdsrce,
     &   xdimeqd, ydimeqd, reqd, redeqd, ymideqd,
     &   rma, zma, psimag, psilim, beqd,
     &   toteqd, psimx1, psimx2, xax1, xax2,
     &   zax1, zax2, psisep, rsep, zsep, fpsi,
     &   presspsi, ffppsi, pppsi, psi, qpsi, eqdsk, myid)

c
c --- done reading eqdsk file
c --- set up the mhdgrid(s)
c
      rmin = redeqd
      rmax = redeqd + xdimeqd

      dxneqd = (rmax - rmin) / (nxeqd - 1)
      do i = 1, nxeqd
         rmhdgrid(i) = rmin + (i - 1) * dxneqd
      end do

      zmin = - ydimeqd / 2.0
      zmax =   ydimeqd / 2.0

      dyneqd = (zmax - zmin) / (nyeqd - 1)
      do j = 1, nyeqd
         zmhdgrid(j) = zmin + (j - 1) * dyneqd
      end do

 1312 format(i10, 1p,8e12.4)
  310 format(1p,6e12.4)

      do i = 1, nxeqd
         do j = 1, nyeqd
           psi(i,j) = psilim - psi(i,j)
         end do
      end do

      psio = psilim - psimag
      ro = rma
      zo = zma

c
c --- set up the psi grid. note that edge is psigrid(1,ieqdsk)
c --- and mag axis is psigrid(nw,ieqdsk)
c

       dpsi=(psimag - psilim) / (nxeqd - 1)
       psigrid(1) = psilim
       do j = 2, nxeqd-1
           psigrid(j) = psigrid(j-1) + dpsi
       end do

       psigrid(nxeqd)=psimag

*-----------------------------------------
* --- Toroidal flux by integrating q:
*-----------------------------------------
c --- form rho from info on eqdsk. use rho*drho=q*dpsi/bt0
c --- which becomes rho=sqrt(2*intg(q*dpsi)/bt0)
c --- psigrid(nw,i) is axis,psigrid(1,i) is edge
c --- due to coarseness of grid there may be some inaccuracy here
c
      rhoeqdsk(nxeqd) = 0.0
      dpsii = psigrid(2) - psigrid(1)
      sum = 0.0
      do j = nxeqd - 1, 1, -1 !JCW rho from eqdsk. doesnt work for mirrors
          qval = 0.5 * (qpsi(j) + qpsi(j+1))
          sum = sum + dpsii * qval
          rhoeqdsk(j) = sqrt(abs(2. * sum / beqd))
      end do
      if (qpsi(1)==0.) then
c        q = 0: a mirror
         rhoeqdsk=sqrt(psigrid)
      end if
      rhomax = rhoeqdsk(1)
      psi_tor_max = rhomax**2 * beqd / 2.
      
      do j = 1, nxeqd
          rhoeqdsk(j) = rhoeqdsk(j) / rhomax
      end do

      do j = 1, nxeqd
         psigridw(j) =   psigrid(nxeqd + 1 - j)
         rhoeqdskw(j) = rhoeqdsk(nxeqd + 1 - j)
         fpsiw(j) = fpsi(nxeqd + 1 - j)
         qpsiw(j) = qpsi(nxeqd + 1 - j)
         agrid(j) = (psigridw(j) - psimag) / (psilim - psimag)
         test = psio * agrid(j)
         if (j.eq.1) agrid(j) = 0.0
      end do

  692 format(4(2x,1p,e12.4))
  700 format(2i10)

      return
      end
c
c***************************************************************************
c

      subroutine deriv_r(f, id, jd, i, j, imax, jmax, rg, dfdr, d2fdr2)

      implicit none

      integer id, jd, i, j, imax, jmax
      real f(id, jd), rg(id), dfdr, d2fdr2

      if(i .ne. 1 .and. i .ne. imax)then
         dfdr = (f(i+1, j) - f(i-1, j)) / (rg(i+1) - rg(i-1))
         d2fdr2 = (f(i+1, j) - 2.0 * f(i,j) + f(i-1, j)) /
     &              (rg(i+1) - rg(i))**2
      end if

      if(i .eq. 1)then
         dfdr = (f(i+1, j) - f(i, j)) / (rg(i+1) - rg(i))
         d2fdr2 = (f(i+2, j) - 2.0 * f(i+1,j) + f(i, j)) /
     &              (rg(i+1) - rg(i))**2
      end if

      if(i .eq. imax)then
         dfdr = (f(i, j) - f(i-1, j)) /  (rg(i) - rg(i-1))
         d2fdr2 = (f(i, j) - 2.0 * f(i-1,j) + f(i-2, j)) /
     &              (rg(i) - rg(i-1))**2
      end if

      return
      end

c
c***************************************************************************
c
      subroutine deriv_z(f, id, jd, i, j, imax, jmax, zg, dfdz, d2fdz2)

      implicit none

      integer id, jd, i, j, imax, jmax
      real f(id, jd), zg(jd), dfdz, d2fdz2

      if(j .ne. 1 .and. j .ne. jmax)then
         dfdz = (f(i, j+1) - f(i, j-1)) / (zg(j+1) - zg(j-1))
         d2fdz2 = (f(i, j+1) - 2.0 * f(i,j) + f(i, j-1)) /
     &      (zg(j+1) - zg(j))**2
      end if

      if(j .eq. 1)then
         dfdz = (f(i, j+1) - f(i, j)) / (zg(j+1) - zg(j))
         d2fdz2 = (f(i, j+2) - 2.0 * f(i,j+1) + f(i, j)) /
     &      (zg(j+1) - zg(j))**2
      end if

      if(j .eq. jmax)then
         dfdz = (f(i, j) - f(i, j-1)) /  (zg(j) - zg(j-1))
         d2fdz2 = (f(i, j) - 2.0 * f(i,j-1) + f(i, j-2)) /
     &      (zg(j) - zg(j-1))**2
      end if

      return
      end

c
c***************************************************************************
c

      subroutine deriv_x_eq(f, x, jd, j, jmax, dfdx)

      implicit none

      integer jd, j, jmax
      real f(jd), x(jd), dfdx

      if(j .ne. 1 .and. j .ne. jmax)
     &   dfdx = (f(j+1) - f(j-1)) / (x(j+1) - x(j-1))
      if(j .eq. 1)
     &   dfdx = (f(j+1) - f(j)) / (x(j+1) - x(j))
      if(j .eq. jmax)
     &   dfdx = (f(j) - f(j-1)) /  (x(j) - x(j-1))

      return
      end

c
c***************************************************************************
c

      subroutine smooth2d_(nsmooth, f, nxmx, nymx, nnodex, nnodey, work)

      implicit none

      integer nxmx, nymx, i, j, nnodex, nnodey, nsmooth, n
      
      real f(nxmx, nymx), work(nxmx, nymx)      
      
      do n = 1, nsmooth
          do j = 2, nnodey - 1
             do i = 2, nnodex - 1
                work(i,j) = 0.5 * (f(i,j)
     &            + 0.25 * (f(i+1,j) + f(i-1,j) + f(i,j-1) +f(i,j+1)))
             end do
          end do
          do j = 2, nnodey - 1
             do i = 2, nnodex - 1
                f(i,j) = work(i,j)
             end do
          end do
      end do

      return
      end

c
c***************************************************************************
c

      subroutine plasma_state_eq(nw, nh, ntitle, nxeqd ,nyeqd, eqdsrce,
     &   xdimeqd, ydimeqd, reqd, redeqd, ymideqd,
     &   rma, zma, psimag, psilim, beqd,
     &   toteqd, psimx1, psimx2, xax1, xax2,
     &   zax1, zax2, psisep, rsep, zsep, fpsi,
     &   presspsi, ffppsi, pppsi, psi, qpsi, eqdsk, myid)

      implicit none

      integer nw, nh, myid
      integer j, l
      integer nxeqd, nyeqd, ipestg

      character(80):: ntitle(5)*8
      character(8):: dati, eqdsrce*40
      CHARACTER(128) :: eqdsk

      real fpsi(nw), presspsi(nw), ffppsi(nw), pppsi(nw)
      real psi(nw, nh), qpsi(nw)
      real zax1, zax2, xax1, xax2, ymideqd, xdimeqd,
     &     toteqd, beqd, psimx2, psimx1, zma, rma
      real zsep, rsep
      real psilim, psimag
      real psisep, redeqd, reqd, ydimeqd

*     -------------------
*     read the eqdsk file
*     -------------------

      open (unit=5, status = 'OLD', file =eqdsk, form ='formatted')
      rewind (5)

      read (5, 8190) (ntitle(j),j=1,5), dati, ipestg,
     &                                      nxeqd ,nyeqd, eqdsrce
      read(5,8200) xdimeqd, ydimeqd, reqd, redeqd, ymideqd
      read(5,8200) rma, zma, psimag, psilim, beqd
      read(5,8200) toteqd, psimx1, psimx2, xax1, xax2
      read(5,8200) zax1, zax2, psisep, rsep, zsep
      read(5,8200) (fpsi(j), j = nxeqd, 1, -1)
      read(5,8200) (presspsi(j), j = nxeqd, 1, -1)
      read(5,8200) (ffppsi(j), j = nxeqd, 1, -1)
      read(5,8200) (pppsi(j), j = nxeqd, 1, -1)
      read(5,8200) ((psi(l,j), l = 1,nxeqd),j = 1, nyeqd)
      read(5,8200) (qpsi(j), j = nxeqd, 1, -1)      
      close (5)
      
   10 format (5i10)
 8190 format(6a8,3i4,t73,a)
 8200 format(5e16.9)
 8210 format(2i5)
 8235 format(4(2x,i5))

      return
      end
