      subroutine run_rf2x(nmodesx, nmodesy, rwleft, rwright,
     &   ytop, ybottom, myid, nxdim, nydim,
     &   rt, b0, rho,
     &   redotje, redotji,
     &   redotj1, redotj2,
     &   redotj3, redotj4,
     &   redotj5, redotj6,
     &   xjprl,  wdote,
     &   wdoti1, wdoti2,
     &   wdoti3, wdoti4,
     &   wdoti5, wdoti6, rhomax)
      
      use text_io
      use size_mod
      
      implicit none

      integer::  nxdim, nydim, myid
      integer n

      integer nxmx, nymx, ieq

      integer mkdim1, mkdim2

      integer nkdim1, nkdim2, nkx1, nkx2, nldim, nldim3,
     1   nky1, nky2, iant

      integer nrhomax
      integer nnodex_fine, nnodey_fine

      parameter (nnodex_fine = 500)
      parameter (nnodey_fine = 500)
      

*     -------------------------------------------------------------------
*     450 x 450 modes:
*     IMPORTANT: These numer must match EXACTLY those in main program!!!!
*     -------------------------------------------------------------------
c      parameter (nmodesmax = 450)
c      parameter (mmodesmax = 450)
      
      

      parameter (nxmx = nmodesmax)
      parameter (nymx = mmodesmax)
      parameter (nrhomax = nmodesmax * 2)

      parameter (nkdim1 = - nmodesmax / 2)
      parameter (nkdim2 =   nmodesmax / 2)

      parameter (mkdim1 = - mmodesmax / 2)
      parameter (mkdim2 =   mmodesmax / 2)

      parameter (nldim  = nxmx * nymx)
      parameter (nldim3 = 3 * nldim)



      real rhomax

      real gaussian_ne, gaussian_te, gaussian_ti1, gaussian_ti2,
     &   gaussian_ti3


      integer nmodesx, nmodesy,
     &    inu, iprint, iexact,
     &    nstep, nabs,
     &    isigma, itemp,
     &    nfreqm,  nkzm,
     &    idens,  iabsorb,
     &    nzfun, nnodex, nnodey, i, j,
     &    iflag, liw, lw, nrhs, icenter

      integer nnoderho

      integer m, nphi, iflag_gammab

      real xant, te0,
     &    xwall, xnwall,
     &    epszet, amu1, amu2, z1, z2, eta,
     &    b0, rt, ytop, ybottom, aplasm, xnlim, 
     &    xn0, flat, b1rat, b2rat, curdnx, curdny, curdnz,
     &    xbnch, 
     &    rhoplasm,
     &    dfreq,  dkz, reomg1, reomg2, reomg3,
     &    r0, adip, efold,
     &    amu3, z3, eta3,
     &    q0, prfin,
     &    alim, grad, qavg0, ymax,
     &    ekappa, xiota0, rholim, psilim, psimol, yant,
     &    rwleft, rwright, xwleft, psi_lim, psi1

      real xktau, xkrho, rant, xnphi
      real rlim

      real domgk, 
     &   vthi10, vthi, rnz, xn2, eta2,
     &   eta1, xmh, xme, 
     &   clight, xmu0, xlnlam,
     &   omgci10, xmax, qe,i3, pi, eps0, xn3, qi3,
     &   costh, sinth, radius, rnx,  rny, rnphi, twopi

      real capr(nxmx), xprime(nxmx), x(nxmx), dx, dxc


      integer maxpair, npair
      parameter (maxpair = nnodex_fine * nnodey_fine)
      integer, allocatable :: ipair(:, :)
      real, allocatable :: wpair(:, :)

      real rhon(nrhomax),   wdoti1avg(nrhomax), wdoti2avg(nrhomax),
     &  wdoti3avg(nrhomax), wdoti4avg(nrhomax), wdoti5avg(nrhomax),
     &  wdoti6avg(nrhomax),
     &  wdoteavg(nrhomax),  wdotavg(nrhomax), drho
     
      real wdoti1_dvol(nrhomax), wdoti2_dvol(nrhomax),
     &     wdoti3_dvol(nrhomax), wdoti4_dvol(nrhomax), 
     &     wdoti5_dvol(nrhomax), wdoti6_dvol(nrhomax),
     &     wdote_dvol(nrhomax)
     
      real redotj1_dvol(nrhomax), redotj2_dvol(nrhomax),
     &     redotj3_dvol(nrhomax), redotj4_dvol(nrhomax),
     &     redotj5_dvol(nrhomax), redotj6_dvol(nrhomax),
     &     redotje_dvol(nrhomax)
     
      real capr_bpol_mid(nrhomax)
      real capr_bpol_mid2(nxmx, nymx)

      real fyavg(nrhomax), qhat, omgte, omgti

      real redotj1avg(nrhomax), redotj2avg(nrhomax),
     &     redotjeavg(nrhomax), redotj3avg(nrhomax),
     &     redotj4avg(nrhomax),
     &     redotj5avg(nrhomax), redotj6avg(nrhomax),
     &     redotjsavg(nrhomax),
     &     redotjiavg(nrhomax), xjprlavg(nrhomax) 
      real darea(nrhomax), dvol(nrhomax), volume(nrhomax)

      real xjprl_int(nrhomax), fyp_int(nrhomax), redotje_int(nrhomax)
      
      real redotji1_int(nrhomax), redotji2_int(nrhomax),
     &     redotji3_int(nrhomax), redotji4_int(nrhomax), 
     &     redotji5_int(nrhomax), redotji6_int(nrhomax)
     
      real wdote_int(nrhomax),
     &     wdoti1_int(nrhomax), wdoti2_int(nrhomax), 
     &     wdoti3_int(nrhomax), wdoti4_int(nrhomax),
     &     wdoti5_int(nrhomax), wdoti6_int(nrhomax)
     
     

      real fypavg(nrhomax), fypi1avg(nrhomax), fypi2avg(nrhomax),
     &     fypeavg(nrhomax), fypi3avg(nrhomax)
      real vyavg(nrhomax),  vyi1avg(nrhomax),  vyi2avg(nrhomax)
      real rhomavg(nrhomax)

      real drhodx, drhodxx, drhody, drhodyy, gradrho

      real dxpsi, dxxpsi, dxypsi, dypsi, dyypsi
        

      real rho(nxdim, nydim), theta(nxmx, nymx),
     &     rhohatx(nxmx, nymx), rhohaty(nxmx, nymx),
     &     theta0(nxmx, nymx),
     &     bx(nxmx, nymx), by(nxmx, nymx), bz(nxmx, nymx),
     &     btau(nxmx, nymx), bzeta(nxmx, nymx),
     &     dxdth(nxmx, nymx), dzdth(nxmx, nymx), xntau(nxmx, nymx),
     &     xn(nxmx, nymx), xkte(nxmx, nymx),
     &     omgce(nxmx, nymx),
     &     omgci1(nxmx, nymx), omgci2(nxmx, nymx), omgci3(nxmx, nymx),
     &     omgpe2(nxmx, nymx),
     &     omgp12(nxmx, nymx), omgp22(nxmx, nymx), omgp32(nxmx, nymx),
     &     xiota(nxmx, nymx), xlprl(nxmx, nymx),
     &     xlprl_e(nxmx, nymx), rho_tor2d(nxmx, nymx)
     
      real dxbx, dxxbx, dxybx, dybx, dyybx
      real dxby, dxxby, dxyby, dyby, dyyby
      real dxbz, dxxbz, dxybz, dybz, dyybz
     
      real dxbmod, dxxbmod, dxybmod, dybmod, dyybmod
          
          
      real wdote(nxdim, nydim), wdoti1(nxmx, nymx),
     &     wdoti2(nxmx, nymx), wdoti3(nxmx, nymx), wdot(nxmx, nymx)
      real wdoti4(nxdim, nydim), wdoti5(nxmx, nymx),
     &     wdoti6(nxmx, nymx)

      real xjprl(nxdim, nydim), xjtot, fyptot

      real redotj1(nxdim, nydim), redotj2(nxdim, nydim),
     &     redotj3(nxdim, nydim), redotj4(nxdim, nydim),
     &     redotj5(nxdim, nydim), redotj6(nxdim, nydim),
     &     redotje(nxdim, nydim), redotji(nxdim, nydim)

      real redotjs(nxmx, nymx)

      real betan, betan2, betan3, betate, betati, betati2,
     &    betati3, taue

      real yprimec(nymx), ycourse(nymx),
     &     yprime(nymx), y(nymx), dy, dyc


!------------------end of declarations----------------------------------

*     ---------------------------------
*     set default values of input data:
*     ---------------------------------

      nnoderho = nmodesx/2 !50  !JCW bad magic number

      rant = 1.6

      psilim = .99
      psimol = 0.90

      yant = .1

      inu = 0
      iprint = 50
      iexact = 1
      xwall = 0.0000E+00

      epszet = 1.0000E-07
      nphi = 33
      amu1 = 2.0000E+00
      amu2 = 1.0000E+00
      z1 = 1.0000E+00
      z2 = 1.0000E+00
      eta = 4.5000E-01
      q0 = 1.0
      ekappa = 2.0

      ymax = 0.0
      aplasm = 7.0000E-01
      alim = 100.0
      grad = 0.0

      xn0 = 3.1100E+19
      flat = 0.0000E+00
      b1rat = 7.0000E-01
      b2rat = 1.3000E+00
      curdnx = 0.0000E+00
      curdny = 1.0
      curdnz = 0.0000E+00
      prfin = 0.0
      nstep  = 16
      nabs = 2
      xbnch = 0.0000E+00

      isigma = 1
      nzfun = 1
      qavg0 = 1.0
      iabsorb = 2
      itemp = 0

      xnlim  = 0.0000E+00

      nfreqm = 1
      dfreq = 0.0000E+00
      nkzm = 1
      dkz = 0.0000E+00
      idens = 0
      r0 = 2.3000E+00
      adip = 0.0000E+00
      efold = 0.0000E+00
      amu3 = 1.2000E+01
      z3 = 6.0000E+00
      eta3 = 4.6600E-02


      nrhs = 1

      nkx2 = nmodesx / 2
      nkx1 = - nmodesx / 2 + 1
      nnodex = nmodesx


      nnodey = nmodesy

      icenter = nnodex / 2

      if (qavg0 .ne. 0.0) xiota0 = 1./qavg0

      rholim = sqrt(psilim)


      qhat = qavg0


      eps0 = 8.85e-12
      pi = 3.141592654
      twopi = 2. * pi
      xlnlam = 20.0
      xmu0 = 1.26e-06
      clight = 1.0 / sqrt(eps0 * xmu0)
      xmax = rwright - rwleft
      ymax = ytop - ybottom

      xn2 = xn0 * eta
      eta2 = xn2 / xn0
      xn3 = xn0 * eta3

      xwleft = rwleft - rt

*--------------------------------------------
*     Define x mesh: x(i), xprime(i), capr(i)
*     xprime: 0 to xmax
*     x(i) : -xmax / 2.0   to   xmax / 2.0
*--------------------------------------------
      dx = xmax / nnodex
      do i = 1, nnodex
         xprime(i) = (i-1) * dx + dx / 2.0
c--   Note: the code gives slightly smoother results with dx/2.0 added

         x(i) = xprime(i) + xwleft
         capr(i) = rt + x(i)

      end do


*--------------------------------------------
*     Define y mesh: y(j), yprime(j)
*     yprime: 0 to ymax
*     y(j) : -ymax / 2.0   to   ymax / 2.0
*--------------------------------------------
      dy = ymax / nnodey
      do j = 1, nnodey
         yprime(j) = (j-1) * dy + dy / 2.0

c--      Note: the code gives slightly smoother results with dy/2.0 added

         y(j) = yprime(j) + ybottom
      end do


*-----------------------
*     define theta0(i,j)
*-----------------------
      do i = 1, nnodex
         do j = 1, nnodey
            if(y(j) .ne. 0.0 .or. x(i) .ne. 0.0) then
               theta0(i,j) = atan2(y(j), x(i))
               if(theta0(i,j) .ge. 0.0) theta(i,j) = theta0(i,j)
               if(theta0(i,j) .lt. 0.0) theta(i,j) =
     &                                       theta0(i,j) + twopi
            end if
         end do
      end do



*-----------------------------
*     Define rho mesh: rhon(n)
*     rhon: 0 to rhomax
*-----------------------------

c      rhomax = 1.0
      drho = rhomax / (nnoderho - 1)
#ifdef DEBUG
      write(*,*) 'rhomax',rhomax,drho
#endif
      do n = 1, nnoderho
         rhon(n) = (n-1) * drho
      end do

      
*     --------------------------------------------------------------
*     Weights of the flux surface averages and differential volumes,
*     on a fine 2-D grid
*     --------------------------------------------------------------
      allocate(ipair(3, maxpair), wpair(0:5, maxpair))
      call flux_weights(rho, nxmx, nymx, nnodex, nnodey, dx, dy,
     &   rt + xwleft, xmax, ymax, nnodex_fine, nnodey_fine,
     &   nnoderho, drho, nrhomax, maxpair, npair, ipair, wpair,
     &   dvol, darea)

*     --------------------------------------------
*     Calculate the integrated volume on even mesh:
*     --------------------------------------------     
      
      volume = 0.0
            
      volume(1) = 0.0      
      do n = 1, nnoderho - 1
         volume(n+1) = volume(n) + dvol(n)
      end do
           


*     -------------------------
*     Do flux surface averages:
*     -------------------------

      call fluxavg2(redotje, redotjeavg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(redotj1, redotj1avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(redotj2, redotj2avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(redotj3, redotj3avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(redotj4, redotj4avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(redotj5, redotj5avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(redotj6, redotj6avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(redotji, redotjiavg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(xjprl, xjprlavg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(wdote, wdoteavg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(wdoti1, wdoti1avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(wdoti2, wdoti2avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(wdoti3, wdoti3avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(wdoti4, wdoti4avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(wdoti5, wdoti5avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(wdoti6, wdoti6avg, nxmx, nymx, nrhomax,
     &   nnoderho, npair, ipair, wpair, dvol)
*     --------------------------------------------
*     Integrate flux averaged quantities over rhon:
*     --------------------------------------------

      call rhograte(rhon, xjprlavg, 1, nnoderho, xjprl_int, 
     &                                               nrhomax, darea)
     
      call rhograte(rhon, redotjeavg, 1, nnoderho, redotje_int, 
     &                                                nrhomax, dvol)
      call rhograte(rhon, redotj1avg, 1, nnoderho, redotji1_int, 
     &                                                nrhomax, dvol)
      call rhograte(rhon, redotj2avg, 1, nnoderho, redotji2_int, 
     &                                                nrhomax, dvol)
      call rhograte(rhon, redotj3avg, 1, nnoderho, redotji3_int, 
     &                                                nrhomax, dvol)
      call rhograte(rhon, redotj4avg, 1, nnoderho, redotji4_int, 
     &                                                nrhomax, dvol)
      call rhograte(rhon, redotj5avg, 1, nnoderho, redotji5_int, 
     &                                                nrhomax, dvol)
      call rhograte(rhon, redotj6avg, 1, nnoderho, redotji6_int, 
     &                                                nrhomax, dvol)
     
     
      call rhograte(rhon, wdoteavg,  1, nnoderho, wdote_int, 
     &                                                nrhomax, dvol)
      call rhograte(rhon, wdoti1avg, 1, nnoderho, wdoti1_int, 
     &                                                nrhomax, dvol) 
      call rhograte(rhon, wdoti2avg, 1, nnoderho, wdoti2_int, 
     &                                                nrhomax, dvol) 
      call rhograte(rhon, wdoti3avg, 1, nnoderho, wdoti3_int, 
     &                                                nrhomax, dvol) 
      call rhograte(rhon, wdoti4avg, 1, nnoderho, wdoti4_int, 
     &                                                nrhomax, dvol) 
      call rhograte(rhon, wdoti5avg, 1, nnoderho, wdoti5_int, 
     &                                                nrhomax, dvol) 
      call rhograte(rhon, wdoti6avg, 1, nnoderho, wdoti6_int, 
     &                                                nrhomax, dvol)
     
     
      wdoti1_dvol = 0.0 
      wdoti2_dvol = 0.0
      wdoti3_dvol = 0.0
      wdoti4_dvol = 0.0
      wdoti5_dvol = 0.0
      wdoti6_dvol = 0.0
      wdote_dvol  = 0.0
     
      redotj1_dvol = 0.0
      redotj2_dvol = 0.0
      redotj3_dvol = 0.0
      redotj4_dvol = 0.0
      redotj5_dvol = 0.0
      redotj6_dvol = 0.0
      redotje_dvol = 0.0
     
      do n = 1, nnoderho - 1

         wdoti1_dvol(n+1) = wdoti1avg(n) * dvol(n) 
         wdoti2_dvol(n+1) = wdoti2avg(n) * dvol(n)
         wdoti3_dvol(n+1) = wdoti3avg(n) * dvol(n)
         wdoti4_dvol(n+1) = wdoti4avg(n) * dvol(n)
         wdoti5_dvol(n+1) = wdoti5avg(n) * dvol(n)
         wdoti6_dvol(n+1) = wdoti6avg(n) * dvol(n)
         wdote_dvol (n+1) = wdoteavg(n)  * dvol(n)
     
         redotj1_dvol(n+1) = redotj1avg(n) * dvol(n)
         redotj2_dvol(n+1) = redotj2avg(n) * dvol(n)
         redotj3_dvol(n+1) = redotj3avg(n) * dvol(n)
         redotj4_dvol(n+1) = redotj4avg(n) * dvol(n)
         redotj5_dvol(n+1) = redotj5avg(n) * dvol(n)
         redotj6_dvol(n+1) = redotj6avg(n) * dvol(n)
         redotje_dvol(n+1) = redotjeavg(n) * dvol(n)
      end do      
                    
*     --------------------------------
*     Open and write SWIM output file:
*     --------------------------------
      if (myid.eq.0) then        
                  
         open(unit=99, file='out_swim', status='unknown',
     &                                              form='formatted')
         
            write(99, 309) nnoderho
            call put_reals(99, rhon(1:nnoderho))
         
            call put_reals(99, dvol(1:nnoderho - 1))
         
            call put_reals(99, redotje_int(1:nnoderho))
            call put_reals(99, redotji1_int(1:nnoderho))
            call put_reals(99, redotji2_int(1:nnoderho))
            call put_reals(99, redotji3_int(1:nnoderho))
            call put_reals(99, redotji4_int(1:nnoderho))
            call put_reals(99, redotji5_int(1:nnoderho))
            call put_reals(99, redotji6_int(1:nnoderho))


            call put_reals(99, wdote_int(1:nnoderho))
            call put_reals(99, wdoti1_int(1:nnoderho))
            call put_reals(99, wdoti2_int(1:nnoderho))
            call put_reals(99, wdoti3_int(1:nnoderho))
            call put_reals(99, wdoti4_int(1:nnoderho))
            call put_reals(99, wdoti5_int(1:nnoderho))
            call put_reals(99, wdoti6_int(1:nnoderho))
            
            call put_reals(99, redotje_dvol(1:nnoderho))
            call put_reals(99, redotj1_dvol(1:nnoderho))
            call put_reals(99, redotj2_dvol(1:nnoderho))
            call put_reals(99, redotj3_dvol(1:nnoderho))
            call put_reals(99, redotj4_dvol(1:nnoderho))
            call put_reals(99, redotj5_dvol(1:nnoderho))
            call put_reals(99, redotj6_dvol(1:nnoderho))


            call put_reals(99, wdote_dvol(1:nnoderho))
            call put_reals(99, wdoti1_dvol(1:nnoderho))
            call put_reals(99, wdoti2_dvol(1:nnoderho))
            call put_reals(99, wdoti3_dvol(1:nnoderho))
            call put_reals(99, wdoti4_dvol(1:nnoderho))
            call put_reals(99, wdoti5_dvol(1:nnoderho))
            call put_reals(99, wdoti6_dvol(1:nnoderho))
                         
         close (99)      
                 
                  
         write(38, 309) nnodex, nnodey
         write(38, 310) psilim
         call put_reals(38, x(1:nnodex))
         call put_reals(38, y(1:nnodey))
         call put_reals(38, capr(1:nnodex))

         call put_reals(38, rho(1:nnodex, 1:nnodey))
         call put_reals(38, theta(1:nnodex, 1:nnodey))
        

         write(38, 309) nnoderho
         call put_reals(38, rhon(1:nnoderho))
         
         call put_reals(38, dvol(1:nnoderho))
         call put_reals(38, volume(1:nnoderho))
         
         call put_reals(38, redotjeavg(1:nnoderho))
         call put_reals(38, redotj1avg(1:nnoderho))
         call put_reals(38, redotj2avg(1:nnoderho))
         call put_reals(38, redotj3avg(1:nnoderho))
         call put_reals(38, redotj4avg(1:nnoderho))
         call put_reals(38, redotj5avg(1:nnoderho))
         call put_reals(38, redotj6avg(1:nnoderho))
         call put_reals(38, redotjiavg(1:nnoderho))

         call put_reals(38, xjprlavg(1:nnoderho))
         call put_reals(38, xjprl_int(1:nnoderho))
         
         call put_reals(38, wdoteavg(1:nnoderho))
         call put_reals(38, wdoti1avg(1:nnoderho))
         call put_reals(38, wdoti2avg(1:nnoderho))
         call put_reals(38, wdoti3avg(1:nnoderho))
         call put_reals(38, wdoti4avg(1:nnoderho))
         call put_reals(38, wdoti5avg(1:nnoderho))
         call put_reals(38, wdoti6avg(1:nnoderho))
         
                

         call put_reals(38, redotje_int(1:nnoderho))
         call put_reals(38, redotji1_int(1:nnoderho))
         call put_reals(38, redotji2_int(1:nnoderho))
         call put_reals(38, redotji3_int(1:nnoderho))
         call put_reals(38, redotji4_int(1:nnoderho))
         call put_reals(38, redotji5_int(1:nnoderho))
         call put_reals(38, redotji6_int(1:nnoderho))

         call put_reals(38, wdote_int(1:nnoderho))
         call put_reals(38, wdoti1_int(1:nnoderho))
         call put_reals(38, wdoti2_int(1:nnoderho))
         call put_reals(38, wdoti3_int(1:nnoderho))
         call put_reals(38, wdoti4_int(1:nnoderho))
         call put_reals(38, wdoti5_int(1:nnoderho))
         call put_reals(38, wdoti6_int(1:nnoderho))


         call put_reals(38, redotje_dvol(1:nnoderho))
         call put_reals(38, redotj1_dvol(1:nnoderho))
         call put_reals(38, redotj2_dvol(1:nnoderho))
         call put_reals(38, redotj3_dvol(1:nnoderho))
         call put_reals(38, redotj4_dvol(1:nnoderho))
         call put_reals(38, redotj5_dvol(1:nnoderho))
         call put_reals(38, redotj6_dvol(1:nnoderho))


         call put_reals(38, wdote_dvol(1:nnoderho))
         call put_reals(38, wdoti1_dvol(1:nnoderho))
         call put_reals(38, wdoti2_dvol(1:nnoderho))
         call put_reals(38, wdoti3_dvol(1:nnoderho))
         call put_reals(38, wdoti4_dvol(1:nnoderho))
         call put_reals(38, wdoti5_dvol(1:nnoderho))
         call put_reals(38, wdoti6_dvol(1:nnoderho))
         
      end if
     

  310 format(1p,6e12.4)
  309 format(10i10)
  311 format(1p,10e12.4)



      deallocate(ipair, wpair)

      return
      end

c
c***************************************************************************
c


      subroutine intplt(xgiv, ygiv, fout, nx, ny, f, 
     &   nxmax, nymax, dx, dy)

      implicit none

      integer nx, ny, nxmax, nymax, n, m
      real x, y, xgiv, ygiv, dx, dy, zeta, eta
      complex f(nxmax, nymax), fout, a, b, c, d


      x = abs(xgiv)
      y = abs(ygiv)
      fout = 0.0

      n = int(x / dx) + 1
      m = int(y / dy) + 1
               
      if (n .ge. nx) return
      if (m .ge. ny) return
      if (m<0) write(*,*) 'ygiv',y,m,dy
      zeta = (x - (n - 1) * dx) / dx
      eta  = (y - (m - 1) * dy) / dy

      a = f(n, m)
      b = f(n+1 ,m) - f(n, m)
      c = f(n, m+1) - f(n, m)
      d = f(n+1, m+1) + f(n, m) - f(n+1, m) - f(n, m+1)

      fout = a + b * zeta + c * eta + d * zeta * eta

      return

      end

c
c***************************************************************************
c
      subroutine intplt_re(xgiv, ygiv, fout, nx, ny, f, 
     &   nxmax, nymax, dx, dy)

      implicit none

      integer nx, ny, nxmax, nymax, n, m
      real x, y, xgiv, ygiv, dx, dy, zeta, eta
      real f(nxmax, nymax), fout, a, b, c, d


      x = abs(xgiv)
      y = abs(ygiv)
      fout = 0.0

      n = int(x / dx) + 1
      m = int(y / dy) + 1
               
      if (n .ge. nx) return
      if (m .ge. ny) return

      zeta = (x - (n - 1) * dx) / dx
      eta  = (y - (m - 1) * dy) / dy

      a = f(n, m)
      b = f(n+1 ,m) - f(n, m)
      c = f(n, m+1) - f(n, m)
      d = f(n+1, m+1) + f(n, m) - f(n+1, m) - f(n, m+1)

      fout = a + b * zeta + c * eta + d * zeta * eta

      return

      end
      
c
c***************************************************************************
c
      subroutine intplt_to_cql3d(x, y, fout, nx, ny, nz, f, 
     &   nxmax, nymax, nzmax, xa, ya, k)
      ! 2D linear interpolation
      implicit none

      integer, intent(in)::  nx, ny, nz, nxmax, nymax, nzmax, k
      real, intent(in):: x, y, f(nxmax, nymax, nzmax)
      real, intent(in):: xa(nxmax), ya(nymax)
      real, intent(out):: fout

      integer:: n, m
      real:: xgiv, ygiv, zeta, eta, dx, dy, xmax, ymax, xmin, ymin
      real:: a, b, c, d
      
      fout = 0.0      !default return
      a = 0. ; b=0. ; c=0. ; d=0.
      xmin = xa(1)
      xmax = xa(nx)      
      ymin = ya(1)
      ymax = ya(ny)
      
      if(x <= xmax .and. x >= xmin .and. y <= ymax .and. y >= ymin) then
      
         dx = (xmax - xmin) / (nx - 1)
         dy = (ymax - ymin) / (ny - 1)

         n = int((x - xmin) / dx) + 1
         m = int((y - ymin) / dy) + 1
               
         zeta = (x - (xmin + (n - 1) * dx)) / dx
         eta  = (y - (ymin + (m - 1) * dy)) / dy

         a = f(n, m, k)
         if (n<nx) b = f(n+1 ,m, k) - f(n, m, k)
         if (m<ny) c = f(n, m+1, k) - f(n, m, k)
         if (n<nx .and. m<ny) then
            d = f(n+1, m+1, k) + f(n, m, k) -f(n+1, m, k) - f(n, m+1, k)
         end if
         fout = a + b * zeta + c * eta + d * zeta * eta
         
      end if

      return

      end


c
c***************************************************************************
c

      subroutine intplt2(xgiv, ygiv, fout, nx, ny, f, nxmax, nymax, dx,
     &   dy)

      implicit none

      integer nx, ny, nxmax, nymax, i, j
      real x, y, xgiv, ygiv, dx, dy, p, q, a, b, c, d, fout
      real a0, a1, a2, a3, a4, a5
      real f(nxmax, nymax)


      x = abs(xgiv)
      y = abs(ygiv)
      fout = 100000.0

      i = int(x / dx) + 1
      j = int(y / dy) + 1

      if (i .ge. nx) return
      if (j .ge. ny) return
      if (i .le. 1) return
      if (j .le. 1) return

      p = (x - (i - 1) * dx) / dx
      q = (y - (j - 1) * dy) / dy

      a0 = .5 * q * (q - 1.)
      a1 = .5 * p * (p - 1.)
      a2 = 1.0 - p**2 - q**2 + p * q
      a3 = .5 * p * (p + 1. - 2. * q)
      a4 = .5 * q * (q + 1. - 2. * p)
      a5 = p * q


      fout = f(i, j-1) * a0 + f(i-1, j) * a1 + f(i,j) * a2
     &     + f(i+1, j) * a3 + f(i, j+1) * a4 + f(i+1, j+1) * a5

      return


      end
      
c
c***************************************************************************
c

      subroutine flux_weights(rho, nxdim, nydim, nnodex, nnodey, dx, dy,
     &   xleft, xmax, ymax, nxf, nyf, nnoderho, drho, nrhodim,
     &   maxpair, npair, ipair, wpair, dvol, darea)

*     Flux surface averages are sums over a fine grid of nxf * nyf points, to
*     which rho and the function are interpolated. The interpolation is
*     linear in the function, so its weights are added up once for each pair
*     of a grid cell and a flux surface:
*        ipair(1:3, k): i, j of the cell and the flux surface n
*        wpair(0:5, k): volume integrals of the interpolation weights of
*                       f(i, j-1), f(i-1, j), f(i, j), f(i+1, j),
*                       f(i, j+1), f(i+1, j+1)
*     Fine points in the outermost cells are left out. There are at most as
*     many pairs as fine points.

      implicit none

      integer nxdim, nydim, nnodex, nnodey, nxf, nyf, nnoderho, nrhodim
      integer maxpair, npair, ipair(3, maxpair)
      real rho(nxdim, nydim), dx, dy, xleft, xmax, ymax, drho
      real wpair(0:5, maxpair), dvol(nrhodim), darea(nrhodim)

      integer i, j, n, l, m1, m2, ic, jc, n1, n2
      integer ix1(nnodex+1), jy1(nnodey+1), bin(nxf)
      real dxf, dyf, twopi, xf, yf, x, y, r
      real p(nxf), q(nyf), vol(nxf), a(0:5, nxf)
      real acc(0:5, nnoderho)

      twopi = 2.0 * 3.141592654
      dxf = xmax / nxf
      dyf = ymax / nyf
      dvol = 0.0
      darea = 0.0
      npair = 0
      acc = 0.0

*     ix1(ic): first fine point in or after cell ic
      ix1 = nxf + 1
      do i = nxf, 1, -1
         xf = (i - 1) * dxf + dxf / 2.0
         ic = int(xf / dx) + 1
         if (ic .le. nnodex) ix1(1:ic) = i
         p(i) = (xf - (ic - 1) * dx) / dx
         vol(i) = dxf * dyf * twopi * (xf + xleft)
      end do
      jy1 = nyf + 1
      do j = nyf, 1, -1
         yf = (j - 1) * dyf + dyf / 2.0
         jc = int(yf / dy) + 1
         if (jc .le. nnodey) jy1(1:jc) = j
         q(j) = (yf - (jc - 1) * dy) / dy
      end do

      do jc = 2, nnodey - 1
         do ic = 2, nnodex - 1
            m1 = ix1(ic)
            m2 = ix1(ic+1) - 1
            n1 = nnoderho + 1
            n2 = 0
            do j = jy1(jc), jy1(jc+1) - 1
               y = q(j)
               do i = m1, m2
                  x = p(i)
                  a(0, i) = .5 * y * (y - 1.)
                  a(1, i) = .5 * x * (x - 1.)
                  a(2, i) = 1.0 - x**2 - y**2 + x * y
                  a(3, i) = .5 * x * (x + 1. - 2. * y)
                  a(4, i) = .5 * y * (y + 1. - 2. * x)
                  a(5, i) = x * y
                  r = rho(ic, jc-1) * a(0, i) + rho(ic-1, jc) * a(1, i)
     &              + rho(ic, jc)   * a(2, i) + rho(ic+1, jc) * a(3, i)
     &              + rho(ic, jc+1) * a(4, i)
     &              + rho(ic+1, jc+1) * a(5, i)
                  bin(i) = int(r / drho) + 1
               end do
               do i = m1, m2
                  n = bin(i)
                  if (n .gt. nnoderho .or. n .lt. 1) cycle
                  n1 = min(n1, n)
                  n2 = max(n2, n)
                  do l = 0, 5
                     acc(l, n) = acc(l, n) + vol(i) * a(l, i)
                  end do
                  dvol(n) = dvol(n) + vol(i)
                  darea(n) = darea(n) + dxf * dyf
               end do
            end do
            do n = n1, n2
               if (all(acc(:, n) .eq. 0.0)) cycle
               npair = npair + 1
               ipair(1, npair) = ic
               ipair(2, npair) = jc
               ipair(3, npair) = n
               wpair(:, npair) = acc(:, n)
               acc(:, n) = 0.0
            end do
         end do
      end do

      end

c
c***************************************************************************
c

      subroutine fluxavg2(f, favg, nxdim, nydim, nrhodim,
     &   nnoderho, npair, ipair, wpair, dvol)

*     Flux surface average of f with the weights from flux_weights

      implicit none

      integer nxdim, nydim, nrhodim, nnoderho, npair, ipair(3, npair)
      integer n, i, j, k
      real f(nxdim, nydim), favg(nrhodim), wpair(0:5, npair)
      real dvol(nrhodim)

      favg = 0.0
      do k = 1, npair
         i = ipair(1, k)
         j = ipair(2, k)
         n = ipair(3, k)
         favg(n) = favg(n)
     &      + f(i, j-1) * wpair(0, k) + f(i-1, j) * wpair(1, k)
     &      + f(i, j)   * wpair(2, k) + f(i+1, j) * wpair(3, k)
     &      + f(i, j+1) * wpair(4, k) + f(i+1, j+1) * wpair(5, k)
      end do

      do n = 1, nnoderho
         if(dvol(n) .ne. 0.0)favg(n) = favg(n) / dvol(n)
      end do

      do n = 2, nnoderho - 1
         if(favg(n) .eq. 0.0)then
            favg(n) = (favg(n-1) + favg(n+1)) / 2.0
         end if
      end do

      if (favg(1) .eq. 0.0) favg(1) = favg(2)
      if (favg(nnoderho) .eq. 0.0) favg(nnoderho) = favg(nnoderho - 1)

      end

c
c***************************************************************************
c


