c
c*******************************************************************
c

      subroutine sftinv_filter(root, x, y, xkx, xky,  
     &   f,
     &   a, nxdim, nydim,
     &   nkdim1, nkdim2, mkdim1, mkdim2, 
     &   nnodex, nnodey, nkx1, nkx2, nky1, nky2, xx, yy, 
     &   myid, nproc, icontxt,
     &   urot,
     &   z, xkte, xkti, xmi, omgrf, omgci, omgce, xkphi,
     &   omgpe2, omgpi2, xme, upshift, nphi, rt, ip, capr, capz, jmid,
     &   n_ono, m_ono, xkperp2_slow_a, xkperp2_fast_a, xkprl_a, P_a, 
     &   xk_cutoff)
      use zfun_mod


      implicit none
      
      CHARACTER(128) :: root      

      integer nxdim, nydim, n, m, i, j, jmid, ipr,
     &   nkdim1, nkdim2, mkdim1, mkdim2, nnodex, nnodey,
     &   nkx1, nkx2, nky1, nky2, myid, nproc, id, ngrid, icontxt
     
      integer upshift, nphi, ip, iprint, imax, n_ono, m_ono
      integer n1, n2, m1, m2

      real x(nxdim), y(nydim), eps0, xmu0, capr(nxdim), capz(nydim)
      real xkx(nkdim1 : nkdim2), xky(mkdim1 : mkdim2)
      real z, xmi, omgrf, clight, va2, vthe, pi, deltax
      real sgn_kprl, vthi, xdebye2, rt, xk_cutoff
      
      complex S, P, R, L, D, aq, bq, cq, Phot, Pcold
      complex sqrt_descr, descrim

      complex Kxx, Kxy, Kzz, delta, deltam, gamma
      
      real urot(nxdim, nydim, 3, 3), kv(3)
     
      real xkphi(nxdim), omgci(nxdim, nydim), omgce(nxdim, nydim), 
     &     xkte(nxdim, nydim), xkti(nxdim, nydim)
      real omgpe2(nxdim, nydim), omgpi2(nxdim, nydim), xme, xk0
     
      real xkalp, xkbet, xkprl, xnprl, xkperp2, cs, xkperp2_eicw, diff
      
      real xkperp2_disp, xkperp, akprl, akprl_min
      complex  xkperp2_1, xkperp2_2
      complex  xkperp2_slow, xkperp2_fast 
      complex xkperp2_slow_a(nxdim, nydim), 
     &        xkperp2_fast_a(nxdim, nydim),
     &        P_a(nxdim, nydim)
      real xkprl_a(nxdim, nydim)
      complex zi, z0, z1, z2, zfunct, zetae, zetat, Kzz_e
           
      complex
     &   f(nxdim, nydim),
     &   a(nkdim1 : nkdim2, mkdim1 : mkdim2)
      complex cexpkxky

      complex xx(nkdim1 : nkdim2, 1 : nxdim),
     &        yy(mkdim1 : mkdim2, 1 : nydim)
     
      common/upcom/akprl_min     
     
c      open(unit=130, file='Ono_disp', status='unknown',form='formatted')
            
      eps0 = 8.85e-12     
      xmu0 = 1.26e-06
      clight = 1.0 / sqrt(eps0 * xmu0)      

      zi = cmplx(0.0,1.0)
            
      xk0 = omgrf / clight 
      xkperp2_slow_a = 0.0
      xkperp2_fast_a = 0.0
      xkprl_a = 0.0 
      P_a = 0.0      
      
*     root = 'none': f is calculated with an FFT by the caller, and the
*     dispersion relation is needed for one mode only
      n1 = nkx1
      n2 = nkx2
      m1 = nky1
      m2 = nky2
      if (root .eq. 'none') then
         n1 = max(n_ono, nkx1)
         n2 = min(n_ono, nkx2)
         m1 = max(m_ono, nky1)
         m2 = min(m_ono, nky2)
      end if

*     --------------------------------------
*     Ono's biquadratic dispersion relation
*     --------------------------------------           
      do i = 1, nnodex
         do j = 1, nnodey                

            ngrid = (j - 1) * nnodex + i
            id = mod(ngrid, nproc)
            if(id .eq. myid)then            

               vthe = sqrt(2.0 * xkte(i,j) / xme)
               
               S = 1.0 - omgpe2(i,j) / (omgrf**2 - omgce(i,j)**2)  
     &                 - omgpi2(i,j) / (omgrf**2 - omgci(i,j)**2)
     
               D = omgce(i,j) / omgrf * omgpe2(i,j) 
     &                                   / (omgrf**2 - omgce(i,j)**2)  
     &           + omgci(i,j) / omgrf * omgpi2(i,j) 
     &                                   / (omgrf**2 - omgci(i,j)**2)                                                           

               if (root .ne. 'none') f(i, j) = 0.0
               

               do n = n1, n2
                  do m = m1, m2
                  
                     kv = [xkx(n), xky(m), xkphi(i)]
                     xkalp = sum(urot(i,j,1,:) * kv)
                     xkbet = sum(urot(i,j,2,:) * kv)
                     xkprl = sum(urot(i,j,3,:) * kv)
                     xkperp2 = xkalp**2 + xkbet**2 
                     xkperp = sqrt(xkperp2) 
     
*                    ------------------------------------
*                    Optional: leave out upshift in xkprl
*                    --------------------------------- --          
                     if (upshift .eq. 0) xkprl = urot(i,j,3,3)*xkphi(i)
c                     if (upshift .eq. 0)  xkprl = nphi / rt 

                    if (upshift .eq. -1) then      
                        if (xkperp  .gt. xk_cutoff) 
     &                  xkprl = urot(i,j,3,3) * xkphi(i)
                    end if                   
                                    
                     if (xkprl  .eq. 0.0) xkprl  = 1.0e-08
                     if (xkperp2 .eq. 0.0) xkperp2 = 1.0e-08                    
     
                     sgn_kprl = sign(1.0, xkprl)
                     akprl = abs(xkprl)       
                     
*                   ----------------------------------------------
*                   Optional: Don't allow xkprl to be 0 (upshift = -2)
*                   ----------------------------------------------        
                    if (upshift .eq. -2) then
                       if (akprl .lt. akprl_min) then
                           xkprl = akprl_min * sgn_kprl
                       end if 
                    end if                      
                     
                     xnprl = xkprl / xk0                                                     
                     
                     zetae = omgrf / (xkprl * vthe)                  
                     
                     call z_approx(sgn_kprl, zetae, 0.0, z0, z1, z2)
                     

                     Kzz_e = omgpe2(i,j) /omgrf * 2. /(xkprl * vthe) *z2 

                     deltam = omgpe2(i,j) / omgce(i,j)**2 
     &                  * vthe / clight**2 * omgrf / xkprl * z0 

                     deltax = xkprl * vthe**2 /(2.* clight * omgce(i,j))
                     
                     delta = -omgpi2(i,j) / clight**2 * vthi**2 
     &                  * omgrf**2 / (omgrf**2 - omgci(i,j)**2)**2
                                                             
                     P = 1.0 - omgpi2(i,j) / omgrf**2  + Kzz_e 
                         
                     
c                     aq = S                 
c                    bq = - P * (S - xnprl**2) - S**2 + D**2  + S * xnprl**2
c                    cq =   P * (S - xnprl**2)**2 - D**2 * P  
                     
                     aq = ( (S - xnprl**2) 
     &                  + xnprl**2 * (1. + delta**2) ) * (1. - deltam)
                     
                     bq = D**2 - deltax**2 * (S - xnprl**2) * Kzz_e**2
     &                  - (S - xnprl**2) * (1. - deltam) * P
     &                  + 2. * deltax * xnprl * (1. + delta) * Kzz_e * D
     &                  - (S - xnprl**2)**2 
     &                  - xnprl**2* (1. + delta)**2 * (S - xnprl**2)
                     
                     cq = ( (S - xnprl**2)**2 - D**2 ) * P 
                                        
                     descrim = bq**2 - 4. * aq * cq
                     sqrt_descr = sqrt(descrim)                      
                                                     
                     xkperp2_1 = (-bq + sqrt_descr) / (2. * aq) * xk0**2    
                     xkperp2_2 = (-bq - sqrt_descr) / (2. * aq) * xk0**2    
                                                                                                             
                     xkperp2_eicw = xkprl**2  * P / S
                     
                     xkperp2_slow = xkperp2_1
                     xkperp2_fast = xkperp2_2
                                     
*                    --------------
*                    Sort the roots
*                    --------------
                     if (cabs(xkperp2_1) .ge. cabs(xkperp2_2)) then
                        xkperp2_slow = xkperp2_1
                        xkperp2_fast = xkperp2_2
                     end if
                     
                     if (cabs(xkperp2_2) .gt. cabs(xkperp2_1)) then
                        xkperp2_slow = xkperp2_2
                        xkperp2_fast = xkperp2_1
                     end if                  
                                     
                     
*                    -------------------------------------
*                    Print xkperp2 for slow and fast roots
*                    -------------------------------------                   
                     if(n .eq. n_ono  .and. m .eq. m_ono
     &                                     .and. ip .eq. 1) then                                     
                        xkperp2_slow_a(i,j) = xkperp2_slow
                        xkperp2_fast_a(i,j) = xkperp2_fast
                        xkprl_a(i,j) = xkprl
                        P_a(i,j) = P                                                                                                                      
                     end if
                     
                                             
                     
                     if (root .eq. 'slow') 
     &                  diff = abs(xkperp2 - real(xkperp2_slow))
     &                       / abs(xkperp2)     
                    
                     if (root .eq. 'fast') 
     &                  diff = abs(xkperp2 - real(xkperp2_fast)) 
     &                       /abs(xkperp2)
                                     
                     if (root .eq. 'none') cycle
                     
                     
*                    if(diff .lt. 0.20 .and.abs(xkperp2).le.1.5e+04)then
                     if(diff .lt. 0.20)then
                      
*                       ----------------------------------------------------
*                       cexpkxky = exp(zi * (xkx(n) * x(i) + xky(m) * y(j)))
*                       ----------------------------------------------------
                        cexpkxky = xx(n, i) * yy(m, j)
                        f(i,j) = f(i,j) + a(n,m) * cexpkxky
                     end if
                     
                  end do
               end do
            end if
         end do
      end do

      call blacs_barrier(icontxt, 'All')

      if (root .ne. 'none')
     & call zgsum2d(icontxt, 'All', ' ', nnodex, nnodey, f,
     &   nxdim, -1, -1)
     
      call zgsum2d(icontxt, 'All', ' ', nnodex, nnodey, xkperp2_slow_a,
     &   nxdim, -1, -1)          
      call zgsum2d(icontxt, 'All', ' ', nnodex, nnodey, xkperp2_fast_a,
     &   nxdim, -1, -1)       
      call dgsum2d(icontxt, 'All', ' ', nnodex, nnodey, xkprl_a,
     &   nxdim, -1, -1)
      call zgsum2d(icontxt, 'All', ' ', nnodex, nnodey, P_a,
     &   nxdim, -1, -1)      
     
c      if (myid .eq. 0) then
c         do i = 1, nnodex      
c            write(130, *) '      xgrid(', i, ') = ',  capr(i) 
c            write(130, *) '      xkperp2_slow(', i,') = ', 
c     &                                    xkperp2_slow_a(i, jmid)
c           write(130, *) '      xkperp2_fast(', i,') = ', 
c     &                                    xkperp2_fast_a(i, jmid)   
c         end do
c      end if    
     
c      close (130)
     
 9100 FORMAT ('      xkperp2_fast = ', 1p1e12.4) 
 9101 FORMAT ('      xkperp2_slow = ', 1p1e12.4)     

      return
      end
c
c*******************************************************************
c
      subroutine four1(data, nn, isign)

      implicit none

      integer isign, nn
      real data(2*nn)
c         Replaces data(1:2*nn) by its discrete Fourier transform, if isign
c         is input as 1; or replaces
c         data(1:2*nn) by nn times its inverse discrete Fourier transform,
c         if isign is input as -1.
c         data is a complex array of length nn or, equivatlently a real
c         array of length 2*nn.  nn MUST be an integer power of 2
c         (this is not checked for!).
      integer i, istep, j, m, mmax, n
      real tempi, tempr
c          Double precision for the trigonometic recurrences
      double precision theta, wi, wpi, wpr, wr, wtemp

      n = 2 * nn
      j = 1
c          This is bit reversal section of the routine
      do i = 1, n, 2
         if (j .gt. i) then
            tempr = data(j)
            tempi = data(j+1)
            data(j) = data(i)
            data(j+1) = data(i+1)
            data(i) = tempr
            data(i+1) = tempi
         endif
         m = n/2

    1    if (m.ge.2 .and. j.gt.m) then
            j = j - m
            m = m/2
            go to 1
         endif
         j = j + m
      end do
      mmax = 2
    2 if (n .gt. mmax) then
         istep = 2*mmax
         theta = 6.28318530717959D0/(isign*mmax)
         wpr=-2.d0*dsin(0.5d0*theta)**2

         wpi=dsin(theta)

         wr=1.d0

         wi=0.d0

         do m = 1, mmax, 2
            do i = m, n, istep
               j = i + mmax
               tempr=sngl(wr)*data(j)-sngl(wi)*data(j+1)
               tempi=sngl(wr)*data(j+1)+sngl(wi)*data(j)

               data(j) = data(i) - tempr
               data(j+1) = data(i+1) - tempi
               data(i) = data(i) + tempr
               data(i+1) = data(i+1) + tempi
            end do
            wtemp = wr
            wr = wr*wpr - wi*wpi + wr
            wi = wi*wpr + wtemp*wpi + wi
         end do
         mmax = istep
         go to 2
      endif
      return
      end

!     Fourier coefficients cn of ftheta
      subroutine fftn2(ftheta, work, ntheta, nthmax, mpmin, mpmax, cn)

      implicit none

      integer:: nhalf, mpol, m, nthmax, ntheta, mpmin, mpmax

      complex:: ftheta(nthmax), work(nthmax),  cn(mpmin : mpmax)

      nhalf = ntheta / 2

      do m = 1, ntheta
         work(m) = ftheta(m)
      end do

      call four1(work, ntheta, -1)

      do m = 1, ntheta
         mpol = m - 1
         if(mpol .gt. nhalf)mpol = mpol - ntheta
         cn(mpol) = work(m) / ntheta
      end do

      return
      end subroutine fftn2

!     and back
      subroutine fftin2(ftheta, work, ntheta, nthmax, mpmin, mpmax, cn)

      implicit none

      integer:: nhalf, mpol, m, nthmax, ntheta, mpmin, mpmax

      complex:: ftheta(nthmax), work(nthmax), cn(mpmin:mpmax)

      nhalf = ntheta / 2

      do m = 1, ntheta
         mpol = m - 1
         if(mpol .gt. nhalf) mpol = mpol - ntheta
         work(m) = cn(mpol)
      end do

      call four1(work, ntheta, +1)

      do m = 1, ntheta
         ftheta(m) = work(m)
      end do

      return
      end subroutine fftin2
