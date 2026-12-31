c
c***************************************************************************
c

       subroutine maxwell_dist(u0, NUPAR, NUPER,
     &                       UminPara, UmaxPara,
     &                       UPERP, UPARA, DFDUPER, DFDUPAR, FPERP)
       implicit none

       integer, intent(in) ::NUPAR,NUPER
       integer:: n,m

       real :: UminPara,UmaxPara
       real :: UPERP(NUPER)
       real :: UPARA(NUPAR)
       real, intent(inout) :: DFDUPER(NUPER,NUPAR), DFDUPAR(NUPER,NUPAR)
       real, intent(inout) :: FPERP(NUPER) 
       real  pi, fnorm, f, u2, u0, u02

       parameter (PI = 3.141592653597932384)

       fnorm = u0**3 / pi**1.5
       u02 = u0**2

       do n = 1, NUPER
          do m = 1, NUPAR
             u2 = UPERP(n)**2 + UPARA(m)**2
             f = fnorm * exp(-u2 * u02)      
             fperp(n) = fnorm * exp(-UPERP(n)**2 * u02)
             DFDUPER(n, m) = f *(-2.0 * UPERP(n) * u02)
             DFDUPAR(n, m) = f *(-2.0 * UPARA(m) * u02)
          end do
       end do


       end subroutine maxwell_dist


c
c***************************************************************************
c


      subroutine besjc (z,n,b,ier)
c
c subroutine besjc (z,n,b,ier)
c
c dimension of           b(n+1)
c arguments
c
c latest revision        october 1978
c
c purpose                to calculate j bessel functions for complex
c                        argument and integer order
c
c usage                  call besjc (z,n,b,ier)
c
c arguments
c
c on input               z
c                          complex argument for which j bessel functions
c                          are to be calculated.  abs(aimag(z)) must be
c                          less than the largest real argument that the
c                          fortran function exp can handle.
c
c                        n
c                          integer, the highest order to be calculated.
c                          n must be greater than or equal to zero.
c
c on output              b
c                          complex vector of length n+1 containing the
c                          bessel function values j-sub-0(z),j-sub-1(z),
c                          &..,j-sub-n(z) in b(1),b(2),...,b(n+1).
c                        ier
c                          an integer error flag.
c                          =0 if all desired orders have been calculated
c                             satisfactorily,
c                          =1 if abs(aimag(z)) is too large,
c                          =2 if n is less than zero,
c                          =2+k if only the first k results are correct.
c                             in the returned values b(m) for m greater
c                             than k, approximately the last
c                             alog10(abs(b(m)/b(k))) significant digits
c                             are in error.
c
c entry points           besjc
c
c special conditions     none
c
c common blocks          none
c
c i/o                    none, except for error messages produced by
c                        calling the error handling routine uliber.
c
c precision              single
c
c specialist             russ rew, ncar, boulder, colorado
c
c accuracy               in tests run on the 7600 with orders from 0
c                        through 10 using random values of the argument
c                        with absolute value less than 50 but
c                        concentrated around the origin, the maximum
c                        relative error (or absolute error when it was
c                        larger) observed was about 8.2e-14.
c
c timing                 on ncar"s control data 7600, besic takes about
c                        &32+.008*n milliseconds when z=(1.0,1.0).
c
c portability            ansi 1966 standard
c
c
c
c
c
c
      complex         z          ,b(1)
      data iorj/0/,xlarge/1000000./
c
      nb = n+1
      call b2slci (real(z),aimag(z),nb,iorj,b,ncalc)
      ier = 0
      if (ncalc .eq. nb) go to 103
      if (ncalc .ge. 0) go to 102
      if (n .ge. 0) go to 101
      ier = 2
      call uliber (ier," in besjc, n out of range",25)
      go to 103
  101 ier = 1
      call uliber (ier," in besjc, x out of range",25)
      go to 103
  102 ier = 2+ncalc
      call uliber (ier," in besjc, accuracy lost for some orders",40)
  103 return
      end


c
c********************************************************************
c



c***************************************************************************
c

      subroutine polavg(f, favg, rho, nxdim, nydim, nrhodim,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, r0, vol, fvol)

      implicit none

      integer nxdim, nydim, nrhodim, nnodex, nnodey, nnoderho
      integer n, i, j

      real f(nxdim, nydim), favg(nrhodim), rho(nxdim, nydim), r0,
     &   drho, dx, dy, fvol(nrhodim), vol(nrhodim), capr(nxdim)

      logical use_vol_ij
      parameter(use_vol_ij=.false.)

      integer n_ij(nnodex,nnodey)
      real fvol_ij(nnodex,nnodey)
      real vol_ij(nnodex,nnodey)
      logical has_n(nnodex,nnodey)

      do n = 1, nnoderho
          fvol(n) = 0.0
          vol(n) = 0.0
          favg(n) = 0.0
      end do

      if (use_vol_ij) then
         do j=1,nnodey
         do i=1,nnodex
            n = int(rho(i,j) / drho) + 1
            has_n(i,j) = (1.le.n).and.(n.le.nnoderho)
            if(has_n(i,j)) then
               n_ij(i,j) = n
               fvol_ij(i,j) =  dx * dy * f(i,j)
               vol_ij(i,j) =   dx * dy
            endif
         enddo
         enddo

!dir$ novector
         do j=1,nnodey
!dir$ novector
         do i=1,nnodex
           if (has_n(i,j)) then
              n = n_ij(i,j)
              fvol(n) = fvol(n) + fvol_ij(i,j)
              vol(n) = vol(n) + vol_ij(i,j)
           endif
         enddo
         enddo
!dir$ vector
        
      else
!seems more like an area average
      do i = 1, nnodex
         do j = 1, nnodey
            n = int(rho(i,j) / drho) + 1
            if(n .le. nnoderho)then
               fvol(n) = fvol(n) + dx * dy * f(i,j)
               vol(n) =  vol(n) + dx * dy
            end if
         end do
      end do
      
      endif

      do n = 1, nnoderho
         favg(n) = 0.0
         if(vol(n) .ne. 0.0)favg(n) = fvol(n) / vol(n)
c         if(favg(n) .eq. 0.0 .and. n .gt. 1)favg(n) = favg(n-1)
      end do

      do n = 2, nnoderho -1
         if(favg(n) .eq. 0.0)then
            favg(n) = (favg(n-1) + favg(n+1)) / 2.0
         end if
      end do

      if (favg(1) .eq. 0.0) favg(1) = favg(2)
      if (favg(nnoderho) .lt. 1.e-03) favg(nnoderho) = favg(nnoderho -1)


  100 format (1i10, 1p8e12.4)
  102 format (2i10)
      return
      end


c
c***************************************************************************
c
      subroutine tridag(a, b, c, r, u, n)

      implicit none

      integer n, nmax
      real a(n), b(n), c(n), r(n), u(n)
      parameter (nmax = 500)
      integer j
      real bet, gam(nmax)

      if(b(1) .eq. 0) write(*,*) 'Caution: tridag: rewrite equations'
      bet = b(1)
      u(1) = r(1) / bet

      do j = 2, n
         gam(j) = c(j-1) / bet
         bet = b(j) - a(j) * gam(j)
c         if(bet .eq. 0) pause 'tridag failed'

         if(bet .eq. 0) then
            write (6, *) "j = ", j
            write (6, *) "a(j) = ", a(j)
            write (6, *) "b(j) = ", b(j)
            write (6, *) "c(j) = ", c(j)
            write (6, *) "gam(j) = ", gam(j)
            write (6, *) "bet = ", bet
            write (6, *) "tridag failed"
            stop 2
         end if
         
         
         u(j) = (r(j) - a(j) * u(j-1)) / bet
      end do

      do j = n-1, 1, -1
         u(j) = u(j) - gam(j+1) * u(j+1)
      enddo

      return
      end

c
c***************************************************************************
c
      subroutine deriv_x(f, id, jd, i, j, imax, jmax, dx, dfdx, d2fdx2)

      implicit none

      integer id, jd, i, j, imax, jmax
      real f(id, jd), dx, dfdx, d2fdx2

      if(i .ne. 1 .and. i .ne. imax)then
         dfdx = (f(i+1, j) - f(i-1, j)) / (2.0 * dx)
         d2fdx2 = (f(i+1, j) - 2.0 * f(i,j) + f(i-1, j)) / dx**2
      end if

      if(i .eq. 1)then
         dfdx = (f(i+1, j) - f(i, j)) / dx
         d2fdx2 = (f(i+2, j) - 2.0 * f(i+1,j) + f(i, j)) / dx**2
      end if

      if(i .eq. imax)then
         dfdx = (f(i, j) - f(i-1, j)) / dx
         d2fdx2 = (f(i, j) - 2.0 * f(i-1,j) + f(i-2, j)) / dx**2
      end if

      return
      end

c
c***************************************************************************
c
      subroutine deriv_y(f, id, jd, i, j, imax, jmax, dy, dfdy, d2fdy2)

      implicit none

      integer id, jd, i, j, imax, jmax
      real f(id, jd), dy, dfdy, d2fdy2

      if(j .ne. 1 .and. j .ne. jmax)then
         dfdy = (f(i, j+1) - f(i, j-1)) / (2.0 * dy)
         d2fdy2 = (f(i, j+1) - 2.0 * f(i,j) + f(i, j-1)) / dy**2
      end if

      if(j .eq. 1)then
         dfdy = (f(i, j+1) - f(i, j)) / dy
         d2fdy2 = (f(i, j+2) - 2.0 * f(i,j+1) + f(i, j)) / dy**2
      end if


      if(j .eq. jmax)then
         dfdy = (f(i, j) - f(i, j-1)) / dy
         d2fdy2 = (f(i, j) - 2.0 * f(i,j-1) + f(i, j-2)) / dy**2
      end if

      return
      end

c
c***************************************************************************
c
      subroutine deriv_xy(f, id, jd, i, j, imax, jmax, dx, dy, d2fdxy)
!JCW make these pure fns with disabled bounds checking?
      implicit none

      integer id, jd, i, j, imax, jmax
      real f(id, jd), dx, dy, d2fdxy

      d2fdxy = 0.0

      if (i .ne. 1 .and. i .ne. imax .and.
     &    j .ne. 1 .and. j .ne. jmax) then

         d2fdxy = (f(i+1,j+1) - f(i-1,j+1) - f(i+1,j-1) + f(i-1,j-1) )
     &      / (4.0 * dx * dy)

      end if


      return
      end

c
c***************************************************************************
c


      subroutine sgrator(x, y, f, nx1, nx2, ny1, ny2, ans,
     &   capr, r0, nxmax, nymax)

      implicit none

      integer i, j, nx1, nx2, ny1, ny2, nxmax, nymax
      real f(nxmax, nymax), x(nxmax), y(nymax), ans, dx, dy
      real capr(nxmax), r0


      ans = 0.0

      do i = nx1, nx2 - 1
         dx = x(i+1) - x(i)

         do j = ny1, ny2 - 1
            dy = y(j+1) - y(j)
            ans = ans + dx * dy* (capr(i)   * f(i, j)
     &                          + capr(i+1) * f(i+1, j)
     &                          + capr(i)   * f(i, j+1)
     &                          + capr(i+1) * f(i+1, j+1) ) / 4.0
         end do
      end do

!      ans = ans / r0

      return
      end
      
c
c***************************************************************************
c
      subroutine sgrator_core(x, y, f, nx1, nx2, ny1, ny2, ans,
     &   capr, r0, nxmax, nymax, rho)

      implicit none

      integer i, j, nx1, nx2, ny1, ny2, nxmax, nymax
      real f(nxmax, nymax), x(nxmax), y(nymax), ans, dx, dy
      real capr(nxmax), r0, rho(nxmax, nymax)


      ans = 0.0

      do i = nx1, nx2 - 1
         dx = x(i+1) - x(i)

         do j = ny1, ny2 - 1
            dy = y(j+1) - y(j)
            if (rho(i,j) .le. 1.0) then
               ans = ans + dx * dy* (capr(i)   * f(i, j)
     &                             + capr(i+1) * f(i+1, j)
     &                             + capr(i)   * f(i, j+1)
     &                             + capr(i+1) * f(i+1, j+1) ) / 4.0
            end if
         end do
      end do

!      ans = ans / r0

      return
      end
      
c
c***************************************************************************
c
      subroutine sgrator_edge(x, y, f, nx1, nx2, ny1, ny2, ans,
     &   capr, r0, nxmax, nymax, rho)

      implicit none

      integer i, j, nx1, nx2, ny1, ny2, nxmax, nymax
      real f(nxmax, nymax), x(nxmax), y(nymax), ans, dx, dy
      real capr(nxmax), r0, rho(nxmax, nymax)


      ans = 0.0

      do i = nx1, nx2 - 1
         dx = x(i+1) - x(i)

         do j = ny1, ny2 - 1
            dy = y(j+1) - y(j)
            if(rho(i,j) .gt. 1.0) then
               ans = ans + dx * dy* (capr(i)   * f(i, j)
     &                             + capr(i+1) * f(i+1, j)
     &                             + capr(i)   * f(i, j+1)
     &                             + capr(i+1) * f(i+1, j+1) ) / 4.0
            end if
         end do
      end do

!      ans = ans / r0

      return
      end
      
c
c***************************************************************************
c


      subroutine sgrator1(x, y, f, nx1, nx2, ny1, ny2, ans,
     &   capr, r0, nxmax, nymax, j)

      implicit none

      integer i, j, nx1, nx2, ny1, ny2, nxmax, nymax
      real f(nxmax, nymax), x(nxmax), y(nymax), ans, dx, dy
      real capr(nxmax), r0


      ans = 0.0

      do i = nx1, nx2 - 1
         dx = x(i+1) - x(i)

         ans = ans + dx * (capr(i)   * f(i, j)
     &                      + capr(i+1) * f(i+1, j) ) / 2.0
      end do

!      ans = ans / r0

      return
      end  
c  zfun and aexpan now live in zfun_mod (src/zfun_mod.f90)
      
c
c***************************************************************************
c
      
      real function second1(dummy)
!     returns a monotonically increasing wall-clock time-stamp in seconds 
!     with an attempt to cross multiple days between calls 
!     (assumes one day if end-of-the-month is spanned between calls)

      implicit none
      
      real dummy

      integer :: v(8)

      integer,save :: ld
      logical,save :: elapsed=.false.

!*****Fortran 90 standard for wall clock time
      call date_and_time(values=v)

      if(elapsed)then  ! second has been called before
        if(v(3).ge.ld)then ! days have advanced monotonically
         second1=(v(3)-ld)*86400+(v(5)*3600)+(v(6)*60)+v(7)+0.001d0*v(8)
        else  ! day counter reset past end of the month
          print *,'WARNING: SECOND1 TRIPPED OVER THE END OF THE MONTH'
          print *,'         SECOND1 IS ASSUMING ONLY ONE ELAPSED DAY'
!         proper fix requires full blown calendar program
          ld=0
         second1=(v(3)-ld)*86400+(v(5)*3600)+(v(6)*60)+v(7)+0.001d0*v(8)
        endif
      else  ! first call
        second1=(v(5)*3600)+(v(6)*60)+v(7)+0.001d0*v(8)
        ld=v(3)
        elapsed=.true.
      endif

      return
      end
      
c
c*******************************************************************************
c

      subroutine intplt_z(xgiv, ygiv, fout, nx, ny, f, 
     &   nxmax, nymax, xa, ya)

      implicit none

      integer nx, ny, nxmax, nymax, n, m
      real x, y, xgiv, ygiv, dx, dy, zeta, eta
      complex f(nxmax, nymax), fout, a, b, c, d
      real xa(nxmax), ya(nymax), xmin, xmax, ymin, ymax

      x = xgiv
      y = ygiv
      fout = 0.0
      
      xmin = xa(1)
      xmax = xa(nx)      
      ymin = ya(1)
      ymax = ya(ny)                 
      
      if(x .le. xmax .and. x .ge. xmin .and. 
     &   y .le. ymax .and. y .ge. ymin) then
      
         dx = (xmax - xmin) / (nx - 1)
         dy = (ymax - ymin) / (ny - 1)

c        clamp so that n+1 and m+1 stay inside the table when x or y
c        falls exactly on the upper edge
         n = min(int((x - xmin) / dx) + 1, nx - 1)
         m = min(int((y - ymin) / dy) + 1, ny - 1)
               
         zeta = (x - (xmin + (n - 1) * dx)) / dx
         eta  = (y - (ymin + (m - 1) * dy)) / dy

         a = f(n, m)
         b = f(n+1 ,m) - f(n, m)
         c = f(n, m+1) - f(n, m)
         d = f(n+1, m+1) + f(n, m) - f(n+1, m) - f(n, m+1)

         fout = a + b * zeta + c * eta + d * zeta * eta
         
      end if

      return

  900 format(1p6e12.4)
  901 format(10i10)      
  910 format(1p8e12.4)
  920 format(2i10)
      end

c
c***************************************************************************
c
           


