* Small routines for the grid: averages over flux surfaces, derivatives,
* integrals, tridiagonal systems and values on the midplane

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

      subroutine sgrator1(x, y, f, nx1, nx2, ny1, ny2, ans,
     &   capr, r0, nxmax, nymax, j)

      implicit none

      integer i, j, nx1, nx2, ny1, ny2, nxmax, nymax
      real f(nxmax, nymax), x(nxmax), y(nymax), ans, dx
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

c
c***************************************************************************
c
      subroutine midplane(igiven, jgiven, f, fmid, rho,
     &   nxdim, nydim, nnodex, nnodey, capr, r0, f0, jmid)

      implicit none

      integer nxdim, nydim, nnodex, nnodey, i, jmid, i0
      integer igiven, jgiven, istart

      real f(nxdim, nydim), fmid, rho(nxdim, nydim), r0, capr(nxdim)
      real rhoij, f0

      rhoij = rho(igiven, jgiven)

      fmid =  0.0
      if (rhoij .gt. 1.0) return

c     DLG: find the first R coord past the axis R=r0
      do i = 1, nnodex
         if(capr(i) .ge. r0)then
            istart = i
            go to 200
         end if
      end do

      stop "ERROR (midplane): no capr(i) >= r0?"

  200 continue

c     DLG: for the z slice on the magnetic axis (jmid)
      if(rhoij .ge. rho(istart, jmid)) then

         if(rhoij .lt. rho(istart,jmid)) i0 = istart
         if(rhoij .ge. rho(nnodex,jmid)) then
            write(*,*) 'WARNING (midplane) : rhoij > rho(nnodex,jmid)'
            write(*,*) rhoij, rho(nnodex,jmid)
            i0 = nnodex-1
         endif

         do i = istart, nnodex - 1
            if(rhoij .ge. rho(i,   jmid) .and.
     .         rhoij .lt. rho(i+1, jmid)) i0 = i
         end do
         fmid = f(i0, jmid) + (f(i0 + 1, jmid) -   f(i0, jmid))
     .                    / (rho(i0 + 1, jmid) - rho(i0, jmid))
     .                    * (rhoij             - rho(i0, jmid))
      end if

      if(rhoij .lt. rho(istart, jmid)) then
         fmid = f0
     .    + (f(istart, jmid) - f0) / (rho(istart, jmid) - 0.0)
     .             * (rhoij - 0.0)
      end if

  100 format (1i10, 1p8e12.4)
  102 format (2i10)
      return
      end
