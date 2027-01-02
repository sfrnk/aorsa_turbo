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
