C subroutine added by LAB to convert from flux to rz for numerical profiles.
c
c***************************************************************************
c
      subroutine flux_to_rz(nnodex,nnodey,profile_in, profile_out, rho, 
     &         nrho, rho_ij)
     
      implicit none

!      integer :: nnodex, nnodey, nrho
!      real,dimension(:),   intent(in)  :: profile_in
!      real,dimension(:),   intent(in)  :: rho
!      real,dimension(:,:), intent(in)  :: rho_ij
!      real,dimension(:,:), intent(out) :: profile_out
      integer :: i, j, k, k2, km



!      nnodex = SIZE(rho_ij, 1)
!      nnodey = SIZE(rho_ij, 2)
!      nrho   = SIZE(rho, 1)      


      integer,intent(in) :: nnodex, nnodey, nrho
      real,intent(in) :: profile_in(nrho)
      real,intent(out) :: profile_out(nnodex,nnodey)
      real,intent(in) :: rho(nrho), rho_ij(nnodex,nnodey)

      do j = 1, nnodey
         do i = 1, nnodex
            if (rho_ij(i,j) <= rho(1)) then !  need one sided to the left
               profile_out(i,j) = profile_in(1) +
     &                   (profile_in(2) - profile_in(1)) /
     &                   (rho(2) - rho(1)) * (rho_ij(i,j) - rho(1))
            else if (rho_ij(i,j) >= rho(nrho)) then! need one sided to the right.
               profile_out(i,j) = profile_in(nrho)
            else
!              bisection: rho(k) <= rho_ij < rho(k2), rho increases
               k = 1
               k2 = nrho
               do while (k2 - k > 1)
                  km = (k + k2) / 2
                  if (rho_ij(i,j) >= rho(km)) then
                     k = km
                  else
                     k2 = km
                  end if
               end do
               profile_out(i,j) = profile_in(k)  +
     &               (profile_in(k+1) - profile_in(k))/
     &               (rho(k+1) - rho(k)) * (rho_ij(i,j) - rho(k))
            end if
            !magic number, " <= -> <  " permit zero in profile for unused species
            if (profile_out(i,j) < 0.0) profile_out(i,j) = 1.0e-10
         end do
      end do

      end subroutine flux_to_rz








