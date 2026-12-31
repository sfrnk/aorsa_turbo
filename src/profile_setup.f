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
      integer :: i, j, k



!      nnodex = SIZE(rho_ij, 1)
!      nnodey = SIZE(rho_ij, 2)
!      nrho   = SIZE(rho, 1)      


      integer,intent(in) :: nnodex, nnodey, nrho
      real,intent(in) :: profile_in(nrho)
      real,intent(out) :: profile_out(nnodex,nnodey)
      real,intent(in) :: rho(nrho), rho_ij(nnodex,nnodey)

      do i = 1, nnodex
         do j = 1, nnodey
            do k = 1, nrho-1

               if (rho_ij(i,j) <= rho(1)) then !  need one sided to the left

                  profile_out(i,j) = profile_in(1) + 
     &                      (profile_in(2) - profile_in(1)) /
     &                      (rho(2) - rho(1)) * (rho_ij(i,j) - rho(1))
       
               else if (rho_ij(i,j) >= rho(nrho)) then! need one sided to the right.
                   
c                 profile_out(i,j) = profile_in(nrho) +
c     &            (profile_in(nrho) - profile_in(nrho - 1)) /
c     &            (rho(nrho) - rho(nrho-1)) * (rho_ij(i,j) - rho(nrho))

                  profile_out(i,j) = profile_in(nrho)     
      
               elseif( rho_ij(i,j) >= rho(k)     .and.
     &                 rho_ij(i,j) <  rho(k+1) ) then
                 
                  profile_out(i,j) = profile_in(k)  +
     &               (profile_in(k+1) - profile_in(k))/
     &               (rho(k+1) - rho(k)) * (rho_ij(i,j) - rho(k))
               end if
               
            enddo
            !magic number, " <= -> <  " permit zero in profile for unused species
            if (profile_out(i,j) < 0.0) profile_out(i,j) = 1.0e-10
         end do
      end do
         
      end subroutine flux_to_rz
      
c
c***************************************************************************
c
      subroutine fluxavg3(f, favg, rho, nxdim, nydim, nrhodim,
     &   nnodex, nnodey, nnoderho, drho, dx, dy, capr, r0, vol)

      implicit none

      integer nxdim, nydim, nrhodim, nnodex, nnodey, nnoderho
      integer n, i, j

      real f(nxdim, nydim), favg(nrhodim), rho(nxdim, nydim), r0,
     &   drho, dx, dy, fvol(nrhodim), vol(nrhodim), capr(nxdim)


      do n = 1, nnoderho
          fvol(n) = 0.0
          vol(n) = 0.0
          favg(n) = 0.0
      end do

      do i = 1, nnodex
         do j = 1, nnodey
            n = int(rho(i,j) / drho) + 1
            if(n .le. nnoderho)then
               fvol(n) = fvol(n) + dx * dy * capr(i)  * f(i,j)
               vol(n) =  vol(n) + dx * dy * capr(i) 
            end if
         end do
      end do

      do n = 1, nnoderho
         favg(n) = 0.0
         if(vol(n) .ne. 0.0)favg(n) = fvol(n) / vol(n)
      end do

      do n = 2, nnoderho -1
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








