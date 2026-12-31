      module ql_myra_mod
      contains
      
      
c
c***************************************************************************
c


      
c
c***************************************************************************
c



      subroutine wdot_qlcheck(wdot_check, 
     &   nnoderho, nrhodim,
     &   bqlavg, cqlavg, xm, omgrf, xktavg, ndist,
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar, fperp, 
     &   UminPara_cql, UmaxPara_cql, UPERP_cql, UPARA_cql, UPERP, UPARA,
     &   vc_mks_cql, df_cql_uprp, df_cql_uprl, rhon, rho_a, myid,
     &   dldbavg)

*     ------------------------------------------------------------------
*     This subroutine calculates the flux averaged wdot for checking QL
*     ------------------------------------------------------------------

      implicit none


      integer nnoderho, nrhodim, n, m, ndist, myid
      integer  :: n_psi_dim, nuper, nupar, n_psi, mi0, ni0

      real bqlavg(nuper, nupar, nnoderho)
      real cqlavg(nuper, nupar, nnoderho)
      real xktavg(nnoderho), alpha, e
      real ans, dfdth, dfdu, u, xm, omgrf, jacobian, upara_mi
      real, dimension(:,:), allocatable :: wdot_int
      real wdot_check(nrhodim), rhon(nrhodim)
      real dldbavg(nrhodim)

      real :: UPERP(NUPER), UPARA(NUPAR)
      real :: UPERP_cql(NUPER), UPARA_cql(NUPAR)
      real :: DFDUPER(NUPER,NUPAR),DFDUPAR(NUPER,NUPAR)
      real :: FPERP(NUPER)     
      
      real :: DFDUPER0, DFDUPAR0, UPARA0
      real :: W, ENORM
      real :: UminPara,UmaxPara
      real :: UminPara_cql,UmaxPara_cql

      real :: df_cql_uprp(NUPER, NUPAR, n_psi_dim)
      real :: df_cql_uprl(NUPER, NUPAR, n_psi_dim)


      real :: vc_mks, vc_mks_cql, rho_a(n_psi_dim)
      real :: eps0, pi, emax, u0, dfdu0, dfdth0, u_0

      parameter (eps0 = 8.85e-12)
      parameter (PI = 3.141592653597932384)

!     ------------------------------------
!efd  initialize allocatable array to zero
!     ------------------------------------
      allocate(wdot_int(nuper, nupar) )
      wdot_int = 0.0


      e = 1.6e-19
      W = omgrf

      if(ndist .eq. 0)then   !--Maxwellian--!

         do n = 1, NUPER
            UPERP(n) = (real(n-1)/real(NUPER-1))
         end do

         UminPara = -1.0
         UmaxPara =  1.0

         do m = 1, NUPAR
            UPARA(m) = (-1.0 + 2. * (real(m-1) / real(NUPAR-1)))
         end do

      else   !--non-Maxwellian--!

         vc_mks = vc_mks_cql
         UminPara = UminPara_cql
         UmaxPara = UmaxPara_cql

         do n = 1, nuper
            uperp(n) = uperp_cql(n)
         end do

         do m = 1, nupar
            upara(m) = upara_cql(m)
         end do

      end if


*     -------------------
*     Loop over rho mesh:
*     -------------------

      do n = 1, nnoderho

         alpha = sqrt(2.0 * xktavg(n) / xm)
         if (ndist .eq. 0) vc_mks =  3.0 * alpha    !--Maxwellian only--!
         u0 = vc_mks / alpha

         Emax = 0.5 * xm * vc_mks**2
         Enorm = Emax / e

!        ------------------------------------------------
!        get CQL3D distribution function on the midplane
!        ------------------------------------------------

         if(ndist .eq. 0)then   !--Maxwellian--!
        
            call maxwell_dist(u0, NUPAR, NUPER,
     &                 UminPara, UmaxPara,
     &                 UPERP, UPARA, DFDUPER, DFDUPAR, FPERP)

         else   !--non-Maxwellian--!
        
            call cql3d_dist(nupar, nuper, n_psi,
     &                 n_psi_dim, rho_a, rhon(n),
     &                 UminPara,UmaxPara,
     &                 df_cql_uprp, df_cql_uprl,
     &                 UPERP, UPARA, DFDUPER, DFDUPAR)



         end if
         
!        -----------------------------
!        loop over MIDPLANE velocities
!        -----------------------------   

         do ni0 = 1, nuper
            do mi0 = 1, nupar

               dfdupar0 = dfdupar(ni0, mi0)
               dfduper0 = dfduper(ni0, mi0)

               u_0 = sqrt(uperp(ni0)**2 + upara(mi0)**2)
               if (u_0 .eq. 0.0) u_0 = 1.0e-08
                
               dfdu0 = (uperp(ni0) * dfduper0 + upara(mi0) * dfdupar0)
     &                / u_0
               dfdth0 = upara(mi0) * dfduper0 - uperp(ni0) * dfdupar0
               
               wdot_int(ni0, mi0) = (bqlavg(ni0, mi0, n) * dfdu0
     &                             + cqlavg(ni0, mi0, n) * dfdth0) / u_0 
!               if(n==2) write(*,*) 'ql',ni0,mi0,bqlavg(ni0, mi0, n) 
            end do

         end do


        
!        ---------------------------------------------------
!        Do velocity space integral over midplane velocities
!        ---------------------------------------------------

         wdot_check(n) = 0.0


         call ugrate(wdot_int, uperp, upara, nuper, nupar, ans, myid,xm)


         wdot_check(n) = - 4.0 * pi * e * enorm / dldbavg(n) * ans


      end do


      deallocate(wdot_int)


      return

 1311 format(1p,9e12.4)
 1312 format(i10, 1p,9e12.4)
 1313 format(2i10, 1p,9e12.4)
  100 format (1p,8e12.4)
  101 format (2i10, 1p,8e12.4)

      end subroutine 
      

c
c***************************************************************************
c


      subroutine ugrate(f, uperp, upara, nuper, nupar, fint, myid, xm)

      implicit none

      integer nuper, nupar, ni, mi, myid

      real uperp(nuper), upara(nupar), f(nuper, nupar)
      real favg, fint, duperp, dupara, xm

      duperp = (uperp(nuper) - uperp(1)) / (nuper - 1)
      dupara = (upara(nupar) - upara(1)) / (nupar - 1)

      fint = 0.0

      do ni = 1, nuper - 1
         do mi = 1, nupar - 1
            favg = (f(ni, mi)   + f(ni+1, mi)
     &            + f(ni, mi+1) + f(ni+1, mi+1)) / 4.0

            fint = fint + favg * uperp(ni) * duperp * dupara
         end do
      end do

      return
      end subroutine  ugrate

c
c***************************************************************************
c

       end module ql_myra_mod
