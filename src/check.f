
c
c***************************************************************************
c
      subroutine invert(rho_in, theta_in, capr_out, capz_out,
     & nnodex, nnodey, nxmx, nymx, rho, theta, capr, capz, myid,
     & drhodr, drhodz, dthedr, dthedz, xj)
     
      implicit none
      integer myid, nnodex, nnodey, nxmx, nymx, n, m, nmin, mmin
      real rho_in, theta_in, capr_out, capz_out, diff_rho, diff_theta, 
     &   diff, diffmin
      real  capr(nxmx), capz(nymx), rk, zk,
     &     rho(nxmx, nymx), theta(nxmx, nymx), 
     &  drhodr(nxmx, nymx), drhodz(nxmx, nymx), 
     &  dthedr(nxmx, nymx), dthedz(nxmx, nymx)
      real  xj, thetak, rhok, dthedrk, drhodzk, drhodrk, dthedzk
    
      
      diffmin = 1.0
      
      
      do n = 1, nnodex
         do m = 1, nnodey
            diff_rho = rho_in - rho(n,m)
            diff_theta = theta_in - theta(n,m)
            diff = sqrt(diff_rho**2 + diff_theta**2)
            
            if(diff .le. diffmin)then
               diffmin = diff
               nmin = n
               mmin = m
            end if 
                         
         end do 
      end do
      if (nmin==0) then
         write(*,*) 'warning check doesnt find min for n'
         nmin=1
      end if
      if (mmin==0) then
         write(*,*) 'warning check doesnt find min for m'
         mmin=1
      end if      
      n = nmin
      m = mmin
      
      rk = capr(n)
      zk = capz(m)
      rhok = rho(n,m)
      thetak = theta(n,m)
      drhodrk = drhodr(n,m)
      drhodzk = drhodz(n,m)
      dthedrk = dthedr(n,m)
      dthedzk = dthedz(n,m)
      
      xj = dthedrk * drhodzk - drhodrk * dthedzk
      
      if(xj .eq. 0)then
         capr_out = rk
         capz_out = zk
         return
      end if
      
      capr_out = rk + 1. / xj * (drhodzk * (theta_in - thetak)
     &                         - dthedzk * (rho_in   - rhok)  )
      capz_out = zk + 1. / xj * (dthedrk * (rho_in   - rhok) 
     &                         - drhodrk * (theta_in - thetak))
      
      return
      end

c
c***************************************************************************
c
