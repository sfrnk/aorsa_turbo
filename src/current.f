c
c***************************************************************************
c
      subroutine odd_order_derivs(i, j, n, m, nxdim, nydim, 
     &   nnodex, nnodey, mkdim1, mkdim2, capr,
     &   nkx1, nkx2, nky1, nky2, nkdim1, nkdim2, 
     &   xm, q, xn, xkt, omgc, omgp2, lmax,
     &   xkxsav, xkysav, xkphi, nzfun, ibessel, nphi, 
     &   bxn, byn, bzn,
     &   uxx, uxy, uxz,
     &   uyx, uyy, uyz,
     &   uzx, uzy, uzz,
     &   sigxx, sigxy, sigxz,
     &   sigyx, sigyy, sigyz,
     &   sigzx, sigzy, sigzz,    
     &   myrow, mycol, nprow, npcol, icontxt, 
     &   desc_amat, dlen_, nboundary,
     &   xx, yy, isigma, xnuomg, psi, psilim, 
     &   myid, nproc, delta0, gradprlb, bmod, 
     &   bmod_mid, ndist, nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar,
     &   UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks, df_cql_uprp, df_cql_uprl, rho, 
     &   rho_a, nbessj, nkperp,
     &   zi, eps0, v0i, omgrf, xk0, kperp_max, 
     &   i_sav, j_sav, upshift, 
     &   damping, xk_cutoff, rt, dx, dy, 
     &   xkalp, xkbet, xkprl)

*-----------------------------------------------------------------
*     This subroutine adds the odd order derivative terms to sigma
*-----------------------------------------------------------------

      implicit none

      logical:: ismine

      complex:: zi
      real:: eps0, v0i, omgrf, xk0, kperp_max, dx, dy, q

      integer::i_sav, j_sav, upshift
      real:: damping, xk_cutoff, rt

      integer::nproc, myid, ngrid, id, ndist, nbessj, nkperp
      integer:: i, j, n, m, lmax, nzfun, ibessel, nphi
      integer::rsrc, csrc, myrow, mycol, nprow, npcol, lrindx, lcindx,
     &   icontxt, nboundary
      integer::dlen_, desc_amat(dlen_)


      integer::nxdim, nydim, nnodex, nnodey,
     1   nkx1, nkx2, nky1, nky2, nkdim1, nkdim2, mkdim1, mkdim2, isigma

      real:: xm, omgc(nxdim, nydim), omgp2(nxdim, nydim),
     &     psi(nxdim, nydim), psilim
      real:: capr(nxdim), xnuomg, delta0
      real:: xkphi(nxdim)
      real:: gradprlb(nxdim, nydim), bmod(nxdim, nydim),
     &                         bmod_mid(nxdim, nydim)
     

      complex:: xx(nkdim1 : nkdim2, 1 : nxdim),
     &        yy(mkdim1 : mkdim2, 1 : nydim)

      complex:: sigxx, sigxy, sigxz,
     &        sigyx, sigyy, sigyz,
     &        sigzx, sigzy, sigzz
     
      complex:: delta_x, delta_y, delta_z
      
      complex:: cexpkxky

      real:: xkxsav(nkdim1 : nkdim2), xkysav(mkdim1 : mkdim2)
      real::  xn(nxdim, nydim), xkt(nxdim, nydim)
      real:: bxn(nxdim, nydim), byn(nxdim, nydim), bzn(nxdim, nydim)

      real:: uxx(nxdim, nydim), uxy(nxdim, nydim), uxz(nxdim,nydim),
     &     uyx(nxdim, nydim), uyy(nxdim, nydim), uyz(nxdim,nydim),
     &     uzx(nxdim, nydim), uzy(nxdim, nydim), uzz(nxdim,nydim)
     
      complex:: dkwxxp, dkwxyp, dkwxzp,
     &        dkwyxp, dkwyyp, dkwyzp, 
     &        dkwzxp, dkwzyp, dkwzzp
     
      complex:: dkwxxm, dkwxym, dkwxzm,
     &        dkwyxm, dkwyym, dkwyzm, 
     &        dkwzxm, dkwzym, dkwzzm                 
     
      complex:: dxdkwxx, dxdkwxy, dxdkwxz,
     &        dxdkwyx, dxdkwyy, dxdkwyz,
     &        dxdkwzx, dxdkwzy, dxdkwzz 
                   
      complex:: dydkwxx, dydkwxy, dydkwxz,
     &        dydkwyx, dydkwyy, dydkwyz,
     &        dydkwzx, dydkwzy, dydkwzz 
          
      complex:: wxx, wxy, wxz,
     &        wyx, wyy, wyz,
     &        wzx, wzy, wzz
     
      complex:: wxxp, wxyp, wxzp,
     &        wyxp, wyyp, wyzp,
     &        wzxp, wzyp, wzzp              

      real:: xkalp, xkbet, xkprl, xkperp2, xkperp, cosa, sina, 
     &   cosa2, sina2

      real:: rho(nxdim, nydim)

      integer:: n_psi_dim, nuper, nupar, n_psi

      real:: UPERP(NUPER), UPARA(NUPAR)
      real:: DFDUPER(NUPER,NUPAR),DFDUPAR(NUPER,NUPAR)
      real:: UminPara,UmaxPara
      real:: df_cql_uprp(NUPER, NUPAR, n_psi_dim)
      real:: df_cql_uprl(NUPER, NUPAR, n_psi_dim)
      real:: vc_mks, rho_a(n_psi_dim)
      
c      xkalp = uxx(i, j) * xkxsav(n) 
c     &      + uxy(i, j) * xkysav(m) 
c     &      + uxz(i, j) * xkphi(i)    
c      xkbet = uyx(i, j) * xkxsav(n) 
c     &      + uyy(i, j) * xkysav(m) 
c     &      + uyz(i, j) * xkphi(i)
c      xkprl = uzx(i, j) * xkxsav(n) 
c     &      + uzy(i, j) * xkysav(m) 
c     &      + uzz(i, j) * xkphi(i)
                          
      xkperp2 = xkalp**2 + xkbet**2
      xkperp = sqrt(xkperp2) 
        
      cosa = xkalp / xkperp
      sina = xkbet / xkperp 
      
      cosa2 = cosa**2
      sina2 = sina**2 

!     no derivatives across the edge of the grid
      dxdkwxx = 0.0
      dxdkwxy = 0.0
      dxdkwxz = 0.0
      dxdkwyx = 0.0
      dxdkwyy = 0.0
      dxdkwyz = 0.0
      dxdkwzx = 0.0
      dxdkwzy = 0.0
      dxdkwzz = 0.0
      dydkwxx = 0.0
      dydkwxy = 0.0
      dydkwxz = 0.0
      dydkwyx = 0.0
      dydkwyy = 0.0
      dydkwyz = 0.0
      dydkwzx = 0.0
      dydkwzy = 0.0
      dydkwzz = 0.0
                  

!     ------------------------------
!     take kperp derivatives in +-x
!     ------------------------------     
      if (i .ne. 1 .and. i .ne. nnodex)then
                             
         call dkw(i+1, j, n, m, rho(i+1,j), rho_a,
     &      gradprlb(i+1,j), bmod(i+1,j), bmod_mid(i+1,j),
     &      xm, q, xn(i+1,j), xnuomg,
     &      xkt(i+1,j), omgc(i+1,j), omgp2(i+1,j),
     &      -lmax, lmax, nzfun, ibessel,
     &      xkxsav(n), xkysav(m), nphi, capr(i+1),
     &      bxn(i+1,j), byn(i+1,j), bzn(i+1,j),
     &      uxx(i+1,j), uxy(i+1,j), uxz(i+1,j),
     &      uyx(i+1,j), uyy(i+1,j), uyz(i+1,j),
     &      uzx(i+1,j), uzy(i+1,j), uzz(i+1,j),
     &      dkwxxp, dkwxyp, dkwxzp,
     &      dkwyxp, dkwyyp, dkwyzp, 
     &      dkwzxp, dkwzyp, dkwzzp,
     &      delta0, ndist, nupar, nuper, n_psi,
     &      n_psi_dim, dfduper, dfdupar,
     &      UminPara, UmaxPara, UPERP, UPARA,
     &      vc_mks, df_cql_uprp, df_cql_uprl, nbessj,
     &      nkperp, zi, eps0, v0i, omgrf, xk0, kperp_max,
     &      i_sav, j_sav, upshift, damping, xk_cutoff,rt,
     &      nkx2, nky2) 
     
         call dkw(i-1, j, n, m, rho(i-1,j), rho_a,
     &      gradprlb(i-1,j), bmod(i-1,j), bmod_mid(i-1,j),
     &      xm, q, xn(i-1,j), xnuomg,
     &      xkt(i-1,j), omgc(i-1,j), omgp2(i-1,j),
     &      -lmax, lmax, nzfun, ibessel,
     &      xkxsav(n), xkysav(m), nphi, capr(i-1),
     &      bxn(i-1,j), byn(i-1,j), bzn(i-1,j),
     &      uxx(i-1,j), uxy(i-1,j), uxz(i-1,j),
     &      uyx(i-1,j), uyy(i-1,j), uyz(i-1,j),
     &      uzx(i-1,j), uzy(i-1,j), uzz(i-1,j),
     &      dkwxxm, dkwxym, dkwxzm,
     &      dkwyxm, dkwyym, dkwyzm, 
     &      dkwzxm, dkwzym, dkwzzm,
     &      delta0, ndist, nupar, nuper, n_psi,
     &      n_psi_dim, dfduper, dfdupar,
     &      UminPara, UmaxPara, UPERP, UPARA,
     &      vc_mks, df_cql_uprp, df_cql_uprl, nbessj,
     &      nkperp, zi, eps0, v0i, omgrf, xk0, kperp_max,
     &      i_sav, j_sav, upshift, damping, xk_cutoff, rt,
     &      nkx2, nky2)
     

!        ------------------
!        take x derivatives
!        ------------------ 
         dxdkwxx = (dkwxxp - dkwxxm) / (2. * dx)
         dxdkwxy = (dkwxyp - dkwxym) / (2. * dx)
         dxdkwxz = (dkwxzp - dkwxzm) / (2. * dx)
         dxdkwyx = (dkwyxp - dkwyxm) / (2. * dx)
         dxdkwyy = (dkwyyp - dkwyym) / (2. * dx)
         dxdkwyz = (dkwyzp - dkwyzm) / (2. * dx)
         dxdkwzx = (dkwzxp - dkwzxm) / (2. * dx)
         dxdkwzy = (dkwzyp - dkwzym) / (2. * dx)
         dxdkwzz = (dkwzzp - dkwzzm) / (2. * dx)
         
      end if
      
      
!     ------------------------------
!     take kperp derivatives in +-y
!     ------------------------------        
      if (j .ne. 1. and. j .ne. nnodey)then
         call dkw(i, j+1, n, m, rho(i,j+1), rho_a,
     &      gradprlb(i,j+1), bmod(i,j+1), bmod_mid(i,j+1),
     &      xm, q, xn(i,j+1), xnuomg,
     &      xkt(i,j+1), omgc(i,j+1), omgp2(i,j+1),
     &      -lmax, lmax, nzfun, ibessel,
     &      xkxsav(n), xkysav(m), nphi, capr(i),
     &      bxn(i,j+1), byn(i,j+1), bzn(i,j+1),
     &      uxx(i,j+1), uxy(i,j+1), uxz(i,j+1),
     &      uyx(i,j+1), uyy(i,j+1), uyz(i,j+1),
     &      uzx(i,j+1), uzy(i,j+1), uzz(i,j+1),
     &      dkwxxp, dkwxyp, dkwxzp,
     &      dkwyxp, dkwyyp, dkwyzp, 
     &      dkwzxp, dkwzyp, dkwzzp,
     &      delta0, ndist, nupar, nuper, n_psi,
     &      n_psi_dim, dfduper, dfdupar,
     &      UminPara, UmaxPara, UPERP, UPARA,
     &      vc_mks, df_cql_uprp, df_cql_uprl, nbessj,
     &      nkperp, zi, eps0, v0i, omgrf, xk0, kperp_max,
     &      i_sav, j_sav, upshift, damping, xk_cutoff,rt,
     &      nkx2, nky2) 
                                 
                        
         call dkw(i, j-1, n, m, rho(i,j-1), rho_a,
     &      gradprlb(i,j-1), bmod(i,j-1), bmod_mid(i,j-1),
     &      xm, q, xn(i,j-1), xnuomg,
     &      xkt(i,j-1), omgc(i,j-1), omgp2(i,j-1),
     &      -lmax, lmax, nzfun, ibessel,
     &      xkxsav(n), xkysav(m), nphi, capr(i),
     &      bxn(i,j-1), byn(i,j-1), bzn(i,j-1),
     &      uxx(i,j-1), uxy(i,j-1), uxz(i,j-1),
     &      uyx(i,j-1), uyy(i,j-1), uyz(i,j-1),
     &      uzx(i,j-1), uzy(i,j-1), uzz(i,j-1),
     &      dkwxxm, dkwxym, dkwxzm,
     &      dkwyxm, dkwyym, dkwyzm, 
     &      dkwzxm, dkwzym, dkwzzm,
     &      delta0, ndist, nupar, nuper, n_psi,
     &      n_psi_dim, dfduper, dfdupar,
     &      UminPara, UmaxPara, UPERP, UPARA,
     &      vc_mks, df_cql_uprp, df_cql_uprl, nbessj,
     &      nkperp, zi, eps0, v0i, omgrf, xk0, kperp_max,
     &      i_sav, j_sav, upshift, damping, xk_cutoff,rt,
     &      nkx2, nky2) 
          
                        
!        ------------------
!        take y derivatives
!        ------------------
         dydkwxx = (dkwxxp - dkwxxm) / (2. * dy)
         dydkwxy = (dkwxyp - dkwxym) / (2. * dy)
         dydkwxz = (dkwxzp - dkwxzm) / (2. * dy)
         dydkwyx = (dkwyxp - dkwyxm) / (2. * dy)
         dydkwyy = (dkwyyp - dkwyym) / (2. * dy)
         dydkwyz = (dkwyzp - dkwyzm) / (2. * dy)
         dydkwzx = (dkwzxp - dkwzxm) / (2. * dy)
         dydkwzy = (dkwzyp - dkwzym) / (2. * dy)
         dydkwzz = (dkwzzp - dkwzzm) / (2. * dy)
                                                                                                   
      end if
      
      wxx = uxx(i,j) * dxdkwxx + uxy(i,j) * dydkwxx 
      wxy = uxx(i,j) * dxdkwxy + uxy(i,j) * dydkwxy     
      wxz = uxx(i,j) * dxdkwxz + uxy(i,j) * dydkwxz 
          
      wyx = uxx(i,j) * dxdkwyx + uxy(i,j) * dydkwyx     
      wyy = uxx(i,j) * dxdkwyy + uxy(i,j) * dydkwyy      
      wyz = uxx(i,j) * dxdkwyz + uxy(i,j) * dydkwyz 
           
      wzx = uxx(i,j) * dxdkwzx + uxy(i,j) * dydkwzx     
      wzy = uxx(i,j) * dxdkwzy + uxy(i,j) * dydkwzy      
      wzz = uxx(i,j) * dxdkwzz + uxy(i,j) * dydkwzz 
                                                        

!     -------------------------------------------------------
!     rotate odd order derivatives for kbeta .ne. 0 (Swanson)
!     -------------------------------------------------------      
      wxxp = cosa2 * wxx + sina2 * wyy - cosa * sina * (wxy + wyx) 
      wxyp = cosa2 * wxy - sina2 * wyx + cosa * sina * (wxx - wyy)
      wxzp = cosa * wxz - sina * wyz          
                   
      wyxp = cosa2 * wyx - sina2 * wxy + cosa * sina * (wxx - wyy)
      wyyp = cosa2 * wyy + sina2 * wxx + cosa * sina * (wxy + wyx)
      wyzp = wxz * sina + wyz * cosa             
     
      wzxp = wzx * cosa - wzy * sina
      wzyp = wzx * sina + wzy * cosa
      wzzp = wzz

            
!     ------------------------------------------
!     add rotated odd-order derivatives to sigma
!     ------------------------------------------                                   
      sigxx = sigxx - zi * wxxp 
      sigxy = sigxy - zi * wxyp      
      sigxz = sigxz - zi * wxzp 
          
      sigyx = sigyx - zi * wyxp    
      sigyy = sigyy - zi * wyyp      
      sigyz = sigyz - zi * wyzp 
           
      sigzx = sigzx - zi * wzxp     
      sigzy = sigzy - zi * wzyp     
      sigzz = sigzz - zi * wzzp
                                                                              
      return
      end


c
c***************************************************************************
c

      subroutine ntilda_(ntilda, nxdim, nydim, nnodex, nnodey,
     &   nkx1, nkx2, nky1, nky2, nkdim1, nkdim2, mkdim1, mkdim2,
     &   xm, q, xn, xkt, omgc, omgp2, lmax,
     &   xkxsav, xkysav, nzfun, ibessel,
     &   exk, eyk, ezk, nphi, capr,
     &   bxn, byn, bzn,
     &   uxx, uxy, uxz,
     &   uyx, uyy, uyz,
     &   uzx, uzy, uzz,
     &   myrow, mycol, nprow, npcol, icontxt, desc_amat, dlen_,
     &   xx, yy, isigma, xnuomga, psi, psilim, nboundary,
     &   myid, nproc, delta0, gradprlb, bmod, ndist, bmod_mid,
     &   nupar, nuper, n_psi,
     &   n_psi_dim, dfduper, dfdupar,
     &   UminPara, UmaxPara, UPERP, UPARA,
     &   vc_mks, df_cql_uprp, df_cql_uprl, rho, rho_a, nbessj, 
     &   nkperp, 
     &   zi, eps0, v0i, omgrf, xk0, kperp_max, i_sav, j_sav, upshift, 
     &   damping, xk_cutoff, rt, xkphi,
     &   dxuzx, dyuzx, dxuzy, dyuzy, dxuzz, dyuzz, drdx,
     &   z0_table1, z1_table1, z2_table1, zetai_table, dKdL_table, 
     &   dKdL_giv, nmax, mmax, use_new_z2, ntable, mtable)     

*-----------------------------------------------------------------------
*     This subroutine calculates the plasma current for a single species
*-----------------------------------------------------------------------

      implicit none

      logical:: ismine
      logical:: use_new_z2      

      complex:: zi
      real:: eps0, v0i, omgrf, xk0, kperp_max
      
      integer::ntable, mtable      
      integer::i_sav, j_sav, upshift, nmax, mmax 
      real:: damping, xk_cutoff, rt
      
      complex:: z0_table1(ntable, mtable)
      complex:: z1_table1(ntable, mtable)
      complex:: z2_table1(ntable, mtable)
            
      real:: dKdL_table(mtable), zetai_table(ntable)      
      

      integer::nproc, myid, ngrid, id, ndist, nbessj, nkperp
      integer:: i, j, n, m, lmax, nzfun, ibessel, nphi
      integer::rsrc, csrc, myrow, mycol, nprow, npcol, lrindx, lcindx,
     &   icontxt, nboundary
      integer::dlen_, desc_amat(dlen_)


      integer::nxdim, nydim, nnodex, nnodey,
     1   nkx1, nkx2, nky1, nky2, nkdim1, nkdim2, mkdim1, mkdim2, isigma
     
      real:: xkphi(nxdim), dkprldl, dKdL_giv, alphae, akprl
      
      real:: xkprl, drdx(nxdim)

      real:: xm, omgc(nxdim, nydim), omgp2(nxdim, nydim),
     &     psi(nxdim, nydim), psilim
      real:: capr(nxdim), xnuomg, delta0
      real:: gradprlb(nxdim, nydim), bmod(nxdim, nydim),
     &    bmod_mid(nxdim, nydim), xnuomga(nxdim, nydim)

      complex:: xx(nkdim1 : nkdim2, 1 : nxdim),
     &        yy(mkdim1 : mkdim2, 1 : nydim)

      complex:: ntilda(nxdim, nydim)

      complex:: sigxx, sigxy, sigxz,
     &        sigyx, sigyy, sigyz,
     &        sigzx, sigzy, sigzz
     
      complex:: delta_x, delta_y, delta_z

      complex:: cexpkxky
      complex:: exk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &        eyk(nkdim1 : nkdim2, mkdim1 : mkdim2),
     &        ezk(nkdim1 : nkdim2, mkdim1 : mkdim2)

      real:: xkxsav(nkdim1 : nkdim2), xkysav(mkdim1 : mkdim2)
      real:: q, xn(nxdim, nydim), xkt(nxdim, nydim)
      
      real:: bxn(nxdim, nydim), byn(nxdim, nydim), bzn(nxdim, nydim)

      real:: uxx(nxdim, nydim), uxy(nxdim, nydim), uxz(nxdim,nydim),
     &     uyx(nxdim, nydim), uyy(nxdim, nydim), uyz(nxdim,nydim),
     &     uzx(nxdim, nydim), uzy(nxdim, nydim), uzz(nxdim,nydim)
      real:: dbxdx, dbxdy, dbydx, dbydy, dbphidx, dbphidy
      real:: bhatgradbx, bhatgradby, bhatgradbz
     
      real:: dxuzx(nxdim,nydim),dyuzx(nxdim, nydim), dxuzy(nxdim,nydim), 
     &     dyuzy(nxdim, nydim), dxuzz(nxdim, nydim), dyuzz(nxdim,nydim)

      real:: rho(nxdim,nydim), xkalp, xkbet, xkperp, sgn_kprl, akprl_min
      common/upcom/akprl_min





      integer:: n_psi_dim, nuper, nupar, n_psi

      real:: UPERP(NUPER), UPARA(NUPAR)
      real:: DFDUPER(NUPER,NUPAR),DFDUPAR(NUPER,NUPAR)
        real:: UminPara,UmaxPara
      real:: df_cql_uprp(NUPER, NUPAR, n_psi_dim)
      real:: df_cql_uprl(NUPER, NUPAR, n_psi_dim)
      real:: vc_mks, rho_a(n_psi_dim)
      
      ntilda(:,:) = 0.0

c--Loop over mode numbers and mesh:
      do i = 1, nnodex
         do j = 1, nnodey
         
            xnuomg = xnuomga(i,j)

            ngrid = (i - 1) * nnodey + j
            id = mod(ngrid, nproc)
            if(id .eq. myid)then

            ntilda(i,j) = 0.0

            if(psi(i,j) .le. psilim .and. nboundary .eq. 1
     &                              .or.  nboundary .eq. 0)then

               do n = nkx1, nkx2
                  do m = nky1, nky2
                  
                     xkalp = uxx(i,j) * xkxsav(n) 
     &                     + uxy(i,j) * xkysav(m) 
     &                     + uxz(i,j) * xkphi(i)
                     xkbet = uyx(i,j) * xkxsav(n) 
     &                     + uyy(i,j) * xkysav(m) 
     &                     + uyz(i,j) * xkphi(i)
                     xkprl = uzx(i,j) * xkxsav(n) 
     &                     + uzy(i,j) * xkysav(m) 
     &                     + uzz(i,j) * xkphi(i)
                     xkperp = sqrt(xkalp**2 + xkbet**2)
      
                     if (xkprl  .eq. 0.0) xkprl  = 1.0e-08
                     if (xkperp .eq. 0.0) xkperp = 1.0e-08                                                                      
                        
                     dbxdx = dxuzx(i,j)
                     dbxdy = dyuzx(i,j)
                     dbydx = dxuzy(i,j)
                     dbydy = dyuzy(i,j)
                     dbphidx = dxuzz(i,j)
                     dbphidy = dyuzz(i,j)
                                                                
      
                     bhatgradbx =  bxn(i,j) * dbxdx 
     &                           + byn(i,j) * dbxdy
                     bhatgradby =  bxn(i,j) * dbydx 
     &                           + byn(i,j) * dbydy 
                     bhatgradbz =  bxn(i,j) * (dbphidx  
     &                           - bzn(i,j) / capr(i) * drdx(i))
     &                           + byn(i,j) * dbphidy
     
                     dkprldl = xkxsav(n) * bhatgradbx
     &                       + xkysav(m) * bhatgradby
     &                       + xkphi(i)  * bhatgradbz
     
                     alphae = sqrt(2. * xkt(i,j) / xm)  
      
                     dKdL_giv = (alphae / omgrf)**2 * dkprldl
                                                                                

      
*                    ------------------------------------
*                    Optional: leave out upshift in xkprl
*                    --------------------------------- --          
                     if (upshift .eq. 0) xkprl = uzz(i, j) * xkphi(i)
c                    if (upshift .eq. 0) xkprl = nphi / rt
      
                     if (upshift .eq. -1) then      
                        if (xkperp .gt. xk_cutoff) 
     &                             xkprl = uzz(i,j) * xkphi(i)
                     end if
      
                     if (xkprl  .eq. 0.0) xkprl  = 1.0e-08
                     if (xkperp .eq. 0.0) xkperp = 1.0e-08
                        
                     sgn_kprl = sign(1.0, xkprl)
                     akprl = abs(xkprl)                       
                     
!                    -------------------------------------------------
!                    Optional: Don't allow xkprl to be 0 (upshift = -2)
!                    -------------------------------------------------        
                     if (upshift .eq. -2)then
                        if (akprl .lt. akprl_min) then
                           xkprl = akprl_min* sgn_kprl
                        end if 
                     end if           
      
                     if(xkperp .gt. kperp_max)then
                        write (6, *)"xkperp gt kperp_max in ntilda_"
                        write (15, *)"xkperp gt kperp_max in ntilda_"
                     end if
                                  
                     call delta_(i, j, n, m, rho(i,j),rho_a,
     &                      delta_x, delta_y, delta_z,
     &                      gradprlb(i,j), bmod(i,j), bmod_mid(i,j),
     &                      xm, q, xn(i,j), xnuomg,
     &                      xkt(i,j), omgc(i,j), omgp2(i,j),
     &                      -lmax, lmax, nzfun, ibessel,
     &                      xkxsav(n), xkysav(m), nphi, capr(i),
     &                      bxn(i,j), byn(i,j), bzn(i,j),
     &                      uxx(i,j), uxy(i,j), uxz(i,j),
     &                      uyx(i,j), uyy(i,j), uyz(i,j),
     &                      uzx(i,j), uzy(i,j), uzz(i,j),
     &                      delta0, ndist, nupar, nuper, n_psi,
     &                      n_psi_dim, dfduper, dfdupar,
     &                      UminPara, UmaxPara, UPERP, UPARA,
     &                      vc_mks, df_cql_uprp, df_cql_uprl, nbessj,
     &                      nkperp, zi, eps0, v0i, omgrf, xk0,
     &                      kperp_max, i_sav, j_sav, upshift, 
     &                      damping, xk_cutoff, rt, nkx2, nky2, xkprl, 
     &                      xkperp, xkalp, xkbet, z0_table1, z1_table1, 
     &                      z2_table1, zetai_table, dKdL_table, 
     &                      dKdL_giv, nmax, mmax, use_new_z2, ntable,
     &                      mtable)


                     cexpkxky = xx(n, i) * yy(m, j)

                     ntilda(i,j) = ntilda(i,j) 
     &                           + (delta_x * exk(n,m)
     &                           +  delta_y * eyk(n,m)
     &                           +  delta_z * ezk(n,m)) * cexpkxky

                  end do
               end do

            end if

            end if

         end do
      end do

      call blacs_barrier(icontxt, 'All')
     
      call zgsum2d(icontxt, 'All', ' ', nnodex, nnodey, ntilda,
     &   nxdim, -1, -1)

      return

 1311 format(1p,9e12.4)
  100 format (1p,8e12.4)
  101 format (10i10)

      end
