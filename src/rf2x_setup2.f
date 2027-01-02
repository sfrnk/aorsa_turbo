      subroutine run_rf2x(nmodesx, nmodesy, rwleft, rwright,
     &   ytop, ybottom, myid, nxdim, nydim,
     &   rt, b0, rho,
     &   redotj_sp, redotji, xjprl, wdot_sp, rhomax, sp, nsp)

      use text_io
      use nc_out
      use size_mod

      implicit none

      integer::  nxdim, nydim, myid
*     species in the output file
      integer :: nsp, sp(nsp)
      integer n

      integer :: nxmx, nymx

      integer nrhomax
      integer nnodex_fine, nnodey_fine

      parameter (nnodex_fine = 500)
      parameter (nnodey_fine = 500)

      parameter (nxmx = nmodesmax)
      parameter (nymx = mmodesmax)
      parameter (nrhomax = nmodesmax * 2)

      real rhomax

      integer :: nmodesx, nmodesy, nnodex, nnodey, i, j

      integer nnoderho

      real :: eta, b0, rt, ytop, ybottom, qavg0, ymax, xiota0,
     &   psilim, rwleft, rwright, xwleft

      real :: xmax, pi, twopi

      real :: capr(nxmx), xprime(nxmx), x(nxmx), dx

      integer maxpair, npair
      parameter (maxpair = nnodex_fine * nnodey_fine)
      integer, allocatable :: ipair(:, :)
      real, allocatable :: wpair(:, :)

*     by species: 0 electrons, 1 to 6 ions
      real redotj_sp(nxdim, nydim, 0:6), wdot_sp(nxdim, nydim, 0:6)
      real, dimension(nrhomax, 0:6) :: redotjavg, wdotavg, redotj_int,
     &   wdot_int, redotj_dvol, wdot_dvol
      integer is

      real rhon(nrhomax), drho

      real redotjiavg(nrhomax), xjprlavg(nrhomax)
      real darea(nrhomax), dvol(nrhomax), volume(nrhomax)

      real :: xjprl_int(nrhomax)

      real :: rho(nxdim, nydim), theta(nxmx, nymx), theta0(nxmx, nymx)

      real :: xjprl(nxdim, nydim)

      real redotji(nxdim, nydim)

      real :: yprime(nymx), y(nymx), dy

!------------------end of declarations----------------------------------

*     ---------------------------------
*     set default values of input data:
*     ---------------------------------

      nnoderho = nmodesx/2 !50  !JCW bad magic number

      psilim = .99

      eta = 4.5000E-01

      ymax = 0.0

      qavg0 = 1.0

      nnodex = nmodesx

      nnodey = nmodesy

      if (qavg0 .ne. 0.0) xiota0 = 1./qavg0

      pi = 3.141592654
      twopi = 2. * pi
      xmax = rwright - rwleft
      ymax = ytop - ybottom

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

*     -------------------------------------------------------------------
*     Flux surface averages, their integrals over rhon, and the power in
*     each shell
*     -------------------------------------------------------------------
      call fluxavg2(redotji, redotjiavg, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, npair, ipair, wpair, dvol)
      call fluxavg2(xjprl, xjprlavg, nxmx, nymx, nrhomax,
     &   nnodex, nnodey, nnoderho, npair, ipair, wpair, dvol)
      call rhograte(rhon, xjprlavg, 1, nnoderho, xjprl_int,
     &   nrhomax, darea)

      redotj_dvol = 0.0
      wdot_dvol = 0.0
      do is = 0, 6
         call fluxavg2(redotj_sp(:,:,is), redotjavg(:,is), nxmx, nymx,
     &      nrhomax, nnodex, nnodey, nnoderho, npair, ipair, wpair,
     &      dvol)
         call fluxavg2(wdot_sp(:,:,is), wdotavg(:,is), nxmx, nymx,
     &      nrhomax, nnodex, nnodey, nnoderho, npair, ipair, wpair,
     &      dvol)
         call rhograte(rhon, redotjavg(:,is), 1, nnoderho,
     &      redotj_int(:,is), nrhomax, dvol)
         call rhograte(rhon, wdotavg(:,is), 1, nnoderho,
     &      wdot_int(:,is), nrhomax, dvol)
         do n = 1, nnoderho - 1
            redotj_dvol(n+1,is) = redotjavg(n,is) * dvol(n)
            wdot_dvol(n+1,is) = wdotavg(n,is) * dvol(n)
         end do
      end do

*     --------------------------------
*     Open and write SWIM output file:
*     --------------------------------
      if (myid.eq.0) then

         call put('dvol_fine', dvol(1:nnoderho), 'rhon',
     &      'volume between rhon(n) and rhon(n+1), fine grid', 'm3')
         call put('darea_fine', darea(1:nnoderho), 'rhon',
     &      'area between rhon(n) and rhon(n+1), fine grid', 'm2')
         call put('redotjavg_fine', redotjavg(1:nnoderho, sp),
     &      'rhon,species,mode',
     &      'average of redotj, fine grid', 'W/m3')
         call put('wdotavg_fine', wdotavg(1:nnoderho, sp),
     &      'rhon,species,mode',
     &      'average of wdot, fine grid', 'W/m3')
         call put('xjprlavg_fine', xjprlavg(1:nnoderho), 'rhon,mode',
     &      'average of the driven current, fine grid', 'A/m2')

         open(unit=99, file='out_swim', status='unknown',
     &                                              form='formatted')

            write(99, 309) nnoderho
            call put_reals(99, rhon(1:nnoderho))

            call put_reals(99, dvol(1:nnoderho - 1))

            call put_by_species(99, redotj_int)
            call put_by_species(99, wdot_int)
            call put_by_species(99, redotj_dvol)
            call put_by_species(99, wdot_dvol)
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

         call put_by_species(38, redotjavg)
         call put_reals(38, redotjiavg(1:nnoderho))

         call put_reals(38, xjprlavg(1:nnoderho))
         call put_reals(38, xjprl_int(1:nnoderho))

         call put_by_species(38, wdotavg)
         call put_by_species(38, redotj_int)
         call put_by_species(38, wdot_int)
         call put_by_species(38, redotj_dvol)
         call put_by_species(38, wdot_dvol)
      end if

  310 format(1p,6e12.4)
  309 format(10i10)

      deallocate(ipair, wpair)

      contains

*     electrons first, then ions 1 to 6
      subroutine put_by_species(unit, f)
      integer, intent(in) :: unit
      real, intent(in) :: f(nrhomax, 0:6)
      integer :: is

      do is = 0, 6
         call put_reals(unit, f(1:nnoderho, is))
      end do
      end subroutine put_by_species

      end subroutine run_rf2x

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
      real :: zeta, eta, dx, dy, xmax, ymax, xmin, ymin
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
*     Cell i has grid point i in its centre, at xprime(i) = (i - 1/2) dx. Beyond
*     the outermost grid points the values there are used (at the axis of a
*     mirror this is the symmetry). There are at most as many pairs as fine
*     points.

      implicit none

      integer nxdim, nydim, nnodex, nnodey, nxf, nyf, nnoderho, nrhodim
      integer maxpair, npair, ipair(3, maxpair)
      real rho(nxdim, nydim), dx, dy, xleft, xmax, ymax, drho
      real wpair(0:5, maxpair), dvol(nrhodim), darea(nrhodim)

      integer i, j, n, l, m1, m2, ic, jc, n1, n2, im, ip, jm, jp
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
         p(i) = xf / dx - ic + 0.5
         vol(i) = dxf * dyf * twopi * (xf + xleft)
      end do
      jy1 = nyf + 1
      do j = nyf, 1, -1
         yf = (j - 1) * dyf + dyf / 2.0
         jc = int(yf / dy) + 1
         if (jc .le. nnodey) jy1(1:jc) = j
         q(j) = yf / dy - jc + 0.5
      end do

      do jc = 1, nnodey
         jm = max(jc - 1, 1)
         jp = min(jc + 1, nnodey)
         do ic = 1, nnodex
            im = max(ic - 1, 1)
            ip = min(ic + 1, nnodex)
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
                  r = rho(ic, jm) * a(0, i) + rho(im, jc) * a(1, i)
     &              + rho(ic, jc) * a(2, i) + rho(ip, jc) * a(3, i)
     &              + rho(ic, jp) * a(4, i) + rho(ip, jp) * a(5, i)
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
     &   nnodex, nnodey, nnoderho, npair, ipair, wpair, dvol)

*     Flux surface average of f with the weights from flux_weights

      implicit none

      integer nxdim, nydim, nrhodim, nnodex, nnodey, nnoderho
      integer npair, ipair(3, npair)
      integer n, i, j, k, im, ip, jm, jp
      real f(nxdim, nydim), favg(nrhodim), wpair(0:5, npair)
      real dvol(nrhodim)

      favg = 0.0
      do k = 1, npair
         i = ipair(1, k)
         j = ipair(2, k)
         n = ipair(3, k)
         im = max(i - 1, 1)
         ip = min(i + 1, nnodex)
         jm = max(j - 1, 1)
         jp = min(j + 1, nnodey)
         favg(n) = favg(n)
     &      + f(i, jm) * wpair(0, k) + f(im, j) * wpair(1, k)
     &      + f(i, j)  * wpair(2, k) + f(ip, j) * wpair(3, k)
     &      + f(i, jp) * wpair(4, k) + f(ip, jp) * wpair(5, k)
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


