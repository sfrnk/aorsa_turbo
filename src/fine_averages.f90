! Flux surface averages of the absorbed power and the driven current on a grid of 500 x 500 points,
! to which rho and the function are interpolated. They are smoother than those of fluxavg (main
! program), which has one value for each grid cell. In aorsa2d.nc their names end in _fine.
module fine_averages_mod
  use nc_out, only: put
  implicit none
  private
  public :: fine_averages

  integer, parameter :: nxf = 500, nyf = 500

contains

  ! redotj, wdot: power by species (R, Z, 0:6). xjprl: driven current. sp: species for the output.
  ! Only rank 0 calls this
  subroutine fine_averages(nnodex, nnodey, rwleft, rwright, ybottom, ytop, rt, rho, rhomax, redotj, wdot, xjprl, sp)
    integer, intent(in) :: nnodex, nnodey, sp(:)
    real, intent(in) :: rwleft, rwright, ybottom, ytop, rt, rhomax
    real, intent(in) :: rho(:, :), redotj(:, :, 0:), wdot(:, :, 0:), xjprl(:, :)
    integer, parameter :: maxpair = nxf*nyf
    integer :: n, npair, k
    integer, allocatable :: ipair(:, :)
    real, allocatable :: wpair(:, :)
    real :: dx, dy, drho, f(nnodex, nnodey)
    real, dimension(nnodex/2) :: dvol, darea, current
    real, dimension(nnodex/2, size(sp)) :: e, w

    n = nnodex/2
    dx = (rwright - rwleft)/nnodex
    dy = (ytop - ybottom)/nnodey
    drho = rhomax/(n - 1)
    allocate(ipair(3, maxpair), wpair(0:5, maxpair))
    f = rho(:nnodex, :nnodey)
    call flux_weights(f, nnodex, nnodey, nnodex, nnodey, dx, dy, rt + (rwleft - rt), rwright - rwleft, ytop - ybottom, &
         nxf, nyf, n, drho, n, maxpair, npair, ipair, wpair, dvol, darea)
    do k = 1, size(sp)
       f = redotj(:nnodex, :nnodey, sp(k))
       call fluxavg2(f, e(:, k), nnodex, nnodey, n, nnodex, nnodey, n, npair, ipair, wpair, dvol)
       f = wdot(:nnodex, :nnodey, sp(k))
       call fluxavg2(f, w(:, k), nnodex, nnodey, n, nnodex, nnodey, n, npair, ipair, wpair, dvol)
    end do
    f = xjprl(:nnodex, :nnodey)
    call fluxavg2(f, current, nnodex, nnodey, n, nnodex, nnodey, n, npair, ipair, wpair, dvol)
    deallocate(ipair, wpair)                                 ! locals are SAVEd here

    call put('dvol_fine', dvol, 'rhon', 'volume between rhon(n) and rhon(n+1), fine grid', 'm3')
    call put('darea_fine', darea, 'rhon', 'area between rhon(n) and rhon(n+1), fine grid', 'm2')
    call put('redotjavg_fine', e, 'rhon,species,mode', 'average of redotj, fine grid', 'W/m3')
    call put('wdotavg_fine', w, 'rhon,species,mode', 'average of wdot, fine grid', 'W/m3')
    call put('xjprlavg_fine', current, 'rhon,mode', 'average of the driven current, fine grid', 'A/m2')
  end subroutine fine_averages

  subroutine flux_weights(rho, nxdim, nydim, nnodex, nnodey, dx, dy, &
    xleft, xmax, ymax, nxf, nyf, nnoderho, drho, nrhodim, &
    maxpair, npair, ipair, wpair, dvol, darea)

  ! Flux surface averages are sums over a fine grid of nxf * nyf points, to
  ! which rho and the function are interpolated. The interpolation is
  ! linear in the function, so its weights are added up once for each pair
  ! of a grid cell and a flux surface:
  !    ipair(1:3, k): i, j of the cell and the flux surface n
  !    wpair(0:5, k): volume integrals of the interpolation weights of
  !                   f(i, j-1), f(i-1, j), f(i, j), f(i+1, j),
  !                   f(i, j+1), f(i+1, j+1)
  ! Cell i has grid point i in its centre, at xprime(i) = (i - 1/2) dx. Beyond
  ! the outermost grid points the values there are used (at the axis of a
  ! mirror this is the symmetry). There are at most as many pairs as fine
  ! points.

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

  ! ix1(ic): first fine point in or after cell ic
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
              r = rho(ic, jm) * a(0, i) + rho(im, jc) * a(1, i) &
               + rho(ic, jc) * a(2, i) + rho(ip, jc) * a(3, i) &
               + rho(ic, jp) * a(4, i) + rho(ip, jp) * a(5, i)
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

  end subroutine flux_weights

  subroutine fluxavg2(f, favg, nxdim, nydim, nrhodim, &
    nnodex, nnodey, nnoderho, npair, ipair, wpair, dvol)

  ! Flux surface average of f with the weights from flux_weights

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
     favg(n) = favg(n) &
       + f(i, jm) * wpair(0, k) + f(im, j) * wpair(1, k) &
       + f(i, j)  * wpair(2, k) + f(ip, j) * wpair(3, k) &
       + f(i, jp) * wpair(4, k) + f(ip, jp) * wpair(5, k)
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

  end subroutine fluxavg2

end module fine_averages_mod
