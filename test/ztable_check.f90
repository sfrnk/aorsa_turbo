! Compare the electron Z table (src/electron_ztable.f90) with direct sums (integral, 10000 points each).
! Random entries of four tables. After make, in the top directory, with TMPDIR set:
!   gfortran -O3 -fopenmp -cpp -fdefault-real-8 -fdefault-double-8 -Imod -J$TMPDIR test/ztable_check.f90 \
!     obj/electron_ztable.o -o $TMPDIR/ztable_check
!   $TMPDIR/ztable_check
program ztable_check
  use electron_ztable
  implicit none
  integer, parameter :: nx = 750, ny = 99, k = 300
  real :: x(nx), y(ny), e, r(2)
  complex, dimension(nx, ny) :: z0, z1, z2
  complex :: a, b, c
  integer :: i, n, m, is, c0, c1, cr
  real, parameter :: lo(4) = [-4.37, -10., -30., -1.e-2], hi(4) = [3.12, 10., 25., 2.e-2], &
     dl(4) = [-.1, -1., -30., -1.e-6], dh(4) = [.1, 1.5, 20., 0.]
  do is = 1, 4
     x = [(lo(is) + (i-1)*(hi(is)-lo(is))/(nx-1), i=1,nx)]
     y = [(dl(is) + (i-1)*(dh(is)-dl(is))/(ny-1), i=1,ny)]
     if (is == 2) x(5) = 0
     call system_clock(c0, cr)
     call ztable_sums(nx, ny, x, y, nx, z0, z1, z2, 0, 1)
     call system_clock(c1)
     e = 0
     do i = 1, k
        call random_number(r); n = 1 + int(r(1)*nx); m = 1 + int(r(2)*ny)
        if (i == 1) n = 5
        call integral(x(n), y(m), a, b, c)
        e = max(e, abs(a-z0(n,m)), abs(b-z1(n,m)), abs(c-z2(n,m)))
     end do
     print '(a,i2,a,es9.1,a,f8.2,a)', 'range', is, ': max abs error', e, '   time', 1e3*(c1-c0)/real(cr), ' ms'
  end do
contains

  ! Z functions of the electrons for l = 0 (Berry 2016, Eq. A6 to A9), trapezoidal rule with a smooth end
  subroutine integral(zetai, dKdL, z0, z1, z2)
    real, intent(in) :: zetai, dKdL
    complex, intent(out) :: z0, z1, z2
    complex, parameter :: zi = (0., 1.)
    integer, parameter :: npts = 10000, j_filt = npts/2
    complex :: beta, c, f(3)
    real :: dz, z, w
    integer :: j
    dz = 0.0628
    if (zetai /= 0) dz = min(dz, 1/(5*abs(zetai)))
    f = 0
    do j = 1, npts
       z = (j-1)*dz
       w = 1
       if (j == 1 .or. j == npts) w = 0.5
       if (j >= npts - j_filt) w = w*cos(real(j - j_filt)/j_filt*2*atan(1.))
       beta = 1/sqrt(1 - 0.5*zi*dKdL*z**2)
       c = w*exp(zi*z - 0.25*(z*beta*zetai)**2)
       f(1) = f(1) + zi*zetai*beta*c
       f(2) = f(2) + 0.5*zetai**2*beta**3*z*c
       f(3) = f(3) + 0.5*zi*zetai*beta**3*(1 - 0.5*(beta*zetai*z)**2)*c
    end do
    z0 = f(1)*dz; z1 = f(2)*dz; z2 = f(3)*dz
  end subroutine integral
end program ztable_check
