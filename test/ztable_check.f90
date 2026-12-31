! Compare the electron Z table (src/electron_ztable.f90) with the direct sums of znew_integral1.
! Random entries of four tables. After make, in the top directory, with TMPDIR set:
!   gfortran -O3 -fopenmp -cpp -fdefault-real-8 -fdefault-double-8 -Imod -J$TMPDIR test/ztable_check.f90 \
!     obj/{electron_ztable,zfunction,zfun_mod,zfun_vec,aorsaSubs,cbessel_mod,bessel,ztable}.o -o $TMPDIR/ztable_check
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
        call znew_integral1(x(n), y(m), a, b, c)
        e = max(e, abs(a-z0(n,m)), abs(b-z1(n,m)), abs(c-z2(n,m)))
     end do
     print '(a,i2,a,es9.1,a,f8.2,a)', 'range', is, ': max abs error', e, '   time', 1e3*(c1-c0)/real(cr), ' ms'
  end do
end program ztable_check
