! Compare src/text_io.f90 with write and read, for ordinary numbers and hard cases.
! In the top directory, with TMPDIR set (writes three files of about 100 MB there):
!   gfortran -O3 -fopenmp -J$TMPDIR src/text_io.f90 test/text_io_check.f90 -o $TMPDIR/text_io_check
!   (cd $TMPDIR && ulimit -s unlimited && ./text_io_check && cmp text1 text2 && echo files are the same)
program text_io_check
  use text_io
  use, intrinsic :: iso_fortran_env, only: r4 => real32, r8 => real64
  use, intrinsic :: ieee_arithmetic
  implicit none
  integer, parameter :: n = 1200000
  real(r8), allocatable :: a(:), b(:), u(:, :)
  real(r4), allocatable :: c(:), d(:)
  character(len=20) :: s
  integer :: i, k, bad, i1, i2, j(12)
  allocate(a(n), b(n), c(n), d(n), u(2, n))
  call random_seed(size=k)
  call random_seed(put=[(12345 + i, i = 1, k)])
  call random_number(u)
  do i = 1, n
     k = int(200*(u(2, i) - 0.5))
     select case (mod(i, 8))
     case (0); a(i) = (u(1, i) - 0.5)*10._r8**(60*(u(2, i) - 0.5))
     case (1); a(i) = (u(1, i) - 0.5)*10._r8**(600*(u(2, i) - 0.5))
     case (2)                                                ! close to a tie
        write(s, '(i6,a,sp,i4.3)') int(u(1, i)*999999), '5E', k
        read(s, *) a(i)
     case (3); a(i) = nint(u(1, i)*2000)*0.125_r8*10**int(u(2, i)*6)   ! ties
     case (4); a(i) = 10._r8**k
     case (5); a(i) = nearest(10._r8**k, u(1, i) - 0.5_r8)
     case (6); a(i) = real((u(1, i) - 0.5)*1e3, r4)
     case (7); a(i) = sign(0._r8, u(1, i) - 0.5)
     end select
  end do
  a(17) = ieee_value(1._r8, ieee_quiet_nan); a(33) = ieee_value(1._r8, ieee_positive_inf)
  a(41) = -huge(1._r8); a(57) = 5e-324_r8

  open(10, file='text1'); open(11, file='text2')
  write(10, '(1p,6e12.4)') a;      call put_reals(11, a)
  write(10, '(1p,6e12.4)') a(1:5); call put_reals(11, a(1:5))
  write(10, '(1p,6e12.4)') a(1:0); call put_reals(11, a(1:0))
  write(10, '(1p,7e14.6)') a;      call put_reals(11, a, 6, 7)
  write(10, '(1p,6e18.10)') a;     call put_reals(11, a, 10)
  write(10, '(1p,8e22.14)') a;     call put_reals(11, a, 14, 8)
  write(10, '(6e17.4)') a;         call put_vtk(11, reshape(a, [n/10, 10]))
  close(10); close(11)

  where (.not. (abs(a) < 1e37 .and. (abs(a) > 1e-37 .or. a == 0))) a = 1    ! 4 bytes in the reader
  open(10, file='text3')
  write(10, '(10i10)') -7, 12345, 6                          ! one more than is read
  write(10, '(10i10)') [(i, i = 1, 12)]
  write(10, '(1p,6e12.4)') a
  write(10, '(1p,6e12.4)') a(1:9)
  write(10, '(1p,6e18.10)') a
  write(10, '(1p,8e22.14)') a
  close(10)
  open(10, file='text3')
  call get_open('text3')
  read(10, *); call get_integers(i1, i2)
  bad = count([i1, i2] /= [-7, 12345])
  read(10, *); read(10, *); call get_integers(j)
  bad = bad + count(j /= [(i, i = 1, 12)])
  read(10, '(1p,6e12.4)') c; call get_reals(d);             bad = bad + count(c /= d)
  read(10, '(1p,6e12.4)') c(1:8); call get_reals(d(1:8));   bad = bad + count(c /= d)
  read(10, '(1p,6e18.10)') u(1, :); call get_reals(b, 10);  bad = bad + count(u(1, :) /= b)
  read(10, '(1p,8e22.14)') u(1, :); call get_reals(b, 14, 8); bad = bad + count(u(1, :) /= b)
  close(10); call get_close
  print *, 'values read differently: ', bad
  if (bad > 0) error stop 1
end program text_io_check
