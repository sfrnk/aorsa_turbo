! Measured limits of this machine, for the floors in doc/speedup_results.md.
!
!   gfortran -O3 -march=native -ffast-math -fopenmp test/limits.f90 -o limits -lopenblas
!   OMP_NUM_THREADS=10 taskset -c 0,2,4,6,8,10,12,14,16,18 ./limits       (one hardware thread per core)
!
! Rates are the best of several repeats, for all threads together:
!   zgemm, zgetrf      GFlop/s at the sizes of the wave solve
!   copy, triad        GB/s for arrays that do not fit in cache
!   exp ... cmul-add   10^9 results/s in double precision on data in the first level cache
!   text               MB/s of a formatted write (one thread)

program limits

  use omp_lib
  use, intrinsic :: iso_fortran_env, only: r8 => real64

  implicit none

  integer :: nthread, sizes(3) = [600, 1806, 7212], i

  nthread = omp_get_max_threads()
  write(*, '(a,i0)') 'threads ', nthread
  do i = 1, 3
     call blas(sizes(i))
  end do
  call memory
  call functions
  call text

contains

  subroutine blas(n)
    integer, intent(in) :: n
    complex(r8), allocatable :: a(:, :), b(:, :), c(:, :)
    integer, allocatable :: ipiv(:)
    real(r8) :: t, tm, tf, x(2)
    integer :: k, info, i, j, m
    m = min(n, 3000)
    allocate(a(n, n), b(m, m), c(m, m), ipiv(n))
    tm = huge(tm); tf = huge(tf)
    do k = 1, merge(2, 5, n > 5000)
       do j = 1, n
          do i = 1, n
             call random_number(x); a(i, j) = cmplx(x(1) - 0.5, x(2) - 0.5, r8)
          end do
       end do
       b = a(1:m, 1:m); c = 0
       t = omp_get_wtime()
       call zgemm('n', 'n', m, m, m, (1._r8, 0._r8), a, n, b, m, (0._r8, 0._r8), c, m)
       tm = min(tm, omp_get_wtime() - t)
       t = omp_get_wtime()
       call zgetrf(n, n, a, n, ipiv, info)
       tf = min(tf, omp_get_wtime() - t)
    end do
    write(*, '(a,i5,f9.1,a,f8.3,a)') 'zgemm  n =', m, 8e-9*real(m, r8)**3/tm, ' GFlop/s ', tm, ' s'
    write(*, '(a,i5,f9.1,a,f8.3,a)') 'zgetrf n =', n, 8e-9/3*real(n, r8)**3/tf, ' GFlop/s ', tf, ' s'
  end subroutine blas

  subroutine memory
    integer, parameter :: n = 40000000
    real(r8), allocatable :: a(:), b(:), c(:)
    real(r8) :: t, tc, tt
    integer :: k, i
    allocate(a(n), b(n), c(n))
    !$omp parallel do schedule(static)
    do i = 1, n
       a(i) = 0; b(i) = 1; c(i) = 2
    end do
    tc = huge(tc); tt = huge(tt)
    do k = 1, 8
       t = omp_get_wtime()
       !$omp parallel do simd schedule(static)
       do i = 1, n
          a(i) = b(i)
       end do
       tc = min(tc, omp_get_wtime() - t)
       t = omp_get_wtime()
       !$omp parallel do simd schedule(static)
       do i = 1, n
          a(i) = b(i) + 3*c(i)
       end do
       tt = min(tt, omp_get_wtime() - t)
    end do
    write(*, '(2(a,f7.1),a)') 'copy ', 16e-9*n/tc, '  triad ', 24e-9*n/tt, ' GB/s (without write-allocate)'
  end subroutine memory

  subroutine functions
    character(8) :: names(5) = ['exp     ', 'sin+cos ', 'divide  ', 'sqrt    ', 'cmul-add']
    integer :: f
    do f = 1, 5
       call rate(f, names(f))
    end do
  end subroutine functions

  subroutine rate(f, name)
    integer, intent(in) :: f
    character(*), intent(in) :: name
    integer, parameter :: n = 512, nrep = 40000
    real(r8) :: x(n), y(n), z(n), w(n), t, best, s
    integer :: k, i, m
    best = huge(best)
    do k = 1, 3
       !$omp parallel private(x, y, z, w, i, m, s)
       do i = 1, n
          x(i) = 0.1_r8 + i*1e-3_r8; y(i) = 1.5_r8 - i*1e-3_r8; z(i) = 0; w(i) = 0
       end do
       !$omp barrier
       !$omp master
       t = omp_get_wtime()
       !$omp end master
       do m = 1, nrep
          s = 1e-9_r8*m
          select case (f)
          case (1)
             !$omp simd
             do i = 1, n
                z(i) = exp(-x(i))
             end do
          case (2)
             !$omp simd
             do i = 1, n
                z(i) = cos(x(i))
             end do
             !$omp simd        ! in one loop gfortran merges the two into a scalar call
             do i = 1, n
                w(i) = sin(x(i))
             end do
          case (3)
             !$omp simd
             do i = 1, n
                z(i) = y(i)/x(i)
             end do
          case (4)
             !$omp simd
             do i = 1, n
                z(i) = sqrt(x(i))
             end do
          case (5)
             !$omp simd
             do i = 1, n
                z(i) = z(i) + s*x(i) - 0.5_r8*y(i)
                w(i) = w(i) + s*y(i) + 0.5_r8*x(i)
             end do
          end select
          x(1 + mod(m, n)) = x(1 + mod(m, n)) + 1e-12_r8*z(1)
       end do
       !$omp barrier
       !$omp master
       best = min(best, omp_get_wtime() - t)
       !$omp end master
       if (sum(z) + sum(w) == 1.2345_r8) write(*, *) 'never'
       !$omp end parallel
    end do
    s = real(n, r8)*nrep*omp_get_max_threads()/best*1e-9
    write(*, '(a,f9.2,a)') name, s, ' 10^9/s'
  end subroutine rate

  subroutine text
    integer, parameter :: n = 1200000
    real(r8), allocatable :: x(:)
    real(r8) :: t
    integer :: lun
    allocate(x(n)); call random_number(x)
    t = omp_get_wtime()
    open(newunit=lun, file='limits.tmp', status='replace')
    write(lun, '(1p,6e12.4)') x
    close(lun)
    t = omp_get_wtime() - t
    write(*, '(a,f8.1,a,f8.1,a)') 'text  ', 12e-6*n/t, ' MB/s, ', 1e9*t/n, ' ns per number'
    open(newunit=lun, file='limits.tmp'); close(lun, status='delete')
  end subroutine text

end program limits
