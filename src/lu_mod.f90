! LU factorization with partial pivoting, triangular solves and condition number of a
! dense complex matrix, with OpenMP threads on one rank. The factors are stored as in
! zgetrf.
!
! lu_factor is faster than the zgetrf of OpenBLAS (1.35 times with 10 threads, n = 7212):
!   - Every thread takes the most urgent job when it is free: factorize the next block
!     column once it is up to date, or else update the first block columns that are not.
!     So nobody waits for a panel or for a slower core.
!   - zgemm3m multiplies complex matrices with 3 real products instead of 4. The error
!     bound of the result is of the same kind, a few times larger.
! The result does not depend on which thread does what, or on the number of threads:
! zgemm3m rounds each column in the same way whether it is called for one block column or
! for two. zgemm and ztrsm do not, so they always get one.
!
! It needs OpenBLAS, both for zgemm3m and to switch off the threads of the BLAS inside the
! jobs. Its routines are looked up when the program runs. Without them zgetrf does the
! work, which is good in the other libraries (MKL, Accelerate, Cray).

module lu_mod

  use, intrinsic :: iso_fortran_env, only: r8 => real64
  use, intrinsic :: iso_c_binding
  !$ use omp_lib

  implicit none
  private
  public :: lu_factor, lu_solve, lu_rcond

  abstract interface
     subroutine set_threads_t(n) bind(c)
       import :: c_int
       integer(c_int), value :: n
     end subroutine set_threads_t
     integer(c_int) function get_threads_t() bind(c)
       import :: c_int
     end function get_threads_t
     subroutine gemm_t(ta, tb, m, n, k, alpha, a, lda, b, ldb, beta, c, ldc)
       import :: r8
       character, intent(in) :: ta, tb
       integer, intent(in) :: m, n, k, lda, ldb, ldc
       complex(r8), intent(in) :: alpha, beta, a(lda, *), b(ldb, *)
       complex(r8), intent(inout) :: c(ldc, *)
     end subroutine gemm_t
  end interface

  interface
     function dlsym(handle, name) bind(c)
       import :: c_ptr, c_funptr, c_char, c_intptr_t
       integer(c_intptr_t), value :: handle
       character(kind=c_char), intent(in) :: name(*)
       type(c_funptr) :: dlsym
     end function dlsym
  end interface

#ifdef __APPLE__
  integer(c_intptr_t), parameter :: rtld_default = -2
#else
  integer(c_intptr_t), parameter :: rtld_default = 0
#endif

  complex(r8), parameter :: one = 1

  ! width of the block columns: a fraction (1/ndiv) of what is left of the matrix, within these
  ! limits. Large blocks are faster, small ones at the end let the panels keep ahead. Best values
  ! on 10 cores: ndiv = 20 for n = 1000 to 3600, 12 for n = 7200.
  integer, parameter :: nbmax = 256, nbmin = 32, nsmall = 5000
  integer, parameter :: npair = 14                           ! if more are left, update two at a time
  integer, parameter :: n3m = 64                             ! zgemm3m only pays off above this width
  integer, parameter :: nbsolve = 128                        ! triangular solves

  procedure(set_threads_t), pointer :: set_threads => null()
  procedure(get_threads_t), pointer :: get_threads => null()
  procedure(gemm_t), pointer :: gemm3m => null()
  logical, save :: ready = .false.

contains

  ! .true. if the BLAS can be used inside of parallel regions here. Not if it has been given
  ! more threads than this code (OMP_NUM_THREADS not set): then its own threads are better.
  logical function use_own_threads()
    if (.not. ready) call lookup_blas
    use_own_threads = .false.
    if (associated(set_threads) .and. associated(get_threads)) use_own_threads = get_threads() <= max_threads()
  end function use_own_threads

  subroutine lookup_blas
    type(c_funptr) :: f
    f = dlsym(rtld_default, 'openblas_set_num_threads'//c_null_char)
    if (c_associated(f)) call c_f_procpointer(f, set_threads)
    f = dlsym(rtld_default, 'openblas_get_num_threads'//c_null_char)
    if (c_associated(f)) call c_f_procpointer(f, get_threads)
    f = dlsym(rtld_default, 'zgemm3m_'//c_null_char)
    if (c_associated(f)) call c_f_procpointer(f, gemm3m)
    ready = .true.
  end subroutine lookup_blas

  integer function max_threads()
    max_threads = 1
    !$ max_threads = omp_get_max_threads()
  end function max_threads

  ! exchange rows i and ipiv(i), i = k1 ... k2, column by column
  subroutine swap_rows(n, a, lda, k1, k2, ipiv)
    integer, intent(in) :: n, lda, k1, k2, ipiv(*)
    complex(r8), intent(inout) :: a(lda, *)
    complex(r8) :: t
    integer :: i, j
    do j = 1, n
       do i = k1, k2
          t = a(i, j); a(i, j) = a(ipiv(i), j); a(ipiv(i), j) = t
       end do
    end do
  end subroutine swap_rows

  ! as zgetrf(n, n, a, lda, ipiv, info)
  subroutine lu_factor(n, a, lda, ipiv, info)
    integer, intent(in) :: n, lda
    complex(r8), intent(inout) :: a(lda, *)
    integer, intent(out) :: ipiv(n), info
    integer, parameter :: wait = 0, panel = 1, update = 2, finished = 3
    integer, allocatable :: p(:)                             ! block column j: columns p(j-1)+1 ... p(j)
    integer, allocatable :: done(:)                          ! panels applied to each block column
    logical, allocatable :: busy(:)
    integer :: nc, nfact, job, j, k, w, k0, kb, c0, nw, m, ierr, i, ndiv
    integer(c_int) :: nblas
    logical :: own

    own = use_own_threads()
    if (.not. own .or. .not. associated(gemm3m) .or. n < 2*nbmin) then
       call zgetrf(n, n, a, lda, ipiv, info)
       return
    end if

    allocate(p(0:n/nbmin+2))
    p(0) = 0; nc = 0
    ndiv = merge(20, 12, n < nsmall)
    do while (p(nc) < n)
       m = n - p(nc)
       kb = max(nbmin, min(nbmax, 16*((m/ndiv + 15)/16)))
       if (m < 2*kb) kb = max((m + 1)/2, min(m, nbmin))
       nc = nc + 1
       p(nc) = p(nc-1) + kb
    end do
    allocate(done(nc), busy(nc))
    done = 0; busy = .false.
    nfact = 0; info = 0
    nblas = get_threads()
    call set_threads(1_c_int)

    !$omp parallel private(job, j, k, w, k0, kb, c0, nw, m, ierr, i)
    do
       !$omp critical (lu_jobs)
       call next_job(job, j, k, w)
       !$omp end critical (lu_jobs)
       select case (job)
       case (finished)
          exit
       case (wait)
          do i = 1, 50
             !$omp flush
          end do
       case (panel)
          k0 = p(j-1); kb = p(j) - k0
          call zgetrf(n - k0, kb, a(k0+1, k0+1), lda, ipiv(k0+1), ierr)
          ipiv(k0+1:k0+kb) = ipiv(k0+1:k0+kb) + k0
          !$omp critical (lu_jobs)
          if (ierr /= 0 .and. info == 0) info = ierr + k0
          busy(j) = .false.
          nfact = j
          !$omp end critical (lu_jobs)
       case (update)
          k0 = p(k-1); kb = p(k) - k0; m = n - p(k)
          c0 = p(j-1); nw = p(j+w-1) - c0
          call swap_rows(nw, a(1, c0+1), lda, k0 + 1, k0 + kb, ipiv)
          do i = j, j + w - 1
             call ztrsm('L', 'L', 'N', 'U', kb, p(i) - p(i-1), one, a(k0+1, k0+1), lda, a(k0+1, p(i-1)+1), lda)
          end do
          if (kb >= n3m) then
             call gemm3m('N', 'N', m, nw, kb, -one, a(p(k)+1, k0+1), lda, a(k0+1, c0+1), lda, &
                  one, a(p(k)+1, c0+1), lda)
          else
             call zgemm('N', 'N', m, nw, kb, -one, a(p(k)+1, k0+1), lda, a(k0+1, c0+1), lda, &
                  one, a(p(k)+1, c0+1), lda)
          end if
          !$omp critical (lu_jobs)
          done(j:j+w-1) = k
          busy(j:j+w-1) = .false.
          !$omp end critical (lu_jobs)
       end select
    end do
    !$omp barrier
    !$omp do schedule(dynamic)
    do j = 1, nc - 1                                         ! row exchanges of the later panels
       call swap_rows(p(j) - p(j-1), a(1, p(j-1)+1), lda, p(j) + 1, n, ipiv)
    end do
    !$omp end parallel
    call set_threads(nblas)

  contains

    ! job = panel: factorize block column j. job = update: apply panel k to the w block
    ! columns from j on
    subroutine next_job(job, j, k, w)
      integer, intent(out) :: job, j, k, w
      job = finished; j = 0; k = 0; w = 1
      if (nfact == nc) return
      job = wait
      j = nfact + 1
      if (done(j) == nfact .and. .not. busy(j)) then
         job = panel
         busy(j) = .true.
         return
      end if
      do j = nfact + 1, nc
         if (busy(j) .or. done(j) >= nfact) cycle
         job = update
         k = done(j) + 1
         busy(j) = .true.
         if (j == nfact + 1 .or. nc - nfact < npair .or. j == nc) return
         if (p(k) - p(k-1) < n3m) return                     ! see above
         if (busy(j+1) .or. done(j+1) /= k - 1) return
         busy(j+1) = .true.
         w = 2
         return
      end do
    end subroutine next_job

  end subroutine lu_factor

  ! Solve A x = b (trans = 'N'), A**T x = b ('T') or A**H x = b ('C') with the factors
  subroutine lu_solve(trans, n, a, lda, ipiv, b)
    character, intent(in) :: trans
    integer, intent(in) :: n, lda, ipiv(n)
    complex(r8), intent(in) :: a(lda, *)
    complex(r8), intent(inout) :: b(n)
    integer :: i
    if (trans == 'N') then
       do i = 1, n
          call exchange(b(i), b(ipiv(i)))
       end do
       call lu_triangular('L', trans, n, a, lda, b)
       call lu_triangular('U', trans, n, a, lda, b)
    else
       call lu_triangular('U', trans, n, a, lda, b)
       call lu_triangular('L', trans, n, a, lda, b)
       do i = n, 1, -1
          call exchange(b(i), b(ipiv(i)))
       end do
    end if
  contains
    subroutine exchange(x, y)
      complex(r8), intent(inout) :: x, y
      complex(r8) :: t
      t = x; x = y; y = t
    end subroutine exchange
  end subroutine lu_solve

  ! Solve with L (unit diagonal) or U
  subroutine lu_triangular(uplo, trans, n, a, lda, b)
    character, intent(in) :: uplo, trans
    integer, intent(in) :: n, lda
    complex(r8), intent(in) :: a(lda, *)
    complex(r8), intent(inout) :: b(n)
    integer :: nb, kk, k, i1, i2, r1, r2, me, nt
    logical :: forward, own
    integer(c_int) :: nblas
    own = use_own_threads()
    forward = (uplo == 'L') .eqv. (trans == 'N')
    nb = (n + nbsolve - 1)/nbsolve
    if (own) then
       nblas = get_threads()
       call set_threads(1_c_int)
    end if
    !$omp parallel private(kk, k, i1, i2, r1, r2, me, nt) if(own)
    me = 0; nt = 1
    !$ me = omp_get_thread_num(); nt = omp_get_num_threads()
    do kk = 1, nb
       k = merge(kk, nb + 1 - kk, forward)
       i1 = (k - 1)*nbsolve + 1; i2 = min(n, k*nbsolve)
       !$omp barrier
       !$omp single
       call ztrsv(uplo, trans, merge('U', 'N', uplo == 'L'), i2 - i1 + 1, a(i1, i1), lda, b(i1), 1)
       !$omp end single
       ! my part of the rows that are left
       if (forward) then
          r1 = i2 + int(int(n - i2, 8)*me/nt) + 1
          r2 = i2 + int(int(n - i2, 8)*(me + 1)/nt)
       else
          r1 = int(int(i1 - 1, 8)*me/nt) + 1
          r2 = int(int(i1 - 1, 8)*(me + 1)/nt)
       end if
       if (r2 < r1) cycle
       if (trans == 'N') then
          call zgemv('N', r2 - r1 + 1, i2 - i1 + 1, -one, a(r1, i1), lda, b(i1), 1, one, b(r1), 1)
       else
          call zgemv(trans, i2 - i1 + 1, r2 - r1 + 1, -one, a(i1, r1), lda, b(i1), 1, one, b(r1), 1)
       end if
    end do
    !$omp end parallel
    if (own) call set_threads(nblas)
  end subroutine lu_triangular

  ! Reciprocal condition number in the infinity norm, as zgecon('I', ...). Zero if the
  ! inverse overflows.
  subroutine lu_rcond(n, a, lda, anorm, rcond)
    integer, intent(in) :: n, lda
    complex(r8), intent(in) :: a(lda, *)
    real(r8), intent(in) :: anorm
    real(r8), intent(out) :: rcond
    complex(r8), allocatable :: v(:), x(:)
    real(r8) :: ainvnm
    integer :: kase, isave(3)
    allocate(v(n), x(n))
    ainvnm = 0; kase = 0
    do
       call zlacn2(n, v, x, ainvnm, kase, isave)             ! 1-norm of inv(A**H) without the pivoting
       if (kase == 0) exit
       if (kase == 2) then
          call lu_triangular('L', 'N', n, a, lda, x)
          call lu_triangular('U', 'N', n, a, lda, x)
       else
          call lu_triangular('U', 'C', n, a, lda, x)
          call lu_triangular('L', 'C', n, a, lda, x)
       end if
    end do
    rcond = 0
    if (ainvnm > 0 .and. ainvnm <= huge(ainvnm) .and. anorm > 0) rcond = (1/ainvnm)/anorm
  end subroutine lu_rcond

end module lu_mod
