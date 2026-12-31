! Discrete Fourier transform of many sequences at once, for any length:
!
!   y(b, j) = sum over k = 0 ... n-1 of  x(b, k) exp(-2 pi i j k/n)
!
! Stockham algorithm with radix 4, 2, 3 and any other prime factor. The sequences b
! are the first index, so all loops are vectorized. Thread safe after fft_plan.

module fft_mod

  use, intrinsic :: iso_fortran_env, only: r8 => real64

  implicit none
  private
  public :: plan_t, fft_plan, fft, fft2, fft2_size, fft2_place

  integer, parameter :: nseq = 8                             ! sequences at a time in fft2

  type plan_t
     integer :: n = 0, nf = 0
     integer :: f(32)
     real(r8), allocatable :: c(:), s(:)                     ! cos, -sin of 2 pi k/n
  end type plan_t

contains

  subroutine fft_plan(p, n)
    type(plan_t), intent(out) :: p
    integer, intent(in) :: n
    real(r8), parameter :: twopi = 6.283185307179586476925287_r8
    integer :: m, r, k
    p%n = n
    m = n; r = 4
    do while (m > 1)
       do while (mod(m, r) /= 0)
          r = merge(2, merge(3, r + 2, r == 2), r == 4)      ! 4, 2, 3, 5, 7, ...
       end do
       p%nf = p%nf + 1; p%f(p%nf) = r
       m = m/r
    end do
    allocate(p%c(0:n-1), p%s(0:n-1))
    do k = 0, n - 1
       p%c(k) = cos(twopi*k/n); p%s(k) = -sin(twopi*k/n)
       if (8*k == n .or. 8*k == 7*n) p%c(k) = sqrt(0.5_r8)
       if (4*k == n .or. 4*k == 3*n) p%c(k) = 0
       if (2*k == n) p%s(k) = 0
    end do
  end subroutine fft_plan

  ! x is overwritten, w is work space of the same size. The result is in w if in_w, otherwise in x
  subroutine fft(p, nb, xr, xi, wr, wi, in_w)
    type(plan_t), intent(in) :: p
    integer, intent(in) :: nb
    real(r8), intent(inout), dimension(nb*p%n) :: xr, xi, wr, wi
    logical, intent(out) :: in_w
    integer :: i, s, n, r
    s = 1; n = p%n
    do i = 1, p%nf
       r = p%f(i)
       if (mod(i, 2) == 1) then
          call pass(p, r, n/r, nb*s, s, xr, xi, wr, wi)
       else
          call pass(p, r, n/r, nb*s, s, wr, wi, xr, xi)
       end if
       n = n/r; s = s*r
    end do
    in_w = mod(p%nf, 2) == 1
  end subroutine fft

  ! 2D transform of b(ny, nx) to c, and the sum of |b|**2 added to b2. A few sequences are done
  ! at a time, so that they stay in the L1 cache with the work space. The layout of c avoids
  ! copies: element (i, j), i = 0 ... nx-1, j = 0 ... ny-1, is at fft2_place(ny, i, j).
  subroutine fft2(px, py, nx, ny, br, bi, cr, ci, tr, ti, b2)
    type(plan_t), intent(in) :: px, py
    integer, intent(in) :: nx, ny
    real(r8), intent(in), dimension(ny, nx) :: br, bi
    real(r8), intent(inout), dimension(nseq*ny, 0:(nx-1)/nseq) :: cr, ci, tr, ti      ! t: work space
    real(r8), intent(inout) :: b2
    real(r8), dimension(nseq*nx) :: xr, xi, wr, wi
    logical :: in_w, in_t
    integer :: k, m
    in_t = mod(py%nf, 2) == 1                                ! where the second transform starts
    do k = 0, ny - 1, nseq
       m = min(nseq, ny - k)
       call get(m, nx, ny, br(k+1, 1), bi(k+1, 1), xr, xi, b2)
       call fft(px, m, xr, xi, wr, wi, in_w)
       if (in_w .and. in_t) then
          call put(m, nx, ny, k, wr, wi, tr, ti)
       else if (in_w) then
          call put(m, nx, ny, k, wr, wi, cr, ci)
       else if (in_t) then
          call put(m, nx, ny, k, xr, xi, tr, ti)
       else
          call put(m, nx, ny, k, xr, xi, cr, ci)
       end if
    end do
    do k = 0, (nx - 1)/nseq
       if (in_t) then
          call fft(py, nseq, tr(1, k), ti(1, k), cr(1, k), ci(1, k), in_w)
       else
          call fft(py, nseq, cr(1, k), ci(1, k), tr(1, k), ti(1, k), in_w)
       end if
    end do
  end subroutine fft2

  pure integer function fft2_size(nx, ny)
    integer, intent(in) :: nx, ny
    fft2_size = nseq*ny*((nx - 1)/nseq + 1)
  end function fft2_size

  pure integer function fft2_place(ny, i, j)
    integer, intent(in) :: ny, i, j
    fft2_place = 1 + mod(i, nseq) + nseq*(j + ny*(i/nseq))
  end function fft2_place

  subroutine get(m, n, ld, ar, ai, xr, xi, s)
    integer, intent(in) :: m, n, ld
    real(r8), intent(in), dimension(ld, n) :: ar, ai
    real(r8), intent(out), dimension(m, n) :: xr, xi
    real(r8), intent(inout) :: s
    integer :: i, j
    do j = 1, n
       !$omp simd reduction(+: s)
       do i = 1, m
          xr(i, j) = ar(i, j)
          xi(i, j) = ai(i, j)
          s = s + ar(i, j)**2 + ai(i, j)**2
       end do
    end do
  end subroutine get

  ! x(j, i) to a(i, k+j); zeros for the sequences after n in the last block
  subroutine put(m, n, ld, k, xr, xi, ar, ai)
    integer, intent(in) :: m, n, ld, k
    real(r8), intent(in), dimension(m, n) :: xr, xi
    real(r8), intent(inout), dimension(nseq, ld, 0:(n-1)/nseq) :: ar, ai
    integer :: i, j, b
    do b = 0, (n - 1)/nseq
       if (n - nseq*b >= nseq) then
          do j = 1, m
             do i = 1, nseq
                ar(i, k+j, b) = xr(j, nseq*b+i)
             end do
             do i = 1, nseq
                ai(i, k+j, b) = xi(j, nseq*b+i)
             end do
          end do
       else
          do j = 1, m
             do i = 1, nseq
                ar(i, k+j, b) = 0; ai(i, k+j, b) = 0
             end do
             do i = 1, n - nseq*b
                ar(i, k+j, b) = xr(j, nseq*b+i); ai(i, k+j, b) = xi(j, nseq*b+i)
             end do
          end do
       end if
    end do
  end subroutine put

  subroutine pass(p, r, m, nv, s, xr, xi, yr, yi)
    type(plan_t), intent(in) :: p
    integer, intent(in) :: r, m, nv, s
    real(r8), intent(in), dimension(nv, 0:m-1, 0:r-1) :: xr, xi
    real(r8), intent(out), dimension(nv, 0:r-1, 0:m-1) :: yr, yi
    real(r8) :: ar, ai, br, bi, cr, ci, dr, di, tr, ti, c1, s1, c2, s2, c3, s3
    integer :: i, j, k, q
    select case (r)
    case (2)
       do q = 0, m - 1
          c1 = p%c(q*s); s1 = p%s(q*s)
          !$omp simd private(tr, ti)
          do i = 1, nv
             yr(i, 0, q) = xr(i, q, 0) + xr(i, q, 1)
             yi(i, 0, q) = xi(i, q, 0) + xi(i, q, 1)
             tr = xr(i, q, 0) - xr(i, q, 1)
             ti = xi(i, q, 0) - xi(i, q, 1)
             yr(i, 1, q) = tr*c1 - ti*s1
             yi(i, 1, q) = tr*s1 + ti*c1
          end do
       end do
    case (4)
       do q = 0, m - 1
          c1 = p%c(q*s); s1 = p%s(q*s)
          c2 = p%c(2*q*s); s2 = p%s(2*q*s)
          c3 = p%c(3*q*s); s3 = p%s(3*q*s)
          !$omp simd private(ar, ai, br, bi, cr, ci, dr, di, tr, ti)
          do i = 1, nv
             ar = xr(i, q, 0) + xr(i, q, 2); ai = xi(i, q, 0) + xi(i, q, 2)
             br = xr(i, q, 0) - xr(i, q, 2); bi = xi(i, q, 0) - xi(i, q, 2)
             cr = xr(i, q, 1) + xr(i, q, 3); ci = xi(i, q, 1) + xi(i, q, 3)
             dr = xi(i, q, 1) - xi(i, q, 3); di = xr(i, q, 3) - xr(i, q, 1)      ! -i*(x1 - x3)
             yr(i, 0, q) = ar + cr; yi(i, 0, q) = ai + ci
             tr = br + dr; ti = bi + di
             yr(i, 1, q) = tr*c1 - ti*s1; yi(i, 1, q) = tr*s1 + ti*c1
             tr = ar - cr; ti = ai - ci
             yr(i, 2, q) = tr*c2 - ti*s2; yi(i, 2, q) = tr*s2 + ti*c2
             tr = br - dr; ti = bi - di
             yr(i, 3, q) = tr*c3 - ti*s3; yi(i, 3, q) = tr*s3 + ti*c3
          end do
       end do
    case default
       yr = 0; yi = 0
       do q = 0, m - 1
          do k = 0, r - 1
             do j = 0, r - 1
                ! exp(-2 pi i (j k/r + q k/(r m)))
                c1 = p%c(mod(k*(j*m + q)*s, p%n)); s1 = p%s(mod(k*(j*m + q)*s, p%n))
                !$omp simd
                do i = 1, nv
                   yr(i, k, q) = yr(i, k, q) + xr(i, q, j)*c1 - xi(i, q, j)*s1
                   yi(i, k, q) = yi(i, k, q) + xr(i, q, j)*s1 + xi(i, q, j)*c1
                end do
             end do
          end do
       end do
    end select
  end subroutine pass

end module fft_mod
