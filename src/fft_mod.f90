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
  public :: plan_t, fft_plan, fft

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

  ! x is transformed in place, w is work space of the same size
  subroutine fft(p, nb, xr, xi, wr, wi)
    type(plan_t), intent(in) :: p
    integer, intent(in) :: nb
    real(r8), intent(inout), dimension(nb*p%n) :: xr, xi, wr, wi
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
    if (mod(p%nf, 2) == 1) then
       xr = wr; xi = wi
    end if
  end subroutine fft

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
