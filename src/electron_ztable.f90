! Table of the Z functions of the electrons with a linear change of k_par along the field
! line: the sums of znew_integral1 (zfunction.f), about 600 times faster.
!
! With s = zetai**2, q = dKdL z**2/2, beta = 1/sqrt(1 - i q) and u = (beta z)**2/4 they are
!
!   z0 = dz i zetai      sum_j  g_j exp(i z_j) beta exp(-s u)                 z_j = j dz,
!   z1 = dz zetai**2/2   sum_j  g_j exp(i z_j) beta**3 z_j exp(-s u)          j = 0 ... 9999
!   z2 = dz i zetai/2    sum_j  g_j exp(i z_j) beta**3 (1 - 2 s u) exp(-s u)
!
! where g is 1, 1/2 at both ends, and goes to zero as a cosine in the second half. All but
! exp(i z) and g is smooth, on the scale of z. In blocks of j that double in length it is
! interpolated from p Chebyshev points; the weights contain the exact sums over j of
! g_j exp(i z_j) T_k(z_j). So this is the same sum, with its truncation error, not another
! quadrature. Largest difference from the direct sum: 1e-13 for abs(zetai) < 4 and
! abs(dKdL) < 0.1, 4e-13 up to 30 for both (test/ztable_check.f90).
!
! dz = min(0.0628, 1/(5 abs(zetai))): the points and weights are the same for all entries
! with abs(zetai) < 3.18.

module electron_ztable

  use, intrinsic :: iso_fortran_env, only: r8 => real64
  implicit none
  private
  public :: ztable_sums

  integer, parameter :: npts = 10000, ntaper = npts/2
  integer, parameter :: p = 28, nblk = 7, first = 64         ! the first points are used as they are
  integer, parameter :: edge(0:nblk) = [first, 128, 256, 512, 1024, 2048, 4999, npts]
  integer, parameter :: nq = first + p*nblk

  type rule_t
     real(r8) :: dz
     real(r8), dimension(nq) :: z, wr, wi                    ! points and weights
  end type rule_t

  type column_t                                              ! values at the points for one dKdL
     real(r8), dimension(nq) :: ur, ui, c(nq, 8)
  end type column_t

contains

  ! Entries n = 1 ... nx, m = 1 ... ny of the tables that belong to this rank; the others are 0
  subroutine ztable_sums(nx, ny, x, y, ld, z0, z1, z2, rank, nranks)
    integer, intent(in) :: nx, ny, ld, rank, nranks
    real(r8), intent(in) :: x(nx), y(ny)                     ! zetai, dKdL
    complex(r8), intent(out), dimension(ld, ny) :: z0, z1, z2
    type(rule_t) :: shared, own
    type(column_t) :: col
    logical :: is_shared(nx)
    integer :: n, m
    is_shared = 5*abs(x)*0.0628_r8 <= 1
    call make_rule(0.0628_r8, shared)
    !$omp parallel private(own, col, n, m)
    !$omp do schedule(static)
    do m = 1, ny
       z0(1:nx, m) = 0; z1(1:nx, m) = 0; z2(1:nx, m) = 0
    end do
    !$omp do schedule(dynamic)
    do m = rank + 1, ny, nranks
       call make_column(shared, y(m), col)
       do n = 1, nx
          if (is_shared(n)) call entry_sums(shared%dz, col, x(n), z0(n, m), z1(n, m), z2(n, m))
       end do
    end do
    !$omp do schedule(dynamic)
    do n = rank + 1, nx, nranks
       if (is_shared(n)) cycle
       call make_rule(1/(5*abs(x(n))), own)
       do m = 1, ny
          call make_column(own, y(m), col)
          call entry_sums(own%dz, col, x(n), z0(n, m), z1(n, m), z2(n, m))
       end do
    end do
    !$omp end parallel
  end subroutine ztable_sums

  subroutine make_rule(dz, r)
    real(r8), intent(in) :: dz
    type(rule_t), intent(out) :: r
    real(r8), parameter :: pi = 3.141592653589793_r8
    real(r8), dimension(npts) :: z, gr, gi
    real(r8), dimension(npts/2 + 1) :: x, t0, t1, t2
    real(r8) :: mr(0:p-1), mi(0:p-1), c, h, th, a, b, g
    integer :: j, k, l, n, i0, q
    do j = 1, npts
       z(j) = (j - 1)*dz
    end do
    do j = 1, npts
       gr(j) = cos(z(j))
    end do
    do j = 1, npts
       gi(j) = sin(z(j))
    end do
    do j = npts - ntaper, npts
       g = cos(real(j - ntaper, r8)/ntaper*(pi/2))
       gr(j) = gr(j)*g; gi(j) = gi(j)*g
    end do
    gr(1) = gr(1)/2; gi(1) = gi(1)/2
    gr(npts) = gr(npts)/2; gi(npts) = gi(npts)/2

    r%dz = dz
    r%z(1:first) = z(1:first); r%wr(1:first) = gr(1:first); r%wi(1:first) = gi(1:first)
    do l = 1, nblk
       i0 = edge(l-1); n = edge(l) - i0
       c = (n - 1)/2._r8; h = c                              ! the points are i0 + c + h x
       do j = 1, n
          x(j) = (j - 1 - c)/h; t0(j) = 1; t1(j) = x(j)
       end do
       do k = 0, p - 1                                       ! t0 = T_k(x)
          a = 0; b = 0
          !$omp simd reduction(+: a, b)
          do j = 1, n
             a = a + t0(j)*gr(i0+j); b = b + t0(j)*gi(i0+j)
             t2(j) = 2*x(j)*t1(j) - t0(j)
             t0(j) = t1(j); t1(j) = t2(j)
          end do
          mr(k) = a; mi(k) = b
       end do
       do q = 1, p
          th = pi*(q - 0.5_r8)/p
          a = mr(0)/2; b = mi(0)/2
          do k = 1, p - 1
             a = a + mr(k)*cos(k*th); b = b + mi(k)*cos(k*th)
          end do
          j = first + (l-1)*p + q
          r%z(j) = (i0 + c + h*cos(th))*dz; r%wr(j) = 2*a/p; r%wi(j) = 2*b/p
       end do
    end do
  end subroutine make_rule

  subroutine make_column(r, dkdl, col)
    type(rule_t), intent(in) :: r
    real(r8), intent(in) :: dkdl
    type(column_t), intent(out) :: col
    real(r8) :: q, d, f, br, bi, b2r, b2i, b3r, b3i, c0r, c0i, c2r, c2i
    integer :: j
    !$omp simd
    do j = 1, nq
       q = dkdl*r%z(j)**2/2
       d = 1/(1 + q*q)
       b2r = d; b2i = q*d                                    ! beta**2 = (1 + i q)/(1 + q**2)
       f = sqrt((sqrt(1 + q*q) + 1)/2)                       ! sqrt(1 + i q) = f + i q/(2 f)
       br = f*sqrt(d); bi = q/(2*f)*sqrt(d)
       b3r = br*b2r - bi*b2i; b3i = br*b2i + bi*b2r
       col%ur(j) = r%z(j)**2/4*b2r; col%ui(j) = r%z(j)**2/4*b2i
       c0r = r%wr(j)*br - r%wi(j)*bi; c0i = r%wr(j)*bi + r%wi(j)*br
       c2r = r%wr(j)*b3r - r%wi(j)*b3i; c2i = r%wr(j)*b3i + r%wi(j)*b3r
       col%c(j, 1) = c0r; col%c(j, 2) = c0i
       col%c(j, 3) = c2r*r%z(j); col%c(j, 4) = c2i*r%z(j)
       col%c(j, 5) = c2r; col%c(j, 6) = c2i
       col%c(j, 7) = 2*(c2r*col%ur(j) - c2i*col%ui(j)); col%c(j, 8) = 2*(c2r*col%ui(j) + c2i*col%ur(j))
    end do
  end subroutine make_column

  subroutine entry_sums(dz, col, zetai, z0, z1, z2)
    real(r8), intent(in) :: dz, zetai
    type(column_t), intent(in) :: col
    complex(r8), intent(out) :: z0, z1, z2
    real(r8), dimension(nq) :: e, er, ei
    real(r8) :: s, a0, b0, a1, b1, a2, b2, cr, ci
    integer :: j
    s = zetai**2
    do j = 1, nq
       e(j) = exp(-s*col%ur(j))
    end do
    do j = 1, nq
       er(j) = cos(s*col%ui(j))
    end do
    do j = 1, nq
       ei(j) = sin(s*col%ui(j))
    end do
    a0 = 0; b0 = 0; a1 = 0; b1 = 0; a2 = 0; b2 = 0
    !$omp simd reduction(+: a0, b0, a1, b1, a2, b2) private(cr, ci)
    do j = 1, nq
       er(j) = e(j)*er(j); ei(j) = -e(j)*ei(j)
       a0 = a0 + col%c(j, 1)*er(j) - col%c(j, 2)*ei(j); b0 = b0 + col%c(j, 1)*ei(j) + col%c(j, 2)*er(j)
       a1 = a1 + col%c(j, 3)*er(j) - col%c(j, 4)*ei(j); b1 = b1 + col%c(j, 3)*ei(j) + col%c(j, 4)*er(j)
       cr = col%c(j, 5) - s*col%c(j, 7); ci = col%c(j, 6) - s*col%c(j, 8)
       a2 = a2 + cr*er(j) - ci*ei(j); b2 = b2 + cr*ei(j) + ci*er(j)
    end do
    z0 = dz*zetai*cmplx(-b0, a0, r8)
    z1 = dz*s/2*cmplx(a1, b1, r8)
    z2 = dz*zetai/2*cmplx(-b2, a2, r8)
  end subroutine entry_sums

end module electron_ztable
