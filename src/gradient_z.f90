! Resonance integrals of a Maxwellian where B changes along the field line, for the symmetric
! operator (doc/symmetric_operator.md, "Gradient terms along B").
!
! For harmonic l, with x = v_par/alpha, L = l omgc, L' = b.grad(L) and W = b.grad(B)/B,
!
!   G_n(k) = i alpha int dx exp(-x**2)/sqrt(pi) x**n int_0^inf dt exp(i phase),     n = 0, 1, 2
!   phase = (omega (1 + i nu) - L) t - k x alpha t + x alpha L' t**2/2
!           + (v_perp**2/4) W (-k t**2 + L' t**3/3)
!
! at the point of the current. Without gradients k G_n is z0, z1, z2 of sigma_kernel: Z, 1 + zeta Z
! and zeta (1 + zeta Z). The first gradient term is that of Smithe and Brambilla (1994), the last
! one the mirror force. At the point of the field all terms with one derivative change sign, which
! is the same as G_n(-k) (-1)**n. So one table serves both halves of the operator.
!
! The integral over x is done by hand, and that over v_perp with the weight v_perp**(2|l|) of
! small gyroradii. With kap**2 = |L'|/(2 alpha) and b = k/kap, the integrand has a second maximum
! at t = 2k/L': the response of particles that come back into phase after they crossed the
! resonance. For b > 5 to 7 they have flown farther than B is linear, and it is left out.
!
! Compiled with -ffast-math, thread safe.

module gradient_z

  use, intrinsic :: iso_fortran_env, only: r8 => real64

  implicit none
  private
  public :: gradz_t, gradz_make, gradz

  real(r8), parameter :: b0 = 6, du = 0.05_r8                ! nodes b = b0 sinh(u/b0), u = j du
  real(r8), parameter :: h0 = 0.15_r8                        ! step of t alpha sqrt(k**2 + kap**2)
  real(r8), parameter :: cut1 = 5, cut2 = 7

  ! real and imaginary parts of G_0, G_1, G_2: t(1:6, node, 1: +l or 2: -l, l)
  type gradz_t
     integer :: n = -1
     integer :: as = 0                                       ! in an array: the element with the table to use
     real(r8), allocatable :: kap(:)
     real(r8), allocatable :: t(:, :, :, :)
  end type gradz_t

contains

  subroutine gradz_make(g, lmax, omega, nu, omgc, alpha, dlnb, kmax)
    type(gradz_t), intent(inout) :: g
    integer, intent(in) :: lmax
    real(r8), intent(in) :: omega, nu, omgc, alpha, dlnb     ! dlnb: b.grad(B)/B
    real(r8), intent(in) :: kmax                             ! no |k_par| is larger
    real(r8) :: kap1, b, s
    integer :: l, j, n
    s = sign(1._r8, omgc*dlnb)                               ! of L' for l > 0
    kap1 = max(sqrt(abs(omgc*dlnb)/(2*alpha)), 2e-3_r8*kmax)
    n = int(b0*asinh(kmax/(kap1*b0))/du) + 3
    if (allocated(g%t)) deallocate(g%t, g%kap)
    allocate(g%t(6, -n:n, 2, lmax), g%kap(lmax))
    g%n = n
    do l = 1, lmax
       g%kap(l) = kap1*sqrt(real(l, r8))
       do j = -n, n
          b = b0*sinh(j*du/b0)
          ! harmonic -l: L' changes sign, so it is that of +l at -b with the conjugate mirror term
          call integrals(l, b, s*b, omega*cmplx(1._r8, nu, r8) - l*omgc, omega*cmplx(1._r8, nu, r8) + l*omgc, &
               alpha, g%kap(l), s, dlnb, g%t(:, j, 1, l), g%t(:, -j, 2, l))
       end do
    end do
  end subroutine gradz_make

  ! G_n of harmonic l at k = b kap and of harmonic -l at -k. sb: b times the sign of L'
  subroutine integrals(l, b, sb, dp, dm, alpha, kap, s, dlnb, gp, gm)
    integer, intent(in) :: l
    real(r8), intent(in) :: b, sb, alpha, kap, s, dlnb
    complex(r8), intent(in) :: dp, dm
    real(r8), intent(out) :: gp(6), gm(6)
    integer, parameter :: mt = 400
    real(r8), dimension(0:mt) :: y, e, fr, fi, cr, ci
    complex(r8) :: p(0:2), m(0:2), f
    real(r8) :: kk, tm, th, t, q, chi, a, c, v
    integer :: nt, i, k
    kk = kap*sqrt(1 + b*b)
    if (sb >= cut2) then
       tm = 0.5_r8*(sb - sqrt(sb*sb - 40))                   ! y**2/4 = 25
    else
       tm = 0.5_r8*(sb + sqrt(sb*sb + 40))
    end if
    tm = tm*kk/kap
    nt = min(mt, 2*(int(tm/(2*h0)) + 1))
    th = tm/nt
    q = s*kap*kap/kk
    c = dlnb/kk**2
    !$omp simd private(t, v, a)
    do i = 0, nt
       t = i*th
       y(i) = t/kk*(b*kap - q*t)
       v = -c*t*t*(-0.25_r8*b*kap + q*t/6)                   ! 1/(1 + i v)
       a = 1/(1 + v*v)
       cr(i) = a; ci(i) = -v*a
    end do
    !$omp simd
    do i = 0, nt
       e(i) = exp(-0.25_r8*y(i)*y(i))
    end do
    if (sb > cut1 .and. sb < cut2) then
       a = (cut2 - sb)/(cut2 - cut1); chi = a*a*(3 - 2*a)
       t = 0.5_r8*sb*kk/kap
       do i = 0, nt
          if (i*th > t) e(i) = e(i)*chi
       end do
    end if
    fr(0:nt) = e(0:nt); fi(0:nt) = 0
    do k = 0, l                                              ! to the power l + 1
       !$omp simd private(a)
       do i = 0, nt
          a = fr(i)*cr(i) - fi(i)*ci(i)
          fi(i) = fr(i)*ci(i) + fi(i)*cr(i)
          fr(i) = a
       end do
    end do
    call filon(nt, th, dp/(kk*alpha), y, fr, fi, p)
    fi(0:nt) = -fi(0:nt)
    call filon(nt, th, dm/(kk*alpha), y, fr, fi, m)
    m(1) = -m(1)
    f = (0._r8, 1._r8)/kk
    do i = 0, 2
       gp(2*i+1) = real(f*p(i)); gp(2*i+2) = aimag(f*p(i))
       gm(2*i+1) = real(f*m(i)); gm(2*i+2) = aimag(f*m(i))
    end do
  end subroutine integrals

  ! Integrals of f exp(i w t) (1, -i y/2, 1/2 - y**2/4) over t, for a smooth f and any w (Filon)
  subroutine filon(nt, h, w, y, fr, fi, r)
    integer, intent(in) :: nt
    real(r8), intent(in) :: h, y(0:nt), fr(0:nt), fi(0:nt)
    complex(r8), intent(in) :: w
    complex(r8), intent(out) :: r(0:2)
    complex(r8) :: q, u0, u1, u2, wm, wp, wc, we, ep
    real(r8) :: a, d, s(6), sr, si, cr, ci
    real(r8), dimension(0:2*nt+1) :: er, ei
    integer :: i, k, m
    q = w*h
    if (abs(q) < 0.3_r8) then
       u0 = 2*(1 - q**2/6 + q**4/120 - q**6/5040)
       u1 = (0._r8, 2._r8)*q*(1._r8/3 - q**2/30 + q**4/840 - q**6/45360)
       u2 = 2*(1._r8/3 - q**2/10 + q**4/168 - q**6/6480)
    else
       u0 = 2*sin(q)/q
       u1 = (0._r8, 2._r8)*(sin(q) - q*cos(q))/q**2
       u2 = 2*((q**2 - 2)*sin(q) + 2*q*cos(q))/q**3
    end if
    ep = exp((0._r8, 1._r8)*q)
    wm = h*0.5_r8*(u2 - u1)*ep                               ! first and last node of a panel, center
    wp = h*0.5_r8*(u2 + u1)/ep
    wc = h*(u0 - u2)
    we = wm + wp
    er(0) = 1; ei(0) = 0                                     ! exp(i w t) at the nodes, by doubling
    m = 1
    do while (m <= nt)
       a = real(ep); d = aimag(ep)
       !$omp simd
       do i = 0, m - 1
          er(m+i) = er(i)*a - ei(i)*d
          ei(m+i) = er(i)*d + ei(i)*a
       end do
       ep = ep*ep
       m = 2*m
    end do
    r = 0
    do k = 0, 1                                              ! even and odd nodes
       s = 0
       !$omp simd private(sr, si) reduction(+: s)
       do i = k, nt, 2
          sr = fr(i)*er(i) - fi(i)*ei(i)
          si = fr(i)*ei(i) + fi(i)*er(i)
          s(1) = s(1) + sr; s(2) = s(2) + si
          s(3) = s(3) + 0.5_r8*y(i)*si; s(4) = s(4) - 0.5_r8*y(i)*sr
          s(5) = s(5) + (0.5_r8 - 0.25_r8*y(i)**2)*sr; s(6) = s(6) + (0.5_r8 - 0.25_r8*y(i)**2)*si
       end do
       q = merge(we, wc, k == 0)
       do i = 0, 2
          r(i) = r(i) + q*cmplx(s(2*i+1), s(2*i+2), r8)
       end do
    end do
    cr = fr(0); ci = fi(0)                                   ! the ends belong to one panel only
    r(0) = r(0) - wp*cmplx(cr, ci, r8)
    r(2) = r(2) - wp*0.5_r8*cmplx(cr, ci, r8)
    q = wm*cmplx(er(nt), ei(nt), r8)*cmplx(fr(nt), fi(nt), r8)
    r(0) = r(0) - q
    r(1) = r(1) + q*(0._r8, 0.5_r8)*y(nt)
    r(2) = r(2) - q*(0.5_r8 - 0.25_r8*y(nt)**2)
  end subroutine filon

  ! z0, z1, z2 (real, imaginary) = k G_n of harmonic m, at the point of the current (half = 1) or
  ! of the field (-1)
  subroutine gradz(g, n, ld, kz, m, half, z)
    type(gradz_t), intent(in) :: g
    integer, intent(in) :: n, ld, m, half
    real(r8), intent(in) :: kz(n)
    real(r8), intent(out) :: z(ld, 6)
    real(r8) :: f, x, c(4), v(6)
    integer :: k, j, i, ih, l
    l = abs(m); ih = merge(1, 2, m > 0)
    f = half/(g%kap(l)*b0)
    !$omp simd private(x)
    do k = 1, n
       x = abs(f*kz(k))
       z(k, 1) = sign(log(x + sqrt(x*x + 1)), f*kz(k))*b0/du
    end do
    do k = 1, n
       x = z(k, 1)
       j = max(-g%n + 1, min(g%n - 2, floor(x)))
       x = x - j
       c(1) = -x*(x - 1)*(x - 2)/6; c(2) = (x*x - 1)*(x - 2)/2
       c(3) = -x*(x + 1)*(x - 2)/2; c(4) = x*(x*x - 1)/6
       !$omp simd
       do i = 1, 6
          v(i) = c(1)*g%t(i, j-1, ih, l) + c(2)*g%t(i, j, ih, l) + c(3)*g%t(i, j+1, ih, l) + c(4)*g%t(i, j+2, ih, l)
       end do
       z(k, 1) = kz(k)*v(1); z(k, 2) = kz(k)*v(2)
       z(k, 3) = half*kz(k)*v(3); z(k, 4) = half*kz(k)*v(4)
       z(k, 5) = kz(k)*v(5); z(k, 6) = kz(k)*v(6)
    end do
  end subroutine gradz

end module gradient_z
