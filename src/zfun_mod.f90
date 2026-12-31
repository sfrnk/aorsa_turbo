!
! Plasma dispersion function Z(zeta) and the finite-k_parallel
! combinations z0, z1, z2 used by the conductivity routines.
!
! zfun and z_approx are PURE (no I/O, no saved state), so they are safe to
! call from threaded regions and can be inlined into the callers' loops.
! The integration weights/abscissae that the old zfun built on first call
! (ITEST/SAVE) are now compile-time constants, and the asymptotic
! expansion that was the separate AEXPAN routine is inlined in zfun.
!
! "recursive" is deliberate: the build uses -fno-automatic, which would
! otherwise make every local static and defeat thread safety.
!
module zfun_mod
  implicit none
  private
  public :: zfun, zfun_w, z_approx

  integer, parameter :: nz = 21
  real, parameter :: yi = -1.0E+0
  real, parameter :: conoi = 5.0E-1 * 5.6418958355E-1
  real, parameter :: tpi = 6.28318530718E+0, delta = 5.0E-1
  real, parameter :: sqrtpi2 = 3.5449077018E+0     ! 2*sqrt(pi)
! asymptotic series coefficients (2k-1)!!/2**k, k = 0..8
  real, parameter :: cc(0:8) = [1.0, 0.5, 0.75, 1.875, 6.5625, 29.53125, &
       162.421875, 1055.7421875, 7918.06640625]

! abscissae x = delta * (-10 ... 10)
  integer, parameter :: ii(nz) = &
       [-10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 0, &
          1,  2,  3,  4,  5,  6,  7,  8,  9, 10]
  real, parameter :: e(nz) = delta * real(ii)
  real, parameter :: f(nz) = yi
! 3 point integration weights: 3/8, 7/6, 23/24 at each end, 1 in between
  real, parameter :: wend(3) = [3.75E-1, 1.1666666667E+0, 9.5833333333E-1]
  real, parameter :: w(nz) = conoi * &
       [wend, spread(1.0, 1, nz - 6), wend(3:1:-1)]
  complex, parameter :: t2(nz) = exp(-cmplx(e, f)**2)
  real, parameter :: c(nz) = real(t2) * w
  real, parameter :: d(nz) = aimag(t2) * w

contains

!
! Z function: numerical integration for |z|**2 < 25, asymptotic
! expansion otherwise (formerly ZFUN + AEXPAN in aorsaSubs.f).
!
  pure recursive subroutine zfun(z, fu)
    complex, intent(in)  :: z
    complex, intent(out) :: fu

    real :: g, yy, h, za, zr, zi, a, b, den, oden, ox2
    complex :: z2, oz, oz2, oz4, oz8, p03, p47
    complex, parameter :: tpiiod = cmplx(0.0, tpi / delta)
    integer :: i

    g  = real(z)
    yy = aimag(z)
    h  = abs(yy)
    za = g * g + yy * yy

    if (za .ge. 2.5E+1) then
!      -----------------------------------------------------------
!      asymptotic expansion (|z| > 5); real arithmetic if Im z = 0
!      -----------------------------------------------------------
       if (yy .ne. 0.0) then
!         Z ~ -(1/z) * sum_{k=0..8} c_k (1/z**2)**k, c_k = (2k-1)!!/2**k.
!         Estrin form: same truncation as the old 8-step recurrence but
!         without the serial dependency chain, so it pipelines/vectorises.
          z2  = z * z
          oz  = cmplx(g, -yy) / za
          oz2 = oz * oz
          oz4 = oz2 * oz2
          oz8 = oz4 * oz4
          p03 = (cc(0) + cc(1) * oz2) + oz4 * (cc(2) + cc(3) * oz2)
          p47 = (cc(4) + cc(5) * oz2) + oz4 * (cc(6) + cc(7) * oz2)
          fu  = -oz * (p03 + oz8 * (p47 + oz4 * oz4 * cc(8)))
          if (yy .lt. 0.0) then
             if (h .gt. sqrt(g * g + 1.72E+2)) &
                  error stop 'zfun: argument too small, exp(-z**2) overflow'
             fu = fu + cmplx(0.0, sqrtpi2) * exp(-z2)
          end if
       else
          ox2 = 1.0E+0 / (g * g)
          zr  = cc(0) + ox2 * (cc(1) + ox2 * (cc(2) + ox2 * (cc(3) + &
                ox2 * (cc(4) + ox2 * (cc(5) + ox2 * (cc(6) + ox2 * (cc(7) + &
                ox2 * cc(8))))))))
          fu = cmplx(-zr / g, 1.7724538509E+0 * exp(-g * g))
       end if
    else
!      ------------------------------------------------------
!      numerical integration along Im x = yi, then correction
!      ------------------------------------------------------
       z2 = z * z
       zr = 0.0
       zi = 0.0
       do i = 1, nz
          a    = e(i) - g
          b    = f(i) - h
          den  = a * a + b * b
          oden = 1.0E+0 / den
          zr   = zr + (a * c(i) + b * d(i)) * oden
          zi   = zi + (a * d(i) - b * c(i)) * oden
       end do
       fu = cmplx(zr, zi) + cmplx(0.0, -sqrtpi2) * &
            exp(-z2 - (tpi / delta) * (h - yi) + tpiiod * g)
       if (yy .lt. 0.0) fu = conjg(fu) + cmplx(0.0, sqrtpi2) * exp(-z2)
    end if
  end subroutine zfun

!
! Z(z) and w = 1 + z*Z(z). For large |z| the two terms of w cancel to
! -1/(2 z**2), and by |z| ~ 1e8 no digits are left, so sum the series
! without its leading term instead. k_parallel is exactly zero for the
! (0,0) mode when B has no toroidal component (mirror), which makes |z|
! very large.
!
  pure recursive subroutine zfun_w(z, fu, w1)
    complex, intent(in)  :: z
    complex, intent(out) :: fu, w1

    real :: g, yy
    complex :: ox2
    integer :: k

    call zfun(z, fu)
    g  = real(z)
    yy = aimag(z)

    if (g * g + yy * yy .ge. 2.5E+1) then
       ox2 = (cmplx(g, -yy) / (g * g + yy * yy))**2
       w1 = cc(8)
       do k = 7, 1, -1
          w1 = cc(k) + ox2 * w1
       end do
       w1 = - ox2 * w1
!      same exponential terms as in zfun
       if (yy .eq. 0.0) w1 = w1 + z * cmplx(0.0, 1.7724538509E+0 * exp(-g * g))
       if (yy .lt. 0.0) w1 = w1 + z * cmplx(0.0, sqrtpi2) * exp(-z * z)
    else
       w1 = 1.0 + z * fu
    end if
  end subroutine zfun_w

!
! Finite k_parallel Z-function combinations.
!
  pure recursive subroutine z_approx(sgn_kprl, zeta, gamma, z0, z1, z2)
    real,    intent(in)  :: sgn_kprl, gamma
    complex, intent(in)  :: zeta
    complex, intent(out) :: z0, z1, z2

    real, parameter :: y0 = 1.5
    real :: fgam, y, descrim
    complex :: zetat, zfunct, w1

    y = y0

    if (sgn_kprl .ge. 0.0) then
       fgam = 1.0
       if (gamma .gt. 1.0e-05) then
          fgam = (sqrt(1. + 4. * gamma * y) - 1.) / (2. * gamma * y)
       end if

       zetat = fgam * zeta
       call zfun_w(zetat, zfunct, w1)

       z0 = fgam * zfunct
       z1 = fgam * w1
       z2 = fgam**2 * zeta * w1
    end if

    if (sgn_kprl .lt. 0.0) then
       fgam = 1.0
       if (gamma .gt. 1.0e-05) then
          descrim = 1. - 4. * gamma * y0
          if (descrim .ge. 0.0) y =   y0
          if (descrim .lt. 0.0) y = - y0
          fgam = (1. - sqrt(1. - 4. * gamma * y)) / (2. * gamma * y)
       end if

       zetat = - fgam * zeta
       call zfun_w(zetat, zfunct, w1)

       z0 = - fgam * zfunct
       z1 = y / abs(y) * fgam * w1
       z2 = fgam**2 * zeta * w1
    end if
  end subroutine z_approx

end module zfun_mod
