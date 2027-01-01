! Vectorized z_approx of zfun_mod: the same formulas for many arguments at once.
!
! For real arguments with |z| < 5 zfun is a sum over 21 points. It is a smooth
! function, so it is replaced by polynomials on cells of width 1/8 that reproduce
! that sum to 1e-15. Otherwise the formulas are evaluated as in zfun_mod.
!
! Compiled with -ffast-math, thread safe after zfun_vec_init.

module zfun_vec

  use, intrinsic :: iso_fortran_env, only: r8 => real64
  use zfun_mod, only: zfun_w

  implicit none
  private
  public :: zfun_vec_init, z_approx_vec, zw_vec, broadening, nblock

  integer, parameter :: nz = 21, ndeg = 9, ncell = 80, nblock = 128
  integer, parameter :: rx = selected_real_kind(18)          ! for the table (80 bits on x86)
  real(r8), parameter :: cells_per_unit = 8
  real(r8), parameter :: tpid = 6.28318530718_r8/0.5_r8, sqrtpi2 = 3.5449077018_r8, sqrtpi = 1.7724538509_r8
  real(r8), parameter :: cc(0:8) = [1._r8, 0.5_r8, 0.75_r8, 1.875_r8, 6.5625_r8, 29.53125_r8, &
       162.421875_r8, 1055.7421875_r8, 7918.06640625_r8]
  real(r8), parameter :: exmax = 700                         ! exp(-exmax) = 1e-304. Beyond 708 the vector
                                                             ! exp calls the scalar one, 10 times slower
  ! polynomials of Z(g) in d = g - center: tab(1:2, j) are the real and imaginary parts of
  ! the coefficient of d**(2j), tab(3:4, j) those of d**(2j+1)
  real(r8), save :: tab(4, 0:ndeg/2, 0:ncell-1)
  real(r8), save :: e(nz), cw(nz), dw(nz)                    ! abscissae and weights of zfun_mod
  logical, save :: ready = .false.

contains

  subroutine zfun_vec_init
    real(r8), parameter :: conoi = 0.5_r8*5.6418958355e-1_r8
    real(r8), parameter :: wend(3) = [3.75e-1_r8, 1.1666666667_r8, 9.5833333333e-1_r8]
    real(rx), parameter :: pi = 3.14159265358979323846264338327950288_rx
    real(r8) :: w(nz)
    complex(r8) :: t
    real(rx) :: x, xc, f(2, 0:ndeg), c(2, 0:ndeg), cheb(0:ndeg, 0:ndeg), ct(0:ndeg, 0:ndeg)
    integer :: i, j, k, n
    if (ready) return
    w = 1; w(1:3) = wend; w(nz:nz-2:-1) = wend
    do i = 1, nz
       e(i) = 0.5_r8*(i - 11)
       t = exp(-cmplx(e(i), -1._r8, r8)**2)
       cw(i) = real(t)*conoi*w(i)
       dw(i) = aimag(t)*conoi*w(i)
    end do
    cheb = 0                                                 ! coefficients of T_n
    cheb(0, 0) = 1; cheb(1, 1) = 1
    do n = 2, ndeg
       cheb(1:, n) = 2*cheb(:ndeg-1, n-1)
       cheb(:, n) = cheb(:, n) - cheb(:, n-2)
    end do
    do j = 0, ndeg                                           ! T_n at the nodes
       do n = 0, ndeg
          ct(j, n) = cos(pi*n*(j + 0.5_rx)/(ndeg + 1))
       end do
    end do
    do i = 0, ncell - 1
       xc = -5 + (i + 0.5_rx)/cells_per_unit
       do j = 0, ndeg
          x = xc + ct(j, 1)/(2*cells_per_unit)
          f(:, j) = zfun_real(x)
       end do
       c = 0
       do n = 0, ndeg
          do k = 1, 2
             x = 0
             do j = 0, ndeg
                x = x + f(k, j)*ct(j, n)
             end do
             x = x*merge(1, 2, n == 0)/(ndeg + 1)
             c(k, :) = c(k, :) + x*cheb(:, n)
          end do
       end do
       do n = 0, ndeg                                        ! polynomial in g - xc
          k = 2*mod(n, 2)
          tab(k+1:k+2, n/2, i) = real(c(:, n)*(2*cells_per_unit)**n, r8)
       end do
    end do
    ready = .true.
  contains
    function zfun_real(g) result(fu)                         ! zfun for Im z = 0, |z| < 5
      real(rx), intent(in) :: g
      real(rx) :: fu(2), a, o
      integer :: i
      fu = 0
      do i = 1, nz
         a = e(i) - g
         o = 1/(a*a + 1)
         fu(1) = fu(1) + (a*cw(i) - dw(i))*o
         fu(2) = fu(2) + (a*dw(i) + cw(i))*o
      end do
      a = sqrtpi2*exp(-g*g - tpid)
      fu(1) = fu(1) + a*sin(tpid*g)
      fu(2) = fu(2) - a*cos(tpid*g)
    end function zfun_real
  end subroutine zfun_vec_init

  ! z0, z1, z2 for n arguments zeta = zr + i zi. Only the sign of kpar is used. gam: see broadening.
  ! has_im = .false.: zi is zero for all of them and not used.
  subroutine z_approx_vec(n, has_im, kpar, zr, zi, gam, z0r, z0i, z1r, z1i, z2r, z2i)
    integer, intent(in) :: n
    logical, intent(in) :: has_im
    real(r8), intent(in), dimension(n) :: kpar, zr, zi, gam
    real(r8), intent(out), dimension(n) :: z0r, z0i, z1r, z1i, z2r, z2i
    real(r8), dimension(nblock) :: fs, s1, fsi, g, gi, h, fr, fi, wr, wi
    integer :: i1, m, i, k
    do i1 = 0, n - 1, nblock
       m = min(nblock, n - i1)
       call broadening(m, kpar(i1+1), gam(i1+1), fs, s1, fsi)
       !$omp simd
       do i = 1, m
          g(i) = fs(i)*zr(i1+i)
          gi(i) = fsi(i)/sign(max(abs(zr(i1+i)), tiny(1._r8)), zr(i1+i))
       end do
       if (has_im) h(1:m) = fs(1:m)*zi(i1+1:i1+m)
       call zw_vec(m, has_im, g, gi, h, fr, fi, wr, wi)
       !$omp simd private(k)
       do i = 1, m
          k = i1 + i
          z0r(k) = fs(i)*fr(i); z0i(k) = fs(i)*fi(i)
          z1r(k) = s1(i)*wr(i); z1i(k) = s1(i)*wi(i)
          z2r(k) = fs(i)*g(i)*wr(i); z2i(k) = fs(i)*g(i)*wi(i)
       end do
       if (has_im) then
          !$omp simd private(k)
          do i = 1, m
             k = i1 + i
             z2r(k) = z2r(k) - fs(i)*h(i)*wi(i); z2i(k) = z2i(k) + fs(i)*h(i)*wr(i)
          end do
       end if
    end do
  end subroutine z_approx_vec

  ! Z(z) and w = 1 + z Z(z) for z = g + i h, n <= nblock. gi = 1/g (any value for g = 0)
  ! is only used if .not. has_im, h only if has_im.
  subroutine zw_vec(n, has_im, g, gi, h, fr, fi, wr, wi)
    integer, intent(in) :: n
    logical, intent(in) :: has_im
    real(r8), intent(in) :: g(n), gi(n), h(n)
    real(r8), intent(out), dimension(n) :: fr, fi, wr, wi
    if (has_im) then
       call zw_complex(n, g, h, fr, fi, wr, wi)
    else
       call zw_real(n, g, gi, fr, fi, wr, wi)
    end if
  end subroutine zw_vec

  ! Brambilla's broadening by the gradient of B, gam = -l (domega_c/ds)/(2 v_th k_par**2) with s
  ! along b. On the way to a point where the particle is now, k_par - l (domega_c/ds) t/2 takes the
  ! place of k_par, so for harmonic l the resonance is wider for gam*k_par > 0 and narrower for
  ! gam*k_par < 0. If that gradient is strong, the effective k_par has the other sign.
  ! fs: fgam with the sign of k_par, so that z = fs*zeta. s1: |fs| with the sign of z1.
  ! fsi: 1/fs. The effective k_par is |k_par| fsi with the sign of s1.
  subroutine broadening(n, kpar, gam, fs, s1, fsi)
    integer, intent(in) :: n
    real(r8), intent(in) :: kpar(n), gam(n)
    real(r8), intent(out) :: fs(n), s1(n), fsi(n)
    real(r8), parameter :: y0 = 1.5_r8
    real(r8) :: c, f, fi, sg, sp
    integer :: i
    ! f = (sqrt(1 + 4 g y0) - 1)/(2 g y0) = 2/(1 + sqrt(1 + 4 g y0)) with g = gam*sign(k_par), and
    ! y0 -> -y0 if that has no real square root (then s1 = -f)
    !$omp simd private(c, f, fi, sg, sp)
    do i = 1, n
       sg = merge(1._r8, -1._r8, kpar(i) >= 0)
       c = 4*y0*sg*merge(gam(i), 0._r8, abs(gam(i)) > 1e-5_r8)
       sp = merge(1._r8, -1._r8, c >= -1)
       fi = 0.5_r8 + 0.5_r8*sqrt(1 + sp*c)
       f = 1/fi
       fs(i) = sg*f
       s1(i) = sp*f
       fsi(i) = sg*fi
    end do
  end subroutine broadening

  subroutine zw_real(n, g, gi, fr, fi, wr, wi)
    integer, intent(in) :: n
    real(r8), intent(in) :: g(n), gi(n)
    real(r8), intent(out), dimension(n) :: fr, fi, wr, wi
    real(r8), dimension(nblock) :: gn, sr
    real(r8) :: o, d, v(4)
    integer :: i, j, k, ic, m, near(nblock+1)

    ! |z| >= 5: asymptotic series, and an exponential that only matters below |z| = 26.5
    !$omp simd private(o)
    do i = 1, n
       o = min(gi(i)*gi(i), 1/25._r8)
       wr(i) = -o*(cc(1) + o*(cc(2) + o*(cc(3) + o*(cc(4) + o*(cc(5) + o*(cc(6) + o*(cc(7) + o*cc(8))))))))
       fr(i) = -(1 - wr(i))*gi(i)
       fi(i) = 0
       wi(i) = 0
    end do
    m = 0
    do k = 0, n - 1, 8                                       ! usually none of 8 neighbours is near
       j = min(8, n - k)
       if (j == 8) then
          if (.not. any_near(g(k+1))) cycle
       end if
       do i = k + 1, k + j
          near(m+1) = i
          m = m + merge(1, 0, g(i)*g(i) < exmax)
       end do
    end do
    if (m == 0) return
    do k = 1, m
       gn(k) = g(near(k))
    end do
    !$omp simd
    do k = 1, m
       sr(k) = sqrtpi*exp(-gn(k)*gn(k))
    end do

    do k = 1, m
       i = near(k)
       if (gn(k)*gn(k) >= 25) then
          fi(i) = sr(k)
          wi(i) = gn(k)*sr(k)
       else
          d = (gn(k) + 5)*cells_per_unit
          ic = min(int(d), ncell - 1)
          d = (d - (ic + 0.5_r8))/cells_per_unit
          v = tab(:, ndeg/2, ic)
          !GCC$ unroll 8
          do j = ndeg/2 - 1, 0, -1
             v = v*(d*d) + tab(:, j, ic)
          end do
          fr(i) = v(1) + v(3)*d
          fi(i) = v(2) + v(4)*d
          wr(i) = 1 + gn(k)*fr(i)
          wi(i) = gn(k)*fi(i)
       end if
    end do
  end subroutine zw_real

  pure logical function any_near(g)
    real(r8), intent(in) :: g(8)
    real(r8) :: a
    integer :: i
    a = huge(a)
    !$omp simd reduction(min: a)
    do i = 1, 8
       a = min(a, g(i)*g(i))
    end do
    any_near = a < exmax
  end function any_near

  subroutine zw_complex(n, g, h, fr, fi, wr, wi)
    integer, intent(in) :: n
    real(r8), intent(in), dimension(n) :: g, h
    real(r8), intent(out), dimension(n) :: fr, fi, wr, wi
    real(r8), dimension(nblock) :: gn, hn, sr, si, ea, ph
    real(r8) :: za, a, b, o, or, oi, qr, qi, pr, pi, t
    complex(r8) :: fu, w1
    integer :: i, j, k, m, near(nblock+1)

    !$omp simd private(za, or, oi, qr, qi, pr, pi, t, j)
    do i = 1, n
       ! |z| >= 5: asymptotic series in q = 1/z**2
       za = max(g(i)*g(i) + h(i)*h(i), 25._r8)
       or = g(i)/za; oi = -h(i)/za
       qr = or*or - oi*oi; qi = 2*or*oi
       pr = cc(8); pi = 0
       !GCC$ unroll 16
       do j = 7, 1, -1
          t = pr*qr - pi*qi + cc(j); pi = pr*qi + pi*qr; pr = t
       end do
       wr(i) = -(pr*qr - pi*qi); wi(i) = -(pr*qi + pi*qr)
       pr = 1 - wr(i); pi = -wi(i)
       fr(i) = -(or*pr - oi*pi); fi(i) = -(or*pi + oi*pr)
    end do

    m = 0
    do i = 1, n
       near(m+1) = i
       m = m + merge(1, 0, g(i)*g(i) + h(i)*h(i) < 25)
    end do
    if (m > 0) then
       do k = 1, m
          gn(k) = g(near(k)); hn(k) = abs(h(near(k)))
       end do
       sr(1:m) = 0; si(1:m) = 0
       do j = 1, nz
          !$omp simd private(a, b, o)
          do k = 1, m
             a = e(j) - gn(k)
             b = -1 - hn(k)
             o = 1/(a*a + b*b)
             sr(k) = sr(k) + (a*cw(j) + b*dw(j))*o
             si(k) = si(k) + (a*dw(j) - b*cw(j))*o
          end do
       end do
       ! sin and cos in separate loops: gfortran merges them into one scalar call
       !$omp simd
       do k = 1, m
          ea(k) = sqrtpi2*exp(hn(k)*hn(k) - gn(k)*gn(k) - tpid*(hn(k) + 1))
          ph(k) = gn(k)*(tpid - 2*hn(k))
       end do
       !$omp simd
       do k = 1, m
          sr(k) = sr(k) + ea(k)*sin(ph(k))
       end do
       !$omp simd
       do k = 1, m
          si(k) = si(k) - ea(k)*cos(ph(k))
       end do
       do k = 1, m
          i = near(k)
          fr(i) = sr(k); fi(i) = si(k)
          wr(i) = 1 + g(i)*fr(i) - h(i)*fi(i); wi(i) = g(i)*fi(i) + h(i)*fr(i)
       end do
    end if

    do i = 1, n                                              ! growing or undamped modes, rare
       if (h(i) > 0) cycle
       call zfun_w(cmplx(g(i), h(i), r8), fu, w1)
       fr(i) = real(fu); fi(i) = aimag(fu); wr(i) = real(w1); wi(i) = aimag(w1)
    end do
  end subroutine zw_complex

end module zfun_vec
