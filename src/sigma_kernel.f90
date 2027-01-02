! Conductivity of one Maxwellian species at one grid point, for many Fourier modes.
!
! The same formulas as sigmad_cql3d and delta_ in sigma.f, for nzfun = 0 and 1.
! In the frame (alpha, beta, b) of the magnetic field
!
!   sigma = |  s1 + s0 kb**2     s2 - s0 ka kb    s4 ka + s5 kb |
!           | -s2 - s0 ka kb     s1 + s0 ka**2    s4 kb - s5 ka |
!           |  s4 ka - s5 kb     s4 kb + s5 ka    s3            |
!
! where s0 ... s5 are sums over harmonics l of Bessel functions of k_perp times Z
! functions of k_par. Only s0 ... s5 depend on the species, so they are added up over the
! species first. Harmonics l and -l have the same Bessel functions and are done together.
!
! Modes come in blocks of up to nblock (zfun_vec), so that all work space fits in the
! first level cache. Compiled with -ffast-math; thread safe after the tables are made.

module sigma_kernel

  use, intrinsic :: iso_fortran_env, only: r8 => real64
  use zfun_vec, only: zw_vec, broadening, nblock, zfun_vec_init
  use gradient_z

  implicit none
  private
  public :: r8, nblock, options_t, species_t, geometry_t, modes_t, ztable_t
  public :: make_bessel_table, make_ztable, mode_geometry, species_sums, density_sums
  public :: dispersion_block, current_block, full_sigma, effective_kz, broadened_kz, bessel_i, rx, gradz_t
  public :: bessel_t, bessel_functions, ion_z, eps0           ! for level_b.f90

  integer, parameter :: rx = selected_real_kind(18)          ! for the tables

  real(r8), parameter :: eps0 = 8.85e-12_r8

  type options_t
     integer :: upshift = 1
     logical :: cold = .false.                               ! isigma = 0
     logical :: broaden = .true.                             ! nzfun = 1
     integer :: half = 0                                     ! gradients along B with their sign, at the
                                                             ! point of the current (1) or of the field (-1)
     real(r8) :: omega, k0, delta0, damping, xk_cutoff, akprl_min
  end type options_t

  ! e^-g I_l(g), l = 0 ... lmax+1, as polynomials of x = k_perp rho = sqrt(2 g). t(j, n, i, k):
  ! function 4*(k-1) + j, power n, cell i
  type bessel_t
     integer :: lmax = -1, nf = 0, ncell = 0
     real(r8), allocatable :: t(:, :, :, :)
  end type bessel_t

  ! z0, z1, z2 of the l = 0 harmonic of electrons, as functions of k_par alpha/omega and
  ! dk_par/dl (alpha/omega)**2
  type ztable_t
     integer :: nx = 0, ny = 0
     real(r8) :: x1, x2, dx, y1, y2, dy
     real(r8), allocatable :: t(:, :, :)
  end type ztable_t

  type species_t
     integer :: lmax
     logical :: electron = .false., use_table = .false.
     real(r8) :: q
     ! at all grid points: thermal speed, cyclotron frequency, plasma frequency squared,
     ! collision frequency/omega in sigma and in the density
     real(r8), allocatable, dimension(:) :: alpha, omgc, omgp2, nu, nu_density
     type(bessel_t) :: b
  end type species_t

  type geometry_t
     real(r8) :: u(3, 3)                                     ! rotation: u(1,:) = uxx, uxy, uxz ...
     real(r8) :: kphi, gradb                                 ! b.grad(B)/B, smoothed, for the broadening
     real(r8) :: dlnb                                        ! b.grad(B)/B
     real(r8) :: dk(3)                                       ! b.grad(b): dk_par/dl = dk.k
  end type geometry_t

  ! what depends on the mode only, for one block
  type modes_t
     real(r8), dimension(nblock) :: ka, kb, kp, kz, ki, dk   ! ki = 1/kz
  end type modes_t

  integer, parameter :: ndeg = 8
  real(r8), parameter :: cells_per_unit = 8

contains

  ! --- tables ---

  ! A_l = e^-g I_l, l = 0 ... lmax+1, for x up to xmax. The kernels also need
  !   B_l = e^-g (I_l - I_l') = A_l - (A_(l-1) + A_(l+1))/2     (B_0 = A_0 - A_1)
  !   C_l = e^-g l I_l/g = (A_(l-1) - A_(l+1))/2
  subroutine make_bessel_table(b, lmax, xmax)
    type(bessel_t), intent(out) :: b
    integer, intent(in) :: lmax
    real(r8), intent(in) :: xmax
    real(rx), parameter :: pi = 3.14159265358979323846264338327950288_rx
    real(rx) :: x, xc, cheb(0:ndeg, 0:ndeg), ct(0:ndeg, 0:ndeg)
    real(rx), allocatable :: f(:, :), c(:, :), a(:)
    integer :: i, j, n
    call zfun_vec_init
    b%lmax = lmax
    b%nf = 4*((lmax + 2 + 3)/4)                              ! full vectors
    b%ncell = int(xmax*cells_per_unit) + 2
    allocate(b%t(4, 0:ndeg, 0:b%ncell-1, b%nf/4), f(b%nf, 0:ndeg), c(b%nf, 0:ndeg), a(b%nf))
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
    f = 0
    do i = 0, b%ncell - 1
       xc = (i + 0.5_rx)/cells_per_unit
       do j = 0, ndeg
          x = xc + ct(j, 1)/(2*cells_per_unit)
          call bessel_i(x*x/2, lmax + 1, f(1:lmax+2, j))
       end do
       c = 0
       do n = 0, ndeg
          a = 0
          do j = 0, ndeg
             a = a + f(:, j)*ct(j, n)
          end do
          a = a*merge(1, 2, n == 0)/(ndeg + 1)
          do j = 0, n
             c(:, j) = c(:, j) + a*cheb(j, n)
          end do
       end do
       do n = 0, ndeg
          b%t(:, n, i, :) = reshape(real(c(:, n)*(2*cells_per_unit)**n, r8), [4, b%nf/4])
       end do
    end do
  end subroutine make_bessel_table

  ! e^-g I_l(g), l = 0 ... n, by downward recurrence
  pure subroutine bessel_i(g, n, b)
    real(rx), intent(in) :: g
    integer, intent(in) :: n
    real(rx), intent(out) :: b(0:n)
    real(rx) :: p, q, r, s
    integer :: m
    p = 0; q = 1e-300_rx; s = 0
    do m = n + 40 + int(12*sqrt(g)), 0, -1                   ! q = I_m
       if (m <= n) b(m) = q
       s = s + merge(1, 2, m == 0)*q
       r = 2*m/g*q + p
       p = q; q = r
    end do
    b = b/s
  end subroutine bessel_i

  subroutine make_ztable(t, nx, ny, x, y, ldz, z0, z1, z2)
    type(ztable_t), intent(out) :: t
    integer, intent(in) :: nx, ny, ldz
    real(r8), intent(in) :: x(nx), y(ny)
    complex(r8), intent(in), dimension(ldz, ny) :: z0, z1, z2
    integer :: i, j
    t%nx = nx; t%ny = ny
    t%x1 = x(1); t%x2 = x(nx); t%y1 = y(1); t%y2 = y(ny)
    t%dx = (t%x2 - t%x1)/(nx - 1)
    t%dy = (t%y2 - t%y1)/(ny - 1)
    allocate(t%t(8, nx, ny))
    do j = 1, ny
       do i = 1, nx
          t%t(:, i, j) = [real(z0(i, j)), aimag(z0(i, j)), real(z1(i, j)), aimag(z1(i, j)), &
               real(z2(i, j)), aimag(z2(i, j)), 0._r8, 0._r8]
       end do
    end do
  end subroutine make_ztable

  ! --- kernels ---

  subroutine mode_geometry(n, kx, ky, g, opt, md)
    integer, intent(in) :: n
    real(r8), intent(in) :: kx(n), ky(n)
    type(geometry_t), intent(in) :: g
    type(options_t), intent(in) :: opt
    type(modes_t), intent(inout) :: md
    real(r8) :: kz0, kz
    integer :: k
    kz0 = g%u(3, 3)*g%kphi
    !$omp simd private(kz)
    do k = 1, n
       md%ka(k) = g%u(1, 1)*kx(k) + g%u(1, 2)*ky(k) + g%u(1, 3)*g%kphi
       md%kb(k) = g%u(2, 1)*kx(k) + g%u(2, 2)*ky(k) + g%u(2, 3)*g%kphi
       kz = g%u(3, 1)*kx(k) + g%u(3, 2)*ky(k) + kz0
       md%kp(k) = sqrt(md%ka(k)**2 + md%kb(k)**2)
       md%kp(k) = merge(1e-8_r8, md%kp(k), md%kp(k) == 0)
       md%kz(k) = merge(1e-8_r8, kz, kz == 0)
       md%dk(k) = g%dk(1)*kx(k) + g%dk(2)*ky(k) + g%dk(3)*g%kphi
    end do
    if (opt%upshift == 0) md%kz(1:n) = merge(1e-8_r8, kz0, kz0 == 0)
    if (opt%upshift == -1) then
       where (md%kp(1:n) > opt%xk_cutoff) md%kz(1:n) = merge(1e-8_r8, kz0, kz0 == 0)
    end if
    if (opt%upshift == -2) then
       where (abs(md%kz(1:n)) < opt%akprl_min) md%kz(1:n) = sign(opt%akprl_min, md%kz(1:n))
    end if
    md%ki(1:n) = 1/md%kz(1:n)
  end subroutine mode_geometry

  subroutine bessel_functions(b, n, x, nf, f)
    type(bessel_t), intent(in) :: b
    integer, intent(in) :: n, nf                             ! nf: multiple of 4
    real(r8), intent(in) :: x(n)
    real(r8), intent(out) :: f(nblock, nf)
    integer :: k
    do k = 1, nf/4
       call bessel4(n, x, b%t(1, 0, 0, k), f(1, 4*k-3))
    end do
  end subroutine bessel_functions

  ! Four functions, which stay in one register, for one mode after the other
  ! (with omp simd, because v = v*d + t(:, j, ic) became scalar code)
  subroutine bessel4(n, x, t, f)
    integer, intent(in) :: n
    real(r8), intent(in) :: x(n), t(4, 0:ndeg, 0:*)
    real(r8), intent(out) :: f(nblock, 4)
    real(r8) :: d, v(4), w(4, 4)
    integer :: i, j, k, m, ic
    do k = 0, n - 1, 4
       do m = 1, min(4, n - k)
          ic = int(x(k+m)*cells_per_unit)
          d = x(k+m) - (ic + 0.5_r8)/cells_per_unit
          v = t(:, ndeg, ic)
          !GCC$ unroll 8
          do j = ndeg - 1, 0, -1
             !$omp simd
             do i = 1, 4
                v(i) = v(i)*d + t(i, j, ic)
             end do
          end do
          w(:, m) = v
       end do
       !GCC$ unroll 4
       do i = 1, 4
          f(k+1:k+4, i) = w(i, :)
       end do
    end do
  end subroutine bessel4

  ! z0, z1, z2 from the table; elsewhere (far outside of it) they stay as they are
  subroutine lookup(t, n, x, y, z)
    type(ztable_t), intent(in) :: t
    integer, intent(in) :: n
    real(r8), intent(in) :: x(n), y(n)
    real(r8), intent(inout) :: z(nblock, 6)
    real(r8) :: xx, yy, a, b, v(8), tx, ty
    integer :: i, k, ix, iy
    tx = 1e-9_r8*(t%x2 - t%x1); ty = 1e-9_r8*(t%y2 - t%y1)
    do k = 1, n
       if (x(k) < t%x1 - tx .or. x(k) > t%x2 + tx .or. y(k) < t%y1 - ty .or. y(k) > t%y2 + ty) cycle
       xx = (x(k) - t%x1)/t%dx; yy = (y(k) - t%y1)/t%dy
       ix = max(0, min(int(xx), t%nx - 2)); iy = max(0, min(int(yy), t%ny - 2))
       a = xx - ix; b = yy - iy
       !$omp simd
       do i = 1, 8
          v(i) = (t%t(i, ix+1, iy+1)*(1 - a) + t%t(i, ix+2, iy+1)*a)*(1 - b) &
               + (t%t(i, ix+1, iy+2)*(1 - a) + t%t(i, ix+2, iy+2)*a)*b
       end do
       z(k, 1) = v(1); z(k, 2) = v(2); z(k, 3) = v(3); z(k, 4) = v(4); z(k, 5) = v(5); z(k, 6) = v(6)
    end do
  end subroutine lookup

  ! z0, z1, z2 (real, imaginary) of harmonic l
  subroutine zfunctions(n, md, sp, ip, l, omega, nu, fs, s1, fsi, z)
    integer, intent(in) :: n, ip, l
    type(modes_t), intent(in) :: md
    type(species_t), intent(in) :: sp
    real(r8), intent(in) :: omega, nu, fs(nblock), s1(nblock), fsi(nblock)
    real(r8), intent(out) :: z(nblock, 6)
    real(r8), dimension(nblock) :: g, gi, h, wr, wi
    real(r8) :: a, ai, b
    integer :: k
    a = (omega - l*sp%omgc(ip))/sp%alpha(ip)
    ai = 1/sign(max(abs(a), 1e-200_r8), a)
    b = omega*nu/sp%alpha(ip)
    !$omp simd
    do k = 1, n
       g(k) = fs(k)*a*md%ki(k)
       gi(k) = fsi(k)*ai*md%kz(k)
    end do
    if (b /= 0) h(1:n) = fs(1:n)*b*md%ki(1:n)
    call zw_vec(n, b /= 0, g, gi, h, z(1, 1), z(1, 2), wr, wi)
    if (b == 0) then
       !$omp simd
       do k = 1, n
          z(k, 1) = fs(k)*z(k, 1); z(k, 2) = fs(k)*z(k, 2)
          z(k, 3) = s1(k)*wr(k); z(k, 4) = s1(k)*wi(k)
          z(k, 5) = fs(k)*g(k)*wr(k); z(k, 6) = fs(k)*g(k)*wi(k)
       end do
    else
       !$omp simd
       do k = 1, n
          z(k, 1) = fs(k)*z(k, 1); z(k, 2) = fs(k)*z(k, 2)
          z(k, 3) = s1(k)*wr(k); z(k, 4) = s1(k)*wi(k)
          z(k, 5) = fs(k)*(g(k)*wr(k) - h(k)*wi(k)); z(k, 6) = fs(k)*(g(k)*wi(k) + h(k)*wr(k))
       end do
    end if
  end subroutine zfunctions

  ! z0, z1, z2 of harmonic l of an ion species, for k_par = kz and ki = 1/kz. half /= 0: with the gradients
  ! along B from gz, at the point of the current (1) or of the field (-1). Without the broadening of nzfun = 1
  subroutine ion_z(n, kz, ki, opt, half, sp, gz, ip, l, z)
    integer, intent(in) :: n, half, ip, l
    real(r8), intent(in) :: kz(n), ki(n)
    type(options_t), intent(in) :: opt
    type(species_t), intent(in) :: sp
    type(gradz_t), intent(in) :: gz
    real(r8), intent(out) :: z(nblock, 6)
    type(modes_t) :: md
    real(r8), dimension(nblock) :: fs, s1, fsi
    if (half /= 0 .and. l /= 0) then
       call gradz(gz, n, nblock, kz, l, half, z)
    else
       md%kz(1:n) = kz; md%ki(1:n) = ki
       call set_broadening(n, md, l, 0._r8, fs, s1, fsi)
       call zfunctions(n, md, sp, ip, l, opt%omega, sp%nu(ip), fs, s1, fsi, z)
    end if
  end subroutine ion_z

  ! Broadening of harmonic l by the gradient of B. g1: -omgc/(2 alpha) grad_par(B)/B
  subroutine set_broadening(n, md, l, g1, fs, s1, fsi)
    integer, intent(in) :: n, l
    type(modes_t), intent(in) :: md
    real(r8), intent(in) :: g1
    real(r8), intent(out), dimension(nblock) :: fs, s1, fsi
    real(r8) :: gam(nblock)
    integer :: k
    if (l == 0 .or. g1 == 0) then
       !$omp simd
       do k = 1, n
          fs(k) = merge(1._r8, -1._r8, md%kz(k) >= 0)
          s1(k) = 1
          fsi(k) = fs(k)
       end do
    else
       !$omp simd
       do k = 1, n
          gam(k) = l*g1*md%ki(k)**2
       end do
       call broadening(n, md%kz, gam, fs, s1, fsi)
    end if
  end subroutine set_broadening

  ! Effective k_par in the resonance of harmonic l. g1 as in set_broadening
  subroutine broadened_kz(n, md, l, g1, kz)
    integer, intent(in) :: n, l
    type(modes_t), intent(in) :: md
    real(r8), intent(in) :: g1
    real(r8), intent(out) :: kz(nblock)
    real(r8), dimension(nblock) :: fs, s1, fsi
    call set_broadening(n, md, l, g1, fs, s1, fsi)
    kz(1:n) = md%kz(1:n)*abs(fsi(1:n))*sign(1._r8, s1(1:n))
  end subroutine broadened_kz

  ! Replace k_par by its value for l = 1
  subroutine effective_kz(n, md, g1)
    integer, intent(in) :: n
    type(modes_t), intent(inout) :: md
    real(r8), intent(in) :: g1
    real(r8) :: kz(nblock)
    call broadened_kz(n, md, 1, g1, kz)
    md%kz(1:n) = kz(1:n)
    md%ki(1:n) = 1/kz(1:n)
  end subroutine effective_kz

  ! Add s0 ... s5 (real and imaginary part) of a species to s
  subroutine species_sums(n, md, g, opt, sp, tab, gz, ip, s)
    integer, intent(in) :: n, ip
    type(modes_t), intent(in) :: md
    type(geometry_t), intent(in) :: g
    type(options_t), intent(in) :: opt
    type(species_t), intent(in) :: sp
    type(ztable_t), intent(in) :: tab
    type(gradz_t), intent(in) :: gz                          ! for opt%half /= 0, ions
    real(r8), intent(inout) :: s(nblock, 0:11)
    real(r8) :: f(nblock, sp%b%nf), t(nblock, 0:11), zp(nblock, 6), zm(nblock, 6)
    real(r8), dimension(nblock) :: x, y, fs, s1, fsi
    real(r8) :: rho, c, g1, a, b, bc, d, kr, step, p0r, p0i, m0r, m0i, p1r, p1i, m1r, m1i, p2r, p2i
    complex(r8) :: w, w1, w2, w3
    integer :: k, l

    if (opt%cold) then
       w = opt%omega*cmplx(1._r8, sp%nu(ip), r8)
       w1 = (0._r8, 1._r8)*eps0*w*sp%omgp2(ip)/(w**2 - sp%omgc(ip)**2)
       w2 = -eps0*sp%omgc(ip)*sp%omgp2(ip)/(w**2 - sp%omgc(ip)**2)
       w3 = (0._r8, 1._r8)*eps0*sp%omgp2(ip)/w
       s(1:n, 2) = s(1:n, 2) + real(w1); s(1:n, 3) = s(1:n, 3) + aimag(w1)
       s(1:n, 4) = s(1:n, 4) + real(w2); s(1:n, 5) = s(1:n, 5) + aimag(w2)
       s(1:n, 6) = s(1:n, 6) + real(w3); s(1:n, 7) = s(1:n, 7) + aimag(w3)
       return
    end if

    rho = sp%alpha(ip)/sp%omgc(ip)
    x(1:n) = md%kp(1:n)*abs(rho)
    call bessel_functions(sp%b, n, x, sp%b%nf, f)

    g1 = -sp%omgc(ip)/(2*sp%alpha(ip))*g%gradb
    if (sp%electron .or. .not. opt%broaden) g1 = 0

    ! l = 0
    call set_broadening(n, md, 0, g1, fs, s1, fsi)
    call zfunctions(n, md, sp, ip, 0, opt%omega, sp%nu(ip), fs, s1, fsi, zp)
    if (sp%use_table) then
       x(1:n) = md%kz(1:n)*sp%alpha(ip)/opt%omega
       y(1:n) = md%dk(1:n)*(sp%alpha(ip)/opt%omega)**2
       if (opt%half == -1) y(1:n) = -y(1:n)
       call lookup(tab, n, x, y, zp)
    end if
    !$omp simd private(a, b)
    do k = 1, n
       a = f(k, 1); b = f(k, 1) - f(k, 2)
       t(k, 0) = b*zp(k, 1); t(k, 1) = b*zp(k, 2)
       t(k, 2) = 0; t(k, 3) = 0; t(k, 4) = 0; t(k, 5) = 0
       t(k, 6) = a*zp(k, 5); t(k, 7) = a*zp(k, 6)
       t(k, 8) = 0; t(k, 9) = 0
       t(k, 10) = b*zp(k, 3); t(k, 11) = b*zp(k, 4)
    end do

    do l = 1, sp%lmax
       if (opt%half /= 0 .and. .not. sp%electron) then
          call gradz(gz, n, nblock, md%kz, l, opt%half, zp)
          call gradz(gz, n, nblock, md%kz, -l, opt%half, zm)
       else
          if (g1 /= 0) call set_broadening(n, md, l, g1, fs, s1, fsi)
          call zfunctions(n, md, sp, ip, l, opt%omega, sp%nu(ip), fs, s1, fsi, zp)
          if (g1 /= 0) call set_broadening(n, md, -l, g1, fs, s1, fsi)
          call zfunctions(n, md, sp, ip, -l, opt%omega, sp%nu(ip), fs, s1, fsi, zm)
       end if
       !$omp simd private(a, b, bc, p0r, p0i, m0r, m0i, p1r, p1i, m1r, m1i, p2r, p2i)
       do k = 1, n
          a = f(k, l+1); b = a - 0.5_r8*(f(k, l) + f(k, l+2)); bc = 0.5_r8*(f(k, l) - f(k, l+2))
          p0r = zp(k, 1) + zm(k, 1); p0i = zp(k, 2) + zm(k, 2)
          m0r = zp(k, 1) - zm(k, 1); m0i = zp(k, 2) - zm(k, 2)
          p1r = zp(k, 3) + zm(k, 3); p1i = zp(k, 4) + zm(k, 4)
          m1r = zp(k, 3) - zm(k, 3); m1i = zp(k, 4) - zm(k, 4)
          p2r = zp(k, 5) + zm(k, 5); p2i = zp(k, 6) + zm(k, 6)
          t(k, 0) = t(k, 0) + b*p0r; t(k, 1) = t(k, 1) + b*p0i
          t(k, 2) = t(k, 2) + l*bc*p0r; t(k, 3) = t(k, 3) + l*bc*p0i
          t(k, 4) = t(k, 4) + l*b*m0r; t(k, 5) = t(k, 5) + l*b*m0i
          t(k, 6) = t(k, 6) + a*p2r; t(k, 7) = t(k, 7) + a*p2i
          t(k, 8) = t(k, 8) + bc*m1r; t(k, 9) = t(k, 9) + bc*m1i
          t(k, 10) = t(k, 10) + b*p1r; t(k, 11) = t(k, 11) + b*p1i
       end do
    end do

    ! factors -i eps0 omgp2/(alpha k_par) (rho**2, 1, -i, 2, rho, -i rho)
    c = eps0*sp%omgp2(ip)/sp%alpha(ip)
    d = opt%delta0*eps0*opt%omega/opt%k0**2                  ! artificial absorption
    if (sp%electron .and. opt%damping /= 0) then
       !$omp simd private(kr, step)
       do k = 1, n
          kr = (md%kp(k)/opt%xk_cutoff)**2
          kr = kr*kr; kr = kr*kr; kr = kr*kr
          step = 1 + opt%damping*kr/(1 + kr)
          s(k, 6) = s(k, 6) + (2*c*md%ki(k)*t(k, 7) + d*md%kp(k)**2)*step
          s(k, 7) = s(k, 7) - 2*c*md%ki(k)*t(k, 6)*step
       end do
    else
       !$omp simd
       do k = 1, n
          s(k, 6) = s(k, 6) + 2*c*md%ki(k)*t(k, 7) + d*md%kp(k)**2
          s(k, 7) = s(k, 7) - 2*c*md%ki(k)*t(k, 6)
       end do
    end if
    !$omp simd private(a)
    do k = 1, n
       a = c*md%ki(k)
       s(k, 0) = s(k, 0) + a*rho**2*t(k, 1); s(k, 1) = s(k, 1) - a*rho**2*t(k, 0)
       s(k, 2) = s(k, 2) + a*t(k, 3) + d*md%kp(k)**2; s(k, 3) = s(k, 3) - a*t(k, 2)
       s(k, 4) = s(k, 4) - a*t(k, 4); s(k, 5) = s(k, 5) - a*t(k, 5)
       s(k, 8) = s(k, 8) + a*rho*t(k, 9); s(k, 9) = s(k, 9) - a*rho*t(k, 8)
       s(k, 10) = s(k, 10) - a*rho*t(k, 10); s(k, 11) = s(k, 11) - a*rho*t(k, 11)
    end do
  end subroutine species_sums

  ! Density fluctuation of a species: the sum over modes of v(:, 1:3).E, where E has the
  ! components (alpha, beta, b). v(:, 1:6): real and imaginary parts.
  subroutine density_sums(n, md, g, opt, sp, tab, ip, v)
    integer, intent(in) :: n, ip
    type(modes_t), intent(in) :: md
    type(geometry_t), intent(in) :: g
    type(options_t), intent(in) :: opt
    type(species_t), intent(in) :: sp
    type(ztable_t), intent(in) :: tab
    real(r8), intent(out) :: v(nblock, 6)
    real(r8) :: f(nblock, sp%b%nf), t(nblock, 6), zp(nblock, 6), zm(nblock, 6)
    real(r8), dimension(nblock) :: x, y, fs, s1, fsi
    real(r8) :: g1, a, b
    complex(r8) :: c, zeta, tx, ty, tz
    integer :: k, l

    x(1:n) = md%kp(1:n)*abs(sp%alpha(ip)/sp%omgc(ip))
    call bessel_functions(sp%b, n, x, sp%b%nf, f)
    g1 = -sp%omgc(ip)/(2*sp%alpha(ip))*g%gradb
    if (sp%electron .or. .not. opt%broaden) g1 = 0
    do l = 0, sp%lmax
       if (l == 0 .or. g1 /= 0) call set_broadening(n, md, l, g1, fs, s1, fsi)
       call zfunctions(n, md, sp, ip, l, opt%omega, sp%nu_density(ip), fs, s1, fsi, zp)
       if (l == 0) then
          if (sp%use_table) then
             x(1:n) = md%kz(1:n)*sp%alpha(ip)/opt%omega
             y(1:n) = md%dk(1:n)*(sp%alpha(ip)/opt%omega)**2
             call lookup(tab, n, x, y, zp)
          end if
          do k = 1, n
             t(k, 1) = 0; t(k, 2) = 0
             b = f(k, 1) - f(k, 2)
             t(k, 3) = -b*zp(k, 1); t(k, 4) = -b*zp(k, 2)
             t(k, 5) = f(k, 1)*zp(k, 3); t(k, 6) = f(k, 1)*zp(k, 4)
          end do
       else
          if (g1 /= 0) call set_broadening(n, md, -l, g1, fs, s1, fsi)
          call zfunctions(n, md, sp, ip, -l, opt%omega, sp%nu_density(ip), fs, s1, fsi, zm)
          do k = 1, n
             a = 0.5_r8*(f(k, l) - f(k, l+2)); b = f(k, l+1) - 0.5_r8*(f(k, l) + f(k, l+2))
             t(k, 1) = t(k, 1) + a*(zp(k, 1) - zm(k, 1)); t(k, 2) = t(k, 2) + a*(zp(k, 2) - zm(k, 2))
             t(k, 3) = t(k, 3) - b*(zp(k, 1) + zm(k, 1)); t(k, 4) = t(k, 4) - b*(zp(k, 2) + zm(k, 2))
             t(k, 5) = t(k, 5) + f(k, l+1)*(zp(k, 3) + zm(k, 3))
             t(k, 6) = t(k, 6) + f(k, l+1)*(zp(k, 4) + zm(k, 4))
          end do
       end if
    end do
    do k = 1, n
       zeta = opt%omega*cmplx(1._r8, sp%nu_density(ip), r8)*md%ki(k)/sp%alpha(ip)
       c = -(0._r8, 1._r8)*eps0/sp%q*sp%omgp2(ip)/opt%omega**2*zeta
       a = md%kp(k)*opt%omega/sp%omgc(ip)
       tx = c*a*cmplx(t(k, 1), t(k, 2), r8)
       ty = c*a*(0._r8, 1._r8)*cmplx(t(k, 3), t(k, 4), r8)
       tz = c*2*md%kz(k)*zeta*cmplx(t(k, 5), t(k, 6), r8)
       v(k, 1) = real(tx); v(k, 2) = aimag(tx)
       v(k, 3) = real(ty); v(k, 4) = aimag(ty)
       v(k, 5) = real(tz); v(k, 6) = aimag(tz)
    end do
  end subroutine density_sums

  ! sigma (real, imaginary part) from s0 ... s5, plus sg. Order: xx, xy, xz, yx, yy, yz, zx, zy, zz
  subroutine full_sigma(n, md, s, has_sg, sg, t)
    integer, intent(in) :: n
    type(modes_t), intent(in) :: md
    real(r8), intent(in) :: s(nblock, 0:11), sg(nblock, 18)
    logical, intent(in) :: has_sg
    real(r8), intent(out) :: t(nblock, 18)
    real(r8) :: a, b
    integer :: k, p
    do p = 0, 1
       !$omp simd private(a, b)
       do k = 1, n
          a = md%ka(k); b = md%kb(k)
          t(k, 1+p) = s(k, 2+p) + s(k, p)*b*b
          t(k, 3+p) = s(k, 4+p) - s(k, p)*a*b
          t(k, 5+p) = s(k, 8+p)*a + s(k, 10+p)*b
          t(k, 7+p) = -s(k, 4+p) - s(k, p)*a*b
          t(k, 9+p) = s(k, 2+p) + s(k, p)*a*a
          t(k, 11+p) = s(k, 8+p)*b - s(k, 10+p)*a
          t(k, 13+p) = s(k, 8+p)*a - s(k, 10+p)*b
          t(k, 15+p) = s(k, 8+p)*b + s(k, 10+p)*a
          t(k, 17+p) = s(k, 6+p)
       end do
    end do
    if (has_sg) t(1:n, :) = t(1:n, :) + sg(1:n, :)
  end subroutine full_sigma

  ! Wave equation in Fourier space: d(k, c, x) is the coefficient of E_c (c: alpha, beta, b)
  ! in the equation for direction x (x, y, phi),
  !   d = sum_r K(r, c) u(r, x) + polynomial cc in kx, ky,   K = i sigma/(eps0 omega)
  ! (the unit tensor in the dielectric tensor is part of cc)
  subroutine dispersion_block(n, md, kx, ky, s, has_sg, sg, omega, u, cc, ld, dr, di)
    integer, intent(in) :: n, ld
    type(modes_t), intent(in) :: md
    real(r8), intent(in) :: kx(n), ky(n), s(nblock, 0:11), sg(nblock, 18), omega, u(3, 3)
    logical, intent(in) :: has_sg
    complex(r8), intent(in) :: cc(6, 3, 3)
    real(r8), intent(inout), dimension(ld, 3, 3) :: dr, di
    real(r8) :: t(nblock, 2, 3, 3), v(3), cr(6), ci(6), k2, l2, kl
    integer :: k, c, x
    call full_sigma(n, md, s, has_sg, sg, t)                 ! t(:, :, c, r)
    do x = 1, 3
       v = u(:, x)/(eps0*omega)
       do c = 1, 3
          cr = real(cc(:, c, x)); ci = aimag(cc(:, c, x))
          !$omp simd private(k2, l2, kl)
          do k = 1, n
             k2 = kx(k)*kx(k); l2 = ky(k)*ky(k); kl = kx(k)*ky(k)
             dr(k, c, x) = -(t(k, 2, c, 1)*v(1) + t(k, 2, c, 2)*v(2) + t(k, 2, c, 3)*v(3)) &
                  + cr(1) + cr(2)*kx(k) + cr(3)*ky(k) + cr(4)*k2 + cr(5)*l2 + cr(6)*kl
             di(k, c, x) = t(k, 1, c, 1)*v(1) + t(k, 1, c, 2)*v(2) + t(k, 1, c, 3)*v(3) &
                  + ci(1) + ci(2)*kx(k) + ci(3)*ky(k) + ci(4)*k2 + ci(5)*l2 + ci(6)*kl
          end do
       end do
    end do
  end subroutine dispersion_block

  ! Add the current of these modes to cur (real and imaginary part of the alpha, beta, b
  ! components). e: field amplitudes times exp(i k.r)
  subroutine current_block(n, md, s, has_sg, sg, e, cur)
    integer, intent(in) :: n
    type(modes_t), intent(in) :: md
    real(r8), intent(in) :: s(nblock, 0:11), sg(nblock, 18), e(nblock, 2, 3)
    logical, intent(in) :: has_sg
    real(r8), intent(inout) :: cur(2, 3)
    real(r8) :: t(nblock, 2, 3, 3), a, b
    integer :: k, c, r
    call full_sigma(n, md, s, has_sg, sg, t)
    do r = 1, 3
       do c = 1, 3
          a = 0; b = 0
          !$omp simd reduction(+: a, b)
          do k = 1, n
             a = a + t(k, 1, c, r)*e(k, 1, c) - t(k, 2, c, r)*e(k, 2, c)
             b = b + t(k, 1, c, r)*e(k, 2, c) + t(k, 2, c, r)*e(k, 1, c)
          end do
          cur(1, r) = cur(1, r) + a; cur(2, r) = cur(2, r) + b
       end do
    end do
  end subroutine current_block

end module sigma_kernel
