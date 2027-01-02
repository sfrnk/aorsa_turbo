! Conductivity of one species with a distribution from CQL3D at one grid point, for many
! Fourier modes.
!
! The same formulas as sigmad_cql3d and getnonmaxsigma_aorsa_newi, which it replaced (see the code
! before 24fd1f6). For harmonic l and k = |k_perp|, integrals over u_perp
!
!   P11_l = 1/2 sum g u_perp**2 J_l**2,  P33_l = sum g J_l**2,  P31 = sqrt(1/2) sum g u_perp u_par J_0 J_1
!
! as functions of u_par, with g = df/du_perp - n_par (u_par df/du_perp - u_perp df/du_par),
! are tabulated for each grid point on a mesh in k (dist_point: matrix products), then
! interpolated to each mode. The integral over u_par with its resonance is a sum of weights
! times these functions. The weights depend only on the resonant u_par = (1 - l wc/w)/n_par.
!
! The points of the u_par mesh are stored as 1, 3, 5, ... and then 2, 4, 6, ..., because the
! rule for the integrals (parabolas through three points) treats the two groups differently.
!
! Compiled with -ffast-math; thread safe.

module dist_kernel

  use sigma_kernel, only: r8, nblock, options_t, modes_t, broadened_kz

  implicit none
  private
  public :: dist_t, dist_point_t, dist_can_do, dist_point, dist_sums

  ! distribution of one species on the midplane
  type dist_t
     integer :: nuper = 0, nupar = 0, npsi = 0, nkperp = 0, lmax = 0
     logical :: electron = .false.
     real(r8) :: xm, q, vc, dk
     real(r8), allocatable :: uper(:), upar(:), rhoa(:)
     real(r8), allocatable, dimension(:, :, :) :: fper, fpar ! df/du_perp, df/du_par (u_perp, u_par, rho)
     ! at all grid points: rho, density, midplane B over local B, cyclotron frequency
     real(r8), allocatable, dimension(:) :: rho, xn, bratio, omgc
  end type dist_t

  ! tables for one grid point
  type dist_point_t
     integer :: nodd, nj                                     ! u_par mesh: padded length of the odd points, of all
     real(r8) :: wcw, npar, vn, g33, fac                     ! wc/w; n_par = npar k_par; vperp_norm = vn/k_perp
     real(r8), allocatable :: u(:), t(:, :, :)               ! u_par; functions (u_par, P11/P33/P31, node in k)
  end type dist_point_t

  real(r8), parameter :: eps0 = 8.85e-12_r8, clight = 2.99792458e8_r8, pi = 3.141592653597932384_r8
  real(r8), parameter :: mpc2 = 938271998.38_r8, eovermh = 9.58084e7_r8, wp2fact = 1.745915_r8
  real(r8), parameter :: roothalf = 0.707106781_r8           ! as in wrotate_aorsa

contains

  ! The rules here are for a uniform mesh with an odd number of points
  logical function dist_can_do(nupar, nkperp, upar)
    integer, intent(in) :: nupar, nkperp
    real(r8), intent(in) :: upar(nupar)
    real(r8) :: h
    h = upar(2) - upar(1)
    dist_can_do = nkperp > 0 .and. mod(nupar, 2) == 1 .and. nupar >= 5
    if (dist_can_do) dist_can_do = all(abs(upar(2:) - upar(:nupar-1) - h) <= 1e-7_r8*(upar(2:) - upar(:nupar-1)))
  end function dist_can_do

  ! Place of point j of the u_par mesh in the order used here
  pure integer function place(j, nodd)
    integer, intent(in) :: j, nodd
    place = merge((j + 1)/2, nodd + j/2, mod(j, 2) == 1)
  end function place

  ! Tables for grid point ip and k_perp up to kpmax. kphi: k_phi, which replaces k_par in g
  subroutine dist_point(d, ip, omega, kphi, kpmax, w)
    type(dist_t), intent(in) :: d
    integer, intent(in) :: ip
    real(r8), intent(in) :: omega, kphi, kpmax
    type(dist_point_t), intent(inout) :: w
    real(r8), dimension(d%nuper, d%nupar) :: fper, fpar
    real(r8), allocatable :: g(:, :), jl(:, :), r(:, :)
    real(r8) :: aspec, zspec, enorm, mut0, npar0, du, dfac, kp, s, h, xfac
    integer :: j, k, l, n, m, nf, nodes, lm, nu

    lm = d%lmax
    w%nodd = 4*(((d%nupar + 1)/2 + 3)/4)
    w%nj = w%nodd + 4*((d%nupar/2 + 3)/4)
    nf = 2*lm + 4                                            ! P11_0 ... P11_lm+1, P33_0 ... P33_lm, P31
    nodes = int(kpmax/d%dk + 0.5_r8) + 2
    if (allocated(w%t)) then
       if (size(w%t, 1) /= w%nj .or. size(w%t, 2) /= nf .or. ubound(w%t, 3) < nodes) deallocate(w%t, w%u)
    end if
    if (.not. allocated(w%t)) allocate(w%t(w%nj, nf, -2:nodes), w%u(w%nj))
    nu = d%nuper - 1                                         ! without u_perp = 0, where all integrands are zero
    allocate(g(w%nj, nu), jl(nu, 0:lm+1), r(nu, nf))

    aspec = d%xm/1.67e-27_r8
    zspec = d%q/1.6e-19_r8
    enorm = 0.5_r8*d%xm*d%vc**2/1.6e-19_r8
    mut0 = 0.5_r8*mpc2*aspec/enorm
    w%wcw = d%omgc(ip)*(d%xm/d%q)*zspec*eovermh/aspec/omega
    w%npar = clight/omega/sqrt(mut0)
    w%vn = sqrt(mut0)*abs(w%wcw)*omega/clight
    w%fac = omega*eps0*2*pi*d%xn(ip)*zspec**2*wp2fact/aspec/omega**2

    call local_distribution(d, d%rho(ip), min(1._r8, d%bratio(ip)), fper, fpar)

    ! g33 = integral of u_par (u_perp df/du_par - u_par df/du_perp), by Simpson's rule
    du = (d%uper(d%nuper) - d%uper(1))/(d%nuper - 1)
    h = (d%upar(d%nupar) - d%upar(1))/(d%nupar - 1)
    npar0 = kphi*w%npar
    g = 0; w%u = 0
    w%g33 = 0
    do j = 1, d%nupar
       m = place(j, w%nodd)
       w%u(m) = d%upar(j)
       s = 0
       do k = 2, d%nuper
          dfac = d%uper(k)*fpar(k, j) - d%upar(j)*fper(k, j)
          if (k < d%nuper) s = s + d%upar(j)*dfac
          g(m, k-1) = (fper(k, j) + npar0*dfac)*du
       end do
       s = s + 0.5_r8*d%upar(j)*dfac
       w%g33 = w%g33 + s*merge(1, merge(4, 2, mod(j, 2) == 0), j == 1 .or. j == d%nupar)
    end do
    w%g33 = w%g33*h/3*du

    ! table: matrix product of g and the Bessel functions
    xfac = clight/sqrt(mut0)/(w%wcw*omega)                   ! k_perp v_perp/omega_c = xfac k_perp u_perp
    do n = 0, nodes
       kp = n*d%dk
       if (kp < 1e-10_r8) kp = 1e-8_r8
       call bessel(nu, lm + 1, abs(kp*xfac), d%uper(2), jl)
       !$omp simd
       do k = 1, nu
          r(k, nf) = sqrt(0.5_r8)*d%uper(k+1)*jl(k, 0)*jl(k, 1)
       end do
       do l = 0, lm + 1
          !$omp simd
          do k = 1, nu
             r(k, l+1) = 0.5_r8*d%uper(k+1)**2*jl(k, l)**2
          end do
          if (l > lm) cycle
          !$omp simd
          do k = 1, nu
             r(k, lm+3+l) = jl(k, l)**2
          end do
       end do
       call product(w%nj, nu, nf, g, r, w%t(1, 1, n))
       !$omp simd
       do j = 1, w%nj
          w%t(j, nf, n) = w%t(j, nf, n)*w%u(j)
       end do
    end do
    do n = 1, 2                                              ! P31 is odd in k_perp
       w%t(:, :, -n) = w%t(:, :, n)
       w%t(:, nf, -n) = -w%t(:, nf, n)
    end do
  end subroutine dist_point

  ! t = g r. nj and nf are multiples of 4 and 2. In blocks of 8 x 4 sums, which stay in registers.
  subroutine product(nj, nu, nf, g, r, t)
    integer, intent(in) :: nj, nu, nf
    real(r8), intent(in) :: g(nj, nu), r(nu, nf)
    real(r8), intent(out) :: t(nj, nf)
    real(r8), dimension(8) :: a, b, c, d
    integer :: f, k, j, i
    do f = 1, nf - 3, 4
       do j = 0, nj - 8, 8
          a = 0; b = 0; c = 0; d = 0
          do k = 1, nu
             !$omp simd
             do i = 1, 8
                a(i) = a(i) + g(j+i, k)*r(k, f)
                b(i) = b(i) + g(j+i, k)*r(k, f+1)
                c(i) = c(i) + g(j+i, k)*r(k, f+2)
                d(i) = d(i) + g(j+i, k)*r(k, f+3)
             end do
          end do
          t(j+1:j+8, f) = a; t(j+1:j+8, f+1) = b; t(j+1:j+8, f+2) = c; t(j+1:j+8, f+3) = d
       end do
    end do
    if (mod(nf, 4) == 2) then
       f = nf - 1
       do j = 0, nj - 8, 8
          a = 0; b = 0
          do k = 1, nu
             !$omp simd
             do i = 1, 8
                a(i) = a(i) + g(j+i, k)*r(k, f)
                b(i) = b(i) + g(j+i, k)*r(k, f+1)
             end do
          end do
          t(j+1:j+8, f) = a; t(j+1:j+8, f+1) = b
       end do
    end if
    if (mod(nj, 8) == 0) return
    j = nj - 4
    do f = 1, nf
       a(1:4) = 0
       do k = 1, nu
          !$omp simd
          do i = 1, 4
             a(i) = a(i) + g(j+i, k)*r(k, f)
          end do
       end do
       t(j+1:nj, f) = a(1:4)
    end do
  end subroutine product

  ! Distribution at rho, mapped from the midplane to where B is larger by 1/bratio
  subroutine local_distribution(d, rho, bratio, fper, fpar)
    type(dist_t), intent(in) :: d
    real(r8), intent(in) :: rho, bratio
    real(r8), intent(out), dimension(d%nuper, d%nupar) :: fper, fpar
    real(r8), dimension(d%nuper*d%nupar) :: f0per, f0par
    real(r8) :: c
    integer :: i, k, j, m
    i = 1
    do k = 1, d%npsi - 1
       if (rho >= d%rhoa(k) .and. rho < d%rhoa(k+1)) i = k
    end do
    if (rho >= d%rhoa(d%npsi)) i = d%npsi
    if (i < d%npsi) then
       c = (rho - d%rhoa(i))/(d%rhoa(i+1) - d%rhoa(i))
    else
       c = 0
    end if
    m = min(i + 1, d%npsi)
    call between(size(f0per), c, d%fper(1, 1, i), d%fper(1, 1, m), f0per)
    call between(size(f0par), c, d%fpar(1, 1, i), d%fpar(1, 1, m), f0par)

    do j = 1, d%nupar
       call map(d%nuper, d%nupar, d%uper, d%upar, j, bratio, f0per, f0par, fper(1, j), fpar(1, j))
    end do
  end subroutine local_distribution

  ! Derivatives at u_par(j) from those on the midplane, by bilinear interpolation. (sic) With
  ! df/du_perp = sqrt(bratio) df0/du_perp0 + ..., and zero outside of the mesh in u_par.
  ! The first point, u_perp = 0, is not needed.
  subroutine map(nu, np, uper, upar, j, bratio, f0per, f0par, fper, fpar)
    integer, intent(in) :: nu, np, j
    real(r8), intent(in) :: uper(nu), upar(np), bratio, f0per(nu*np), f0par(nu*np)
    real(r8), intent(out) :: fper(nu), fpar(nu)
    real(r8), dimension(nu) :: v0, ze, et, a, b
    integer :: m(nu)
    real(r8) :: rper, rpar, sb, sgn, x, y, up, q00, q01, q10, q11
    integer :: k, k0, j0
    rper = (nu - 1)/uper(nu)
    rpar = (np - 1)/(2*upar(np))
    sb = sqrt(bratio)
    sgn = sign(1._r8, upar(j))
    up = upar(j)
    !$omp simd private(x, y, k0, j0)
    do k = 2, nu
       x = uper(k)**2*(1 - bratio) + up**2
       v0(k) = sgn*sqrt(merge(x, 1e-6_r8, x > 0))
       x = (uper(k)*sb - uper(1))*rper
       y = (v0(k) - upar(1))*rpar
       k0 = min(int(x), nu - 2)
       j0 = max(0, min(int(y), np - 2))
       ze(k) = x - k0
       et(k) = y - j0
       m(k) = 1 + k0 + nu*j0
    end do
    !$omp simd private(q00, q01, q10, q11)
    do k = 2, nu
       q00 = (1 - ze(k))*(1 - et(k)); q01 = (1 - ze(k))*et(k); q10 = ze(k)*(1 - et(k)); q11 = ze(k)*et(k)
       a(k) = q00*f0per(m(k)) + q10*f0per(m(k)+1) + q01*f0per(m(k)+nu) + q11*f0per(m(k)+nu+1)
       b(k) = q00*f0par(m(k)) + q10*f0par(m(k)+1) + q01*f0par(m(k)+nu) + q11*f0par(m(k)+nu+1)
    end do
    !$omp simd private(x)
    do k = 2, nu
       x = merge(1._r8, 0._r8, v0(k) >= upar(1) .and. v0(k) <= upar(np))
       fpar(k) = x*b(k)*up/v0(k)
       fper(k) = x*(a(k)*sb + b(k)*uper(k)/v0(k)*(1 - bratio))
    end do
  end subroutine map

  subroutine between(n, c, a, b, f)
    integer, intent(in) :: n
    real(r8), intent(in) :: c, a(n), b(n)
    real(r8), intent(out) :: f(n)
    integer :: k
    !$omp simd
    do k = 1, n
       f(k) = a(k) + (b(k) - a(k))*c
    end do
  end subroutine between

  ! J_l(c u), l = 0 ... lm, as in bessj of mets2aorsa.f90: where x >= l the approximations of
  ! bessj0 and bessj1 (good to 1e-8) and the recurrence upwards, otherwise exact.
  ! (sic) Without the sign of J_1, J_3 ... for negative charges. u: in ascending order
  subroutine bessel(nu, lm, c, u, jl)
    integer, intent(in) :: nu, lm
    real(r8), intent(in) :: c, u(nu)
    real(r8), intent(out) :: jl(nu, 0:lm)
    real(r8), dimension(nu) :: x, z, f0, f1, f2, b0, b1
    real(r8) :: fac, y, a, t, zi, p, q, s, cd, sd
    integer :: k, l, m, n1, n8
    n1 = min(nu, 4*((count(c*u < lm) + 3)/4))                ! some x < lm
    n8 = 4*(count(c*u < 8)/4) + 1                            ! x >= 8 from here on, and maybe a few before
    ! J_l = (x/2)**l/l! f_l, f_l = sum over m of (-x**2/4)**m l!/(m! (l+m)!)
    !$omp simd
    do k = 1, nu
       x(k) = c*u(k)
       z(k) = min(x(k), real(lm, r8))
       f0(k) = 1; f1(k) = 1
    end do
    do m = 11 + lm, 1, -1                                    ! f1 = f_lm, f2 = f_lm+1
       !$omp simd
       do k = 1, n1
          f1(k) = 1 - 0.25_r8*z(k)**2/(m*(lm + m))*f1(k)
          f0(k) = 1 - 0.25_r8*z(k)**2/(m*(lm + 1 + m))*f0(k)
       end do
    end do
    f2 = f0
    do l = lm, 0, -1
       !$omp simd private(t)
       do k = 1, n1
          jl(k, l) = f1(k)
          t = f1(k) - 0.25_r8*z(k)**2/(max(l, 1)*(l + 1))*f2(k)
          f2(k) = f1(k)
          f1(k) = t
       end do
    end do
    f0 = 1
    do l = 1, lm
       fac = 0.5_r8/l
       !$omp simd
       do k = 1, n1
          f0(k) = f0(k)*x(k)*fac
          jl(k, l) = jl(k, l)*f0(k)
       end do
    end do

    !$omp simd private(y, a)
    do k = 1, min(nu, n8 + 3)
       y = x(k)*x(k)
       a = (57568490574.0_r8 + y*(-13362590354.0_r8 + y*(651619640.7_r8 + y*(-11214424.18_r8 &
            + y*(77392.33017_r8 + y*(-184.9052456_r8)))))) &
            /(57568490411.0_r8 + y*(1029532985.0_r8 + y*(9494680.718_r8 + y*(59272.64853_r8 &
            + y*(267.8532712_r8 + y)))))
       b0(k) = a
       a = x(k)*(72362614232.0_r8 + y*(-7895059235.0_r8 + y*(242396853.1_r8 + y*(-2972611.439_r8 &
            + y*(15704.48260_r8 + y*(-30.16036606_r8)))))) &
            /(144725228442.0_r8 + y*(2300535178.0_r8 + y*(18583304.74_r8 + y*(99447.43394_r8 &
            + y*(376.9991397_r8 + y)))))
       b1(k) = a
    end do
    if (n8 <= nu) then
       ! cos and sin in separate loops: together they are not vectorized
       !$omp simd
       do k = n8, nu
          z(k) = max(x(k), 8._r8)
          f0(k) = cos(z(k) - 0.785398164_r8)
       end do
       !$omp simd
       do k = n8, nu
          f1(k) = sin(z(k) - 0.785398164_r8)
       end do
       cd = cos(2.356194491_r8 - 0.785398164_r8)
       sd = sin(2.356194491_r8 - 0.785398164_r8)
       !$omp simd private(y, zi, p, q, s, t)
       do k = n8, nu
          zi = 8/z(k)
          y = zi*zi
          s = sqrt(0.636619772_r8/z(k))
          p = 1 + y*(-0.1098628627e-2_r8 + y*(0.2734510407e-4_r8 + y*(-0.2073370639e-5_r8 + y*0.2093887211e-6_r8)))
          q = -0.1562499995e-1_r8 + y*(0.1430488765e-3_r8 + y*(-0.6911147651e-5_r8 &
               + y*(0.7621095161e-6_r8 + y*(-0.934945152e-7_r8))))
          b0(k) = merge(s*(f0(k)*p - zi*f1(k)*q), b0(k), x(k) >= 8)
          p = 1 + y*(0.183105e-2_r8 + y*(-0.3516396496e-4_r8 + y*(0.2457520174e-5_r8 + y*(-0.240337019e-6_r8))))
          q = 0.04687499995_r8 + y*(-0.2002690873e-3_r8 + y*(0.8449199096e-5_r8 &
               + y*(-0.88228987e-6_r8 + y*0.105787412e-6_r8)))
          t = f0(k)*cd + f1(k)*sd                            ! cos and sin(z - 2.356194491)
          b1(k) = merge(s*(t*p - zi*(f1(k)*cd - f0(k)*sd)*q), b1(k), x(k) >= 8)
       end do
    end if
    f2 = 1/max(x, 1e-30_r8)
    do l = 0, lm
       !$omp simd private(t)
       do k = 1, nu
          jl(k, l) = merge(b0(k), jl(k, l), x(k) >= l .and. x(k) > 0)
          t = 2*(l + 1)*b1(k)*f2(k) - b0(k)
          b0(k) = b1(k)
          b1(k) = merge(t, 0._r8, x(k) >= l + 1)             ! not used further where x < l + 1
       end do
    end do
  end subroutine bessel

  ! Adds to s0 ... s5 (see sigma_kernel). g1: -omgc/(2 alpha) grad_par(B)/B, for the broadening
  subroutine dist_sums(n, md, opt, d, w, g1, s)
    integer, intent(in) :: n
    type(modes_t), intent(in) :: md
    type(options_t), intent(in) :: opt
    type(dist_t), intent(in) :: d
    type(dist_point_t), intent(in) :: w
    real(r8), intent(in) :: g1
    real(r8), intent(inout) :: s(nblock, 0:11)
    real(r8) :: kz(nblock, -d%lmax:d%lmax)                   ! effective k_par of each harmonic
    real(r8) :: c(w%nj, 2*d%lmax + 4), wp(w%nj), wm(w%nj), u2(w%nj)
    real(r8) :: e(w%nj, 0:d%lmax)                            ! sqrt(1/2) u_perp u_par J_l J_l+1
    real(r8) :: qp(3), qm(3), x, p, a1, a2, a3, a4, a5, vn, vn2, f, r2, dd, kr, step
    real(r8), dimension(2) :: s1, s2, s21, s3, s4, s5
    real(r8) :: y1, y2, y3, y4, y5, y6
    integer :: k, l, j, i, m, nj, nf, lm, jp(3), jm(3)
    nj = w%nj; lm = d%lmax; nf = 2*lm + 4
    dd = opt%delta0*eps0*opt%omega/opt%k0**2
    r2 = roothalf**2
    u2 = w%u(1:nj)**2
    do l = -lm, lm
       call broadened_kz(n, md, l, g1, kz(1, l))
    end do
    do k = 1, n
       ! interpolation in k_perp, fourth order
       x = md%kp(k)/d%dk
       m = int(x + 0.5_r8)
       p = x - m
       a1 = (p*p - 1)*p*(p - 2)/24
       a2 = -(p - 1)*p*(p*p - 4)/6
       a3 = (p*p - 1)*(p*p - 4)/4
       a4 = -(p + 1)*p*(p*p - 4)/6
       a5 = (p*p - 1)*p*(p + 2)/24
       call interpolate(nj*nf, a1, a2, a3, a4, a5, w%t(1, 1, m-2), w%t(1, 1, m-1), w%t(1, 1, m), &
            w%t(1, 1, m+1), w%t(1, 1, m+2), c)
       vn = w%vn/md%kp(k)
       vn2 = vn*vn

       ! l = 0
       call weights(d, w, w%npar*kz(k, 0), 0._r8, wp, jp, qp)
       y1 = 0; y2 = 0; y3 = 0
       !$omp simd reduction(+: y1, y2, y3)
       do j = 1, nj
          y1 = y1 + wp(j)*c(j, 2)
          y2 = y2 + wp(j)*c(j, nf)
          y3 = y3 + wp(j)*u2(j)*c(j, lm+3)
       end do
       s1 = 0; s2 = 0; s4 = 0
       s21 = [-y1, -sum(qp*c(jp, 2))]
       s5 = [-2*y2, -2*sum(qp*c(jp, nf))]
       s3 = [y3, sum(qp*u2(jp)*c(jp, lm+3))]
       e(:, 0) = c(:, nf)

       do l = 1, lm
          call weights(d, w, w%npar*kz(k, l), l*w%wcw, wp, jp, qp)
          call weights(d, w, w%npar*kz(k, -l), -l*w%wcw, wm, jm, qm)
          f = vn2*l*l
          a1 = sqrt(0.5_r8)/(l*vn)
          y1 = 0; y2 = 0; y3 = 0; y4 = 0; y5 = 0; y6 = 0
          !$omp simd private(p, x) reduction(+: y1, y2, y3, y4, y5, y6)
          do j = 1, nj
             p = wp(j) + wm(j); x = wp(j) - wm(j)
             e(j, l) = w%u(j)*a1*(0.5_r8*(c(j, l+2) - c(j, l)) + f*c(j, lm+3+l))
             y1 = y1 + p*c(j, lm+3+l)
             y2 = y2 + p*(c(j, l+2) + c(j, l))
             y3 = y3 + p*u2(j)*c(j, lm+3+l)
             y4 = y4 + x*(c(j, l) - c(j, l+2))
             y5 = y5 + x*(e(j, l) + e(j, l-1))
             y6 = y6 + p*(e(j, l-1) - e(j, l))
          end do
          s1(1) = s1(1) + 2*f*y1
          s21(1) = s21(1) + f*y1 - 0.5_r8*y2
          s3(1) = s3(1) + y3
          s2(1) = s2(1) + y4
          s4(1) = s4(1) + y5
          s5(1) = s5(1) + y6
          do i = 1, 3
             j = jp(i); m = jm(i)
             y1 = qp(i)*c(j, lm+3+l) + qm(i)*c(m, lm+3+l)
             y2 = qp(i)*(c(j, l+2) + c(j, l)) + qm(i)*(c(m, l+2) + c(m, l))
             s1(2) = s1(2) + 2*f*y1
             s21(2) = s21(2) + f*y1 - 0.5_r8*y2
             s3(2) = s3(2) + qp(i)*u2(j)*c(j, lm+3+l) + qm(i)*u2(m)*c(m, lm+3+l)
             s2(2) = s2(2) + qp(i)*(c(j, l) - c(j, l+2)) - qm(i)*(c(m, l) - c(m, l+2))
             s4(2) = s4(2) + qp(i)*(e(j, l) + e(j, l-1)) - qm(i)*(e(m, l) + e(m, l-1))
             s5(2) = s5(2) + qp(i)*(e(j, l-1) - e(j, l)) + qm(i)*(e(m, l-1) - e(m, l))
          end do
       end do

       ! -i fac times the sums, rotated from circular to Cartesian components
       f = w%fac
       step = 1
       if (d%electron) then
          kr = (md%kp(k)/opt%xk_cutoff)**16
          step = 1 + opt%damping*kr/(1 + kr)
       end if
       s(k, 2) = s(k, 2) + f*r2*s1(2) + dd*md%kp(k)**2
       s(k, 3) = s(k, 3) - f*r2*s1(1)
       s(k, 4) = s(k, 4) + f*r2*s2(1)
       s(k, 5) = s(k, 5) + f*r2*s2(2)
       s(k, 6) = s(k, 6) + (f*s3(2) + dd*md%kp(k)**2)*step
       s(k, 7) = s(k, 7) - f*(s3(1) + w%g33)*step
       if (md%kp(k) > 0.01_r8) then
          s(k, 0) = s(k, 0) - 4*f*r2*s21(2)/md%kp(k)**2
          s(k, 1) = s(k, 1) + 4*f*r2*s21(1)/md%kp(k)**2
          s(k, 8) = s(k, 8) + f*roothalf*s4(2)/md%kp(k)
          s(k, 9) = s(k, 9) - f*roothalf*s4(1)/md%kp(k)
          s(k, 10) = s(k, 10) + f*roothalf*s5(1)/md%kp(k)
          s(k, 11) = s(k, 11) + f*roothalf*s5(2)/md%kp(k)
       end if
    end do
  end subroutine dist_sums

  subroutine interpolate(n, a1, a2, a3, a4, a5, t1, t2, t3, t4, t5, c)
    integer, intent(in) :: n
    real(r8), intent(in) :: a1, a2, a3, a4, a5
    real(r8), intent(in), dimension(n) :: t1, t2, t3, t4, t5
    real(r8), intent(out) :: c(n)
    integer :: j
    !$omp simd
    do j = 1, n
       c(j) = a1*t1(j) + a2*t2(j) + a3*t3(j) + a4*t4(j) + a5*t5(j)
    end do
  end subroutine interpolate

  ! Integral over u of f(u)/(1 - lwc - npar u) = sum of wt(j) f(j) + i sum of q(i) f(jq(i))
  subroutine weights(d, w, npar, lwc, wt, jq, q)
    type(dist_t), intent(in) :: d
    type(dist_point_t), intent(in) :: w
    real(r8), intent(in) :: npar, lwc
    real(r8), intent(out) :: wt(w%nj), q(3)
    integer, intent(out) :: jq(3)
    real(r8), dimension(w%nodd + 4) :: v1, v3
    real(r8) :: h, u0, hi, l2, d2, g, a, b, p, r
    integer :: j, np, i, no
    no = w%nodd; np = d%nupar/2                              ! np parabolas
    h = (d%upar(d%nupar) - d%upar(1))/(d%nupar - 1)
    jq = 1; q = 0
    if ((1 - lwc - npar*d%upar(d%nupar))*(1 - lwc - npar*d%upar(1)) > 0) then
       a = h/3
       !$omp simd
       do j = 1, no
          wt(j) = 2*a/(1 - lwc - npar*w%u(j))
       end do
       !$omp simd
       do j = no + 1, w%nj
          wt(j) = 4*a/(1 - lwc - npar*w%u(j))
       end do
       wt(1) = 0.5_r8*wt(1)
       wt(np+1) = 0.5_r8*wt(np+1)
       wt(np+2:no) = 0
       wt(no+np+1:) = 0
       return
    end if

    ! principal value: exact integrals of the parabolas over 1/(u - u0)
    r = -1/npar
    u0 = -(1 - lwc)*r
    hi = 1/h
    !$omp simd private(l2, d2, g, a, b)
    do j = 1, np
       l2 = log(abs((w%u(j+1) - u0)/(w%u(j) - u0)))
       d2 = w%u(no+j) - u0
       g = 2*h - d2*l2
       a = 0.5_r8*g*hi
       b = a*d2*hi
       v1(j) = r*(-a - b)
       v3(j) = r*(a - b)
       wt(no+j) = r*(l2 + 2*b)
    end do
    wt(no+np+1:) = 0
    wt(1) = v1(1)
    !$omp simd
    do j = 2, np
       wt(j) = v1(j) + v3(j-1)
    end do
    wt(np+1) = v3(np)
    wt(np+2:no) = 0

    ! residue: parabola through the nearest points
    if (u0 < d%upar(1) .or. u0 > d%upar(d%nupar)) return
    a = -pi*abs(r)
    i = int(1 + (u0 - d%upar(1))*hi)
    p = (u0 - d%upar(i))*hi
    if (i == d%nupar) then
       jq(1) = place(i, no); q(1) = a
    else if (i == 1) then
       jq(1:2) = [place(1, no), place(2, no)]; q(1:2) = [a*(1-p), a*p]
    else
       jq = [place(i-1, no), place(i, no), place(i+1, no)]
       q = a*[0.5_r8*p*(p-1), 1 - p*p, 0.5_r8*p*(p+1)]
    end if
  end subroutine weights

end module dist_kernel
