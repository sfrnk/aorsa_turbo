! Quasilinear coefficients and absorbed power at one grid point where B changes along the field
! line, for the symmetric operator with nzfun = 1 (doc/symmetric_operator.md, "wdot and the
! quasilinear coefficients with gradients").
!
! Without gradients a mode k is resonant at one v_par, pi delta(omega - l Omega - k v_par). Here
! this becomes half the integral of exp(i phase) over all times t, with the phase of
! gradient_z.f90: t > 0 is the half of the operator with sigma at the point of the current, and
! t < 0 that with sigma at the point of the field. In the units tau = alpha kap t, b = k/kap,
! x = v_par/alpha, p = v_perp/alpha, with s = sign(L'), c = W/(4 kap), d = (omega - L)/(alpha kap):
!
!   phase = d tau + s x tau**2 + 2/3 s c p**2 tau**3 - b sig,   sig = x tau + c p**2 tau**2
!
! So the sum over the modes is the field that the particle sees at the distance -sig/kap along the
! field line. It is calculated once on a mesh in sig, with an FFT. The integral over tau is then done
! for every velocity of the mesh, with interpolation in sig, and with no more times than the phase
! needs (from a table of times and weights, see times_t). Times with |tau| > 5 to 7 are left out as
! in gradient_z.f90: B is not linear that far away.
!
! Modes with |b| > bmax are so fast that the gradient does not matter. They have the sharp
! resonance. Both parts are averages over the linear elements of the mesh in u_par, so that the
! sum over the mesh with a distribution is the same as with the tables of gradient_z.f90.
!
! Compiled with -ffast-math and without SAVEd locals: called by many threads.

module ql_gradient

  use, intrinsic :: iso_fortran_env, only: r8 => real64, r4 => real32
  use ql_kernel
  use gradient_z, only: gradz_make
  use fft_mod, only: plan_t, fft_plan, fft

  implicit none
  private
  public :: grad_work_t, ql_point_gradient, ql_gradient_init

  real(r8), parameter :: pi = 3.141592653597932384_r8, sq2 = sqrt(2._r8)
  real(r8), parameter :: bmax = 7                            ! limit between both kinds of modes
  real(r8), parameter :: tau1 = 5, tau2 = 7                  ! end of the time integral
  real(r8), parameter :: step = 1.3_r8                       ! phase from node to node in sig and in b

  type time_work_t                                           ! interpolation at every time
     integer, allocatable :: k(:)
     real(r4), allocatable :: a(:, :)
  end type time_work_t

  type grad_work_t
     ! field along the orbit: (Re, Im of the part with J_l+1 and J_l-1, of that with J_l; sig; u_perp)
     real(r4), allocatable :: f(:, :, :)
     real(r8), allocatable :: g(:, :, :)                     ! modes collected on meshes: (b, 6, node)
     real(r8), allocatable :: acc(:, :, :)                   ! time integral (4, fine mesh in u_par, u_perp)
     type(time_work_t) :: tw
     real(r8), allocatable :: t(:, :, :)                     ! resonant sums (4, u_perp, u_par)
     type(plan_t) :: plan(0:30)
  end type grad_work_t

  ! Times and weights for the integral over tau, calculated once: the step is 2 pi/(1.4 rate) for a rate
  ! of the phase that grows from r0 at tau = 0 to r1 at tau2. times(i, j): r0 = r_min grow**i, r1 = r0 grow**j
  type times_t
     integer :: n = 0
     real(r4), allocatable, dimension(:) :: t, w, t2, t3     ! tau >= 0, weight, tau**2, tau**3
  end type times_t
  real(r8), parameter :: r_min = 8, grow = 1.15_r8, r_max = 2000
  integer, parameter :: nr0 = 32, nr1 = 24
  type(times_t) :: times(0:nr0, 0:nr1)

contains

  subroutine ql_gradient_init
    integer :: i, j
    if (times(0, 0)%n > 0) return
    do j = 0, nr1
       do i = 0, nr0
          if (r_min*grow**(i + j) < r_max) call make_times(r_min*grow**i, r_min*grow**(i + j), times(i, j))
       end do
    end do
  end subroutine ql_gradient_init

  subroutine make_times(r0, r1, a)
    real(r8), intent(in) :: r0, r1
    type(times_t), intent(out) :: a
    real(r8), parameter :: h = 2*pi/1.4_r8                   ! no aliasing
    real(r8) :: t, c, k1, k2, k3, k4
    integer :: n
    n = int(r1*tau2/h) + 2                                   ! at most
    allocate(a%t(n), a%w(n), a%t2(n), a%t3(n))
    t = 0
    do while (t < tau2)
       a%n = a%n + 1
       k1 = step_of(t)
       c = 1
       if (t > tau1) then
          c = (tau2 - t)/(tau2 - tau1)
          c = c*c*(3 - 2*c)
       end if
       a%t(a%n) = real(t, r4); a%w(a%n) = real(c*k1, r4)
       a%t2(a%n) = real(t**2, r4); a%t3(a%n) = real(t**3, r4)
       k2 = step_of(t + 0.5_r8*k1); k3 = step_of(t + 0.5_r8*k2); k4 = step_of(t + k3)
       t = t + (k1 + 2*k2 + 2*k3 + k4)/6                     ! Runge-Kutta
    end do
  contains
    pure real(r8) function step_of(t)
      real(r8), intent(in) :: t
      step_of = h/(r0 + (r1 - r0)*(smooth(t) - smooth(0._r8))/(smooth(tau2) - smooth(0._r8)))
    end function step_of
  end subroutine make_times

  ! |t|, but smooth at 0
  elemental real(r8) function smooth(t)
    real(r8), intent(in) :: t
    smooth = sqrt(t*t + 1)
  end function smooth

  ! b, c, e, f in w%q as the former ql_point, but c, e times u_par and f times u_par**2. The power
  ! wdot and the forces fx, fy are those of a Maxwellian with the tables of gradient_z.f90, in the
  ! units of wdot_all of ql_point. dlnb: b.grad(B)/B
  subroutine ql_point_gradient(md, sp, pt, w, gw, dlnb, fperp, wdot, fx, fy, nresonant)
    type(modes_t), intent(in) :: md
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(inout) :: w
    type(grad_work_t), intent(inout) :: gw
    real(r8), intent(in) :: dlnb, fperp(sp%nuper)
    real(r8), intent(out) :: wdot, fx, fy
    real(r8), intent(inout) :: nresonant
    real(r8), dimension(sp%nuper) :: v0r, v0i, v1r, v1i, s0r, s0i, s1r, s1i
    real(r8) :: cw(size(w%cw, 1), pt%nnode), field(md%nk, 6)
    real(r8) :: sgn(3), kmax, kap, nwcw, du, r
    integer :: l, nu, nn, nk, j
    logical :: first

    nu = sp%nuper; nn = pt%nnode; nk = md%nk
    du = (sp%upar(sp%nupar) - sp%upar(1))/(sp%nupar - 1)
    wdot = 0; fx = 0; fy = 0
    w%used = .true.; w%q = 0
    if (.not. allocated(gw%t)) allocate(gw%t(4, nu, sp%nupar))

    kmax = maxval(abs(w%kpar(1:nk)))*(1 + 1e-9_r8)
    call gradz_make(w%gz, sp%lmax, real(pt%omgrfc), aimag(pt%omgrfc)/real(pt%omgrfc), pt%omgc, pt%alpha, dlnb, kmax)
    w%gradient = .true.

    call start_harmonics(nk, -sp%lmax, w)
    do l = -sp%lmax, sp%lmax
       first = l == -sp%lmax
       sgn = [bessel_sign(l + 1, pt%sgnz), bessel_sign(l - 1, pt%sgnz), bessel_sign(l, pt%sgnz)]

       ! power, and the forces as the same sums with kx and ky
       call mode_sums(md, sp, pt, w, l, first, .true., .true.)
       cw = w%cw(:, 1:nn)
       call sums(v0r, v0i, v1r, v1i)
       call all_terms(sp, pt, w, l, sgn(1), sgn(2), sgn(3), fperp, v0r, v0i, v1r, v1i, wdot)
       field(:, 1) = w%xr(1:nk); field(:, 2) = w%xi(1:nk); field(:, 3) = w%yr(1:nk)
       field(:, 4) = w%yi(1:nk); field(:, 5) = w%zr(1:nk); field(:, 6) = w%zi(1:nk)
       call force(w%kx, fx)
       call force(w%ky, fy)
       w%xr(1:nk) = field(:, 1); w%xi(1:nk) = field(:, 2); w%yr(1:nk) = field(:, 3)
       w%yi(1:nk) = field(:, 4); w%zr(1:nk) = field(:, 5); w%zi(1:nk) = field(:, 6)

       ! resonant sums
       gw%t = 0
       nwcw = l*pt%wcw
       kap = sqrt(abs(l*pt%omgc*dlnb)/(2*pt%alpha))
       call sharp(nk, nu, sp, pt, w, l, sgn, kap*bmax, du, gw%t, nresonant)
       call along_orbit(nk, nu, sp, pt, w, gw, l, sgn, kap, dlnb, nresonant)

       do j = 1, sp%nupar
          r = sp%upar(j)
          call coefficients(nu, sp%up, r, nwcw, v0r, v0i, v1r, v1i, gw%t(1, 1, j), w%q(1, 1, j))
       end do
    end do

  contains

    ! sums S over all modes: a = S12 (J_l+1 and J_l-1), b = S3 (J_l)
    subroutine sums(ar, ai, br, bi)
      real(r8), intent(out), dimension(nu) :: ar, ai, br, bi
      ar = 0; ai = 0; br = 0; bi = 0
      call expand(nu, nn, 8, w%c(1, 1), sgn(1), w%jt(1, 1, abs(l + 1)), ar, ai)
      call expand(nu, nn, 8, w%c(3, 1), sgn(2), w%jt(1, 1, abs(l - 1)), ar, ai)
      call expand(nu, nn, 8, w%c(5, 1), sgn(3), w%jt(1, 1, abs(l)), br, bi)
    end subroutine sums

    ! sum over both modes of (k1 + k2) times their power
    subroutine force(k, f)
      real(r8), intent(in) :: k(nk)
      real(r8), intent(inout) :: f
      w%xr(1:nk) = k*field(:, 1); w%xi(1:nk) = k*field(:, 2); w%yr(1:nk) = k*field(:, 3)
      w%yi(1:nk) = k*field(:, 4); w%zr(1:nk) = k*field(:, 5); w%zi(1:nk) = k*field(:, 6)
      call mode_sums(md, sp, pt, w, l, .true., .true., .true.)
      call all_terms(sp, pt, w, l, sgn(1), sgn(2), sgn(3), fperp, v0r, v0i, v1r, v1i, f)
      call sums(s0r, s0i, s1r, s1i)
      w%cw(:, 1:nn) = cw
      call all_terms(sp, pt, w, l, sgn(1), sgn(2), sgn(3), fperp, s0r, s0i, s1r, s1i, f)
    end subroutine force
  end subroutine ql_point_gradient

  ! Modes with |k_par| > kmin: pi delta(1 - l Omega/omega - n_par u_par/sqmut0), shared between the two
  ! nearest u_par
  subroutine sharp(nk, nu, sp, pt, w, l, sgn, kmin, du, t, nresonant)
    integer, intent(in) :: nk, nu, l
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(in) :: w
    real(r8), intent(in) :: sgn(3), kmin, du
    real(r8), intent(inout) :: t(4, nu, sp%nupar), nresonant
    real(r8), parameter :: c = 2.99792458e8_r8
    real(r8) :: rr, npar, up0, f, q, a, g(4, nu), v(6), jp, jm, j0
    integer :: k, i, j, n, m
    rr = 1 - l*pt%wcw
    do k = 1, nk
       if (abs(w%kpar(k)) <= kmin .or. w%kpar(k) == 0) cycle
       npar = w%kpar(k)*c/sp%omega
       up0 = pt%sqmut0/npar*rr
       q = (up0 - sp%upar(1))/du
       if (.not. (q > -1 .and. q < sp%nupar)) cycle
       nresonant = nresonant + 1
       f = pi*pt%sqmut0/abs(npar)
       v = f*[sgn(1)*w%xr(k), sgn(1)*w%xi(k), sgn(2)*w%yr(k), sgn(2)*w%yi(k), sq2*sgn(3)*w%zr(k), sq2*sgn(3)*w%zi(k)]
       g = 0
       do j = 1, pt%npt
          n = w%node(k) + j - 1; a = w%a(k, j)
          !$omp simd private(jp, jm, j0)
          do i = 1, nu
             jp = a*w%jt(i, n, abs(l + 1))*sp%up(i); jm = a*w%jt(i, n, abs(l - 1))*sp%up(i); j0 = a*w%jt(i, n, abs(l))
             g(1, i) = g(1, i) + jp*v(1) + jm*v(3); g(2, i) = g(2, i) + jp*v(2) + jm*v(4)
             g(3, i) = g(3, i) + j0*v(5); g(4, i) = g(4, i) + j0*v(6)
          end do
       end do
       m = floor(q)
       q = q - m
       if (m >= 0) t(:, :, m + 1) = t(:, :, m + 1) + (1 - q)*g
       if (m + 2 <= sp%nupar) t(:, :, m + 2) = t(:, :, m + 2) + q*g
    end do
  end subroutine sharp

  ! Modes with |k_par| <= bmax kap: integral along the orbit
  subroutine along_orbit(nk, nu, sp, pt, w, gw, l, sgn, kap, dlnb, nresonant)
    integer, intent(in) :: nk, nu, l
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(in) :: w
    type(grad_work_t), intent(inout) :: gw
    real(r8), intent(in) :: sgn(3), kap, dlnb
    real(r8), intent(inout) :: nresonant
    real(r8) :: b, s, c, d, nu_c, xm, pm, lo, hi, dsig, x0, dx, a, r, r0, r1, h, x, xmax, p2(nu)
    integer :: k, ns, sub, nf, i, j, m

    if (kap == 0) return
    b = 0; m = 0
    do k = 1, nk
       r = abs(w%kpar(k))/kap
       if (r > bmax) cycle
       m = m + 1; b = max(b, r)
    end do
    if (m == 0) return
    b = max(b, 0.5_r8)
    r = pt%vc/pt%alpha                                       ! velocities here are in units of alpha
    xm = r*maxval(abs(sp%upar)); pm = r*maxval(sp%up)
    x0 = r*sp%upar(1); dx = r*(sp%upar(sp%nupar) - sp%upar(1))/(sp%nupar - 1)
    p2 = (r*sp%up)**2
    s = sign(1._r8, l*pt%omgc*dlnb)
    c = dlnb/(4*kap)
    d = (real(pt%omgrfc) - l*pt%omgc)/(pt%alpha*kap)
    nu_c = aimag(pt%omgrfc)/(pt%alpha*kap)
    if (abs(d) > xm*(b + 2*tau2) + 2*abs(c)*pm**2*tau2*(b + tau2) + 2) return      ! never resonant
    nresonant = nresonant + m

    lo = -xm*tau2 + min(0._r8, c)*(pm*tau2)**2
    hi = xm*tau2 + max(0._r8, c)*(pm*tau2)**2
    dsig = step/b
    ns = int((hi - lo)/dsig) + 5
    lo = lo - dsig
    call field_on_orbit(nk, nu, sp, pt, w, gw, l, sgn, kap, b, lo, dsig, ns)

    ! mesh in u_par fine enough for every phase below tau2 (b + tau2)
    sub = max(2, ceiling(dx*(tau2*(b + tau2) + 6)/(2*pi)))
    nf = (sp%nupar - 1)*sub + 1
    if (allocated(gw%acc)) then
       if (size(gw%acc, 2) < nf) deallocate(gw%acc)
    end if
    if (.not. allocated(gw%acc)) allocate(gw%acc(4, nf, nu))
    gw%acc(:, 1:nf, :) = 0
    h = dx/sub
    do i = 1, nu
       xmax = sqrt(max(0._r8, maxval(p2) - p2(i))) + 2*dx    ! only |u| < 1, as in midplane_bins
       do j = max(1, int((-xmax - x0)/h) + 1), min(nf, int((xmax - x0)/h) + 2)
          x = x0 + (j - 1)*h
          r0 = largest_rate(x, p2(i), smooth(0._r8))         ! as a function of smooth(tau) it is convex
          r1 = largest_rate(x, p2(i), smooth(tau2))
          if (2*abs(d) > r1 + 1) cycle                       ! never resonant
          call time_integral(r0, r1, x, c*p2(i), d, s, nu_c, lo, dsig, ns, gw%f(1, 1, i), gw%tw, gw%acc(1, j, i))
       end do
    end do

    ! average over the linear elements
    a = real(pt%omgrfc)*dx/(2*pt%vc*kap*sub)
    do j = 1, sp%nupar
       do m = -sub + 1, sub - 1
          k = (j - 1)*sub + 1 + m
          if (k < 1 .or. k > nf) cycle
          r = a*(1 - abs(m)/real(sub, r8))
          do i = 1, nu
             gw%t(:, i, j) = gw%t(:, i, j) + r*gw%acc(:, k, i)
          end do
       end do
    end do
  contains

    ! largest |d phase/d tau| of all modes at the time q
    pure real(r8) function largest_rate(x, p2, q)
      real(r8), intent(in) :: x, p2, q
      largest_rate = abs(d) + abs(x)*(b + 2*q) + 2*abs(c)*p2*q*(b + q) + 1
    end function largest_rate
  end subroutine along_orbit

  ! Integral of f(sig) exp(i phase) over tau, for one velocity: x, q = c p**2. The interpolation of f is
  ! done with cubic B-splines; the modes contain the factor that corrects their amplitude.
  subroutine time_integral(r0, r1, x, q, d, s, nu_c, lo, dsig, ns, f, tw, res)
    real(r8), intent(in) :: r0, r1, x, q, d, s, nu_c, lo, dsig
    integer, intent(in) :: ns
    real(r4), intent(in) :: f(4, 0:ns-1)
    type(time_work_t), intent(inout) :: tw
    real(r8), intent(out) :: res(4)
    type(times_t) :: own
    integer :: i, j
    i = max(0, ceiling(log(r0/r_min)/log(grow)))
    j = max(0, ceiling(log(r1/r_min)/log(grow)) - i)
    if (i <= nr0 .and. j <= nr1) then
       if (times(i, j)%n > 0) then
          call sum_times(times(i, j)%n, times(i, j)%t, times(i, j)%w, times(i, j)%t2, times(i, j)%t3)
          return
       end if
    end if
    call make_times(r0, r1, own)                             ! very large gyroradius
    call sum_times(own%n, own%t, own%w, own%t2, own%t3)

  contains

    subroutine sum_times(n, t, w, t2, t3)
      integer, intent(in) :: n
      real(r4), intent(in), dimension(n) :: t, w, t2, t3
      real(r4) :: cr(4), ci(4), v, u
      integer :: m, k, k2, i, j
      if (.not. allocated(tw%k)) allocate(tw%k(0), tw%a(0, 6))
      if (size(tw%k) < 2*n) then
         deallocate(tw%k, tw%a)
         allocate(tw%k(2*n + 100), tw%a(2*n + 100, 6))
      end if
      call nodes(n, 1._r8, t, w, t2, t3, tw%k(1), tw%a(1, 1))
      call nodes(n, -1._r8, t, w, t2, t3, tw%k(n+1), tw%a(n+1, 1))
      tw%a(n+1, 5:6) = 0                                     ! tau = 0 only once
      m = 2*n
      cr = 0; ci = 0
      do i = 1, m, 2
         k = tw%k(i); k2 = tw%k(i+1)
         !$omp simd private(v, u)
         do j = 1, 4
            v = tw%a(i, 1)*f(j, k-1) + tw%a(i, 2)*f(j, k) + tw%a(i, 3)*f(j, k+1) + tw%a(i, 4)*f(j, k+2)
            u = tw%a(i+1, 1)*f(j, k2-1) + tw%a(i+1, 2)*f(j, k2) + tw%a(i+1, 3)*f(j, k2+1) + tw%a(i+1, 4)*f(j, k2+2)
            cr(j) = cr(j) + tw%a(i, 5)*v + tw%a(i+1, 5)*u
            ci(j) = ci(j) + tw%a(i, 6)*v + tw%a(i+1, 6)*u
         end do
      end do
      res = [cr(1) - ci(2), cr(2) + ci(1), cr(3) - ci(4), cr(4) + ci(3)]
    end subroutine sum_times

    ! Places and weights of the interpolation, and weight times exp(i phase), at the times g t. Single
    ! precision is enough: the phase is at most some 100.
    subroutine nodes(n, g, t, w, t2, t3, k, a)
      integer, intent(in) :: n
      real(r8), intent(in) :: g
      real(r4), intent(in) :: t(n), w(n), t2(n), t3(n)
      integer, intent(inout) :: k(n)
      real(r4), intent(inout) :: a(size(tw%a, 1), 6)
      real(r4), parameter :: h1 = 1.5703125_r4, h2 = 4.8382679e-4_r4      ! pi/2 in two parts
      real(r4) :: y, z, sn, cs, e, s0, s1, s2, c1, c2, c3
      integer :: i, iq
      s0 = real(-lo/dsig, r4); s1 = real(g*x/dsig, r4); s2 = real(q/dsig, r4)
      c1 = real(g*d, r4); c2 = real(s*x, r4); c3 = real(s*2._r8/3*q*g, r4)
      !$omp simd private(y, z, sn, cs, e, iq)
      do i = 1, n
         y = s0 + s1*t(i) + s2*t2(i)
         k(i) = int(y)
         y = y - k(i)
         a(i, 4) = y*y*y*(1._r4/6)
         a(i, 1) = (1 - y)*(1 - y)*(1 - y)*(1._r4/6)
         a(i, 2) = 2._r4/3 - y*y*(1 - 0.5_r4*y)
         a(i, 3) = 1 - a(i, 1) - a(i, 2) - a(i, 4)
         y = c1*t(i) + c2*t2(i) + c3*t3(i)
         iq = nint(y*0.63661977_r4)                          ! sine and cosine within 1e-6
         y = (y - iq*h1) - iq*h2
         z = y*y
         sn = y*(1 - z*(1._r4/6 - z*(1._r4/120 - z*(1._r4/5040))))
         cs = 1 - z*(0.5_r4 - z*(1._r4/24 - z*(1._r4/720 - z*(1._r4/40320))))
         e = merge(cs, sn, iand(iq, 1) == 0)
         sn = merge(sn, cs, iand(iq, 1) == 0)
         a(i, 5) = merge(e, -e, iand(iq + 1, 2) == 0)*w(i)
         a(i, 6) = merge(sn, -sn, iand(iq, 2) == 0)*w(i)
      end do
      if (nu_c /= 0) then
         !$omp simd private(e)
         do i = 1, n
            e = exp(-real(nu_c, r4)*t(i))
            a(i, 5) = e*a(i, 5); a(i, 6) = e*a(i, 6)
         end do
      end if
    end subroutine nodes
  end subroutine time_integral

  ! Sum of the modes times exp(-i b sig) at sig = lo + (m-1) dsig, for every u_perp. The modes are
  ! first collected on a mesh in b, for every node of the Bessel functions, and then transformed with
  ! an FFT of length n: db dsig = 2 pi/n. In both directions the mesh is fine enough for cubic B-splines.
  subroutine field_on_orbit(nk, nu, sp, pt, w, gw, l, sgn, kap, bm, lo, dsig, ns)
    integer, intent(in) :: nk, nu, l, ns
    type(species_t), intent(in) :: sp
    type(point_t), intent(in) :: pt
    type(work_t), intent(in) :: w
    type(grad_work_t), intent(inout) :: gw
    real(r8), intent(in) :: sgn(3), kap, bm, lo, dsig        ! bm: largest |b|
    integer, parameter :: nseq = 8                           ! sequences in one FFT: 4 u_perp
    real(r8), allocatable, dimension(:, :) :: xr, xi, yr, yi
    real(r8), allocatable :: h(:, :)
    real(r8) :: b, a, x, y, q, db, v(6), c(4), cr, ci
    integer :: k, i, i1, j, n, m, m0, ip, nb, nn, nm
    logical :: in_w

    ip = 0                                                   ! length of the FFT: 64, 96, 128, 192 ...
    do
       n = merge(64, 96, mod(ip, 2) == 0)*2**(ip/2)
       if (n*step >= pi*ns) exit
       ip = ip + 1
    end do
    if (gw%plan(ip)%n /= n) call fft_plan(gw%plan(ip), n)
    db = 2*pi/(n*dsig)
    nb = int(bm/db) + 3
    nm = 2*nb + 1
    nn = pt%nnode
    m0 = ns/2

    if (allocated(gw%f)) then
       if (size(gw%f, 2) < ns) deallocate(gw%f)
    end if
    if (.not. allocated(gw%f)) allocate(gw%f(4, ns + ns/4, nu))
    if (allocated(gw%g)) then
       if (size(gw%g, 1) < nm .or. size(gw%g, 3) < nn) deallocate(gw%g)
    end if
    if (.not. allocated(gw%g)) allocate(gw%g(nm + nm/4, 6, nn + nn/4))
    gw%g(1:nm, :, 1:nn) = 0

    do k = 1, nk
       b = w%kpar(k)/kap
       if (abs(b) > bmax) cycle
       x = 0.5_r8*b*dsig
       a = 1
       if (abs(x) > 1e-4_r8) a = (x/sin(x))**4               ! for the interpolation in sig
       x = b*(lo + m0*dsig)
       cr = a*cos(x); ci = -a*sin(x)
       v(1:5:2) = [cr*w%xr(k) - ci*w%xi(k), cr*w%yr(k) - ci*w%yi(k), cr*w%zr(k) - ci*w%zi(k)]
       v(2:6:2) = [cr*w%xi(k) + ci*w%xr(k), cr*w%yi(k) + ci*w%yr(k), cr*w%zi(k) + ci*w%zr(k)]
       q = b/db + nb + 1
       m = int(q)
       y = q - m
       c(4) = y**3/6
       c(1) = (1 - y)**3/6
       c(2) = 2._r8/3 - y*y*(1 - 0.5_r8*y)
       c(3) = 1 - c(1) - c(2) - c(4)
       do j = 1, pt%npt
          do i = 1, 6
             gw%g(m-1:m+2, i, w%node(k)+j-1) = gw%g(m-1:m+2, i, w%node(k)+j-1) + w%a(k, j)*v(i)*c
          end do
       end do
    end do

    allocate(xr(nseq, 0:n-1), xi(nseq, 0:n-1), yr(nseq, 0:n-1), yi(nseq, 0:n-1), h(nm, 4))
    do i1 = 1, nu, nseq/2
       xr = 0; xi = 0
       do i = i1, min(i1 + nseq/2 - 1, nu)
          h = 0
          do k = 1, nn
             v(1) = sgn(1)*sp%up(i)*w%jt(i, k, abs(l + 1))
             v(2) = sgn(2)*sp%up(i)*w%jt(i, k, abs(l - 1))
             v(3) = sq2*sgn(3)*w%jt(i, k, abs(l))
             !$omp simd
             do m = 1, nm
                h(m, 1) = h(m, 1) + v(1)*gw%g(m, 1, k) + v(2)*gw%g(m, 3, k)
                h(m, 2) = h(m, 2) + v(1)*gw%g(m, 2, k) + v(2)*gw%g(m, 4, k)
                h(m, 3) = h(m, 3) + v(3)*gw%g(m, 5, k)
                h(m, 4) = h(m, 4) + v(3)*gw%g(m, 6, k)
             end do
          end do
          j = 2*(i - i1) + 1
          do m = 1, nm
             k = modulo(m - nb - 1, n)
             xr(j, k) = h(m, 1); xi(j, k) = h(m, 2); xr(j+1, k) = h(m, 3); xi(j+1, k) = h(m, 4)
          end do
       end do
       call fft(gw%plan(ip), nseq, xr, xi, yr, yi, in_w)
       if (.not. in_w) then
          yr = xr; yi = xi
       end if
       do i = i1, min(i1 + nseq/2 - 1, nu)
          j = 2*(i - i1) + 1
          do m = 1, ns
             k = modulo(m - 1 - m0, n)
             x = 0.5_r8*(m - 1 - m0)*dsig*db
             a = 1
             if (abs(x) > 1e-4_r8) a = (x/sin(x))**4         ! for the mesh in b
             gw%f(:, m, i) = real(a*[yr(j, k), yi(j, k), yr(j+1, k), yi(j+1, k)], r4)
          end do
       end do
    end do
  end subroutine field_on_orbit

  ! Adds b, c, e, f of a harmonic at one u_par, see bins in ql_kernel.f90. c, e and f are finite at
  ! u_par = 0 because they contain u_par, u_par and u_par**2.
  subroutine coefficients(nu, up, upar, nwcw, v0r, v0i, v1r, v1i, t, q)
    integer, intent(in) :: nu
    real(r8), intent(in) :: up(nu), upar, nwcw, t(4, nu)
    real(r8), intent(in), dimension(nu) :: v0r, v0i, v1r, v1i
    real(r8), intent(inout) :: q(nu, 4)
    real(r8) :: u, w2, si, fac, b, e, c
    integer :: i
    !$omp simd private(u, w2, si, fac, b, e, c)
    do i = 1, nu
       u = sqrt(upar**2 + up(i)**2) + 1e-8_r8
       w2 = up(i) + 1e-8_r8*u
       si = w2/u
       fac = nwcw - si*si
       b = (v0r(i)*up(i) + sq2*upar*v1r(i))*(t(1, i) + upar*t(3, i)) &
            - (v0i(i)*up(i) + sq2*upar*v1i(i))*(t(2, i) + upar*t(4, i))
       e = b*fac
       c = e/si
       q(i, 1) = q(i, 1) + b
       q(i, 2) = q(i, 2) + c
       q(i, 3) = q(i, 3) + e
       q(i, 4) = q(i, 4) + c*fac
    end do
  end subroutine coefficients

end module ql_gradient
