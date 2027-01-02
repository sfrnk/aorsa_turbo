! Plasma current with the product of Bessel functions of both modes, "level B" of the symmetric
! operator (symmetric_op = 2, doc/symmetric_operator.md), for one Maxwellian ion species at one
! guiding centre r.
!
! A particle takes energy from mode k2 in proportion to J_l(k2_perp rho) and gives it to mode k1
! in proportion to J_l(k1_perp rho). In the bilinear form of the power, with u = v_perp/alpha,
!
!   conjg(E_k1).W.E_k2 = -2i eps0 omgp2/alpha  sum_l  int d(u**2) exp(-u**2)
!                        conjg(A1, B1) . 1/2 [Z(k1) + Z(k2)] . (A2, B2)
!
!   A = u (P_(l-1) F+ + P_(l+1) F-),   B = P_l E_b,    P_m = J_m(k_perp u rho) exp(i m phi)
!   F+ = (E_alpha + i E_beta)/2,       F- = (E_alpha - i E_beta)/2
!   Z = 1/k_par ( z0  z1 )
!               ( z1  z2 )      with z0, z1, z2 of sigma_kernel.f90, or gradient_z.f90
!
! where phi is the angle of k_perp. This is a product of a function of k1 and one of k2 for each
! l and u. So the sum over k2 is done once, and the result is used for all k1. For k1 = k2 the
! integral over u gives the conductivity of sigma_kernel.f90.
!
! Compiled with -ffast-math, thread safe after level_b_setup.

module level_b

  use sigma_kernel
  use ql_kernel, only: ql_species_t => species_t, bessel_table

  implicit none
  private
  public :: level_b_t, level_b_work_t, level_b_setup, level_b_point

  type level_b_t
     integer :: lmax = -1, nu = 0
     real(r8), allocatable :: u(:), w(:)                     ! nodes v_perp/alpha, weights with exp(-u**2)
     type(bessel_t) :: b                                     ! J_0 ... J_(lmax+1)
  end type level_b_t

  type level_b_work_t
     real(r8), allocatable, dimension(:, :) :: x, kz, ki     ! (mode of the block, block)
     real(r8), allocatable, dimension(:, :, :) :: pr, pi     ! exp(i m phi), m = 0 ... lmax+1
     real(r8), allocatable, dimension(:, :, :) :: fr, fi     ! F+, F-, E_b
     real(r8), allocatable, dimension(:, :, :) :: gr, gi     ! the same for the result
     real(r8), allocatable :: j(:, :, :, :)                  ! Bessel functions (mode, m, u, block)
     type(modes_t) :: md
  end type level_b_work_t

contains

  ! xmax: largest k_perp alpha/Omega. nodes: number of velocities, for tests
  subroutine level_b_setup(lb, lmax, xmax, nodes)
    type(level_b_t), intent(out) :: lb
    integer, intent(in) :: lmax
    real(r8), intent(in) :: xmax
    integer, intent(in), optional :: nodes
    type(ql_species_t) :: s
    integer :: i, n
    lb%lmax = lmax
    lb%nu = 5 + max(0, lmax - 3)/2 + int(1.6_r8*xmax + 0.25_r8*xmax**2)               ! error below 1e-9
    if (present(nodes)) lb%nu = nodes
    allocate(lb%u(lb%nu), lb%w(lb%nu))
    call laguerre(lb%nu, lb%u, lb%w)
    lb%nu = count(lb%w > 1e-14_r8)
    lb%u = sqrt(lb%u)
    s%lmax = lmax
    call bessel_table(s, xmax*lb%u(lb%nu)*(1 + 1e-9_r8))
    lb%b%lmax = lmax
    lb%b%nf = size(s%jtab, 1)
    lb%b%ncell = s%ncell
    allocate(lb%b%t(4, 0:size(s%jtab, 2)-1, 0:s%ncell-1, lb%b%nf/4))
    do i = 1, s%ncell
       do n = 0, size(s%jtab, 2) - 1
          lb%b%t(:, n, i-1, :) = reshape(s%jtab(:, n, i), [4, lb%b%nf/4])
       end do
    end do
  end subroutine level_b_setup

  ! Gauss-Laguerre quadrature: the nodes x, in ascending order, are the eigenvalues of a tridiagonal
  ! matrix, and the weights w the first components of its eigenvectors squared
  subroutine laguerre(n, x, w)
    integer, intent(in) :: n
    real(r8), intent(out) :: x(n), w(n)
    real(r8) :: e(n), z(n, n), work(2*n)
    integer :: i, info
    x = [(2*i - 1, i = 1, n)]
    e = [(i, i = 1, n)]
    call dstev('V', n, x, e, z, n, work, info)
    if (info /= 0) error stop 'level_b: dstev failed'
    w = z(1, :)**2
  end subroutine laguerre

  ! Add the current to g(mode, 1:3), a function of k1 in the components alpha, beta, b.
  ! ph: exp(i k.r) of all modes, ek: amplitudes of the field, f: a factor.
  ! opt%half /= 0: with the gradients along B, from the table gz
  subroutine level_b_point(nk, kx, ky, geo, opt, sp, lb, gz, ip, ph, ek, f, g, w)
    integer, intent(in) :: nk, ip
    real(r8), intent(in) :: kx(nk), ky(nk), f
    type(geometry_t), intent(in) :: geo
    type(options_t), intent(in) :: opt
    type(species_t), intent(in) :: sp
    type(level_b_t), intent(in) :: lb
    type(gradz_t), intent(in) :: gz
    complex(r8), intent(in) :: ph(nk), ek(nk, 3)
    complex(r8), intent(inout) :: g(nk, 3)
    type(level_b_work_t), intent(inout) :: w
    complex(r8), parameter :: zi = (0._r8, 1._r8)
    real(r8) :: s(lb%nu, 6, 3, -lb%lmax:lb%lmax), c(lb%nu, 6), zo(nblock, 6), zs(nblock, 6), h(nblock, 6), rho, u, sg, a, b
    complex(r8) :: q, p1, p2, p3
    integer :: nb, ib, n, k, l, m, t, i, j, k0

    nb = (nk + nblock - 1)/nblock
    call allocate_work
    rho = sp%alpha(ip)/abs(sp%omgc(ip))
    do ib = 1, nb
       k0 = (ib-1)*nblock; n = min(nblock, nk - k0)
       call mode_geometry(n, kx(k0+1), ky(k0+1), geo, opt, w%md)
       do k = 1, n
          w%x(k, ib) = w%md%kp(k)*rho; w%kz(k, ib) = w%md%kz(k); w%ki(k, ib) = w%md%ki(k)
          a = w%md%ka(k)/w%md%kp(k); b = w%md%kb(k)/w%md%kp(k)
          w%pr(k, ib, 0) = 1; w%pi(k, ib, 0) = 0
          w%pr(k, ib, 1) = a; w%pi(k, ib, 1) = b
          p1 = 0.5_r8*ph(k0+k)*(ek(k0+k, 1) + zi*ek(k0+k, 2))
          p2 = 0.5_r8*ph(k0+k)*(ek(k0+k, 1) - zi*ek(k0+k, 2))
          p3 = ph(k0+k)*ek(k0+k, 3)
          w%fr(k, ib, 1) = real(p1); w%fi(k, ib, 1) = aimag(p1)
          w%fr(k, ib, 2) = real(p2); w%fi(k, ib, 2) = aimag(p2)
          w%fr(k, ib, 3) = real(p3); w%fi(k, ib, 3) = aimag(p3)
       end do
       do m = 2, lb%lmax + 1
          !$omp simd
          do k = 1, n
             w%pr(k, ib, m) = w%pr(k, ib, m-1)*w%pr(k, ib, 1) - w%pi(k, ib, m-1)*w%pi(k, ib, 1)
             w%pi(k, ib, m) = w%pr(k, ib, m-1)*w%pi(k, ib, 1) + w%pi(k, ib, m-1)*w%pr(k, ib, 1)
          end do
       end do
       do i = 1, lb%nu
          zo(1:n, 1) = w%x(1:n, ib)*lb%u(i)
          call bessel_functions(lb%b, n, zo, lb%b%nf, w%j(1, 1, i, ib))
       end do
    end do
    w%gr = 0; w%gi = 0

    s = 0
    do ib = 1, nb                                            ! sums over k2
       n = min(nblock, nk - (ib-1)*nblock)
       do l = -lb%lmax, lb%lmax
          call resonance(ib, n, l, 1, zo)
          do t = 1, 3
             m = harmonic(l, t)
             j = merge(1, 3, t < 3)                          ! z0, z1 or z1, z2
             sg = merge(-1._r8, 1._r8, m < 0)                ! exp(i m phi)
             !$omp simd private(a, b)
             do k = 1, n
                a = w%pr(k, ib, abs(m))*w%fr(k, ib, t) - sg*w%pi(k, ib, abs(m))*w%fi(k, ib, t)
                b = w%pr(k, ib, abs(m))*w%fi(k, ib, t) + sg*w%pi(k, ib, abs(m))*w%fr(k, ib, t)
                h(k, 1) = a; h(k, 2) = b
                h(k, 3) = zo(k, j)*a - zo(k, j+1)*b; h(k, 4) = zo(k, j)*b + zo(k, j+1)*a
                h(k, 5) = zo(k, j+2)*a - zo(k, j+3)*b; h(k, 6) = zo(k, j+2)*b + zo(k, j+3)*a
             end do
             call add_products(n, w%j(1, 1, 1, ib), abs(m) + 1, h, s(1, 1, t, l))
          end do
       end do
    end do

    do l = -lb%lmax, lb%lmax
       do t = 1, 3
          m = harmonic(l, t)
          if (m < 0 .and. mod(m, 2) /= 0) s(:, :, t, l) = -s(:, :, t, l)
       end do
       do i = 1, lb%nu
          s(i, :, 1, l) = lb%u(i)*(s(i, :, 1, l) + s(i, :, 2, l))
          s(i, :, 2, l) = s(i, :, 3, l)
          ! now s(1:2, 1) = sum of A, s(1:2, 2) = sum of B, and with Z(k2):
          s(i, 3:6, 3, l) = s(i, 3:6, 1, l) + s(i, 3:6, 2, l)
       end do
    end do

    do ib = 1, nb                                            ! all k1
       n = min(nblock, nk - (ib-1)*nblock)
       do l = -lb%lmax, lb%lmax
          call resonance(ib, n, l, -1, zs)
          do t = 1, 3
             m = harmonic(l, t)
             j = merge(1, 3, t < 3)
             sg = 1
             if (m < 0 .and. mod(m, 2) /= 0) sg = -1
             do i = 1, lb%nu
                u = sg*lb%w(i)*merge(lb%u(i), 1._r8, t < 3)
                c(i, 1:2) = u*s(i, 1:2, 1, l); c(i, 3:4) = u*s(i, 1:2, 2, l)
                c(i, 5:6) = u*s(i, merge(3, 5, t < 3):merge(4, 6, t < 3), 3, l)
             end do
             call expand(n, w%j(1, 1, 1, ib), abs(m) + 1, c, h)
             sg = merge(1._r8, -1._r8, m < 0)                ! exp(-i m phi)
             !$omp simd private(a, b)
             do k = 1, n
                a = zs(k, j)*h(k, 1) - zs(k, j+1)*h(k, 2) + zs(k, j+2)*h(k, 3) - zs(k, j+3)*h(k, 4) + h(k, 5)
                b = zs(k, j)*h(k, 2) + zs(k, j+1)*h(k, 1) + zs(k, j+2)*h(k, 4) + zs(k, j+3)*h(k, 3) + h(k, 6)
                w%gr(k, ib, t) = w%gr(k, ib, t) + w%pr(k, ib, abs(m))*a - sg*w%pi(k, ib, abs(m))*b
                w%gi(k, ib, t) = w%gi(k, ib, t) + w%pr(k, ib, abs(m))*b + sg*w%pi(k, ib, abs(m))*a
             end do
          end do
       end do
    end do

    q = -zi*eps0*sp%omgp2(ip)/sp%alpha(ip)*f                 ! with the 1/2 of the average
    do ib = 1, nb
       k0 = (ib-1)*nblock
       do k = 1, min(nblock, nk - k0)
          p1 = cmplx(w%gr(k, ib, 1), w%gi(k, ib, 1), r8); p2 = cmplx(w%gr(k, ib, 2), w%gi(k, ib, 2), r8)
          g(k0+k, 1) = g(k0+k, 1) + q*conjg(ph(k0+k))*0.5_r8*(p1 + p2)
          g(k0+k, 2) = g(k0+k, 2) - q*conjg(ph(k0+k))*0.5_r8*zi*(p1 - p2)
          g(k0+k, 3) = g(k0+k, 3) + q*conjg(ph(k0+k))*cmplx(w%gr(k, ib, 3), w%gi(k, ib, 3), r8)
       end do
    end do

  contains

    pure integer function harmonic(l, t)
      integer, intent(in) :: l, t
      harmonic = l + merge(-1, merge(1, 0, t == 2), t == 1)
    end function harmonic

    ! z0, z1, z2 over k_par. half: 1 for k2, -1 for k1
    subroutine resonance(ib, n, l, half, z)
      integer, intent(in) :: ib, n, l, half
      real(r8), intent(out) :: z(nblock, 6)
      integer :: i
      call ion_z(n, w%kz(1, ib), w%ki(1, ib), opt, merge(0, half, opt%half == 0), sp, gz, ip, l, z)
      do i = 1, 6
         z(1:n, i) = z(1:n, i)*w%ki(1:n, ib)
      end do
    end subroutine resonance

    ! s(u, i) = s(u, i) + sum over the modes of J_m(mode, u) h(mode, i)
    subroutine add_products(n, bj, m, h, s)
      integer, intent(in) :: n, m
      real(r8), intent(in) :: bj(nblock, lb%b%nf, lb%nu), h(nblock, 6)
      real(r8), intent(inout) :: s(lb%nu, 6)
      real(r8) :: s1, s2, s3, s4, s5, s6
      integer :: i, k
      do i = 1, lb%nu
         s1 = 0; s2 = 0; s3 = 0; s4 = 0; s5 = 0; s6 = 0
         !$omp simd reduction(+: s1, s2, s3, s4, s5, s6)
         do k = 1, n
            s1 = s1 + bj(k, m, i)*h(k, 1); s2 = s2 + bj(k, m, i)*h(k, 2)
            s3 = s3 + bj(k, m, i)*h(k, 3); s4 = s4 + bj(k, m, i)*h(k, 4)
            s5 = s5 + bj(k, m, i)*h(k, 5); s6 = s6 + bj(k, m, i)*h(k, 6)
         end do
         s(i, 1) = s(i, 1) + s1; s(i, 2) = s(i, 2) + s2; s(i, 3) = s(i, 3) + s3
         s(i, 4) = s(i, 4) + s4; s(i, 5) = s(i, 5) + s5; s(i, 6) = s(i, 6) + s6
      end do
    end subroutine add_products

    ! h(mode, i) = sum over u of J_m(mode, u) c(u, i)
    subroutine expand(n, bj, m, c, h)
      integer, intent(in) :: n, m
      real(r8), intent(in) :: bj(nblock, lb%b%nf, lb%nu), c(lb%nu, 6)
      real(r8), intent(out) :: h(nblock, 6)
      integer :: i, k
      h = 0
      do i = 1, lb%nu
         !$omp simd
         do k = 1, n
            h(k, 1) = h(k, 1) + bj(k, m, i)*c(i, 1); h(k, 2) = h(k, 2) + bj(k, m, i)*c(i, 2)
            h(k, 3) = h(k, 3) + bj(k, m, i)*c(i, 3); h(k, 4) = h(k, 4) + bj(k, m, i)*c(i, 4)
            h(k, 5) = h(k, 5) + bj(k, m, i)*c(i, 5); h(k, 6) = h(k, 6) + bj(k, m, i)*c(i, 6)
         end do
      end do
    end subroutine expand

    subroutine allocate_work
      if (allocated(w%j)) then
         if (size(w%j, 4) == nb .and. size(w%j, 3) >= lb%nu .and. size(w%j, 2) == lb%b%nf &
              .and. ubound(w%pr, 3) >= lb%lmax + 1) return
         deallocate(w%x, w%kz, w%ki, w%pr, w%pi, w%fr, w%fi, w%gr, w%gi, w%j)
      end if
      allocate(w%x(nblock, nb), w%kz(nblock, nb), w%ki(nblock, nb), w%pr(nblock, nb, 0:lb%lmax+1), &
           w%pi(nblock, nb, 0:lb%lmax+1), w%fr(nblock, nb, 3), w%fi(nblock, nb, 3), w%gr(nblock, nb, 3), &
           w%gi(nblock, nb, 3), w%j(nblock, lb%b%nf, lb%nu, nb))
    end subroutine allocate_work

  end subroutine level_b_point

end module level_b
