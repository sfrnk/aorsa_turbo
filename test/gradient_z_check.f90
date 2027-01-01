! Compare the tables of src/gradient_z.f90 with the same integrals over t on 100000 points, for random
! k_par, harmonics and both halves of the symmetric operator. In the top directory, with TMPDIR set:
!   gfortran -O3 -fopenmp -ffast-math -J$TMPDIR src/gradient_z.f90 test/gradient_z_check.f90 -o $TMPDIR/gradient_z_check
!   $TMPDIR/gradient_z_check
program gradient_z_check
  use, intrinsic :: iso_fortran_env, only: r8 => real64
  use gradient_z
  implicit none
  integer, parameter :: k = 100
  real(r8), parameter :: w = 1e8_r8
  ! omega, collisions, omega_c, thermal speed, b.grad(B)/B, largest k_par: mirror at the resonance and
  ! in front of it, nearly constant B, reversed field, tokamak
  real(r8), parameter :: p(6, 5) = reshape([w, 1e-2_r8, w, 1e6_r8, 1._r8, 60._r8, &
       w, 1e-2_r8, 0.7_r8*w, 1e6_r8, 1._r8, 60._r8, w, 0._r8, 1.02_r8*w, 1e6_r8, 1e-2_r8, 60._r8, &
       w, 1e-3_r8, -1.4_r8*w, 1e6_r8, -1.5_r8, 100._r8, 2.3e8_r8, 0._r8, 2.5e8_r8, 7e5_r8, 6e-2_r8, 45._r8], [6, 5])
  type(gradz_t) :: g
  real(r8) :: r(3), kz(1), z(1, 6), e, top
  complex(r8) :: d(0:2)
  integer :: is, i, l, half
  do is = 1, size(p, 2)
     call gradz_make(g, 3, p(1, is), p(2, is), p(3, is), p(4, is), p(5, is), p(6, is))
     e = 0; top = 0
     do i = 1, k
        call random_number(r)
        kz = (2*r(1) - 1)**3*p(6, is)
        l = 1 + int(3*r(2)); if (r(3) < 0.5_r8) l = -l
        half = merge(1, -1, mod(i, 2) == 0)
        call gradz(g, 1, 1, kz, l, half, z)
        call direct(p(:, is), kz(1), l, half, d)
        e = max(e, maxval(abs(cmplx(z(1, 1::2), z(1, 2::2), r8) - d))); top = max(top, maxval(abs(d)))
     end do
     print '(a, i2, a, es9.1, a, f6.2, a, i5)', 'set', is, ': max abs error', e, '   largest value', top, '   nodes', 2*g%n + 1
  end do

contains

  subroutine direct(p, k, l, half, d)
    real(r8), intent(in) :: p(6), k
    integer, intent(in) :: l, half
    complex(r8), intent(out) :: d(0:2)
    complex(r8), parameter :: zi = (0._r8, 1._r8)
    integer, parameter :: n = 100000
    real(r8) :: lp, kap, b, tm, dt, t, y, psi, a
    complex(r8) :: f
    integer :: i
    lp = half*l*p(3)*p(5)                                    ! gradient of l omega_c
    kap = sqrt(abs(lp)/(2*p(4)))
    b = sign(1._r8, lp)*k/kap
    if (b < 7) tm = (b + sqrt(b*b + 60))/2/(kap*p(4))
    if (b >= 7) tm = (b - sqrt(b*b - 40))/2/(kap*p(4))
    dt = tm/n
    d = 0
    do i = 0, n
       t = i*dt
       y = p(4)*t*(k - lp*t/2)
       psi = half*p(5)*(-k*t**2/4 + lp*t**3/12)*p(4)**2
       f = exp(zi*(p(1)*cmplx(1._r8, p(2), r8) - l*p(3))*t - y*y/4)/(1 - zi*psi)**(abs(l) + 1)*dt
       if (i == 0 .or. i == n) f = f/2
       a = (7 - b)/2
       if (b > 5 .and. b < 7 .and. t*kap*p(4) > b/2) f = f*a*a*(3 - 2*a)
       d = d + f*[cmplx(1, 0, r8), -zi*y/2, cmplx(0.5_r8 - y*y/4, 0, r8)]
    end do
    d = zi*p(4)*k*d
  end subroutine direct

end program gradient_z_check
