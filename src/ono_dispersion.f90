! Dispersion relation of Ono for one mode (kx, ky, k_phi): k_perp**2 of the slow and the fast
! wave on the grid. Cold ions, and electrons with the Z function along B. Only for plots and the
! single pass absorption; the field does not use it.

module ono_dispersion_mod
  use zfun_mod, only: z_approx
  implicit none
  private
  public :: ono_dispersion

  real, parameter :: eps0 = 8.85e-12, xmu0 = 1.26e-06

contains

  ! At one grid point. urot: rotation from the lab frame to (alpha, beta, b).
  ! Output: k_perp**2 of both waves, k_par, and the element P of the dielectric tensor
  subroutine ono_dispersion(omgrf, kv, urot, xkte, xme, omgce, omgci, omgpe2, omgpi2, upshift, xk_cutoff, &
       akprl_min, slow, fast, xkprl, P)
    real, intent(in) :: omgrf, kv(3), urot(3, 3), xkte, xme, omgce, omgci, omgpe2, omgpi2, xk_cutoff, akprl_min
    integer, intent(in) :: upshift
    complex, intent(out) :: slow, fast, P
    real, intent(out) :: xkprl
    real :: clight, xk0, vthe, S, D, xkperp, xkperp2, sgn_kprl, xnprl, deltax
    complex :: z0, z1, z2, zetae, Kzz_e, deltam, aq, bq, cq, sqrt_descr, root1, root2
    ! The gyroradius of the ions, -omgpi2/c**2 v_ti**2 omgrf**2/(omgrf**2 - omgci**2)**2, was never
    ! in the results: v_ti was not set
    complex, parameter :: delta = 0.0

    clight = 1.0/sqrt(eps0*xmu0)
    xk0 = omgrf/clight
    vthe = sqrt(2.0*xkte/xme)

    S = 1.0 - omgpe2/(omgrf**2 - omgce**2) - omgpi2/(omgrf**2 - omgci**2)
    D = omgce/omgrf*omgpe2/(omgrf**2 - omgce**2) + omgci/omgrf*omgpi2/(omgrf**2 - omgci**2)

    xkperp2 = sum(urot(1, :)*kv)**2 + sum(urot(2, :)*kv)**2
    xkperp = sqrt(xkperp2)
    xkprl = sum(urot(3, :)*kv)
    if (upshift == 0 .or. upshift == -1 .and. xkperp > xk_cutoff) xkprl = urot(3, 3)*kv(3)
    if (xkprl == 0.0) xkprl = 1.0e-08
    sgn_kprl = sign(1.0, xkprl)
    if (upshift == -2 .and. abs(xkprl) < akprl_min) xkprl = akprl_min*sgn_kprl
    xnprl = xkprl/xk0

    zetae = omgrf/(xkprl*vthe)
    call z_approx(sgn_kprl, zetae, 0.0, z0, z1, z2)
    Kzz_e = omgpe2/omgrf*2./(xkprl*vthe)*z2
    deltam = omgpe2/omgce**2*vthe/clight**2*omgrf/xkprl*z0
    deltax = xkprl*vthe**2/(2.*clight*omgce)
    P = 1.0 - omgpi2/omgrf**2 + Kzz_e

    ! aq n_perp**4 + bq n_perp**2 + cq = 0
    aq = ((S - xnprl**2) + xnprl**2*(1. + delta**2))*(1. - deltam)
    bq = D**2 - deltax**2*(S - xnprl**2)*Kzz_e**2 - (S - xnprl**2)*(1. - deltam)*P &
         + 2.*deltax*xnprl*(1. + delta)*Kzz_e*D - (S - xnprl**2)**2 &
         - xnprl**2*(1. + delta)**2*(S - xnprl**2)
    cq = ((S - xnprl**2)**2 - D**2)*P
    sqrt_descr = sqrt(bq**2 - 4.*aq*cq)
    root1 = (-bq + sqrt_descr)/(2.*aq)*xk0**2
    root2 = (-bq - sqrt_descr)/(2.*aq)*xk0**2
    if (abs(root1) >= abs(root2)) then
       slow = root1
       fast = root2
    else
       slow = root2
       fast = root1
    end if
  end subroutine ono_dispersion

end module ono_dispersion_mod
