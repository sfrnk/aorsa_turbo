! Flux surface average of the absorbed power from the quasilinear coefficients,
!
!   wdot = -4 pi E_max / (dl/B) * integral of (B df/du + C df/dtheta) / u over the midplane velocities,
!
! to compare with wdot from ql_operator.f90.
module wdot_check_mod
  implicit none
  private
  public :: wdot_qlcheck

contains

  ! uperp_cql, upara_cql and vc_mks_cql (the velocity for u = 1) are for a distribution from CQL3D
  ! (ndist = 1). For a Maxwellian species vc is 3 thermal velocities of the flux surface.
  subroutine wdot_qlcheck(wdot_check, nnoderho, nrhodim, bqlavg, cqlavg, xm, xktavg, ndist, nupar, nuper, &
       n_psi, n_psi_dim, uperp_cql, upara_cql, vc_mks_cql, df_cql_uprp, df_cql_uprl, rhon, rho_a, dldbavg)
    integer, intent(in) :: nnoderho, nrhodim, ndist, nupar, nuper, n_psi, n_psi_dim
    real, intent(out) :: wdot_check(nrhodim)
    real, intent(in), dimension(nuper, nupar, nnoderho) :: bqlavg, cqlavg
    real, intent(in) :: xm, xktavg(nnoderho), vc_mks_cql, rhon(nrhodim), rho_a(n_psi_dim), dldbavg(nrhodim)
    real, intent(in) :: uperp_cql(nuper), upara_cql(nupar)
    real, intent(in), dimension(nuper, nupar, n_psi_dim) :: df_cql_uprp, df_cql_uprl
    real, parameter :: pi = 3.141592653597932384, e = 1.6e-19
    real, dimension(nuper, nupar) :: dfduper, dfdupar, wdot_int
    real :: uperp(nuper), upara(nupar), alpha, vc, enorm, u, dfdu, dfdth
    integer :: n, m, k

    uperp = uperp_cql
    upara = upara_cql
    if (ndist == 0) then
       uperp = [(real(n-1)/real(nuper-1), n = 1, nuper)]
       upara = [(-1.0 + 2.*(real(m-1)/real(nupar-1)), m = 1, nupar)]
    end if
    vc = vc_mks_cql
    do k = 1, nnoderho
       alpha = sqrt(2.0*xktavg(k)/xm)
       if (ndist == 0) vc = 3.0*alpha
       enorm = 0.5*xm*vc**2/e
       if (ndist == 0) then
          call maxwell_dist(vc/alpha, uperp, upara, dfduper, dfdupar)
       else
          call cql3d_dist(rho_a(1:n_psi), rhon(k), df_cql_uprp, df_cql_uprl, dfduper, dfdupar)
       end if
       do n = 1, nuper
          do m = 1, nupar
             u = sqrt(uperp(n)**2 + upara(m)**2)
             if (u == 0.0) u = 1.0e-08
             dfdu = (uperp(n)*dfduper(n, m) + upara(m)*dfdupar(n, m))/u
             dfdth = upara(m)*dfduper(n, m) - uperp(n)*dfdupar(n, m)
             wdot_int(n, m) = (bqlavg(n, m, k)*dfdu + cqlavg(n, m, k)*dfdth)/u
          end do
       end do
       wdot_check(k) = -4.0*pi*e*enorm/dldbavg(k)*velocity_integral(wdot_int, uperp, upara)
    end do
  end subroutine wdot_qlcheck

  ! Integral of f u_perp over u_perp and u_par
  real function velocity_integral(f, uperp, upara) result(s)
    real, intent(in) :: f(:, :), uperp(:), upara(:)
    real :: duperp, dupara
    integer :: n, m
    duperp = (uperp(size(uperp)) - uperp(1))/(size(uperp) - 1)
    dupara = (upara(size(upara)) - upara(1))/(size(upara) - 1)
    s = 0.0
    do n = 1, size(uperp) - 1
       do m = 1, size(upara) - 1
          s = s + (f(n, m) + f(n+1, m) + f(n, m+1) + f(n+1, m+1))/4.0*uperp(n)*duperp*dupara
       end do
    end do
  end function velocity_integral

  ! Derivatives of a Maxwellian. u0: vc over the thermal velocity
  subroutine maxwell_dist(u0, uperp, upara, dfduper, dfdupar)
    real, intent(in) :: u0, uperp(:), upara(:)
    real, intent(out), dimension(:, :) :: dfduper, dfdupar
    real, parameter :: pi = 3.141592653597932384
    real :: fnorm, u02, u2, f
    integer :: n, m
    fnorm = u0**3/pi**1.5
    u02 = u0**2
    do n = 1, size(uperp)
       do m = 1, size(upara)
          u2 = uperp(n)**2 + upara(m)**2
          f = fnorm*exp(-u2*u02)
          dfduper(n, m) = f*(-2.0*uperp(n)*u02)
          dfdupar(n, m) = f*(-2.0*upara(m)*u02)
       end do
    end do
  end subroutine maxwell_dist

  ! Derivatives of a distribution from CQL3D at rho, between its flux surfaces rho_a
  subroutine cql3d_dist(rho_a, rho, df_uprp, df_uprl, dfduper, dfdupar)
    real, intent(in) :: rho_a(:), rho, df_uprp(:, :, :), df_uprl(:, :, :)
    real, intent(out), dimension(:, :) :: dfduper, dfdupar
    integer :: i, k, n
    n = size(rho_a)
    k = 1
    do i = 1, n - 1
       if (rho >= rho_a(i) .and. rho < rho_a(i+1)) k = i
    end do
    if (rho >= rho_a(n)) then
       dfduper = df_uprp(:, :, n)
       dfdupar = df_uprl(:, :, n)
    else
       dfduper = df_uprp(:, :, k) + (df_uprp(:, :, k+1) - df_uprp(:, :, k))*(rho - rho_a(k))/(rho_a(k+1) - rho_a(k))
       dfdupar = df_uprl(:, :, k) + (df_uprl(:, :, k+1) - df_uprl(:, :, k))*(rho - rho_a(k))/(rho_a(k+1) - rho_a(k))
    end if
  end subroutine cql3d_dist

end module wdot_check_mod
