!     Conductivity of one species for one mode at one grid point, for the
!     options that sigma_kernel.f90 and dist_kernel.f90 do not have
!     (old_sigma in aorsa2dMain.F). Also the average of a CQL3D distribution
!     over rho and the value of a function on the midplane.

      module sigma_mod
*     ------------------------------------------------------------------
*     s(a,b): conductivity, a and b = alpha, beta (perpendicular), b
*     sig(0:5): the same in the Stix frame, in Swanson's notation
*     u(a,:): unit vector a in the lab frame (x, y, phi)
*     l: harmonic of the cyclotron frequency, from -lmax to lmax
*     ------------------------------------------------------------------
      use zfun_mod
      use aorsa2din_mod, only: eqtype
      implicit none
      private
      public :: local_wave_vector, sigmad_cql3d, sigmah_slow, dkw,
     &   delta_

      integer, parameter :: lmaxdim = 99
      real, parameter :: xme = 9.11e-31
      complex, parameter :: zi = cmplx(0.0, 1.0)

      contains

*     ==================================================================
*     Wave vector in the local frame
*     ==================================================================
      subroutine local_wave_vector(u, xkx, xky, xkphi, upshift,
     &   xk_cutoff, kperp_max, xkalp, xkbet, xkprl, xkperp)
      real, intent(in) :: u(3,3), xkx, xky, xkphi, xk_cutoff, kperp_max
      integer, intent(in) :: upshift
      real, intent(out) :: xkalp, xkbet, xkprl, xkperp
      real :: akprl_min
      common/upcom/akprl_min

      xkalp = u(1,1) * xkx + u(1,2) * xky + u(1,3) * xkphi
      xkbet = u(2,1) * xkx + u(2,2) * xky + u(2,3) * xkphi
      xkprl = u(3,1) * xkx + u(3,2) * xky + u(3,3) * xkphi
      xkperp = sqrt(xkalp**2 + xkbet**2)

*     Optional: leave out the upshift of k_par (for upshift = -1 only at
*     large k_perp)
      if (upshift .eq. 0 .or.
     &    upshift .eq. -1 .and. xkperp .gt. xk_cutoff)
     &   xkprl = u(3,3) * xkphi

      if (xkprl  .eq. 0.0) xkprl  = 1.0e-08
      if (xkperp .eq. 0.0) xkperp = 1.0e-08

*     Optional: do not allow k_par to be 0
      if (upshift .eq. -2 .and. abs(xkprl) .lt. akprl_min)
     &   xkprl = sign(akprl_min, xkprl)

      if (xkperp .gt. kperp_max) then
         write (6, *)"xkperp gt kperp_max"
         write (15, *)"xkperp gt kperp_max"
      end if
      end subroutine local_wave_vector

*     ==================================================================
*     Functions Z0, Z1, Z2 of all harmonics, with the sign changes for
*     k_par < 0.
*     collisions: use the collision frequency xnuomg * omgrf
*     gamma_min: lower limit of the broadening by the gradient of B
*     ==================================================================
      subroutine z_functions(lmax, nzfun, xm, xnuomg, alpha, omgc,
     &   omgrf, xkprl, gradprlb, bmod, collisions, gamma_min,
     &   zetal, gammab, z0, z1, z2)
      integer, intent(in) :: lmax, nzfun
      real, intent(in) :: xm, xnuomg, alpha, omgc, omgrf, xkprl,
     &   gradprlb, bmod, gamma_min
      logical, intent(in) :: collisions
      complex, intent(out), dimension(-lmax:lmax) :: zetal, z0, z1, z2
      real, intent(out) :: gammab(-lmax:lmax)
      real :: nu_coll, gamma_coll, sgn_kprl
      complex :: omgrfc
      integer :: l

      nu_coll =  .01 * omgrf
      omgrfc = omgrf * (1. + zi * xnuomg)
      sgn_kprl = sign(1.0, xkprl)

      do l = -lmax, lmax
         if (collisions) then
            zetal(l) = (omgrfc - l * omgc) / (xkprl * alpha)
         else
            zetal(l) = (omgrf  - l * omgc) / (xkprl * alpha)
         end if

         gammab(l) = broadening(l, xm, alpha, omgc, xkprl,
     &                          gradprlb, bmod, gamma_min)
         gamma_coll = nu_coll / (abs(xkprl) * alpha)

         select case (nzfun)
         case (0)
            call z_approx(sgn_kprl, zetal(l), 0.0,
     &                                       z0(l), z1(l), z2(l))
         case (1)
            call z_approx(sgn_kprl, zetal(l), gammab(l),
     &                                       z0(l), z1(l), z2(l))
         case (2)
            call z_smithe(sgn_kprl, zetal(l), gammab(l),
     &                                       z0(l), z1(l), z2(l))
         case (3)
            call z_table(sgn_kprl, zetal(l), gammab(l), gamma_coll,
     &                                       z0(l), z1(l), z2(l))
         end select
      end do
      end subroutine z_functions

*     ==================================================================
*     Broadening of harmonic l by the gradient of B; none for electrons
*     ==================================================================
      real function broadening(l, xm, alpha, omgc, xkprl, gradprlb,
     &   bmod, gamma_min)
      integer, intent(in) :: l
      real, intent(in) :: xm, alpha, omgc, xkprl, gradprlb, bmod,
     &   gamma_min
      broadening = abs(l * omgc / (2.0 * alpha * xkprl**2)
     &                                           * gradprlb / bmod)
      if (xm .eq. xme) broadening = 0.0
      if (broadening .lt. gamma_min) broadening = gamma_min
      end function broadening

*     ==================================================================
*     k_par with Brambilla's broadening by the gradient of B, gamma is
*     that of l = 1
*     ==================================================================
      real function broadened_kprl(xkprl, gamma)
      real, intent(in) :: xkprl, gamma
      real :: fgam, y
      real, parameter :: y0 = 1.5

      fgam = 1.0
      if (gamma .gt. 1.0e-05) then
         if (xkprl .ge. 0.0) then
            y = y0
            fgam = (sqrt(1. +  4. * gamma * y) - 1.)
     &         / (2. * gamma * y)
         else
            y = y0
            if (1. - 4. * gamma * y0 .lt. 0.0) y = - y0
            fgam = (1. - sqrt(1. -  4. * gamma * y) )
     &         / (2. * gamma * y)
         end if
      end if
      broadened_kprl = xkprl / fgam
      end function broadened_kprl

*     ==================================================================
*     Conductivity of electrons (if the tables are present) or ions, for a
*     Maxwellian (ndist = 0) or a CQL3D distribution (ndist = 1).
*
*     Electrons differ from ions in four ways:
*     - collisions count only for rho > 1, except in a mirror
*     - no lower limit of the broadening by the gradient of B
*     - with use_new_z2 the functions Z of l = 0 come from the tables
*     - sige3_new, if not 0, replaces the term l = 0 of s(3,3)
*
*     first: first mode for this species and grid point. The integrals over
*     the CQL3D distribution are then calculated and kept.
*     xkprl: with a CQL3D distribution, the broadened k_par on return
*     ==================================================================
      subroutine sigmad_cql3d(first, rho, rho_a, gradprlb, bmod, bmod0,
     &   xm, q, xn, xnuomg, xkt, omgc, omgp2, lmax, nzfun, nphi, capr,
     &   s, delta0, ndist, nupar, nuper, n_psi, n_psi_dim,
     &   UminPara, UmaxPara, UPERP, UPARA, vc_mks,
     &   df_cql_uprp, df_cql_uprl, nbessj, nkperp, eps0, omgrf, xk0,
     &   kperp_max, upshift, damping, xk_cutoff,
     &   xkprl, xkperp, xkalp, xkbet,
     &   ntable, mtable, nmax, mmax, z0_table, z1_table, z2_table,
     &   zetai_table, dKdL_table, dKdL_giv, use_new_z2, sige3_new)

      logical, intent(in) :: first
      real, intent(in) :: rho, gradprlb, bmod, bmod0, xm, q, xn, xnuomg,
     &   xkt, omgc, omgp2, capr, delta0, UminPara, UmaxPara, vc_mks,
     &   eps0, omgrf, xk0, kperp_max, damping, xk_cutoff,
     &   xkperp, xkalp, xkbet
      real, intent(inout) :: xkprl
      integer, intent(in) :: lmax, nzfun, nphi, ndist, nupar, nuper,
     &   n_psi, n_psi_dim, nbessj, nkperp, upshift, ntable, mtable
      complex, intent(out) :: s(3,3)
      real, intent(in) :: rho_a(n_psi_dim), UPERP(nuper), UPARA(nupar)
      real, intent(in), dimension(nuper, nupar, n_psi_dim) ::
     &   df_cql_uprp, df_cql_uprl
      integer, intent(in), optional :: nmax, mmax
      complex, intent(in), dimension(ntable, mtable), optional ::
     &   z0_table, z1_table, z2_table
      real, intent(in), optional :: zetai_table(ntable),
     &   dKdL_table(mtable), dKdL_giv
      logical, intent(in), optional :: use_new_z2
      complex, intent(in), optional :: sige3_new

      complex, dimension(-lmax:lmax) :: zetal, z0, z1, z2
      real :: gammab(-lmax:lmax), alpha, gamma_min, kr, step
      complex :: sig(0:5), sig3_l0
      logical :: electrons, collisions

      electrons = present(z0_table)
      collisions = .true.
      if (electrons) collisions = eqtype .eq. 'mirror' .or. rho .gt. 1.0
      gamma_min = 0.01
      if (electrons) gamma_min = 0.0

      alpha = sqrt(2. * xkt / xm)

      if (ndist .eq. 0) then
         call z_functions(lmax, nzfun, xm, xnuomg, alpha, omgc,
     &      omgrf, xkprl, gradprlb, bmod, collisions, gamma_min,
     &      zetal, gammab, z0, z1, z2)
         sig3_l0 = 0.0
         if (electrons) then
            if (nzfun .eq. 1 .and. use_new_z2) call z_approx_e(
     &         sign(1.0, xkprl), zetal(0), gammab(0),
     &         z0(0), z1(0), z2(0), zetai_table,
     &         dKdL_table, z0_table, z1_table, z2_table,
     &         dKdL_giv, nmax, mmax, ntable, mtable)
            sig3_l0 = sige3_new
         end if
         call maxwellian_sigma(lmax, alpha, omgc, omgp2, eps0, xkprl,
     &      xkperp, z0, z1, z2, sig3_l0, sig)
      else
         if (upshift .ne. 0) xkprl = broadened_kprl(xkprl,
     &      broadening(1, xm, alpha, omgc, xkprl, gradprlb, bmod,
     &                 gamma_min))
         call cql3d_sigma(first, rho, rho_a, bmod0 / bmod,
     &      xm, q, xn, omgc, nphi / capr, nupar, nuper, n_psi,
     &      n_psi_dim, UminPara, UmaxPara, UPERP, UPARA, vc_mks,
     &      df_cql_uprp, df_cql_uprl, nbessj, nkperp, kperp_max,
     &      eps0, omgrf, xkprl, xkperp, sig)
      end if

*     artificial absorption
      sig(1) = sig(1) + delta0 * eps0 * omgrf * xkperp**2 / xk0**2
      sig(3) = sig(3) + delta0 * eps0 * omgrf * xkperp**2 / xk0**2

*     damping of the electrons at large k_perp
      kr = xkperp / xk_cutoff
      step = damping * kr**16 / (1. + kr**16)
      if (xm .eq. xme) sig(3) = sig(3) * (1.0 + step)

      call rotate(sig, xkalp, xkbet, s)
      end subroutine sigmad_cql3d

*     ==================================================================
*     Swanson's rotation about B, from k_beta = 0 to the direction of k
*     ==================================================================
      subroutine rotate(sig, xkalp, xkbet, s)
      complex, intent(in) :: sig(0:5)
      real, intent(in) :: xkalp, xkbet
      complex, intent(out) :: s(3,3)

      s(1,1) = sig(1) + sig(0) * xkbet**2
      s(1,2) = sig(2) - sig(0) * xkbet * xkalp
      s(1,3) = sig(4) * xkalp + sig(5) * xkbet

      s(2,1) = - sig(2) - sig(0) * xkbet * xkalp
      s(2,2) =   sig(1) + sig(0) * xkalp**2
      s(2,3) =   sig(4) * xkbet - sig(5) * xkalp

      s(3,1) = sig(4) * xkalp - sig(5) * xkbet
      s(3,2) = sig(4) * xkbet + sig(5) * xkalp
      s(3,3) = sig(3)
      end subroutine rotate

*     ==================================================================
*     Maxwellian distribution
*     sig3_l0: replaces the term l = 0 of sig(3), if it is not 0
*     ==================================================================
      subroutine maxwellian_sigma(lmax, alpha, omgc, omgp2, eps0, xkprl,
     &   xkperp, z0, z1, z2, sig3_l0, sig)
      integer, intent(in) :: lmax
      real, intent(in) :: alpha, omgc, omgp2, eps0, xkprl, xkperp
      complex, intent(in), dimension(-lmax:lmax) :: z0, z1, z2
      complex, intent(in) :: sig3_l0
      complex, intent(out) :: sig(0:5)
      complex, dimension(0:lmaxdim) :: exil, exilp, exilovergam
      complex :: zieps0, gamma, al, bl, cl, sig3l
      real :: rhol
      integer :: l, labs

      zieps0 = zi * eps0
      rhol = alpha / omgc
      gamma = 0.5 * xkperp**2 * rhol**2
      call besiexp(gamma, lmax, exil, exilp, lmaxdim, exilovergam)

      sig = 0.0
      do l = -lmax, lmax
         labs = abs(l)

         al = 1.0 / (xkprl * alpha) * z0(l)
         bl = 1.0 / (xkprl * alpha) * z1(l)
         cl = 1.0 / (xkprl * alpha) * z2(l)

         sig(0) = sig(0) - zieps0 * omgp2 * rhol**2
     &                              * (exil(labs) - exilp(labs)) * al
         sig(1) = sig(1) - zieps0 * omgp2 * l**2
     &                              * exilovergam(labs) * al
         sig(2) = sig(2) - eps0 * omgp2 * l
     &                              * (exil(labs) - exilp(labs)) * al
         sig3l = - zieps0 * omgp2 * 2.0 * exil(labs) * cl
         if (l .eq. 0 .and. sig3_l0 .ne. 0.0) sig3l = sig3_l0
         sig(3) = sig(3) + sig3l
         sig(4) = sig(4) - zieps0 * omgp2 * rhol * l
     &                              * exilovergam(labs) * bl
         sig(5) = sig(5) - eps0 * omgp2 * rhol
     &                              * (exil(labs) - exilp(labs)) * bl
      end do
      end subroutine maxwellian_sigma

*     ==================================================================
*     CQL3D distribution ("funky METS calls for non Maxwellian")
*     bratio0: B on the midplane over B here
*     ==================================================================
      subroutine cql3d_sigma(first, rho, rho_a, bratio0,
     &   xm, q, xn, omgc, xkphi, nupar, nuper, n_psi,
     &   n_psi_dim, UminPara, UmaxPara, UPERP, UPARA, vc_mks,
     &   df_cql_uprp, df_cql_uprl, nbessj, nkperp, kperp_max,
     &   eps0, omgrf, xkprl, xkperp, sig)
      logical, intent(in) :: first
      real, intent(in) :: rho, bratio0, xm, q, xn, omgc, xkphi,
     &   UminPara, UmaxPara, vc_mks, kperp_max, eps0, omgrf,
     &   xkprl, xkperp
      integer, intent(in) :: nupar, nuper, n_psi, n_psi_dim, nbessj,
     &   nkperp
      real, intent(in) :: rho_a(n_psi_dim), UPERP(nuper), UPARA(nupar)
      real, intent(in), dimension(nuper, nupar, n_psi_dim) ::
     &   df_cql_uprp, df_cql_uprl
      complex, intent(out) :: sig(0:5)

*     derivatives of the distribution here, kept from the first mode on
      real, allocatable, save, dimension(:,:) :: dfduper, dfdupar
      real, dimension(nuper, nupar) :: dfduper0, dfdupar0
      real :: XI1(nuper), JNXI1(nuper, nbessj)
      real :: bratio, K1(3), ENORM, ZSPEC, ASPEC, BMAG
      complex :: WSPEC(3,3), factor
      integer :: NSBESSJ, IFAIL

      Enorm = 0.5 * xm * vc_mks**2 / 1.6e-19
      K1 = [xkperp, 0.0, xkprl]
      ZSPEC = q / 1.6e-19
      ASPEC = xm / 1.67e-27
      BMAG = omgc * (xm / q)
      NSBESSJ = 2 * NBESSJ + 8
      bratio = min(bratio0, 1.0)

      if (first) then
         call cql3d_dist(nupar, nuper, n_psi,
     &              n_psi_dim, rho_a, rho,
     &              UminPara, UmaxPara,
     &              df_cql_uprp, df_cql_uprl,
     &              UPERP, UPARA, DFDUPER0, DFDUPAR0)
         if (allocated(dfduper)) deallocate(dfduper, dfdupar)
         allocate(dfduper(nuper, nupar), dfdupar(nuper, nupar))
         call map_off_midplane

         if (nkperp .ne. 0) call new_integrals(.true.)
      end if

      if (nkperp .eq. 0) then
*        no interpolation in k_perp
         call WMATPRECALC_AORSA(ZSPEC, ASPEC, ENORM, BMAG, xkperp,
     &                UPERP, NUPER, NBESSJ, NSBESSJ, XI1, JNXI1, IFAIL)
         call GETNONMAX_SIGMA_AORSA_NEW(omgrf,
     &                       ZSPEC, ASPEC, xn, BMAG,
     &                       K1, XI1, JNXI1,
     &                       K1, XI1, JNXI1, NBESSJ,
     &                       Enorm, UminPara, UmaxPara,
     &                       NUPAR, NUPER, UPERP, UPARA,
     &                       DFDUPER, DFDUPAR,
     &                       WSPEC, IFAIL)
      else
         call new_integrals(.false.)
      end if

      factor = cmplx(0., -omgrf * eps0)
      sig = 0.0
      sig(1) = WSPEC(1,1) * factor
      sig(2) = WSPEC(1,2) * factor
      sig(3) = WSPEC(3,3) * factor
      if (xkperp .gt. 0.01) then
         sig(4) = WSPEC(3,1) / xkperp * factor
         sig(5) = WSPEC(3,2) / xkperp * factor
         sig(0) = (WSPEC(2,2) * factor - sig(1)) / xkperp**2
      end if

      contains

      subroutine new_integrals(l_first)
      logical, intent(in) :: l_first
      logical :: calculate
      calculate = l_first
      call GETNONMAXSIGMA_AORSA_NEWi(omgrf,
     &                       ZSPEC, ASPEC, xn, BMAG,
     &                       K1, XI1, JNXI1,
     &                       K1, XI1, JNXI1, NBESSJ,
     &                       Enorm, UminPara, UmaxPara,
     &                       NUPAR, NUPER, UPERP, UPARA,
     &                       DFDUPER, DFDUPAR,
     &                       WSPEC, IFAIL,
     &                       calculate, .true., kperp_max, nkperp,
     &                       xkphi)
      end subroutine new_integrals

*     from the midplane to here, by conservation of energy and magnetic
*     moment
      subroutine map_off_midplane
      real :: duperp, dupara, argd, uperp0, upara0, zeta, eta, d1, d2
      integer :: ni, mi, ni0, mi0

      dfduper = 0.0
      dfdupar = 0.0
      if (bratio .lt. 0.0) return
      duperp = uperp(nuper) / (nuper - 1)
      dupara = 2.0 * upara(nupar) / (nupar - 1)

      do ni = 1, nuper
         do mi = 1, nupar
            argd = uperp(ni)**2 * (1. - bratio) + upara(mi)**2
            if (argd .le. 0.0) argd = 1.0e-06
            uperp0 = uperp(ni) * sqrt(bratio)
            upara0 = sign(1.0, upara(mi)) * sqrt(argd)
            if (upara0 .lt. upara(1) .or. upara0 .gt. upara(nupar)
     &          .or. upara0 .eq. 0.0) cycle

            ni0 = int((uperp0 - uperp(1)) / duperp) + 1
            mi0 = int((upara0 - upara(1)) / dupara) + 1
            zeta = (uperp0 - (uperp(1) + (ni0 - 1) * duperp)) / duperp
            eta  = (upara0 - (upara(1) + (mi0 - 1) * dupara)) / dupara
            d1 = between(dfduper0, ni0, mi0, zeta, eta)
            d2 = between(dfdupar0, ni0, mi0, zeta, eta)

            dfdupar(ni, mi) = d2 * upara(mi) / upara0
            dfduper(ni, mi) = d1 * sqrt(bratio)
     &                      + d2 * uperp(ni) / upara0 * (1.0 - bratio)
         end do
      end do
      end subroutine map_off_midplane

*     bilinear interpolation; on the last lines of the mesh, the value there
      real function between(f, n, m, zeta, eta)
      real, intent(in) :: f(nuper, nupar), zeta, eta
      integer, intent(in) :: n, m
      real :: b, c, d
      between = f(n, m)
      if (n .ge. nuper .or. m .ge. nupar) return
      b = f(n+1, m) - f(n, m)
      c = f(n, m+1) - f(n, m)
      d = f(n+1, m+1) + f(n, m) - f(n+1, m) - f(n, m+1)
      between = f(n, m) + b * zeta + c * eta + d * zeta * eta
      end function between

      end subroutine cql3d_sigma

*     ==================================================================
*     Derivative of the conductivity in the Stix frame with respect to
*     k_alpha, for the terms of odd order (Maxwellian only)
*     ==================================================================
      subroutine dkw(rho, gradprlb, bmod, xm, xnuomg, xkt, omgc, omgp2,
     &   lmax, nzfun, xkx, xky, nphi, capr, u, eps0, omgrf, kperp_max,
     &   upshift, xk_cutoff, dk)
      real, intent(in) :: rho, gradprlb, bmod, xm, xnuomg, xkt, omgc,
     &   omgp2, xkx, xky, capr, u(3,3), eps0, omgrf, kperp_max,
     &   xk_cutoff
      integer, intent(in) :: lmax, nzfun, nphi, upshift
      complex, intent(out) :: dk(3,3)

      complex, dimension(-lmax:lmax) :: zetal, z0, z1, z2
      complex, dimension(0:lmaxdim) :: exil, exilp, exilovergam
      real :: gammab(-lmax:lmax), alpha, rhol
      real :: xkalp, xkbet, xkprl, xkperp
      complex :: zieps0, gamma, al, bl, cl, dl(3,3)
      integer :: l, labs

      call local_wave_vector(u, xkx, xky, nphi / capr, upshift,
     &   xk_cutoff, kperp_max, xkalp, xkbet, xkprl, xkperp)

      zieps0 = zi * eps0
      alpha = sqrt(2. * xkt / xm)
      rhol = alpha / omgc

      call z_functions(lmax, nzfun, xm, xnuomg, alpha, omgc,
     &   omgrf, xkprl, gradprlb, bmod, rho .gt. 1.0, 0.01,
     &   zetal, gammab, z0, z1, z2)

      gamma = 0.5 * xkperp**2 * rhol**2
      call besiexp(gamma, lmax, exil, exilp, lmaxdim, exilovergam)

      dk = 0.0
      do l = -lmax, lmax
         labs = abs(l)

         al = 1.0 / (xkprl * alpha) * z0(l)
         bl = 1.0 / (xkprl * alpha) * z1(l)
         cl = 1.0 / (xkprl * alpha) * z2(l)

         dl(1,1) = -zieps0 * omgp2 * l**2 / xkperp * (exilp(labs)
     &      - exil(labs) * (1. + 1. / gamma) ) * al

         dl(1,2) =  eps0 * omgp2 * l / xkperp * (
     &      (2. * gamma + l**2 / gamma + 1.) * exil(labs)
     &      - ( 1. + 2. * gamma) * exilp(labs)   ) * al

         dl(1,3) = -zieps0 * omgp2 * rhol * l * (exilp(labs)
     &      - exil(labs) - exil(labs) / gamma) * bl

         dl(2,1) =  -eps0 * omgp2 * l / xkperp * (
     &      (2. * gamma + l**2 / gamma - 1.) * exil(labs)
     &      - ( 1. + 2. * gamma) * exilp(labs)   ) * al

         dl(2,2) = zieps0 * omgp2 / xkperp * (
     &      exil(labs) * (3. * l**2 - 2. * gamma + l**2 / gamma
     &      + 4. * gamma**2)  - exilp(labs)* (l**2 + 4. * gamma**2) )
     &      * al

         dl(2,3) =  eps0 * omgp2 * rhol * (
     &      (1. - l**2 / gamma - 2. * gamma) * exil(labs)
     &      + ( 1. + 2. * gamma) * exilp(labs)   ) * bl

         dl(3,1) = -zieps0 * omgp2 * rhol *
     &                l * (exilp(labs) - exil(labs)) * bl

         dl(3,2) = - eps0 * omgp2 * rhol * (
     &      ( -l**2 / gamma - 2. * gamma) * exil(labs)
     &      + 2. * gamma * exilp(labs)   ) * bl

         dl(3,3) = -zieps0 * omgp2 * xkperp * rhol**2
     &                  * (exilp(labs) - exil(labs)) * cl

         dk = dk + dl * sign(1.0, xkalp)
      end do
      end subroutine dkw

*     ==================================================================
*     Coefficients of E_alpha, E_beta and E_b in the density fluctuation
*     of the electrons
*     ==================================================================
      subroutine delta_(delta, rho, gradprlb, bmod, xm, q, xnuomg, xkt,
     &   omgc, omgp2, lmax, nzfun, eps0, omgrf, xkprl, xkperp,
     &   z0_table, z1_table, z2_table, zetai_table, dKdL_table,
     &   dKdL_giv, nmax, mmax, use_new_z2, ntable, mtable)
      complex, intent(out) :: delta(3)
      real, intent(in) :: rho, gradprlb, bmod, xm, q, xnuomg, xkt, omgc,
     &   omgp2, eps0, omgrf, xkprl, xkperp
      integer, intent(in) :: lmax, nzfun, nmax, mmax, ntable, mtable
      complex, intent(in), dimension(ntable, mtable) ::
     &   z0_table, z1_table, z2_table
      real, intent(in) :: zetai_table(ntable), dKdL_table(mtable),
     &   dKdL_giv
      logical, intent(in) :: use_new_z2

      complex, dimension(-lmax:lmax) :: zetal, z0, z1, z2
      complex, dimension(0:lmaxdim) :: exil, exilp, exilovergam
      real :: gammab(-lmax:lmax), alpha, rhol
      complex :: zieps0, gamma
      integer :: l, labs

      zieps0 = zi * eps0
      alpha = sqrt(2. * xkt / xm)
      rhol = alpha / omgc

      call z_functions(lmax, nzfun, xm, xnuomg, alpha, omgc,
     &   omgrf, xkprl, gradprlb, bmod, rho .gt. 1.0, 0.01,
     &   zetal, gammab, z0, z1, z2)
      if (nzfun .eq. 1 .and. use_new_z2) call z_approx_e(
     &   sign(1.0, xkprl), zetal(0), gammab(0),
     &   z0(0), z1(0), z2(0), zetai_table,
     &   dKdL_table, z0_table, z1_table, z2_table,
     &   dKdL_giv, nmax, mmax, ntable, mtable)

      gamma = 0.5 * xkperp**2 * rhol**2
      call besiexp(gamma, lmax, exil, exilp, lmaxdim, exilovergam)

      delta = 0.0
      do l = -lmax, lmax
         labs = abs(l)
         delta(1) = delta(1) - zieps0 / q * omgp2 / omgrf**2 * zetal(0)
     &      * xkperp * l * exilovergam(labs)  * omgrf / omgc * z0(l)
         delta(2) = delta(2) - zieps0 / q * omgp2 / omgrf**2 * zetal(0)
     &      * zi * xkperp * omgrf /omgc * (exilp(labs) - exil(labs))
     &      * z0(l)
         delta(3) = delta(3) - zieps0 / q * omgp2 / omgrf**2 * zetal(0)
     &      * xkprl * 2.0 * zetal(0) * exil(labs) * z1(l)
      end do
      end subroutine delta_

*     ==================================================================
*     Slowing-down distribution
*     ==================================================================
      subroutine sigmah_slow(xm, q, eslow, omgc, omgp2, lmax,
     &   xkx, xky, xkphi, u, xkte, zeff, omgrf, s)
      real, intent(in) :: xm, q, eslow, omgc, omgp2, xkx, xky, xkphi,
     &   u(3,3), xkte, zeff, omgrf
      integer, intent(in) :: lmax
      complex, intent(inout) :: s(3,3)
      complex :: sig(0:5), t(3,3)
      real :: valpha, velect, xkalp, xkbet, xkprl, xkperp

      valpha = sqrt(2. * eslow / xm)
      velect = sqrt(2.0 * xkte / xme)
      if (velect .eq. 0.0) return

      xkalp = u(1,1) * xkx + u(1,2) * xky + u(1,3) * xkphi
      xkbet = u(2,1) * xkx + u(2,2) * xky + u(2,3) * xkphi
      xkprl = u(3,1) * xkx + u(3,2) * xky + u(3,3) * xkphi
      xkperp = sqrt(xkalp**2 + xkbet**2)

      call sigslo(q, zeff, velect, valpha, omgc, omgp2, omgrf,
     &   t(1,1), t(1,2), t(1,3), t(2,1), t(2,2), t(2,3),
     &   t(3,1), t(3,2), t(3,3), xkprl, xkperp, -lmax, lmax)

      sig(1) = t(1,1)
      sig(2) = t(1,2)
      sig(3) = t(3,3)
      sig(4) = t(1,3) / xkperp
      sig(5) = - t(2,3) / xkperp
      sig(0) = (t(2,2) - sig(1)) / xkperp**2
      call rotate(sig, xkalp, xkbet, s)
      end subroutine sigmah_slow

*     ==================================================================
      subroutine besiexp(gamma, lmax, expbes, expbesp, lmaxdim,
     &   expbesovergam)

      use Complex_Bessel
!     ----------------------------------------------------------
!     Calculates exp(-gamma) times the modified bessel functions
!     (and derivatives) of order up to lmax
!     ----------------------------------------------------------

      implicit none

      integer lmax, nmax, ier, l, lmaxdim, nz
      real gammod
      complex gamma, expbes(0: lmaxdim), expbesp(0: lmaxdim),
     &   expbesovergam(0: lmaxdim),
     &   xil(0: lmaxdim), xilp(0: lmaxdim), exgam

      complex b(100) !jcw magic number

      exgam = exp(-gamma)
      gammod = cabs(gamma)

      nmax = lmax + 1
      call cbesi(gamma, 0.0, 2, nmax+1, b,nz, ier)
      if(ier .ne. 0)write(6,100) ier

      do l = 0, lmax
         xil(l) = b(l+1)
      end do

      do l = 0, lmax
        if(l .eq. 0) xilp(0) = xil(1)
        if(l .ne. 0) xilp(l) = xil(l-1) - l / gamma * xil(l)  !derivative by recurrence
        expbes(l) =  xil(l)  !*exgam JCW bad way to do this
        expbesp(l) = xilp(l) !*exgam
      end do


      do l = 0, lmax
         expbesovergam(l) = expbes(l) / gamma
      end do

  100 format('ier = ', i5, 'cbesi failed')
      return
      end subroutine besiexp

      end module sigma_mod

c
c***************************************************************************
c

      subroutine cql3d_dist(nupar, nuper, n_psi,
     .                       n_psi_dim, rho_a, rho,
     .                       UminPara,UmaxPara,
     .                       df_cql_uprp, df_cql_uprl,
     .                       UPERP, UPARA, DFDUPER, DFDUPAR)

      implicit none
      integer   :: nupar, nuper, n_psi
      integer   :: n_psi_dim

      real   :: UminPara,UmaxPara
      real   :: UPERP(NUPER)
      real   :: UPARA(NUPAR)
      real   :: DFDUPER(NUPER,NUPAR),
     .                      DFDUPAR(NUPER,NUPAR)

      real   :: df_cql_uprp(NUPER, NUPAR, n_psi_dim)
      real   :: df_cql_uprl(NUPER, NUPAR, n_psi_dim)
      real :: f, u2, rho, rho_a(n_psi_dim)

      integer n, m, i_psi, i_psin

      i_psi = 1


      do i_psin = 1, n_psi - 1
         if(rho .ge. rho_a(i_psin)     .and.
     .      rho .lt. rho_a(i_psin + 1))
     .      i_psi = i_psin
      end do


      if(rho .ge. rho_a(n_psi)) i_psi = n_psi


      if(i_psi .lt. n_psi)then
         do n = 1, nuper
            do m = 1, nupar
               DFDUPER(n, m) = df_cql_uprp(n, m, i_psi)
     .            + (df_cql_uprp(n, m, i_psi + 1)
     .                                     - df_cql_uprp(n, m, i_psi))
     .                    * (rho              - rho_a(i_psi))
     .                    / (rho_a(i_psi + 1) - rho_a(i_psi))
               DFDUPAR(n, m) = df_cql_uprl(n, m, i_psi)
     .            + (df_cql_uprl(n, m, i_psi + 1)
     .                                     - df_cql_uprl(n, m, i_psi))
     .                    * (rho              - rho_a(i_psi))
     .                    / (rho_a(i_psi + 1) - rho_a(i_psi))
            end do
         end do
      end if



      if(i_psi .eq. n_psi)then
         do n = 1, nuper
            do m = 1, nupar
               DFDUPER(n, m) = df_cql_uprp(n, m, i_psi)
               DFDUPAR(n, m) = df_cql_uprl(n, m, i_psi)
            end do
         end do
      end if

  310 format(1p6e12.4)
  311 format(i10, 1p6e12.4)


      return
      end subroutine cql3d_dist

c
c***************************************************************************
c

      subroutine midplane(igiven, jgiven, f, fmid, rho,
     &   nxdim, nydim, nnodex, nnodey, capr, r0, f0, jmid)

      implicit none

      integer nxdim, nydim, nnodex, nnodey, i, j, jmid, i0
      integer igiven, jgiven, istart

      real f(nxdim, nydim), fmid, rho(nxdim, nydim), r0, capr(nxdim)
      real rhoij, f0

      rhoij = rho(igiven, jgiven)

      fmid =  0.0
      if (rhoij .gt. 1.0) return


c     DLG: find the first R coord past the axis R=r0
      do i = 1, nnodex
         if(capr(i) .ge. r0)then
            istart = i
            go to 200
         end if
      end do

      stop "ERROR (sigma.f): no capr(i) >= r0?"

  200 continue

c     DLG: for the z slice on the magnetic axis (jmid)
      if(rhoij .ge. rho(istart, jmid)) then

         if(rhoij .lt. rho(istart,jmid)) i0 = istart
         if(rhoij .ge. rho(nnodex,jmid)) then
            write(*,*) 'WARNING (sigma.f) : rhoij > rho(nnodex,jmid)'
            write(*,*) rhoij, rho(nnodex,jmid)
            i0 = nnodex-1
         endif

         do i = istart, nnodex - 1
            if(rhoij .ge. rho(i,   jmid) .and.
     .         rhoij .lt. rho(i+1, jmid)) i0 = i
         end do
         fmid = f(i0, jmid) + (f(i0 + 1, jmid) -   f(i0, jmid))
     .                    / (rho(i0 + 1, jmid) - rho(i0, jmid))
     .                    * (rhoij             - rho(i0, jmid))
      end if


      if(rhoij .lt. rho(istart, jmid)) then
         fmid = f0
     .    + (f(istart, jmid) - f0) / (rho(istart, jmid) - 0.0)
     .             * (rhoij - 0.0)
      end if



  100 format (1i10, 1p8e12.4)
  102 format (2i10)
      return
      end
