!     Plots of the sum over the toroidal modes (aorsa2dSum.ps) from the
!     files out36, out_swim and, for ndisti2 = 1, out_cql3d.coef2.
!     Compiled with 4-byte default reals.

      subroutine plot(ndisti2)

      use, intrinsic:: iso_fortran_env, only: real64
      use text_io
      use plot_lib

      implicit none

      integer, intent(in):: ndisti2

!     order of the species in out36, and in the first plots
      integer, parameter:: order(6) = [2, 0, 1, 3, 4, 5]
      character(len=9), parameter:: species(0:5) =
     &   [character(len=9) :: 'electrons', 'majority', 'minority',
     &    'species 3', 'species 4', 'species 5']

      integer:: nphi1, nphi2, nt_max, nnoderho, nnodex, nnodey, nphi3d
      integer:: nxplot, nyplot, nuper, nupar, n, k, jmid, khalf
      integer:: i_psi(6)
      integer, allocatable:: kshift(:)
      real:: prfin, two(2), capr_minmax(2), vc_cgs(1)

!     for each toroidal mode
      real, allocatable, dimension(:):: xnphi, cnmod2, pabs, jdriven
!     (rho, species 0 to 6), _int: integrated over rho
      real, allocatable, dimension(:,:):: redotj, redotj_int,
     &   redotj_dvol, wdot, wdot_int, wdot_dvol, wdot_ql
      real, allocatable, dimension(:):: rhon, dvol, xjprl, xjprl_int
!     (R, Z, phi)
      complex, allocatable, dimension(:,:,:):: ealpha, ebeta, eb, ntilda
      real, allocatable, dimension(:,:,:):: ealpha_mod, ebeta_mod, edotj
      real, allocatable:: capr(:), capz(:), phi3d(:), phi3d_shift(:)
      real, allocatable:: rho(:,:)
!     toroidal cross-section
      real, allocatable, dimension(:,:):: ealpha_re, ealpha_im,
     &   capr_plot, power
      real, allocatable:: xplotm(:), yplotm(:)
!     quasilinear coefficients of species 2
      real, allocatable:: uperp(:), upara(:)
      real(real64), allocatable:: bql(:,:,:), cql(:,:,:)

!     -----
!     out36
!     -----
      call get_open('out36')
      call get_integers(nphi1, nphi2, nt_max, nnoderho)
      allocate(xnphi(nt_max), cnmod2(nt_max), pabs(nt_max),
     &   jdriven(nt_max))
      allocate(rhon(nnoderho), dvol(nnoderho), xjprl(nnoderho),
     &   xjprl_int(nnoderho))
      allocate(redotj(nnoderho, 0:6), redotj_int(nnoderho, 0:6),
     &   redotj_dvol(nnoderho, 0:6), wdot(nnoderho, 0:6),
     &   wdot_int(nnoderho, 0:6), wdot_dvol(nnoderho, 0:6),
     &   wdot_ql(nnoderho, 0:6))
      call get_reals(prfin)
      call get_reals(xnphi)
      call get_reals(cnmod2)
      call get_reals(pabs)
      call get_reals(jdriven)
      call get_reals(rhon)
      call get_species(redotj, order)
      call get_species(redotj_int, order)
      call get_reals(xjprl)
      call get_reals(xjprl_int)
      call get_species(wdot, order)
      call get_species(wdot_ql, order)
      call get_species(wdot_int, order)
      call get_reals(dvol)

      call get_integers(nnodex, nnodey, nphi3d)
      allocate(capr(nnodex), capz(nnodey), phi3d(nphi3d),
     &   phi3d_shift(nphi3d), rho(nnodex, nnodey))
      allocate(ealpha(nnodex, nnodey, nphi3d),
     &   ebeta(nnodex, nnodey, nphi3d), eb(nnodex, nnodey, nphi3d),
     &   ntilda(nnodex, nnodey, nphi3d),
     &   ealpha_mod(nnodex, nnodey, nphi3d),
     &   ebeta_mod(nnodex, nnodey, nphi3d),
     &   edotj(nnodex, nnodey, nphi3d))
      call get_reals(capr)
      call get_reals(capz)
      call get_reals(phi3d)
      call get_reals(phi3d_shift)
      call get_reals(rho)
      call get_reals(two)                                    ! rhoplasm, rt
      call get_reals(ealpha)
      call get_reals(ealpha_mod)
      call get_reals(ebeta)
      call get_reals(ebeta_mod)
      call get_reals(eb)
      call get_reals(edotj)

      call get_integers(nxplot, nyplot)
      allocate(xplotm(nxplot), yplotm(nyplot),
     &   ealpha_re(nxplot, nyplot), ealpha_im(nxplot, nyplot),
     &   capr_plot(nxplot, nyplot), power(nxplot, nyplot))
      call get_reals(two)                                    ! capr_max, capr_min
      capr_minmax = two(2:1:-1)
      call get_reals(xplotm)
      call get_reals(yplotm)
      call get_reals(ealpha_re)
      call get_reals(ealpha_im)
      call get_reals(capr_plot)
      call get_reals(power)
      call get_reals(ntilda)
      call get_close

!     --------------------------------------------------------
!     out_swim: some of this again, and power per rho interval
!     --------------------------------------------------------
      call get_open('out_swim')
      call get_integers(nnoderho)
      call get_reals(rhon)
      call get_reals(dvol(1:nnoderho-1))
      call get_species(redotj_int, [(k, k = 0, 6)])
      call get_species(wdot_int, [(k, k = 0, 6)])
      call get_species(redotj_dvol, [(k, k = 0, 6)])
      call get_species(wdot_dvol, [(k, k = 0, 6)])
      call get_close

      i_psi = min([2, 10, 20, 30, 40, 50], nnoderho)

      if (ndisti2 == 1) then
         call get_open('out_cql3d.coef2')
         call get_integers(nuper)
         call get_integers(nupar)
         call get_integers(nnoderho)
         allocate(uperp(nuper), upara(nupar))
         allocate(bql(nuper, nupar, nnoderho),
     &      cql(nuper, nupar, nnoderho))
         call get_reals(vc_cgs, digits=10)
         call get_reals(two, digits=10)                      ! UminPara, UmaxPara
         call get_reals(rhon, digits=10)
         call get_reals(uperp, digits=10)
         call get_reals(upara, digits=10)
         call get_reals(bql, digits=10)
         call get_reals(cql, digits=10)
         call get_close
      end if

      open(unit=37, file='ryan', status='unknown', form='formatted')
      call put_reals(37, rhon)
      do k = 1, 6
         call put_reals(37, wdot_ql(:, order(k)))
      end do
      close(37)

      open(unit=362, file='murakami3d', status='unknown',
     &   form='formatted')
      write(362, '(10i10)') nnoderho
      do n = 1, nnoderho
         write(362, '(i10,1p,8e12.4)') n, rhon(n), wdot(n, 0:3),
     &      xjprl(n)
      end do
      close(362)

!     -----
!     Plots
!     -----
      call open_plot('aorsa2dSum', height=1.5, width=2)
      call pgsci(nblack)

      call two_axes('Toroidal spectrum (power)',
     &   'toroidal mode number', 'weight', 'pabs', xnphi, cnmod2, pabs)
      call line('Toroidal spectrum (power)', 'weight', 'weight',
     &   xnphi, cnmod2, 'padded')
      call two_axes('Toroidal spectrum (current)',
     &   'toroidal mode number', 'weight', 'current', xnphi, cnmod2,
     &   jdriven)

!     B and C on six flux surfaces. Without ndisti2 = 1 the files are empty
      open(unit=242, file='Bql_sum_2D.vtk', status='unknown',
     &   form='formatted')
      open(unit=342, file='Cql_sum_2D.vtk', status='unknown',
     &   form='formatted')
      if (ndisti2 == 1) then
         do k = 1, 6
            write(6, *) 'i_psi'//achar(48 + k)//' = ', i_psi(k)
            write(16, *) 'i_psi'//achar(48 + k)//' = ', i_psi(k)
         end do
         call velocity_space(242, 'bqlsum', bql, 1.0e+36)
         call velocity_space(342, 'cqlsum', cql, 1.0e+26)
      end if
      close(242)
      close(342)

      call species_plot('Flux surface average redotj',
     &   'redotj (watts/m3)', redotj, order)
      call line('Flux surface average redotj1', 'rho',
     &   'redotj (watts/m3)', rhon, redotj(:, 1), 'padded')
      call line('Flux surface average redotj2', 'rho',
     &   'redotj (watts/m3)', rhon, redotj(:, 2), 'padded')
      call species_plot('Integrated redotj', 'P (watts)', redotj_int,
     &   order)

      call two_axes('Flux surface driven current', 'rho',
     &   'xjprl (Amps/m2)', 'I (Amps)', rhon, xjprl, xjprl_int)
      if (xjprl_int(nnoderho) < 0.0) then
         xjprl = -xjprl
         xjprl_int = -xjprl_int
         call two_axes('Flux surface driven current', 'rho',
     &      '-xjprl (Amps/m2)', '-I (Amps)', rhon, xjprl, xjprl_int)
      end if
      if (xjprl_int(nnoderho) /= 0.0) then
         call line('Flux surface driven current', 'rho',
     &      'xjprl (MA/m2/MW)', rhon, xjprl / prfin, 'padded')
         call line('Flux surface driven current', 'rho', 'I (kA)',
     &      rhon, xjprl_int / 1.0e+03, 'padded')
      end if

      call species_plot('Flux surface average wdot', 'wdot (watts/m3)',
     &   wdot, order)
      call species_plot('Integrated wdot', 'P (watts)', wdot_int, order)
      call species_plot('Quasilinear wdot', 'wdot (watts/m3)', wdot_ql,
     &   order)
      call line('Quasilinear wdot1', 'rho', 'wdot (watts/m3)', rhon,
     &   wdot_ql(:, 1), 'from zero')
      call line('Quasilinear wdot2', 'rho', 'wdot (watts/m3)', rhon,
     &   wdot_ql(:, 2), 'from zero')
      call line('Volume element, dvol', 'rho', 'dvol (m3)', rhon, dvol,
     &   'padded')

!     poloidal cross-section and midplane at the antenna
      jmid = nnodey / 2
      call field2d('Real E alpha', real(ealpha(:, :, 1)))
      call field2d('Real Eb', real(eb(:, :, 1)))
      call field2d('Imag Eb', aimag(eb(:, :, 1)))
      call field2d('Real ntilda', real(ntilda(:, :, 1)))
      call plot_re_im('Ealpha', 'R (m)', 'Re Ealpha (V/m)',
     &   'Im Ealpha (V/m)', capr, ealpha(:, jmid, 1))
      call plot_pair('Mod ealpha', 'R (m)', 'Mod ealpha (V/m)', ' ',
     &   capr, ealpha_mod(:, jmid, 1), ealpha_mod(:, jmid, 1))
      call plot_pair('Mod ebeta', 'R (m)', 'Mod ebeta (V/m)', ' ',
     &   capr, ebeta_mod(:, jmid, 1), ebeta_mod(:, jmid, 1))
      call field2d('Imag E alpha', aimag(ealpha(:, :, 1)))
      call field2d('Real E dot J', edotj(:, :, 1))

!     other toroidal angles
      call field2d('Real E alpha (1/4)',
     &   real(ealpha(:, :, nphi3d / 4)))
      call field2d('Real E alpha (1/2)',
     &   real(ealpha(:, :, nphi3d / 4 * 2)))
      call field2d('Real E alpha (3/4)',
     &   real(ealpha(:, :, nphi3d / 4 * 3)))

!     R and phi, with the antenna in the middle
      khalf = nphi3d / 2
      kshift = [(merge(k + khalf, k - khalf + 1, k < khalf),
     &   k = 1, nphi3d)]
      call plot_contour('Real E alpha', 'R (m)', 'phi (radians)', capr,
     &   phi3d_shift, real(ealpha(:, jmid, kshift)), 19)
      call plot_contour('Imag E alpha', 'R (m)', 'phi (radians)', capr,
     &   phi3d_shift, aimag(ealpha(:, jmid, kshift)), 19)
      call plot_contour('Real E dot J', 'R (m)', 'phi (radians)', capr,
     &   phi3d_shift, edotj(:, jmid, kshift), 19)
      call line('Mod(E_alpha)', 'phi', 'Mod(E_alpha)', phi3d_shift,
     &   ealpha_mod(nnodex / 2, jmid, kshift), 'padded')

!     toroidal cross-section
      call toroidal('Real E alpha', ealpha_re)
      call toroidal('Imag E alpha', ealpha_im)
      call toroidal('Real EdotJ', power)

!     out_swim
      call line('Volume element, dvol', 'rho', 'dvol (m3)', rhon, dvol,
     &   'padded')
      call species_plot('Integrated redotj', 'P (watts)', redotj_int,
     &   order)
      call species_plot('Integrated wdot', 'P (watts)', wdot_int, order)
      call species_plot('Real(EdotJ) * dvol', 'P(watts)', redotj_dvol,
     &   [1, 2, 3, 4, 5, 0])
      call species_plot('Wdot * dvol', 'P (watts)', wdot_dvol,
     &   [1, 2, 3, 4, 5, 0])

      call pgclos

      contains

      subroutine get_species(a, is)
      real, intent(out):: a(:, 0:)
      integer, intent(in):: is(:)
      integer:: k
      do k = 1, size(is)
         call get_reals(a(:, is(k)))
      end do
      end subroutine get_species

      subroutine line(title, xlab, ylab, x, y, rule)
      character(len=*), intent(in):: title, xlab, ylab, rule
      real, intent(in):: x(:), y(:)
      call plot_curves(title, xlab, ylab, x, reshape(y, [size(y), 1]),
     &   [nblue], y_range(y, rule, narrow=.true.), ylab_color=nblue)
      end subroutine line

      subroutine two_axes(title, xlab, ylab, ylab2, x, y1, y2)
      character(len=*), intent(in):: title, xlab, ylab, ylab2
      real, intent(in):: x(:), y1(:), y2(:)
      call plot_two_axes(title, xlab, ylab, ylab2, x, y1, y2,
     &   y_range(y1, 'padded'), y_range(y2, 'top'))
      end subroutine two_axes

!     Species is(1:6) in the order of the colours. Also if all are 0
      subroutine species_plot(title, ylab, y, is)
      character(len=*), intent(in):: title, ylab
      real, intent(in):: y(:, 0:)
      integer, intent(in):: is(6)
      call plot_curves(title, 'rho', ylab, rhon, y(:, is),
     &   [nblue, nred, ncyan, ngreen, nyellow, nmagenta],
     &   y_range(y(:, is), 'top', narrow=.true.), names=species(is),
     &   empty_page=.true.)
      end subroutine species_plot

!     The black line is not the edge of the plasma, but the contour of
!     rho at the first level of f
      subroutine field2d(title, f)
      character(len=*), intent(in):: title
      real, intent(in):: f(:,:)
      call plot_contour(title, 'R (m)', 'Z (m)', capr, capz, f, 19,
     &   edge=rho, edge_at_first_level=.true.)
      end subroutine field2d

      subroutine toroidal(title, f)
      character(len=*), intent(in):: title
      real, intent(in):: f(:,:)
      call plot_contour(title, ' ', ' ', xplotm, yplotm, f, 10,
     &   edge=capr_plot, edge_level=capr_minmax)
      end subroutine toroidal

      subroutine velocity_space(unit, name, f, scale)
      integer, intent(in):: unit
      character(len=*), intent(in):: name
      real(real64), intent(in):: f(:,:,:)
      real, intent(in):: scale
      character(len=16):: name_psi
      real:: g(nupar, nuper)
      integer:: k
      call vtk_head(unit, 'Quasilinear diffusion coefficients',
     &   upara, uperp, short=.true.)
      do k = 1, 6
         g = transpose(f(:, :, i_psi(k))) / scale
         name_psi = name//'_psi'//achar(48 + k)
         call plot_contour(trim(name_psi)//'(u_perp, u_parallel)',
     &      'u_parallel', 'u_perp', upara, uperp, g, 15)
         call vtk_scalar(unit, trim(name_psi), g, short=.true.)
      end do
      end subroutine velocity_space

      end subroutine plot
