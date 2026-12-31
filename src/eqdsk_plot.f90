! Plots of the equilibrium. Compiled with 4-byte default reals.

!*******************************************************************************
! One field line in the poloidal plane, from the file 'trace'. Nothing calls this now
!*******************************************************************************
      subroutine trace_plot
      use plot_lib
      use aorsa2din_mod, only: eqtype
      implicit none
      integer:: nnodex, nnodey, n_phi_max
      real:: rhoplasm, scalex
      real, allocatable:: x(:), y(:), capr(:), rho(:,:), capr_x(:), capz_x(:)

      open(unit=116, file='trace', status='old', form='formatted')
      read(116, 309) nnodex, nnodey
      allocate(x(nnodex), y(nnodey), capr(nnodex), rho(nnodex, nnodey))
      read(116, 310) rhoplasm
      read(116, 310) x
      read(116, 310) y
      read(116, 310) capr
      read(116, 310) rho
      read(116, 309) n_phi_max
      allocate(capr_x(n_phi_max), capz_x(n_phi_max))
      read(116, 310) capr_x
      read(116, 310) capz_x
      close (116)

      scalex = 1.0
      if (eqtype == 'mirror') scalex = 10.0

      call open_plot('trace', height=1.5)
      call plot_contour('poloidal rho surfaces', 'R (m)', 'Y (m)', capr, y, rho, 20, scale=scalex, &
         edge=rho, edge_at_first_level=.true.)
      call draw(capr_x, capz_x, nred, 1)
      call pgclos

  310 format(1p6e12.4)
  309 format(10i10)
      end subroutine trace_plot

!*******************************************************************************
! Reads out138 and plots what eqdsk_setup calculated (eqdsk_setup.ps). Also writes B to fpm2
! and Bfield_2D.vtk
!*******************************************************************************
      subroutine eqdsk_plot
      use text_io
      use plot_lib
      use aorsa2din_mod, only: eqtype
      implicit none

!     derivatives of B, in the order of out138
      character(len=7), parameter:: name1(8) = [character(len=7) :: &
         'dbxdx', 'dbydx', 'dbzdx', 'dbxdy', 'dbydy', 'dbzdy', 'dbdx', 'dbdy']
      character(len=7), parameter:: name2(12) = [character(len=7) :: &
         'dxxbxn', 'dxxbyn', 'dxxbzn', 'dxybxn', 'dxybyn', 'dxybzn', &
         'dyybxn', 'dyybyn', 'dyybzn', 'dxxmodb', 'dxymodb', 'dyymodb']

      integer:: nnodex, nnodey, nnoderho, nh, nxeqd, n_phi_max, i, j, k, jmid
      real:: rhoplasm, scalex, qmax
      real, allocatable:: x(:), y(:), capr(:), rhon(:), rhon_half(:), unused(:)
      real, allocatable:: capr_x(:), capz_x(:), xiotamid(:)
      real, allocatable:: capr_bpol_midavg(:), bmod_midavg(:), dldbavg(:)
      real, dimension(:,:), allocatable:: bmod, rho, psi, qsafety, btau, bzeta, gradprlb, &
         bmod_mid, capr_bpol_mid2, rho_tor2d, dldb_tot12, bx, by, bz
      real, allocatable:: deriv1(:,:,:), deriv2(:,:,:)

!     ---------------------------------------------------
!     Read out138: the order of the writes in eqdsk_setup
!     ---------------------------------------------------
      call get_open('out138')
      call get_integers(nnodex, nnodey, nxeqd)
      allocate(x(nnodex), y(nnodey), capr(nnodex), xiotamid(nnodex), unused(nxeqd))
      allocate(bmod(nnodex, nnodey), rho(nnodex, nnodey), psi(nnodex, nnodey), &
         qsafety(nnodex, nnodey), btau(nnodex, nnodey), bzeta(nnodex, nnodey), &
         gradprlb(nnodex, nnodey), bmod_mid(nnodex, nnodey), &
         capr_bpol_mid2(nnodex, nnodey), rho_tor2d(nnodex, nnodey), &
         dldb_tot12(nnodex, nnodey), bx(nnodex, nnodey), by(nnodex, nnodey), &
         bz(nnodex, nnodey), deriv1(nnodex, nnodey, 8), deriv2(nnodex, nnodey, 12))
      call get_reals(rhoplasm)
      call get_reals(x)
      call get_reals(y)
      call get_reals(capr)
      call get_reals(bmod)
      call get_reals(rho)
      call get_reals(psi)
      call get_reals(qsafety)
      call get_reals(btau)
      call get_reals(bzeta)
      do k = 1, 8
         call get_reals(deriv1(:, :, k))
      end do
      call get_reals(unused)                                 ! psigrid
      call get_reals(unused)                                 ! rhoeqdsk
      call get_reals(unused)                                 ! qpsi
      do k = 1, 12
         call get_reals(deriv2(:, :, k))
      end do
      call get_reals(gradprlb)
      call get_reals(bmod_mid)
      call get_reals(capr_bpol_mid2)
      call get_integers(nnoderho)
      allocate(rhon(nnoderho), capr_bpol_midavg(nnoderho), bmod_midavg(nnoderho), dldbavg(nnoderho))
      call get_reals(rhon)
      call get_reals(capr_bpol_midavg)
      call get_reals(bmod_midavg)
      call get_reals(rho_tor2d)
      call get_integers(n_phi_max)
      allocate(capr_x(n_phi_max), capz_x(n_phi_max))
      call get_reals(capr_x)
      call get_reals(capz_x)
      call get_reals(dldb_tot12)
      call get_reals(dldbavg)
      call get_reals(bx)
      call get_reals(by)
      call get_reals(bz)
      call get_close

      open(unit=638, file='fpm2', status='unknown', form='formatted')
      write(638, '(10i10)') nnodex, nnodey
      call put_reals(638, bx)
      call put_reals(638, by)
      call put_reals(638, bz)
      close (638)

      open(unit=145, file='Bfield_2D.vtk', status='unknown', form='formatted')
      call vtk_head(145, '2D vector B field', capr, y)
      call vtk_scalar(145, 'Bx', bx)
      call vtk_scalar(145, 'By', by)
      call vtk_scalar(145, 'Bz', bz)
      write(145, '(a)') 'VECTORS B_vector float'
      write(145, '(3f17.4)') ((bx(i,j), by(i,j), 0.0, i = 1, nnodex), j = 1, nnodey)
      close (145)

!     -----
!     Plots
!     -----
      scalex = 1.0
      if (eqtype == 'mirror') scalex = 10.0
      jmid = nnodey / 2
      nh = nnoderho - 1                                      ! values between the rhon points
      rhon_half = (rhon(1:nh) + rhon(2:nh+1)) / 2.

      call open_plot('eqdsk_setup', height=1.5)

      call field2d('poloidal rho surfaces', rho, 20)
      call draw(capr_x, capz_x, nred, 1)
      call field2d('toroidal rho surfaces', rho_tor2d, 20)
      call field2d('psi surfaces', psi, 20)
      call field2d('dl/B surfaces', dldb_tot12, 20)
      call field2d('q surfaces', qsafety, 20)
      call field2d('Mod 1/B surfaces', 1.0 / bmod, 20)
      call field2d('bmod_{mid} surfaces', bmod_mid, 20)
      call field2d('(R*Bpol)_{mid2} surfaces', capr_bpol_mid2, 20)

      call plot_line('Midplane B_x', 'B (T)', capr, bx(:, jmid), 'padded', 'R (m)')
      call plot_line('Midplane B_y', 'B (T)', capr, by(:, jmid), 'padded', 'R (m)')
      call plot_line('Midplane B_z', 'B (T)', capr, bz(:, jmid), 'padded', 'R (m)')
      call plot_line('Flux average bmod_{mid}', 'bmod_mid (T)', rhon_half, bmod_midavg(1:nh), 'padded')
      call plot_line('Flux average R*B_{pol}', '<r*bpol> (m-T)', rhon_half, capr_bpol_midavg(1:nh), 'padded')
      call plot_line('Integral dl/B', 'Integral dl/B (m)', rhon_half, dldbavg(1:nh), 'from zero')

!     levels at 1, 2, ... 15 T (or T/m), so there are only a few or none
      call field2d('B poloidal', btau, 15, whole=.true.)
      call field2d('B toroidal', bzeta, 15, whole=.true.)
      call field2d('grad_{||} B', gradprlb, 15, whole=.true.)

      xiotamid = 100.0
      where (abs(qsafety(:, jmid)) >= 1.e-6) xiotamid = 1.0 / qsafety(:, jmid)
      qmax = max(1.0, maxval(qsafety(:, jmid), mask = capr > minval(capr) * 1.01 .and. capr < maxval(capr) * .99))
      call plot_q(capr, qsafety(:, jmid), xiotamid, btau(:, jmid), qmax)

      do k = 1, 8
         call field2d(trim(name1(k))//' surfaces', deriv1(:, :, k), 50)
      end do
      do k = 1, 12
         call field2d(trim(name2(k))//' surfaces', deriv2(:, :, k), 50)
      end do

      call pgclos

      contains

!     Contours in the poloidal plane. The black line is not the edge of the plasma (rho = 1),
!     but the contour of rho at the first level of f
      subroutine field2d(title, f, nlevel, whole)
      character(len=*), intent(in):: title
      real, intent(in):: f(:,:)
      integer, intent(in):: nlevel
      logical, intent(in), optional:: whole
      call plot_contour(title, 'R (m)', 'Y (m)', capr, y, f, nlevel, scale=scalex, whole=whole, &
         edge=rho, edge_at_first_level=.true.)
      end subroutine field2d

      end subroutine eqdsk_plot
