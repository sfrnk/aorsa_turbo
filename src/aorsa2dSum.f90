! Sum over the toroidal modes, after the last mode or alone (nphi_sum_only).
!
! Reads the results of each mode from fpm (and B from fpm2), adds them with the spectrum of the
! antenna current as weights, and scales the sum to the power prfin. Writes out36 (for plot.f),
! out16, out_swim, naoto, bharvey2_3d, VTK files and the coefficients for CQL3D.
!
! Species: 0 electrons, 1 to 6 ions. Quantities by species are arrays (rho, species).

module mode_sum_mod

  use text_io
  use species_io, only: power_table, write_ql_grid, write_ql
  use size_mod, only: version_number
  use aorsa2din_mod, only: aorsa2din, nphi_number, nphi_array, phase_array, nstrap, xlt, wd, rant, prfin, &
       signbz, ndisti1, ndisti2
  implicit none
  private
  public :: aorsa2dSum

  real, parameter :: pi = 3.141592654, xmu0 = 1.26e-06
  real, parameter :: xi0 = 57.385758                         ! antenna current (A)
  complex, parameter :: zi = (0.0, 1.0)
  integer, parameter :: nphi1 = -50, nphi2 = 50              ! other modes have the weight 0
  integer, parameter :: nphi3d = 200                         ! toroidal angles
  integer, parameter :: nplot = 1000                         ! points in x and in y of the toroidal cross-section
  integer, parameter :: units(2) = [6, 16]                   ! messages: standard output and out16

contains

  subroutine aorsa2dSum
    ! Sums of the fields (R, Z, phi, component). E: alpha, beta, b. jp: current of the plasma,
    ! jant: of the antenna. e_lab, b_wave: R, Z, phi
    complex, allocatable, dimension(:, :, :, :) :: e, jp, jant, e_lab, b_wave, ntilda
    real, allocatable, dimension(:, :, :) :: edotj_3d, ntilda_real, s_r, s_phi, s_z
    real, allocatable :: capr(:), capz(:), rho(:, :), b(:, :, :)

    ! (rho) and (rho, species). _int: integrated over rho, up to rhon(n)
    real, allocatable, dimension(:) :: rhon, dvol, darea
    real, allocatable, dimension(:, :) :: wdot, wdot_ql, edotj, xjprl, wdot_int, wdot_ql_int, edotj_int, xjprl_int

    ! Quasilinear coefficients (u_perp, u_parallel, rho, B C E F, k) of ion species cql(k)
    integer, allocatable :: cql(:)
    real, allocatable :: uperp(:), upara(:), vc(:), xm(:), ql(:, :, :, :, :)
    real :: u_limits(2)

    ! By toroidal mode
    complex :: cn(-1024:1024)                                ! Fourier coefficients of the antenna current
    real, dimension(nphi1:nphi2) :: cnmod2, pabs, jdriven

    ! plane: in the midplane (R, phi), section: the same on a square grid (x, y). Last index:
    ! real and imaginary part of E alpha, E*.J, R
    real :: plane_shift(nphi3d), x_section(nplot)
    real, allocatable :: plane(:, :, :), section(:, :, :)

    real :: phi3d(nphi3d), rt, pabs_sum, jdriven_sum, pscale, ptotal, ptotal_edge, ptotal_core
    integer :: nnodex, nnodey, nr, i, k, u

    open(unit=63, file='aorsa2d.in', status='old', form='formatted')
    read(63, aorsa2din)
    close(63)
    write(6, aorsa2din)
    nphi_array(nphi_number+1:) = 0
    open(unit=16, file='out16', status='unknown', form='formatted')
    do i = 1, 2
       write(units(i), *) 'AORSA2D: version_number = ', version_number
       write(units(i), *) 'nphi_number = ', nphi_number
       write(units(i), *) 'nphi_array = ', nphi_array
       write(units(i), *) 'phase_array = ', phase_array
    end do

    phi3d = [((k - 1)*(2.0*pi/nphi3d), k = 1, nphi3d)]
    call antenna_spectrum(phi3d, cn, cnmod2)
    call read_modes
    call scale_sums
    call flux_surfaces

    ntilda_real = real(ntilda(:, :, :, 1))/1.0e+20
    edotj_3d = 0.5*real(conjg(e(:, :, :, 1))*jp(:, :, :, 1) + conjg(e(:, :, :, 2))*jp(:, :, :, 2) &
         + conjg(e(:, :, :, 3))*jp(:, :, :, 3))
    ptotal = total_3d(edotj_3d)
    ptotal_edge = total_3d(edotj_3d, rho > 1.0)
    ptotal_core = total_3d(edotj_3d, rho <= 1.0)
    do i = 1, 2
       write(units(i), *) 'ntilda_max = ', maxval(ntilda_real)
       write(units(i), *) 'ptotal = ', ptotal, 'Watts'
       write(units(i), *) 'jdriven = ', jdriven_sum, 'Amps'
    end do
    call toroidal_section

    call write_out_swim
    call write_out36
    call write_naoto
    call write_vtk_3d
    call write_vtk_2d
    do k = 1, size(cql)
       open(newunit=u, file='out_cql3d.coef'//achar(48 + cql(k)), status='unknown', form='formatted')
       call write_ql_grid(u, vc(k:k), u_limits(1), u_limits(2), rhon, uperp, upara)
       call write_ql(u, ql(:, :, :, :, k), xm(k))
       close(u)
       call dql_write_nc('out_cql3d.coef'//achar(48 + cql(k)))
    end do

    do i = 1, 2
       write(units(i), '("0"/3x, "   power absorbed  = ", 1p, e12.4, " Watts   ")') ptotal
       write(units(i), *) 'fraction absorbed in edge = ', ptotal_edge/ptotal*100.0, ' %'
       write(units(i), *) 'fraction absorbed in core = ', ptotal_core/ptotal*100.0, ' %'
       write(units(i), '("0"/3x, "total fast wave current driven = ", 1p, e12.4, " Amps   ")') jdriven_sum
    end do
    call plot(ndisti2)
    close(16)

  contains

    ! --- input and sum ---

    ! The order is that of the writes to unit 34 in aorsa2dMain.F
    subroutine read_modes
      complex :: weight(nphi3d)
      real :: unused(4), power(5), w, pabs_weight
      complex, allocatable :: unused_field(:, :)
      real, allocatable :: f(:, :, :)
      integer :: n, nphi, nuper, nupar, l, i1, i2

      call get_open('fpm')
      call get_integers(i1, i2)                              ! nphi1, nphi2
      call get_integers(i1, i2)                              ! nmodesx, nmodesy
      call get_reals(unused)                                 ! rwleft, rwright, ytop, ybottom
      call get_integers(nnodex, nnodey)
      allocate(capr(nnodex), capz(nnodey), rho(nnodex, nnodey), unused_field(nnodex, nnodey))
      call get_reals(capr)
      call get_reals(capz)
      call get_reals(unused(1), rt, unused(2))               ! rhoplasm, rt, b0
      call get_reals(rho)
      allocate(f(nnodex, nnodey, 1))
      call get_reals(f)                                      ! electron density
      deallocate(f)
      call get_integers(nuper)
      call get_integers(nupar)
      call get_integers(nr)
      cql = pack([1, 2], [ndisti1, ndisti2] == 1)
      allocate(vc(size(cql)), xm(size(cql)), rhon(nr), uperp(nuper), upara(nupar), f(nuper, nupar, nr))
      do k = 1, size(cql)
         call get_reals(vc(k), digits=10)
      end do
      call get_reals(u_limits, digits=10)
      call get_reals(rhon, digits=10)
      call get_reals(uperp, digits=10)
      call get_reals(upara, digits=10)

      allocate(e(nnodex, nnodey, nphi3d, 3), jp(nnodex, nnodey, nphi3d, 3), jant(nnodex, nnodey, nphi3d, 3), &
           b_wave(nnodex, nnodey, nphi3d, 3), e_lab(nnodex, nnodey, nphi3d, 3), ntilda(nnodex, nnodey, nphi3d, 1))
      allocate(edotj(nr, 0:6), wdot(nr, 0:6), wdot_ql(nr, 0:5), xjprl(nr, 1), ql(nuper, nupar, nr, 4, size(cql)))
      e = 0.0; jp = 0.0; jant = 0.0; b_wave = 0.0; e_lab = 0.0; ntilda = 0.0
      edotj = 0.0; wdot = 0.0; wdot_ql = 0.0; xjprl = 0.0; ql = 0.0
      pabs = 0.0; jdriven = 0.0; pabs_sum = 0.0; jdriven_sum = 0.0

      do i = 1, 2
         write(units(i), '(/a/)') &
              '        nphi       nt     xnphi      cnmod2      pabs     jdriven         spa'
      end do
      do n = 1, nphi_number
         nphi = nphi_array(n)
         weight = xi0/xlt*cn(nphi)*exp(zi*nphi*phi3d)        ! of the fields
         w = conjg(cn(nphi))*cn(nphi)*(xi0/xlt)**2           ! of power and current
         call get_integers(i1)                               ! nphi
         call add_fields(e, weight)
         call add_fields(jp, weight)
         call add_fields(jant, weight, real_field=.true.)
         do k = 1, 3
            call get_reals(unused_field)                     ! xjpxe_lab, xjpye_lab, xjpze_lab
         end do
         call add_fields(b_wave, weight)
         call add_fields(e_lab, weight)
         call add_fields(ntilda, weight)
         call get_reals(power)                               ! ptot, pcrto2, pcito2, xjtot, spa
         if (w == 0.0) power = 0.0
         call get_integers(i1)                               ! nr
         call get_reals(rhon)                                ! again, with 5 digits
         call add_profiles(edotj, w)
         call add_profiles(wdot, w)
         call add_profiles(wdot_ql, w)
         call add_profiles(xjprl, w)
         do k = 1, size(cql)
            do l = 1, 4
               call get_reals(f, digits=10)
               ql(:, :, :, l, k) = ql(:, :, :, l, k) + f*w
            end do
            call get_reals(xm(k), digits=10)
         end do

         pabs_weight = power(1)*w*2.*pi                      ! in power(1) the integral over phi is missing
         pabs_sum = pabs_sum + pabs_weight
         jdriven_sum = jdriven_sum + power(4)*w
         do i = 1, 2
            write(units(i), '(2i10, 1p, 9e12.4)') nphi, nphi - nphi1 + 1, real(nphi), w, power([1, 4, 5])
         end do
         if (nphi >= nphi1 .and. nphi <= nphi2) then
            pabs(nphi) = power(1)
            jdriven(nphi) = power(4)
         end if
      end do
      call get_close

      allocate(b(nnodex, nnodey, 3))
      call get_open('fpm2')
      call get_integers(i1, i2)                              ! nnodex, nnodey
      do k = 1, 3
         call get_reals(b(:, :, k))
      end do
      call get_close
    end subroutine read_modes

    ! Adds the next fields in fpm to the sums, one for each component of f
    subroutine add_fields(f, weight, real_field)
      complex, intent(inout) :: f(:, :, :, :)
      complex, intent(in) :: weight(:)
      logical, intent(in), optional :: real_field            ! the numbers in the file are not complex
      complex :: mode(nnodex, nnodey)
      real :: re(nnodex, nnodey)
      integer :: k, n
      do n = 1, size(f, 4)
         if (present(real_field)) then
            call get_reals(re)
            mode = re
         else
            call get_reals(mode)
         end if
         do k = 1, nphi3d
            f(:, :, k, n) = f(:, :, k, n) + mode*weight(k)
         end do
      end do
    end subroutine add_fields

    ! The same for flux averages, one for each species
    subroutine add_profiles(f, weight)
      real, intent(inout) :: f(:, :)
      real, intent(in) :: weight
      real :: mode(nr)
      integer :: is
      do is = 1, size(f, 2)
         call get_reals(mode)
         f(:, is) = f(:, is) + mode*weight
      end do
    end subroutine add_profiles

    subroutine scale_sums
      real :: factor
      pscale = 1.0
      if (pabs_sum /= 0.0) pscale = prfin/pabs_sum
      do i = 1, 2
         write(units(i), *) 'pscale = ', pscale
      end do
      ! Poynting vector: from the fields before they are scaled (known bug)
      s_r = 1./(2.*xmu0)*real(conjg(e_lab(:, :, :, 3))*b_wave(:, :, :, 2) - conjg(e_lab(:, :, :, 2))*b_wave(:, :, :, 3))
      s_phi = signbz/(2.*xmu0)*real(conjg(e_lab(:, :, :, 2))*b_wave(:, :, :, 1) &
           - conjg(e_lab(:, :, :, 1))*b_wave(:, :, :, 2))
      s_z = 1./(2.*xmu0)*real(conjg(e_lab(:, :, :, 1))*b_wave(:, :, :, 3) - conjg(e_lab(:, :, :, 3))*b_wave(:, :, :, 1))
      factor = sqrt(pscale)
      e = e*factor
      jp = jp*factor
      jant = jant*factor
      ntilda = ntilda*factor
      jdriven_sum = jdriven_sum*pscale
      wdot = wdot*pscale
      wdot_ql = wdot_ql*pscale
      edotj = edotj*pscale
      xjprl = xjprl*pscale
      ql = ql*pscale
    end subroutine scale_sums

    ! --- totals ---

    subroutine flux_surfaces
      real :: dx, dy, drho
      integer :: i, j, n
      dx = capr(2) - capr(1)
      dy = capz(2) - capz(1)
      drho = rhon(2) - rhon(1)
      allocate(dvol(nr), darea(nr))
      dvol = 0.0
      darea = 0.0
      do i = 1, nnodex
         do j = 1, nnodey
            n = int(rho(i, j)/drho) + 1
            if (n <= nr .and. n >= 1) then
               dvol(n) = dvol(n) + dx*dy*2.0*pi*capr(i)
               darea(n) = darea(n) + dx*dy*capr(i)/rt
            end if
         end do
      end do
      dvol(1) = 0.0
      call integrate(edotj, dvol, edotj_int)
      call integrate(wdot, dvol, wdot_int)
      call integrate(wdot_ql, dvol, wdot_ql_int)
      call integrate(xjprl, darea, xjprl_int)
      call absorption('Species absorption from Estar dot J:', edotj_int(nr, :))
      call absorption('Species absorption from Wdot:', wdot_int(nr, :))
      call absorption('Species absorption from quasilinear Wdot:', wdot_ql_int(nr, :))
      do i = 1, 2
         write(units(i), '(3x, "total driven current = ", 1p, e12.4, " Amps")') xjprl_int(nr, 1)
      end do
    end subroutine flux_surfaces

    ! f_int(n, species) = integral of f from rhon(1) to rhon(n). dv: volume (or area) by rho interval
    subroutine integrate(f, dv, f_int)
      real, allocatable, intent(in) :: f(:, :)
      real, intent(in) :: dv(:)
      real, allocatable, intent(out) :: f_int(:, :)
      integer :: is
      allocate(f_int(nr, lbound(f, 2):ubound(f, 2)))
      do is = lbound(f, 2), ubound(f, 2)
         call rhograte(rhon, f(:, is), 1, nr, f_int(:, is), nr, dv)
      end do
    end subroutine integrate

    subroutine absorption(title, p)
      character(len=*), intent(in) :: title
      real, intent(in) :: p(:)                               ! by species
      real :: total, percent(size(p))
      total = sum(p)
      percent = 0.0
      if (total /= 0.0) percent = p/total*100.
      call power_table(units, title, p, percent, total, sum(percent))
    end subroutine absorption

    ! Integral of f(R, Z, phi) over the volume, or the part where region(R, Z) is true
    real function total_3d(f, region)
      real, intent(in) :: f(:, :, :)
      logical, intent(in), optional :: region(:, :)
      real :: dx, dy, dphi
      integer :: i, j, k
      total_3d = 0.0
      do k = 1, nphi3d - 1                                   ! without the last interval (known bug)
         dphi = phi3d(k+1) - phi3d(k)
         do i = 1, nnodex - 1
            dx = capr(i+1) - capr(i)
            do j = 1, nnodey - 1
               dy = capz(j+1) - capz(j)
               if (present(region)) then
                  if (.not. region(i, j)) cycle
               end if
               total_3d = total_3d + dx*dy*dphi*(capr(i)*f(i, j, k) + capr(i+1)*f(i+1, j, k) &
                    + capr(i)*f(i, j+1, k) + capr(i+1)*f(i+1, j+1, k) + capr(i)*f(i, j, k+1) &
                    + capr(i+1)*f(i+1, j, k+1) + capr(i)*f(i, j+1, k+1) + capr(i+1)*f(i+1, j+1, k+1))/8.0
            end do
         end do
      end do
    end function total_3d

    ! --- toroidal cross-section ---

    subroutine toroidal_section
      real :: dphi, dr, r, r_min, r_max, phi, zeta, eta
      integer :: i, j, k, jhalf, khalf, kshift, n, m, m1
      jhalf = nnodey/2
      khalf = nphi3d/2
      dphi = 2.0*pi/nphi3d
      plane_shift = [(-pi + (k - 1)*dphi, k = 1, nphi3d)]
      allocate(plane(nnodex, nphi3d, 4), section(nplot, nplot, 4))
      do k = 1, nphi3d
         kshift = merge(k + khalf, k - khalf + 1, k < khalf) ! one too large for k >= khalf (known bug)
         plane(:, k, 1) = real(e(:, jhalf, kshift, 1))
         plane(:, k, 2) = aimag(e(:, jhalf, kshift, 1))
         plane(:, k, 3) = edotj_3d(:, jhalf, kshift)
         plane(:, k, 4) = capr
      end do

      r_min = minval(capr)
      r_max = maxval(capr)
      dr = (r_max - r_min)/(nnodex - 1)
      x_section = [(-(r_max*1.1) + (i - 1)*((r_max*1.1 + r_max*1.1)/(nplot - 1)), i = 1, nplot)]
      section = 0.0
      do j = 1, nplot
         do i = 1, nplot
            r = sqrt(x_section(i)**2 + x_section(j)**2)
            if (r < r_min .or. r > r_max) cycle
            r = r - r_min
            phi = atan2(x_section(j), x_section(i))
            if (phi < 0.0) phi = phi + 2.0*pi
            n = int(r/dr) + 1
            if (n >= nnodex) cycle
            m = min(int(phi/dphi) + 1, nphi3d)
            m1 = mod(m, nphi3d) + 1
            zeta = (r - (n - 1)*dr)/dr
            eta = (phi - (m - 1)*dphi)/dphi
            section(i, j, :) = plane(n, m, :) + (plane(n+1, m, :) - plane(n, m, :))*zeta &
                 + (plane(n, m1, :) - plane(n, m, :))*eta &
                 + (plane(n+1, m1, :) + plane(n, m, :) - plane(n+1, m, :) - plane(n, m1, :))*zeta*eta
         end do
      end do
      x_section = -x_section                                 ! phi = 0 is in the middle of plane

      call largest_ebeta
      do i = 1, 2
         write(units(i), *) 'jhalf = ', jhalf
         write(units(i), *) 'nnodex = ', nnodex
         write(units(i), *) 'nphi3d = ', nphi3d
         write(units(i), *) 'signbz = ', signbz
         write(units(i), *) 'capr_max = ', r_max
         write(units(i), *) 'capr_min = ', r_min
      end do
    end subroutine toroidal_section

    subroutine largest_ebeta
      real :: ebeta(nnodex, nnodey, nphi3d)
      integer :: ijk(3)
      ebeta = modulus(e(:, :, :, 2))
      ijk = maxloc(ebeta)
      do i = 1, 2
         write(units(i), *) 'emax = ', maxval(ebeta)
         write(units(i), *) 'imax = ', ijk(1)
         write(units(i), *) 'jmax = ', ijk(2)
         write(units(i), *) 'kmax = ', ijk(3)
      end do
    end subroutine largest_ebeta

    ! --- output ---

    subroutine write_out_swim
      integer :: u, n
      open(newunit=u, file='out_swim', status='unknown', form='formatted')
      write(u, '(10i10)') nr
      call put_reals(u, rhon)
      call put_reals(u, dvol(1:nr-1))
      call put_profiles(u, edotj_int, [0, 1, 2, 3, 4, 5, 6])
      call put_profiles(u, wdot_int, [0, 1, 2, 3, 4, 5, 6])
      do n = 0, 6
         call put_reals(u, [0.0, edotj(1:nr-1, n)*dvol(1:nr-1)])
      end do
      do n = 0, 6
         call put_reals(u, [0.0, wdot(1:nr-1, n)*dvol(1:nr-1)])
      end do
      close(u)
    end subroutine write_out_swim

    subroutine put_profiles(u, f, species)
      integer, intent(in) :: u, species(:)
      real, intent(in) :: f(:, 0:)
      integer :: k
      do k = 1, size(species)
         call put_reals(u, f(:, species(k)))
      end do
    end subroutine put_profiles

    ! plot.f reads this file. Without ion species 6
    subroutine write_out36
      integer, parameter :: order(6) = [2, 0, 1, 3, 4, 5]
      integer :: u, n
      open(newunit=u, file='out36', status='unknown', form='formatted')
      write(u, '(10i10)') nphi1, nphi2, nphi2 - nphi1 + 1, nr
      write(u, '(1p, 6e12.4)') prfin
      call put_reals(u, [(real(n), n = nphi1, nphi2)])
      call put_reals(u, cnmod2)
      call put_reals(u, pabs)
      call put_reals(u, jdriven)
      call put_reals(u, rhon)
      call put_profiles(u, edotj, order)
      call put_profiles(u, edotj_int, order)
      call put_reals(u, xjprl(:, 1))
      call put_reals(u, xjprl_int(:, 1))
      call put_profiles(u, wdot, order)
      call put_profiles(u, wdot_ql, order)
      call put_profiles(u, wdot_int, order)
      call put_reals(u, dvol)
      write(u, '(10i10)') nnodex, nnodey, nphi3d
      call put_reals(u, capr)
      call put_reals(u, capz)
      call put_reals(u, phi3d)
      call put_reals(u, plane_shift)
      call put_reals(u, rho)
      write(u, '(1p, 6e12.4)') .99, rt                       ! rhoplasm, rt
      call put_reals(u, e(:, :, :, 1))
      call put_reals(u, modulus(e(:, :, :, 1)))
      call put_reals(u, e(:, :, :, 2))
      call put_reals(u, modulus(e(:, :, :, 2)))
      call put_reals(u, e(:, :, :, 3))
      call put_reals(u, edotj_3d)
      write(u, '(10i10)') nplot, nplot
      write(u, '(1p, 6e12.4)') maxval(capr), minval(capr)
      call put_reals(u, x_section)
      call put_reals(u, x_section)
      call put_reals(u, section(:, :, 1))
      call put_reals(u, section(:, :, 2))
      call put_reals(u, section(:, :, 4))
      call put_reals(u, section(:, :, 3))
      call put_reals(u, ntilda(:, :, :, 1))
      close(u)
    end subroutine write_out36

    subroutine write_naoto
      integer :: u, n
      open(newunit=u, file='naoto', status='unknown', form='formatted')
      write(u, '(10i10)') nnodex, nnodey, nphi3d
      call put_reals(u, capr)
      call put_reals(u, capz)
      call put_reals(u, signbz*phi3d)
      do n = 1, 3
         call put_reals(u, e(:, :, :, n))
      end do
      call put_reals(u, ntilda(:, :, :, 1))
      close(u)
    end subroutine write_naoto

    subroutine write_vtk_3d
      character(len=*), parameter :: line = '(6e16.4)'
      integer :: u
      open(newunit=u, file='E_sum_3D.vtk', status='unknown', form='formatted')
      write(u, '(a)') '# vtk DataFile Version 2.0', '3D electric field', 'ASCII', 'DATASET RECTILINEAR_GRID'
      write(u, '(a, 3i8)') 'DIMENSIONS', nnodex, nnodey, nphi3d
      write(u, '(a, i8, a)') 'X_COORDINATES', nnodex, ' float'
      write(u, line) capr
      write(u, '(a, i8, a)') 'Y_COORDINATES', nnodey, ' float'
      write(u, line) capz
      write(u, '(a, i8, a)') 'Z_COORDINATES', nphi3d, ' float'
      write(u, line) signbz*phi3d
      write(u, '(a, i10)') 'POINT_DATA', nnodex*nnodey*nphi3d
      call vtk_scalar(u, 'redotj', edotj_3d, short=.true.)
      call vtk_scalar(u, 'mod_E_sum', modulus3(e), short=.true.)
      call vtk_scalar(u, 'ealpha_sum_mod', modulus(e(:, :, :, 1)), short=.true.)
      call vtk_scalar(u, 'ealpha_sum_real', real(e(:, :, :, 1)), short=.true.)
      call vtk_scalar(u, 'ealpha_sum_imag', aimag(e(:, :, :, 1)), short=.true.)
      call vtk_scalar(u, 'rho_sum', spread(rho, 3, nphi3d), short=.true.)
      call vtk_scalar(u, 'ntilda_real', ntilda_real, short=.true.)
      call vtk_scalar(u, 'xjmod_sum', modulus3(jant), short=.true.)
      call vectors(u, 'B_3d_vector', spread(b(:, :, 1), 3, nphi3d), spread(signbz*b(:, :, 3), 3, nphi3d), &
           spread(b(:, :, 2), 3, nphi3d))
      call vectors(u, 'Sp_3d_vector', s_r, s_phi, s_z)
      close(u)
    end subroutine write_vtk_3d

    subroutine vectors(u, name, f_r, f_phi, f_z)
      integer, intent(in) :: u
      character(len=*), intent(in) :: name
      real, intent(in), dimension(:, :, :) :: f_r, f_phi, f_z
      integer :: i, j, k
      write(u, '(a)') 'VECTORS '//name//' float'
      write(u, '(3f17.4)') (((f_r(i, j, k), f_phi(i, j, k), f_z(i, j, k), i = 1, nnodex), j = 1, nnodey), k = 1, nphi3d)
    end subroutine vectors

    subroutine write_vtk_2d
      character(len=1) :: quarter
      integer :: u, n
      open(newunit=u, file='Efield2D_sum.vtk', status='unknown', form='formatted')
      call vtk_head(u, 'Real E_alpha', capr, capz, short=.true.)
      call vtk_scalar(u, 'Real_E_alpha', real(e(:, :, 1, 1)), short=.true.)
      call vtk_scalar(u, 'Imag_E_alpha', aimag(e(:, :, 1, 1)), short=.true.)
      call vtk_scalar(u, 'rho', rho, short=.true.)
      call vtk_scalar(u, 'redotj', edotj_3d(:, :, 1), short=.true.)
      call vtk_scalar(u, 'fluctuation', ntilda_real(:, :, 1), short=.true.)
      call vtk_scalar(u, 'Real_Eb', real(e(:, :, 1, 3)), short=.true.)
      call vtk_scalar(u, 'Imag_Eb', aimag(e(:, :, 1, 3)), short=.true.)
      do n = 1, 3                                            ! after 1/4, 2/4 and 3/4 of the torus
         write(quarter, '(i1)') n
         call vtk_scalar(u, 'ealpha_re_'//quarter//'_4th', real(e(:, :, nphi3d/4*n, 1)), short=.true.)
      end do
      close(u)

      open(newunit=u, file='E_Sum_rect.vtk', status='unknown', form='formatted')
      call vtk_head(u, 'Real E alpha', capr, plane_shift, short=.true.)
      call vtk_scalar(u, 'Re_E_alpha', plane(:, :, 1), short=.true.)
      call vtk_scalar(u, 'Im_E_alpha', plane(:, :, 2), short=.true.)
      call vtk_scalar(u, 'Re_EdotJ', plane(:, :, 3), short=.true.)
      close(u)

      open(newunit=u, file='E_Sum_toroidal.vtk', status='unknown', form='formatted')
      call vtk_head(u, 'Real E_toroidal_2D', x_section, x_section, short=.true.)
      call vtk_scalar(u, 'E_alpha_re', section(:, :, 1), short=.true.)
      call vtk_scalar(u, 'E_alpha_im', section(:, :, 2), short=.true.)
      call vtk_scalar(u, 'Real_EdotJ', section(:, :, 3), short=.true.)
      call vtk_scalar(u, 'capr_plot', section(:, :, 4), short=.true.)
      close(u)
    end subroutine write_vtk_2d

  end subroutine aorsa2dSum

  elemental real function modulus(z)
    complex, intent(in) :: z
    modulus = sqrt(real(conjg(z)*z))
  end function modulus

  function modulus3(f) result(m)                             ! of a vector
    complex, intent(in) :: f(:, :, :, :)
    real :: m(size(f, 1), size(f, 2), size(f, 3))
    m = sqrt(real(conjg(f(:, :, :, 1))*f(:, :, :, 1) + conjg(f(:, :, :, 2))*f(:, :, :, 2) &
         + conjg(f(:, :, :, 3))*f(:, :, :, 3)))
  end function modulus3

  ! --- antenna ---

  ! Fourier coefficients of the current in the straps, 0 for modes that are not in the sum
  subroutine antenna_spectrum(phi3d, cn, cnmod2)
    real, intent(in) :: phi3d(:)
    complex, intent(out) :: cn(-1024:1024)
    real, intent(out) :: cnmod2(nphi1:nphi2)                 ! weights for the power
    integer, parameter :: n = 2048
    character(len=*), parameter :: line = '(i10, 1p, 9e12.4)'
    character(len=*), parameter :: head = '("1"/6x, "  k   ", 2x, " phi  ", 6x, "re cur", 4x, " im cur ", ' &
         //'4x, " re jsum", 4x, " im jsum", 4x, " re csum", 4x, " im csum"/"0")'
    real :: phi(n)
    complex :: current(n), back(n), work(n)
    integer :: k, u
    phi = [((k - 1)*(2.0*pi/n), k = 1, n)]
    current = [(antenna_current(rant*phi(k)), k = 1, n)]
    cn = 0.0
    call fftn2(current, work, n, n, -1024, 1024, cn)
    call fftin2(back, work, n, n, -1024, 1024, cn)
    write(16, head)
    do k = 1, n
       write(16, line) k, phi(k), current(k), back(k), series(-1023, 1024, phi(k))
    end do
    cn(:nphi1-1) = 0.0
    cn(nphi2+1:) = 0.0
    write(16, head)
    do k = 1, nphi3d
       write(16, line) k, phi3d(k), antenna_current(rant*phi3d(k)), series(nphi1, nphi2, phi3d(k))
    end do

    open(newunit=u, file='bharvey2_3d', status='unknown', form='formatted')
    write(u, '(1p, 6e12.4)') xi0, xlt
    do k = nphi1, nphi2
       cnmod2(k) = conjg(cn(k))*cn(k)*(xi0/xlt)**2
       write(u, '(2i10, 1p, 9e12.4)') k - nphi1 + 1, k, cn(k), cnmod2(k)
    end do
    close(u)

  contains

    complex function series(k1, k2, phi)
      integer, intent(in) :: k1, k2
      real, intent(in) :: phi
      integer :: k
      series = 0.0
      do k = k1, k2
         series = series + cn(k)*exp(zi*k*phi)
      end do
    end function series
  end subroutine antenna_spectrum

  ! Current at the distance z along the wall, relative to that of one strap: 1 within the width of
  ! a strap, with its phase
  complex function antenna_current(z)
    real, intent(in) :: z
    real :: z_strap, zmax, distance
    integer :: n
    zmax = rant*(2.0*pi)
    antenna_current = 0.0
    do n = 1, nstrap
       z_strap = -wd*(real(nstrap) - 1.)/2. + (n - 1)*wd
       if (z_strap < 0.0) z_strap = z_strap + zmax
       if (z_strap > zmax) z_strap = z_strap - zmax
       distance = z - z_strap
       if (z_strap == 0.0) distance = min(z, zmax - z)
       if (abs(distance) <= xlt/2.) antenna_current = antenna_current + exp(zi*(phase_array(n)*pi/180.))
    end do
  end function antenna_current

end module mode_sum_mod
