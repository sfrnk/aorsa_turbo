! Reads out38 and makes the plots aorsa2d.ps, aorsa_wdot.ps and movie.ps, the VTK files and the
! text files for other codes. Compiled with 4-byte default reals.
!
! Arrays by species have the index 0 (electrons) to 6. The names of the arrays are those of
! aorsa2dMain.F where the data come from; test/out38.layout lists the order in out38.
! _avg: flux average, between rhon(n) and rhon(n+1). _int: integrated over rho, up to rhon(n)

module fieldws_mod

  use, intrinsic :: iso_fortran_env, only: real32, real64
  use text_io
  use plot_lib
  use prof_mod, only: profstart, profend
  use aorsa2din_mod, only: eqtype, nzeta_wdoti, plot_only, ql_plot_interp
  implicit none
  private
  public :: fieldws

  real, parameter :: q = 1.6e-19

contains

subroutine fieldws(dfquotient, rmin_zoom, rmax_zoom)
  real, intent(in) :: dfquotient             ! level of the plot of D(x, kx), see plot_contour. 0: 20 levels
  real, intent(in) :: rmin_zoom, rmax_zoom   ! range of R in the plot of the profiles at the edge

  complex, parameter :: zi = (0.0, 1.0)

  integer :: nnodex, nnodey, jmid, nkx, nky, nnoderho, nh, nthetam, ndisti1, ndisti2
  real :: rhoplasm, prfin, omgrf, scalex

  ! (R, Z) and (R, Z, species)
  real, allocatable :: capr(:), y(:), xkphi(:)
  real, allocatable, dimension(:, :) :: rho, theta, xn, xkte, xkti, reomg1, reomg2, reomg3, reomglh, &
       xjx, xjy, xjz, redotjt, redotjs, bmod, bmod_mid, bratio, qsafety, btau, bzeta, spx, spy, spz, &
       wdott, divq, fz0t, gpsi, kpsi, muhat, nu_star, ipsi, omgexb, uzeta, utheta, capr_bpol_mid2, &
       fpsi0, ftheta0, pressi, dldb_tot12, dxxuyy, dyyuzz, gradprlb, xkprl
  real, allocatable, dimension(:, :, :) :: redotj, wdot, fz0
  complex, allocatable, dimension(:, :) :: xkperp_cold, xkperp_cold2, acold, bcold, ccold, ex, ey, ez, &
       xjpxe, xjpye, xjpze, ealpha, ebeta, eb, eplus, eminus, bxwave, bywave, bzwave, ntilda_e, &
       eplus_flux_plot, eminus_flux_plot, xkperp_flux_plot, xkperp2_slow, xkperp2_fast, p_ono

  ! (kx, ky) and (R, kx)
  real, allocatable :: xkxsav(:), xkysav(:)
  real, allocatable, dimension(:, :) :: exkmod, eykmod, ezkmod, capd, xkb

  ! (rho), (rho, species) and (rho, theta)
  real, allocatable, dimension(:) :: rhon, rhon_half, gradprlb2_avg, thetam, dvol, volume, xnavg, vyavg, &
       fz0tavg, fz0t_int, xjprlavg, xjprl_int, xjhat, xkhat, gpsi_avg, kpsi_avg, muhat_avg, nu_star_avg, &
       ipsi_avg, bmod_midavg, capr_bpol_midavg, dldbavg
  real, allocatable, dimension(:, :) :: redotjavg, redotjavg_int, wdotavg, wdotavg_int, wdot_ql, &
       wdot_ql_int, fz0avg, xniavg, xktavg, capr_flux, capz_flux, bmod_flux
  complex, allocatable, dimension(:, :) :: eplus_flux, eminus_flux, xkperp_flux

  ! The same from run_rf2x (rf2x_setup2.f), which has its own rho grid. _dvol: per rho interval
  integer :: nnoderho2, nh2
  real, allocatable, dimension(:) :: rhon2, rhon2_half, dvol2, volume2, redotjiavg2, xjprlavg2, xjprl_int2
  real, allocatable, dimension(:, :) :: redotjavg2, redotj_int2, redotj_dvol2, wdotavg2, wdot_int2, wdot_dvol2

  call profstart('read out38')
  call read_out38
  call profend('read out38')

  ! the contours of a mirror are stretched in R
  scalex = 1.0
  if (eqtype == 'mirror') scalex = 10.0

  eplus = sqrt(0.5)*(ealpha + zi*ebeta)
  eminus = sqrt(0.5)*(ealpha - zi*ebeta)
  bratio = min(bmod_mid/bmod, 1.0)
  nh = nnoderho - 1
  nh2 = nnoderho2 - 1
  rhon_half = (rhon(1:nh) + rhon(2:nh+1))/2.
  rhon2_half = (rhon2(1:nh2) + rhon2(2:nh2+1))/2.0

  call write_vtk
  call write_profiles
  call write_fields

  call open_plot('aorsa2d', height=1.5, width=3)
  call equilibrium_pages
  call flux_average_pages
  call flow_pages
  call midplane_pages
  call cold_plasma_pages
  call wave_pages
  call absorption_pages
  call spectrum_pages
  call wave_modulus_pages
  call pgclos

  call open_plot('aorsa_wdot')
  call power_pages
  if (ndisti1 == 1 .or. ndisti2 == 1) then
     call velocity_space_pages(ndisti1, ndisti2, rhon)
  else
     call empty_files
  end if
  call wave_b_pages
  call flux_surface_pages
  call pgclos

  call open_plot('movie', height=1.5)
  call movie_pages
  call pgclos

contains

  ! --- input ---

  subroutine read_out38
    integer :: n1, n2, is, k
    call get_open('out38')
    call get_integers(n1, n2)                                ! electron Z table, not plotted
    call skip(n1)
    call skip(n2)
    do k = 1, 3
       call skip(2*n1*n2)
    end do

    call get_integers(nnodex, nnodey, jmid, n1, n2)
    call allocate_fields
    call get_reals(rhoplasm, prfin, omgrf)
    call skip(nnodex)                                        ! x
    call get_reals(y)
    call get_reals(capr)
    call get_reals(xkphi)
    call get_reals(rho)
    call get_reals(theta)
    call get_reals(xn)
    call get_reals(xkte)
    call get_reals(xkti)
    call get_reals(xkperp_cold)
    call get_reals(xkperp_cold2)
    call get_reals(acold)
    call get_reals(bcold)
    call get_reals(ccold)
    call get_reals(reomg1)
    call get_reals(reomg2)
    call get_reals(reomg3)
    call get_reals(reomglh)
    call get_reals(xjx)
    call get_reals(xjy)
    call get_reals(xjz)
    call get_reals(ex)
    call get_reals(ey)
    call get_reals(ez)
    call get_reals(xjpxe)
    call get_reals(xjpye)
    call get_reals(xjpze)

    call get_integers(n1, nkx)
    call get_integers(n2, nky)
    k = 2*(nkx - n1 + 1)*(nky - n2 + 1)                      ! size of exk, eyk, ezk
    nkx = 2*nkx
    nky = 2*nky
    allocate(xkxsav(nkx), xkysav(nky), exkmod(nkx, nky), eykmod(nkx, nky), ezkmod(nkx, nky))
    allocate(capd(nnodex, nkx), xkb(nnodex, nkx))
    call get_reals(xkxsav)
    call get_reals(xkysav)
    call get_reals(exkmod)
    call get_reals(eykmod)
    call get_reals(ezkmod)
    do is = 0, 3
       call get_reals(redotj(:, :, is))
    end do
    call get_reals(redotjt)
    call get_reals(bmod)
    call get_reals(qsafety)
    call get_reals(ealpha)
    call get_reals(ebeta)
    call get_reals(eb)
    call get_reals(btau)
    call get_reals(bzeta)
    call get_reals(spx)
    call get_reals(spy)
    call get_reals(spz)
    do n1 = 1, 3
       call skip(k)
    end do
    do is = 0, 2
       call get_reals(wdot(:, :, is))
    end do
    call get_reals(wdott)
    call get_reals(divq)
    call get_reals(capd)
    call get_reals(xkb)

    call get_integers(nnoderho)
    call allocate_averages
    call get_reals(rhon)
    call get_reals(gradprlb2_avg)
    call get_integers(nthetam)
    allocate(thetam(nthetam))
    call get_reals(thetam)
    call get_reals(dvol)
    call get_reals(volume)
    call get_reals(xnavg)
    call get_species(wdotavg, 0, 2)
    call get_reals(vyavg)
    call skip(nnoderho)                                      ! dvydrho
    call get_species(redotjavg, 0, 3)
    call skip(nnoderho)                                      ! redotjtavg
    call get_reals(redotjs)
    call get_reals(wdot(:, :, 3))
    call get_species(wdotavg, 3, 3)
    do is = 0, 3
       call get_reals(fz0(:, :, is))
    end do
    call get_reals(fz0t)
    call get_species(fz0avg, 0, 3)
    call get_reals(fz0tavg)
    call get_reals(xjprlavg)
    call get_reals(xjprl_int)
    call get_reals(fz0t_int)
    call get_reals(xjhat)
    call get_reals(xkhat)
    call get_reals(gpsi_avg)
    call get_reals(gpsi)
    call get_reals(kpsi_avg)
    call get_reals(kpsi)
    call get_reals(muhat_avg)
    call get_reals(muhat)
    call get_reals(nu_star_avg)
    call get_reals(nu_star)
    call get_reals(ipsi_avg)
    call get_reals(ipsi)
    call get_reals(omgexb)
    call get_reals(uzeta)
    call get_reals(utheta)
    call get_species(xniavg, 1, 3)
    call skip(nnoderho)                                      ! xna_sloavg
    call get_species(xktavg, 0, 3)
    call skip(nnoderho)                                      ! redotjsavg
    call get_reals(bmod_mid)
    call get_reals(bmod_midavg)
    call get_reals(capr_bpol_mid2)
    call get_reals(capr_bpol_midavg)
    do is = 4, 6
       call get_reals(redotj(:, :, is))
    end do
    call get_species(redotjavg, 4, 6)
    do is = 4, 6
       call get_reals(wdot(:, :, is))
    end do
    call get_species(wdotavg, 4, 6)
    do is = 4, 6
       call get_reals(fz0(:, :, is))
    end do
    call get_species(fz0avg, 4, 6)
    call get_species(xniavg, 4, 6)
    call get_species(xktavg, 4, 6)
    call get_species(wdotavg_int, 0, 6)
    call get_species(wdot_ql_int, 0, 6)
    call get_species(redotjavg_int, 0, 6)

    ! written by run_rf2x
    call get_integers(n1, n2)                                ! nnodex, nnodey
    call get_reals(rhoplasm)
    call skip(nnodex)                                        ! x
    call get_reals(y)
    call get_reals(capr)
    call get_reals(rho)
    call get_reals(theta)
    call get_integers(nnoderho2)
    allocate(rhon2(nnoderho2), dvol2(nnoderho2), volume2(nnoderho2), redotjiavg2(nnoderho2), &
         xjprlavg2(nnoderho2), xjprl_int2(nnoderho2))
    allocate(redotjavg2(nnoderho2, 0:6), redotj_int2(nnoderho2, 0:6), redotj_dvol2(nnoderho2, 0:6), &
         wdotavg2(nnoderho2, 0:6), wdot_int2(nnoderho2, 0:6), wdot_dvol2(nnoderho2, 0:6))
    call get_reals(rhon2)
    call get_reals(dvol2)
    call get_reals(volume2)
    call get_species(redotjavg2, 0, 6)
    call get_reals(redotjiavg2)
    call get_reals(xjprlavg2)
    call get_reals(xjprl_int2)
    call get_species(wdotavg2, 0, 6)
    call get_species(redotj_int2, 0, 6)
    call get_species(wdot_int2, 0, 6)
    call get_species(redotj_dvol2, 0, 6)
    call get_species(wdot_dvol2, 0, 6)

    call get_species(wdot_ql, 0, 6)
    call get_reals(dldbavg)
    call get_reals(bxwave)
    call get_reals(bywave)
    call get_reals(bzwave)
    call get_reals(ntilda_e)
    call get_reals(fpsi0)
    call get_reals(ftheta0)
    call get_reals(pressi)
    call get_reals(dldb_tot12)
    call get_integers(ndisti1, ndisti2, n1)
    call get_reals(eplus_flux_plot)
    call get_reals(eminus_flux_plot)
    call get_reals(xkperp_flux_plot)
    allocate(eplus_flux(nnoderho, nthetam), eminus_flux(nnoderho, nthetam), xkperp_flux(nnoderho, nthetam), &
         capr_flux(nnoderho, nthetam), capz_flux(nnoderho, nthetam), bmod_flux(nnoderho, nthetam))
    call get_reals(eplus_flux)
    call get_reals(eminus_flux)
    call get_reals(xkperp_flux)
    call get_reals(capr_flux)
    call get_reals(capz_flux)
    call get_reals(bmod_flux)
    call get_reals(dxxuyy)
    call get_reals(dyyuzz)
    call get_reals(gradprlb)
    call get_reals(xkperp2_slow)
    call get_reals(xkperp2_fast)
    call get_reals(xkprl)
    call get_reals(p_ono)
    call get_close
  end subroutine read_out38

  subroutine allocate_fields
    integer :: nx, ny
    nx = nnodex
    ny = nnodey
    allocate(capr(nx), y(ny), xkphi(nx))
    allocate(rho(nx, ny), theta(nx, ny), xn(nx, ny), xkte(nx, ny), xkti(nx, ny), reomg1(nx, ny), &
         reomg2(nx, ny), reomg3(nx, ny), reomglh(nx, ny), xjx(nx, ny), xjy(nx, ny), xjz(nx, ny), &
         redotjt(nx, ny), redotjs(nx, ny), bmod(nx, ny), bmod_mid(nx, ny), bratio(nx, ny), &
         qsafety(nx, ny), btau(nx, ny), bzeta(nx, ny), spx(nx, ny), spy(nx, ny), spz(nx, ny), &
         wdott(nx, ny), divq(nx, ny), fz0t(nx, ny), gpsi(nx, ny), kpsi(nx, ny), muhat(nx, ny), &
         nu_star(nx, ny), ipsi(nx, ny), omgexb(nx, ny), uzeta(nx, ny), utheta(nx, ny), &
         capr_bpol_mid2(nx, ny), fpsi0(nx, ny), ftheta0(nx, ny), pressi(nx, ny), dldb_tot12(nx, ny), &
         dxxuyy(nx, ny), dyyuzz(nx, ny), gradprlb(nx, ny), xkprl(nx, ny))
    allocate(redotj(nx, ny, 0:6), wdot(nx, ny, 0:6), fz0(nx, ny, 0:6))
    allocate(xkperp_cold(nx, ny), xkperp_cold2(nx, ny), acold(nx, ny), bcold(nx, ny), ccold(nx, ny), &
         ex(nx, ny), ey(nx, ny), ez(nx, ny), xjpxe(nx, ny), xjpye(nx, ny), xjpze(nx, ny), &
         ealpha(nx, ny), ebeta(nx, ny), eb(nx, ny), eplus(nx, ny), eminus(nx, ny), bxwave(nx, ny), &
         bywave(nx, ny), bzwave(nx, ny), ntilda_e(nx, ny), eplus_flux_plot(nx, ny), &
         eminus_flux_plot(nx, ny), xkperp_flux_plot(nx, ny), xkperp2_slow(nx, ny), &
         xkperp2_fast(nx, ny), p_ono(nx, ny))
  end subroutine allocate_fields

  subroutine allocate_averages
    integer :: n
    n = nnoderho
    allocate(rhon(n), gradprlb2_avg(n), dvol(n), volume(n), xnavg(n), vyavg(n), fz0tavg(n), fz0t_int(n), &
         xjprlavg(n), xjprl_int(n), xjhat(n), xkhat(n), gpsi_avg(n), kpsi_avg(n), muhat_avg(n), &
         nu_star_avg(n), ipsi_avg(n), bmod_midavg(n), capr_bpol_midavg(n), dldbavg(n))
    allocate(redotjavg(n, 0:6), redotjavg_int(n, 0:6), wdotavg(n, 0:6), wdotavg_int(n, 0:6), &
         wdot_ql(n, 0:6), wdot_ql_int(n, 0:6), fz0avg(n, 0:6), xniavg(n, 1:6), xktavg(n, 0:6))
    xniavg = 0.0
  end subroutine allocate_averages

  ! f(rho) of species is1 to is2
  subroutine get_species(f, is1, is2)
    real, intent(inout) :: f(:, :)                           ! the last species is always 6
    integer, intent(in) :: is1, is2
    integer :: is
    do is = is1, is2
       call get_reals(f(:, size(f, 2) - 6 + is))
    end do
  end subroutine get_species

  ! --- other output files ---

  ! Without a CQL3D distribution these files are empty
  subroutine empty_files
    close(new_file('E_kicks_2D.vtk'))
    close(new_file('Bql_avg_2D.vtk'))
    close(new_file('Cql_avg_2D.vtk'))
  end subroutine empty_files

  subroutine write_vtk
    integer :: u
    u = new_file('Efield_2D.vtk')
    call vtk_head(u, 'Real E_alpha', capr, y)
    call vtk_scalar(u, 'Real_E_alpha', real(ealpha))
    call vtk_scalar(u, 'Acold', real(acold))
    call vtk_scalar(u, 'Bcold', real(bcold))
    call vtk_scalar(u, 'Ccold', real(ccold))
    call vtk_scalar(u, 'Real_eb', real(eb))
    call vtk_scalar(u, 'Imag_eb', aimag(eb))
    call vtk_scalar(u, 'redotj', redotjt)
    call vtk_scalar(u, 'redotje', redotj(:, :, 0))
    call vtk_scalar(u, 'redotj1', redotj(:, :, 1))
    call vtk_scalar(u, 'redotj2', redotj(:, :, 2))
    call vtk_scalar(u, 'redotj3', redotj(:, :, 3))
    call vtk_scalar(u, 'wdote', wdot(:, :, 0))
    call vtk_scalar(u, 'wdoti2', wdot(:, :, 2))
    call vtk_scalar(u, 'wdoti1', wdot(:, :, 1))
    call vtk_scalar(u, 'wdoti3', wdot(:, :, 3))
    call vtk_scalar(u, 'wdoti4', wdot(:, :, 4))
    call vtk_scalar(u, 'wdot_tot', wdott)
    call vtk_scalar(u, 'rho', rho)
    call vtk_scalar(u, 'fz0', fz0t)
    call vtk_scalar(u, 'mod_eb', modulus(eb))
    call vtk_scalar(u, 'mod_e', sqrt(real(conjg(ealpha)*ealpha + conjg(ebeta)*ebeta + conjg(eb)*eb)))
    call vtk_scalar(u, 'mod_eplus', modulus(eplus))
    call vtk_scalar(u, 'mod_eminus', modulus(eminus))
    call vtk_scalar(u, 're_eplus', real(eplus))
    call vtk_scalar(u, 'im_eplus', aimag(eplus))
    call vtk_scalar(u, 're_eminus', real(eminus))
    call vtk_scalar(u, 'im_eminus', aimag(eminus))
    call vtk_scalar(u, 'omgexb', omgexb)
    call vtk_scalar(u, 'uzeta', uzeta)
    call vtk_scalar(u, 'fpsi0', fpsi0)
    call vtk_scalar(u, 'ftheta0', ftheta0)
    call vtk_scalar(u, 'ntilda_e_real', real(ntilda_e)/1.0e+19)
    call vtk_scalar(u, 'divq', divq)
    call vtk_scalar(u, 'reomg1', reomg1)
    call vtk_scalar(u, 'reomg2', reomg2)
    call vtk_scalar(u, 'reomglh', reomglh)
    call vtk_scalar(u, 'Re_kperp2_fast', real(xkperp2_fast))
    call vtk_scalar(u, 'Im_kperp2_fast', aimag(xkperp2_fast))
    call vtk_scalar(u, 'Re_kperp2_slow', real(xkperp2_slow))
    call vtk_scalar(u, 'Im_kperp2_slow', aimag(xkperp2_slow))
    call vtk_scalar(u, 'xkprl_a', xkprl)
    call vtk_scalar(u, 'Re_P_a', real(p_ono))
    call vtk_scalar(u, 'Re_P_a', real(p_ono))
    call vtk_scalar(u, 'xn', xn/1.0e+19)
    call vtk_scalar(u, 'xkte', xkte/q)
    close(u)

    u = new_file('Poynting_2D.vtk')
    call vtk_head(u, '2D Poynting vector field', capr, y)
    call vtk_scalar(u, 'Spx', spx)
    call vtk_scalar(u, 'Spy', spy)
    call vtk_scalar(u, 'Spz', spz)
    call vtk_scalar(u, 'abs_jantx', abs(xjx))
    call vtk_scalar(u, 'abs_janty', abs(xjy))
    call vtk_scalar(u, 'abs_jantz', abs(xjz))
    close(u)

    u = new_file('capd.vtk')
    call vtk_head(u, 'Contour plot of D(x, kx)', capr, xkxsav)
    call vtk_scalar(u, 'capd', capd*1.0e-15)
    call vtk_scalar(u, 'xkb', xkb)
    close(u)

    u = new_file('Eb_spectrum.vtk')
    call vtk_head(u, 'Contour plot of Eb(kx, ky)', xkxsav, xkysav)
    call vtk_scalar(u, 'Eb_spectrum', ezkmod)
    call vtk_scalar(u, 'Ex_spectrum', exkmod)
    call vtk_scalar(u, 'Ey_spectrum', eykmod)
    close(u)
  end subroutine write_vtk

  ! Flux averages: one line for each rho
  subroutine write_profiles
    character(len=*), parameter :: line = '(i10,1p,9e12.4)'
    integer :: u, n
    u = new_file('swain')
    write(u, '(i10)') nnoderho
    do n = 1, nnoderho
       write(u, line) n, rhon(n), redotjavg(n, 0:5), xjprlavg(n)
    end do
    close(u)
    u = new_file('murakami')
    write(u, '(i10)') nnoderho
    do n = 1, nnoderho
       write(u, line) n, rhon(n), wdotavg(n, :), xjprlavg(n)
    end do
    close(u)
    u = new_file('mchoi2')
    write(u, '(i10)') nh
    do n = 1, nh
       write(u, line) n, rhon_half(n), redotjavg(n, 2), wdotavg(n, 2), wdot_ql(n, 2)
    end do
    close(u)
    ! stays open: this file has all toroidal modes, the others only the last one
    open(unit=72, file='bertelli', status='unknown', form='formatted')
    write(72, '(i10)') nh2
    do n = 1, nh2
       write(72, line) n, rhon2_half(n), wdotavg2(n, :)
    end do
  end subroutine write_profiles

  subroutine write_fields
    integer :: u, i, j
    u = new_file('bharvey')                                  ! also aorsa_flds_xyz.dat in mcgo for nphi = 1
    write(u, '(10i10)') nnodex, nnodey
    call put_reals(u, capr)
    call put_reals(u, y)
    call put_reals(u, eplus)
    call put_reals(u, eminus)
    call put_reals(u, eb)
    call put_reals(u, ex)
    call put_reals(u, ey)
    call put_reals(u, ez)
    call put_reals(u, bxwave)
    call put_reals(u, bywave)
    call put_reals(u, bzwave)
    write(u, '(1p,6e12.4)') rhoplasm
    call put_reals(u, rho)
    close(u)
    u = new_file('zowens')
    write(u, '(10i10)') nnodex, nnodey
    call put_reals(u, capr)
    call put_reals(u, y)
    call put_reals(u, rho)
    call put_reals(u, bratio)
    close(u)
    u = new_file('E_lab_frame')
    write(u, '(10i10)') nnodex, nnodey
    call put_reals(u, capr)
    call put_reals(u, y)
    call put_reals(u, ex)
    call put_reals(u, ey)
    call put_reals(u, ez)
    close(u)
    u = new_file('mchoi3')
    write(u, '(10i10)') nnodex, nnodey
    do i = 1, nnodex
       do j = 1, nnodey
          write(u, '(2i10,1p,10e12.4)') i, j, capr(i), y(j), wdot(i, j, 2)
       end do
    end do
    close(u)
  end subroutine write_fields

  elemental real function modulus(z)
    complex, intent(in) :: z
    modulus = sqrt(real(conjg(z)*z))
  end function modulus

  ! --- kinds of pages ---

  ! Contours in the poloidal plane, with the edge of the plasma (rho = 1). 20 levels if n is not given
  subroutine field2d(title, f, n, whole)
    character(len=*), intent(in) :: title
    real, intent(in) :: f(:, :)
    integer, intent(in), optional :: n
    logical, intent(in), optional :: whole
    integer :: nlevel
    nlevel = 20
    if (present(n)) nlevel = n
    call plot_contour(title, 'R (m)', 'Z (m)', capr, y, f, nlevel, scale=scalex, whole=whole, edge=rho)
  end subroutine field2d

  ! Curve in the midplane
  subroutine midplane(title, ylab, f)
    character(len=*), intent(in) :: title, ylab
    real, intent(in) :: f(:, :)
    call plot_line(title, ylab, capr, f(:, jmid), 'padded', 'R (m)')
  end subroutine midplane

  ! Real and imaginary part of name in the midplane
  subroutine midplane_re_im(title, name, unit, z)
    character(len=*), intent(in) :: title, name, unit
    complex, intent(in) :: z(:, :)
    call plot_re_im(title, 'R (m)', 'Re '//name//' '//unit, 'Im '//name//' '//unit, capr, z(:, jmid))
  end subroutine midplane_re_im

  subroutine two_axes(title, xlab, ylab, ylab2, x, y1, y2)
    character(len=*), intent(in) :: title, xlab, ylab, ylab2
    real, intent(in) :: x(:), y1(:), y2(:)
    real :: r2(2)
    r2 = [minval(y2), maxval(y2)]
    call plot_two_axes(title, xlab, ylab, ylab2, x, y1, y2, y_range(y1, 'padded'), r2 + [-0.1, 0.1]*abs(r2))
  end subroutine two_axes

  ! current_density and current (integrated over rho) at x, and per MW of power: density times
  ! factor/prfin, with the label ylab
  subroutine driven_current(x, current_density, current, total, ylab, factor)
    real, intent(in) :: x(:), current_density(:), current(:), total, factor
    character(len=*), intent(in) :: ylab
    character(len=*), parameter :: title = 'Flux surface driven current'
    real :: s
    call two_axes(title, 'rho', 'xjprl (Amps/m2)', 'I (Amps)', x, current_density, current)
    if (total < 0.0) call two_axes(title, 'rho', '-xjprl (Amps/m2)', '-I (Amps)', x, -current_density, -current)
    if (total /= 0.0) then
       s = sign(1.0, total)
       if (prfin /= 0.0) s = s*factor/prfin
       call plot_line(title, ylab, x, s*current_density, 'padded')
       call plot_line(title, 'I (kA)', x, sign(1.0, total)*current/1.0e+03, 'padded')
    end if
  end subroutine driven_current

  ! --- pages of aorsa2d.ps ---

  subroutine equilibrium_pages
    real :: n_range(2), t_range(2), te(nnodex), ti(nnodex), n(nnodex), jy(nnodex)
    logical :: inside(nnodex)
    call field2d('|B|_{mid} surfaces', bmod_mid, 50)
    call field2d('Bratio surfaces', bratio)
    call field2d('ipsi', ipsi)
    call plot_line('I(psi) ', 'I(psi) m-T', rhon, ipsi_avg, 'bottom')
    call field2d('R*B_{pol}-mid2 surfaces', capr_bpol_mid2)
    call plot_line('<|B|_{mid}>', 'bmod_{mid} (T)', rhon_half, bmod_midavg(1:nh), 'bottom')
    call plot_line('parallel gradient of B', 'gradprlb avg (T/m)', rhon_half, gradprlb2_avg(1:nh), 'bottom')
    call plot_line('<R*B_{pol}>', 'capr_bpol (mT)', rhon_half, capr_bpol_midavg(1:nh), 'padded')

    n = xn(:, jmid)
    te = xkte(:, jmid)/q
    ti = xkti(:, jmid)/q
    jy = xjy(:, jmid)
    inside = capr > minval(capr)*1.01 .and. capr < maxval(capr)*.99
    n_range = [min(0.0, minval(n, inside)), 2.0*max(0.0, maxval(n, inside))]
    t_range = [0.0, max(maxval(ti), maxval(te))]
    call profiles('Plasma profiles', ' n [m^{-3}]', 'T (eV)', 'Jy (scaled)', n, te, ti, jy, &
         [minval(capr), maxval(capr)], n_range, t_range, 3.5, 2)
    n_range = [min(0.0, minval(n), minval(te), minval(ti), minval(jy)), &
         0.5*max(maxval(n), maxval(te), maxval(ti), maxval(jy), 0.0)]
    if (abs(n_range(1) - n_range(2)) < 1e-3) n_range(2) = n_range(1) + 1e-3
    call profiles('Edge density in midplane', 'density (m-3)', ' ', 'Jy', n, te, ti, jy, &
         [rmin_zoom, rmax_zoom], n_range, 0.5*t_range, 2.0, 1)
    call plot_line('k_{\phi} = n_{phi} / R', 'kphi [m^{-1}]', capr, xkphi, 'padded', 'R (m)')

  end subroutine equilibrium_pages

  ! Density with the axis on the left, temperatures on the right, antenna current without axis
  subroutine profiles(title, ylab, ylab2, name_jy, n, te, ti, jy, xr, n_range, t_range, offset, te_style)
    character(len=*), intent(in) :: title, ylab, ylab2, name_jy
    real, intent(in) :: n(:), te(:), ti(:), jy(:), xr(2), n_range(2), t_range(2), offset
    integer, intent(in) :: te_style
    character(len=11) :: names(4)
    names = [character(len=11) :: 'n', 'Te', 'Ti', ' ']
    call open_page(title, 'R (m)', ylab, xr, n_range, 'BNST', nblue, offset)
    call draw(capr, n, nblue, 1)
    call right_axis(ylab2, xr, t_range, nred, offset)
    call draw(capr, te, nred, te_style)
    call draw(capr, ti, ngreen, 3)
    if (maxval(jy) > minval(jy)) then
       names(4) = name_jy
       call pgswin_g(xr, [minval(jy), maxval(jy)])
       call draw(capr, jy, nblack, 1)
    end if
    call legend(names, [nblue, nred, ngreen, nblack], [1, te_style, 3, 1])
    call pgsci(nblack)
    call pgsls(1)
  end subroutine profiles

  subroutine flux_average_pages
    call plot_line('Flux surface average density', 'density [m^{-3}]', rhon_half, xnavg(1:nh), 'padded')
    call plot_line('Differential volume element', 'dVol (m3)', rhon_half, dvol(1:nh), 'padded')
    call plot_line('Integrated volume', 'volume (m3)', rhon, volume, 'padded')
    call plot_line('<electron temperature>', 'kTe (eV)', rhon_half, xktavg(1:nh, 0)/q, 'padded')
    call plot_line('<ion temperature>', 'kTi (eV)', rhon_half, xktavg(1:nh, 1)/q, 'padded')
    call plot_line('Flux average beam density', 'density (m-3)', rhon_half, xniavg(1:nh, 3), 'padded')
    call plot_line('Flux average beam temperature', 'kTi_fast (eV)', rhon_half, xktavg(1:nh, 3)/q, 'padded')
    call plot_line('Flux average minority density', 'density (m-3)', rhon_half, xniavg(1:nh, 2), 'padded')
    call plot_line('Flux average majority density', 'density (m-3)', rhon_half, xniavg(1:nh, 1), 'padded')
    call plot_line('<minority temperature>_{psi}', 'kT2 (eV)', rhon_half, xktavg(1:nh, 2)/q, 'padded')
    call field2d('Contour plot of density', xn)

    call plot_species('Flux surface average redotj', 'rho', 'redotj (watts/m3)', rhon_half, redotjavg(1:nh, :), .false.)
    call plot_species('Flux surface average redotj', 'rho', 'redotj (watts/m3)', rhon_half, redotjavg(1:nh, :), .true.)
    call plot_species('Integrated redotj', 'rho', 'P (Watts)', rhon, redotjavg_int, .false.)
    call driven_current(rhon_half, xjprlavg(1:nh), xjprl_int(1:nh), xjprl_int(nnoderho), 'xjprl (A/cm2/MW)', &
         1.0e+06*1.0e-04)
    if (nzeta_wdoti /= 0) then
       call plot_species('Flux surface average wdot', 'rho', 'wdot (Watts/m3)', rhon_half, wdotavg(1:nh, :), .false.)
       call plot_species('Integrated wdot', 'rho', 'P (Watts)', rhon, wdotavg_int, .false.)
       call plot_line('Flux surface average wdoti1', 'wdoti1 (watts/m3)', rhon_half, wdotavg(1:nh, 1), 'padded')
       call plot_line('Flux surface average wdoti2', 'wdoti2 (watts/m3)', rhon_half, wdotavg(1:nh, 2), 'padded')
    end if
    call plot_species('Flux average Toroidal force', 'rho', 'force (Nt/m^{3})', rhon_half, fz0avg(1:nh, :), .false.)
    call two_axes('Flux average toroidal force', 'rho', 'force (Nt/m3)', 'integrated force (Nt/m)', rhon_half, &
         fz0tavg(1:nh), fz0t_int(1:nh))
  end subroutine flux_average_pages

  ! Flows driven by the wave
  subroutine flow_pages
    call plot_line('Flux surface average Vy', 'Vy (m/s)', rhon_half, vyavg(1:nh), 'padded')
    call field2d('Toroidal angular speed G(psi)', gpsi)
    call midplane('Toroidal angular speed G(psi)', 'Gpsi (sec-1)', gpsi)
    call field2d('Poloidal speed/B_{pol} = K(psi)', kpsi)
    call midplane('Poloidal speed / B_pol = K(psi)', 'K(psi) (m/s/T)', kpsi)
    call field2d('Toroidal velocity (uzeta)', uzeta)
    call midplane('Toroidal velocity (uzeta)', 'uzeta (m/sec)', uzeta)
    call field2d('Poloidal velocity (utheta)', utheta)
    call midplane('Poloidal velocity (utheta)', 'utheta (m/sec)', utheta)
    call field2d('ExB shearing rate (omgexb)', omgexb)
    call midplane('ExB shearing rate (omgexb)', 'omgexb (sec-1)', omgexb)
    call plot_line('xjhat(rho)', 'xjhat (kg m-2 s-1)', rhon_half, xjhat(1:nh), 'padded')
    if (eqtype == 'tokamak') then                            ! these are NaN for a mirror
       call plot_line('xkhat(rho)', 'xkhat (kg m-2 s-1)', rhon_half, xkhat(1:nh), 'padded')
       call plot_line('poloidal speed <K(rho)>', 'K(rho) (m s-1 T-1)', rhon_half, kpsi_avg(1:nh), 'padded')
       call plot_line('toroidal angular speed <G(\rho)>', 'G(\rho) (s^{-1})', rhon_half, gpsi_avg(1:nh), 'padded')
    end if
    call plot_line('normalized viscosity <mu hat>', 'mu hat (kg/m**3/s-1)', rhon_half, muhat_avg(1:nh), 'bottom')
    call plot_line('collisionality (nu^{*})', 'nu*', rhon_half, nu_star_avg(1:nh), 'bottom')
    call field2d('collisionality (nu_star)', nu_star)
  end subroutine flow_pages

  subroutine midplane_pages
    real :: xiota(nnodex)
    call plot_species('J dot E in midplane', 'R (m)', 'Re edotj (W/m3)', capr, redotj(:, jmid, :), .false.)
    call plot_species('Midplane Wdot', 'R (m)', 'Wdot (W/m3)', capr, wdot(:, jmid, :), .true.)
    call midplane('Midplane Mod B', 'Mod B (T)', bmod)
    call plot_species('Toroidal force', 'R (m)', 'F_toroidal (Nt/m3)', capr, fz0(:, jmid, :), .false.)
    xiota = 1.0
    where (qsafety(:, jmid) > epsilon(1.0)) xiota = 1.0/qsafety(:, jmid)
    call plot_q(capr, qsafety(:, jmid), xiota, btau(:, jmid), 5.0)
    call field2d('Contour plot of psi', rho**2)
    call midplane('psi = rho**2 in midplane', 'psi', rho**2)
    call field2d('Mod 1/B surfaces', 1.0/bmod)
    if (eqtype /= 'mirror') call field2d('Contour plot of theta', theta, 28)
  end subroutine midplane_pages

  ! Cold plasma waves and resonances
  subroutine cold_plasma_pages
    call field2d('Re xkperp cold', real(xkperp_cold))
    call field2d('Im xkperp cold', aimag(xkperp_cold))
    call two_axes('Midplane xkperp cold', 'R (m)', 'Re xkperp (1/m)', 'Im xkperp (1/m)', capr, &
         real(xkperp_cold(:, jmid)), aimag(xkperp_cold(:, jmid)))
    call two_axes('Axis xkperp cold2', 'Z (m)', 'Re xkperp^{2} (1/m)', 'Im xkperp^{2} (1/m)', y, &
         real(xkperp_cold2(1, :)), aimag(xkperp_cold2(1, :)))
    call two_axes('Midplane xkperp cold2', 'R (m)', 'Re xkperp^{2} (1/m)', 'Im xkperp^{2} (1/m)', capr, &
         real(xkperp_cold2(:, jmid)), aimag(xkperp_cold2(:, jmid)))
    call field2d('Re xkperp cold2', real(xkperp_cold2))
    call field2d('Re Acold (resonance)', real(acold), 1)
    call field2d('Re Bcold (slow wave cutoff)', real(bcold), 1)
    call field2d('Re Ccold (fast wave cutoff)', real(ccold), 1)
    call field2d('Majority resonant surfaces', reomg1, 15, whole=.true.)
    call field2d('Minority resonant surfaces', reomg2, 15, whole=.true.)
    call field2d('Species 3 resonant surfaces', reomg3, 15, whole=.true.)
    call field2d('Lower hybrid resonant surface', reomglh, 1)
    call field2d('Contour plot of Janty', xjy, 2)
    call field2d('Contour plot of Jantx', xjx, 2)
    call field2d('Contour plot of Jantz', xjz, 2)
  end subroutine cold_plasma_pages

  subroutine wave_pages
    call field2d('Real E alpha', real(ealpha))
    call field2d('Imag E alpha', aimag(ealpha))
    call field2d('Real Ebeta', real(ebeta))
    call field2d('Imag Ebeta', aimag(ebeta))
    call field2d('Real Eb', real(eb))
    call field2d('Imag Eb', aimag(eb))
    call field2d('Real Je_{alpha}', real(xjpxe))
    call field2d('Real Je_{beta}', real(xjpye))
    call field2d('Real Je_{b}', real(xjpze))
    call midplane_re_im('Ealpha', 'Ealpha', '(V/m)', ealpha)
    call midplane_re_im('Ebeta', 'Ebeta', '(V/m)', ebeta)
    call midplane_re_im('Eplus', 'Eplus', '(V/m)', eplus)
    call midplane_re_im('E_{-}', 'Eminus', '(V/m)', eminus)
    call midplane_re_im('E parallel', 'E parallel', '(V/m)', eb)
  end subroutine wave_pages

  subroutine absorption_pages
    character(len=1), parameter :: ion(6) = ['1', '2', '3', '4', '5', '6']
    integer :: is, n
    call field2d('1/2 Re JedotE', redotj(:, :, 0))
    do is = 1, 6
       call field2d('1/2 Re J'//ion(is)//'dotE', redotj(:, :, is))
    end do
    call field2d('1/2 Re JsdotE', redotjs)
    call field2d('1/2 Re JdotE', redotjt)
    call field2d('div Q', divq)
    n = 20
    if (dfquotient /= 0.0) n = 1
    call plot_contour('Contour plot of D(x, kx)', 'R (m)', 'kx (1/m)', capr, xkxsav, capd, n, &
         quotient=dfquotient, fill='page')
    call plot_contour('Contour plot of xkb(x, kx)', 'R (m)', 'kx (1/m)', capr, xkxsav, xkb, n, &
         quotient=dfquotient, fill='page')
    call field2d('wdote', wdot(:, :, 0))
    do is = 1, 6
       call field2d('wdoti'//ion(is), wdot(:, :, is))
    end do
    call field2d('wdot_{tot}', wdott)
  end subroutine absorption_pages

  subroutine spectrum_pages
    call spectrum('E alpha', 'E alpha', exkmod, '(m-1)', 1.0)
    call spectrum('E beta', 'E beta', eykmod, '(m^{-1})', 1.0)
    call spectrum('E b', 'Eb', ezkmod, '(m^{-1})', 1.0/scalex)
  end subroutine spectrum_pages

  ! ek(kx, ky), cuts through its middle, and log10(ek), shifted to a maximum of 2.
  ! name1: in the titles of the contour plots, scale: of kx in the last one
  subroutine spectrum(name1, name, ek, unit, scale)
    character(len=*), intent(in) :: name1, name, unit
    real, intent(in) :: ek(:, :), scale
    real :: eklog(nkx, nky), top
    integer :: n
    eklog = 0.0
    where (ek /= 0.0) eklog = log10(abs(ek))
    top = maxval(eklog(2:nkx-1, :))
    where (eklog /= 0.0) eklog = eklog + (2.0 - top)
    call plot_contour('Mod '//name1//'(kx, ky)', 'kx '//unit, 'ky '//unit, xkxsav, xkysav, ek, 20)
    n = nkx/2
    call spectrum_cut('Mod '//name//'(ky) Spectrum', 'ky '//unit, 'Mod '//name//' (V/m)', xkysav, eklog(n, :))
    n = nky/2
    call spectrum_cut('Mod '//name//'(kx) Spectrum', 'kx '//unit, 'Mod '//name//' (V/m)', xkxsav, eklog(:, n))
    call plot_contour('log '//name1//'(kx, ky)', 'kx (m^{-1})', 'ky (m^{-1})', xkxsav, xkysav, eklog, 20, &
         scale=scale)
  end subroutine spectrum

  subroutine spectrum_cut(title, xlab, ylab, x, f)
    character(len=*), intent(in) :: title, xlab, ylab
    real, intent(in) :: x(:), f(:)
    call plot_curves(title, xlab, ylab, x, reshape(f, [size(f), 1]), [nblue], &
         y_range(f, 'exact'), ylab_color=nblack, logarithmic=.true., empty_page=.true.)
  end subroutine spectrum_cut

  subroutine wave_modulus_pages
    call field2d('Mod E alpha', modulus(ealpha))
    call field2d('Mod E beta', modulus(ebeta))
    call field2d('Mod Eb', modulus(eb))
    call field2d(' Mod(E_{+})', modulus(eplus))
    call field2d(' Mod(Eminus)', modulus(eminus))
    call field2d('Real(E_{+})', real(eplus))
    call field2d('Real(E_{minus})', real(eminus))
    call field2d('B toroidal', bzeta)
    call field2d('B poloidal', btau)
    call field2d('Spx', spx)
    call field2d('Spy', spy)
    call field2d('Spz', spz)
  end subroutine wave_modulus_pages

  ! --- pages of aorsa_wdot.ps ---

  subroutine power_pages
    real :: c(nh2, 2)
    integer :: n
    call plot_line('Integral dl/B', 'Integral dl/B (m)', rhon_half, dldbavg(1:nh), 'from zero')
    call plot_species('Quasilinear wdot', 'rho', 'wdot (watts/m3)', rhon_half, wdot_ql(1:nh, :), .true.)
    call plot_species('Integrated quasilinear wdot', 'rho', 'P (Watts)', rhon_half, wdot_ql_int(1:nh, :), .false.)
    call plot_line('Quasilinear wdoti1', 'wdoti1 (watts/m3)', rhon_half, wdot_ql(1:nh, 1), 'from zero')
    call plot_line('Quasilinear wdoti2', 'wdoti2 (watts/m3)', rhon_half, wdot_ql(1:nh, 2), 'from zero')
    call plot_line('Quasilinear wdoti3', 'wdoti3 (watts/m3)', rhon_half, wdot_ql(1:nh, 3), 'from zero')

    ! from run_rf2x
    call plot_species('Flux surface average redotj', 'rho', 'redotj (watts/m3)', rhon2_half, redotjavg2(1:nh2, :), &
         .false.)
    call plot_species('Flux surface average redotj', 'rho', 'redotj (watts/m3)', rhon2_half, redotjavg2(1:nh2, :), &
         .true.)
    call plot_species('Integrated Real(EdotJ)', 'rho', 'P(watts)', rhon2, redotj_int2, .false.)
    call plot_species('Real(EdotJ) * dvol', 'rho', 'P(watts)', rhon2, redotj_dvol2, .false.)
    call plot_species('Flux surface average wdot', 'rho', 'wdot (watts/m3)', rhon2_half, wdotavg2(1:nh2, :), .false.)
    call plot_species('Integrated Wdot', 'rho', 'P (watts)', rhon2, wdot_int2, .false.)
    call plot_species('Wdot * dvol', 'rho', 'P (watts)', rhon2, wdot_dvol2, .false.)
    c(:, 1) = redotjavg2(1:nh2, 0)
    c(:, 2) = redotjiavg2(1:nh2)
    call plot_curves('Flux surface average redotj', 'rho', 'redotj (watts/m3)', rhon2_half, c, [nred, nblue], &
         y_range(c, 'top', narrow=.true.), names=['electrons', 'ions     '], ylab_color=nblack)

    call say(' ')
    call say('Flux surface driven current')
    call say(' ')
    call say('        n      rho       J (A/m2)     I (A)')
    call say(' ')
    do n = 1, nh2
       write(6, '(i10,1p,9e12.4)') n, rhon2_half(n), xjprlavg2(n), xjprl_int2(n)
       if (.not. plot_only) write(15, '(i10,1p,9e12.4)') n, rhon2_half(n), xjprlavg2(n), xjprl_int2(n)
    end do
    call driven_current(rhon2_half, xjprlavg2(1:nh2), xjprl_int2(1:nh2), xjprl_int2(nnoderho2), 'xjprl (MA/m2/MW)', 1.0)
    call plot_line('Volume element dvol', 'dvol (m3)', rhon2_half, dvol2(1:nh2), 'padded')
    call plot_line('Integrated volume', 'volume (m3)', rhon2, volume2, 'padded')
  end subroutine power_pages

  subroutine wave_b_pages
    call field2d('Real Bx wave', real(bxwave))
    call field2d('Real Bz wave', real(bzwave))
    call field2d('dxxuyy', merge(0.0, dxxuyy, rho > 1.0))
    call field2d('dyyuzz', merge(0.0, dyyuzz, rho > 1.0))
    call field2d('gradprlb', merge(0.0, gradprlb, rho > 1.0))
    call field2d('Real ntilda_e', real(ntilda_e))
    call plot_re_im('ntilda_e', 'R (m)', 'Re ntilda_e (m-3)', 'Im ntilda_e (m-3)', capr, ntilda_e(:, nnodey/3 - 1))
    call midplane_re_im('Bx wave', 'Bx wave', '(T)', bxwave)
    call midplane_re_im('Bz wave', 'Bz wave', '(T)', bzwave)
    call field2d('Radial force (fpsi0)', fpsi0)
    call field2d('Poloidal force (ftheta0)', ftheta0)
    call field2d('pressure surfaces', pressi)
    call field2d('dl/B surfaces', dldb_tot12)
  end subroutine wave_b_pages

  ! E and k_perp on the grid of rho and theta
  subroutine flux_surface_pages
    integer :: u, n, m
    call field2d('E_{+} flux plot', real(eplus_flux_plot))
    call field2d('E_{-} flux plot', real(eminus_flux_plot))
    call field2d('xkperp flux plot', real(xkperp_flux_plot))
    call midplane_re_im('Eplus flux plot', 'Eplus', '(V/m)', eplus_flux_plot)
    call midplane_re_im('E_{-} flux plot', 'Eminus', '(V/m)', eminus_flux_plot)
    call plot_re_im('xkperp flux plot', 'R (m)', 'Re xkperp s(1/m)', 'Im xkperp (1/m)', capr, xkperp_flux_plot(:, jmid))
    if (eqtype /= 'mirror') call plot_line('Mod B (theta = 0)', 'bmod flux (T)', rhon, bmod_flux(:, 1), 'bottom')
    call plot_contour('E_{+} flux', 'rho', 'theta', rhon, thetam, real(eplus_flux), 20, scale=scalex)
    call plot_contour('E_{-} flux', 'rho', 'theta', rhon, thetam, real(eminus_flux), 20, scale=scalex)

    u = new_file('mchoi')
    write(u, '(10i10)') nnoderho, nthetam
    do n = 1, nnoderho
       do m = 1, nthetam
          write(u, '(2i10,1p,10e12.4)') n, m, rhon(n), thetam(m), capr_flux(n, m), capz_flux(n, m), &
               eplus_flux(n, m), eminus_flux(n, m), xkperp_flux(n, m)
       end do
    end do
    close(u)
  end subroutine flux_surface_pages

  ! --- movie.ps ---

  ! E parallel in 50 steps of a tenth of the period
  subroutine movie_pages
    real :: time, dt
    integer :: it
    dt = 2.0*3.14159/omgrf/10.
    time = 0.0
    do it = 1, 50
       time = time + dt
       call field2d('Real Eb(t)', real(eb*exp(-zi*omgrf*time)))
    end do
  end subroutine movie_pages

end subroutine fieldws

  ! For a CQL3D distribution of ion species 1 or 2: the distribution and the quasilinear
  ! coefficients B and C at six flux surfaces of CQL3D. If both have one, B and C are those of 2
  subroutine velocity_space_pages(ndisti1, ndisti2, rhon)
    integer, intent(in) :: ndisti1, ndisti2
    real, intent(inout) :: rhon(:)                           ! read again, with more digits
    integer, parameter :: ns = 6
    integer :: nnoderho, nuper, nupar, n_psi, n_u, i_psi(ns), i_uperp, i, k, m, u, i_theta(7)
    integer, allocatable :: n_theta(:), first(:)
    real :: unused(2), vc_cgs, xmi, e_ev, vperp_mks, duperp
    real, allocatable :: uperp(:), upara(:), rho_cql(:), v(:), f(:), f_cart(:, :, :), curves(:, :), kick(:, :)
    ! 8 bytes: B in cgs units can be larger than the limit of 4 bytes, 3.4e38
    real(real64), allocatable :: bql(:, :, :), cql(:, :, :), bql_s(:, :, :), cql_s(:, :, :)
    character(len=1) :: digit
    character(len=32) :: title
    character(len=120) :: line

    call get_open('out_cql3d.coef'//merge('2', '1', ndisti2 == 1))
    call get_integers(nuper)
    call get_integers(nupar)
    call get_integers(nnoderho)
    allocate(uperp(nuper), upara(nupar), bql(nuper, nupar, nnoderho), cql(nuper, nupar, nnoderho))
    call get_reals(vc_cgs, digits=10)
    call get_reals(unused, digits=10)                        ! limits of u_parallel
    call get_reals(rhon, digits=10)
    call get_reals(uperp, digits=10)
    call get_reals(upara, digits=10)
    call get_reals(bql, digits=10)
    call get_reals(cql, digits=10)
    call skip(size(bql), digits=10)                          ! E, F
    call skip(size(bql), digits=10)
    call get_reals(xmi, digits=10)
    call get_close
    if (ndisti1 == 1) call read_distribution('out237', 'cql3d.out', 'Wperp1 and Wpar1 (keV)')
    if (ndisti2 == 1) call read_distribution('out238', 'cql3d_f2.out', 'Wperp2 and Wpar2 (keV)')

    i_psi = [(min(1 + (k - 1)*max(1, n_psi/ns), n_psi), k = 1, ns)]
    allocate(bql_s(nupar, nuper, ns), cql_s(nupar, nuper, ns), curves(n_u, 7))
    do k = 1, ns
       bql_s(:, :, k) = transpose(at_rho(bql, rho_cql(i_psi(k))))
       cql_s(:, :, k) = transpose(at_rho(cql, rho_cql(i_psi(k))))
    end do

    ! log10(f) along v at 7 poloidal angles
    do k = 1, ns
       m = n_theta(i_psi(k))
       i_theta = [1, (nint(real(i)/6.*m), i = 1, 5), m]
       curves = -40.0
       do i = 1, 7
          associate (g => f(first(i_psi(k)) + i_theta(i) : first(i_psi(k)) + i_theta(i) + (n_u - 1)*m : m))
            where (g > 0.0) curves(:, i) = log10(g)
          end associate
       end do
       write(title, '("log f_{psi", i1, "}(u,th=const)")') k
       call plot_curves(trim(title), 'u', 'log f(u)', v, curves, spread(nblue, 1, 7), [-10.0, 4.0], &
            ylab_color=nblack, logarithmic=.true.)
    end do

    do k = 1, ns
       write(line, '(a, i1, a, i12, a, i1, a, es16.8)') 'i_psi', k, ' = ', i_psi(k), '   rho', k, ' = ', rho_cql(i_psi(k))
       call say(trim(line))
    end do
    do k = 1, ns
       write(digit, '(i1)') k
       call plot_contour('f_{cql}(ipsi='//digit//')', 'u_{para}', 'u_{perp}', upara, uperp, &
            transpose(f_cart(:, :, i_psi(k))), 25, fill='last')
    end do

    u = new_file('Bql_avg_2D.vtk')
    call vtk_head(u, 'Quasilinear diffusion coefficients', upara, uperp)
    do k = 1, ns
       write(digit, '(i1)') k
       call plot_contour('bqlavg(ipsi='//digit//',u_{perp},u_{para})', 'u_{para}', 'u_{perp}', upara, uperp, &
            real(bql_s(:, :, k)/1.0e+36, real32), 20)
       call vtk_scalar(u, 'bqlavg_psi'//digit, real(bql_s(:, :, k)/1.0e+36, real32))
    end do
    close(u)
    u = new_file('Cql_avg_2D.vtk')
    call vtk_head(u, 'Quasilinear diffusion coefficients', upara, uperp)
    do k = 1, ns
       write(digit, '(i1)') k
       write(title, '("cqlavg(psi=", f6.3, ")")') rho_cql(i_psi(k))
       call plot_contour(trim(title), 'u_{para}', 'u_{perp}', upara, uperp, real(cql_s(:, :, k)/1.0e+26, real32), 20)
       call vtk_scalar(u, 'cqlavg_psi'//digit, real(cql_s(:, :, k)/1.0e+26, real32))
    end do
    close(u)

    ! change of the energy in one pass through the resonance
    call say('energy kicks (eV)')
    do k = 1, ns
       call plot_contour('Energy kick (eV)', 'u_{para}', 'u_{perp}', upara, uperp, &
            energy_kick(bql_s(:, :, k), spread(upara, 2, nuper)), 15, fill='last')
    end do
    e_ev = 1000.
    vperp_mks = sqrt(2.0*e_ev*q/xmi)
    duperp = uperp(3) - uperp(2)                             ! the grid is uniform
    i_uperp = min(int(vperp_mks*100./vc_cgs/duperp) + 2, nuper)
    vperp_mks = (i_uperp - 1)*duperp*vc_cgs/100.
    e_ev = 0.5*xmi*(vperp_mks**2)/q
    call say(' ')
    call say('energy kicks for 1 keV ion (eV)')
    write(line, '(a, i12)') 'i_uperp =', i_uperp
    call say(trim(line))
    write(line, '(a, es16.8, a)') 'E = ', e_ev, ' eV'
    call say(trim(line))
    kick = energy_kick(bql(i_uperp, :, :), spread(upara, 2, nnoderho))
    call plot_contour('Energy kick for 1 keV ion (eV)', 'u_{para}', 'rho', upara, rhon, kick, 15, fill='last')
    u = new_file('E_kicks_2D.vtk')
    call vtk_head(u, 'Energy kicks for 1 keV', upara, rhon)
    call vtk_scalar(u, 'E_kick_2d', kick)
    close(u)

  contains

    ! The files that aorsa2dMain.F writes for a CQL3D distribution: f(theta, v, psi), and f at
    ! theta = 0 on the grid of u_perp and u_parallel. file_rho: has rho of the flux surfaces
    subroutine read_distribution(file, file_rho, title)
      character(len=*), intent(in) :: file, file_rho, title
      real, allocatable :: wperp(:), wpar(:)
      real :: vc
      integer :: k
      if (allocated(f)) deallocate(f, v, n_theta, first, f_cart, rho_cql)
      call get_open(file)
      call get_integers(n_u)
      call get_integers(n_psi)
      allocate(v(n_u), n_theta(n_psi), first(n_psi))
      call get_reals(vc)
      call get_reals(v)
      call get_integers(n_theta)
      call skip(sum(n_theta))                                ! theta
      first = [(sum(n_theta(1:k-1))*n_u, k = 1, n_psi)]      ! f(first(k) + 1) is the first value for psi(k)
      allocate(f(sum(n_theta)*n_u))
      call get_reals(f)
      call get_integers(nuper)
      call get_integers(nupar)
      call get_integers(n_psi)
      allocate(f_cart(nuper, nupar, n_psi), wperp(n_psi), wpar(n_psi), rho_cql(n_psi))
      call get_reals(uperp)
      call get_reals(upara)
      call get_reals(f_cart)
      call get_reals(wperp)
      call get_reals(wpar)
      call get_close
      call read_rho(file_rho, rho_cql)
      call plot_pair(title, 'rho', 'W (keV)', ' ', rho_cql, wperp, wpar, names=['Wperp', 'Wpar '])
    end subroutine read_distribution

    ! rho of the CQL3D flux surfaces, from the header of the file that cql3d_setup writes:
    ! nuper, nupar, n_psi, vc, u limits, rho
    subroutine read_rho(file, rho)
      character(len=*), intent(in) :: file
      real, intent(out) :: rho(:)
      integer :: iunit, n_file
      open(newunit=iunit, file=file, status='old', form='formatted', action='read')
      read(iunit, '(//i10)') n_file
      if (n_file /= size(rho)) then
         write(6, *) 'ERROR: ', file, ' has ', n_file, ' flux surfaces, expected ', size(rho)
         stop 'fieldws'
      end if
      read(iunit, '(/)')
      read(iunit, '(6e18.10)') rho
      close(iunit)
    end subroutine read_rho

    ! Quasilinear coefficient at rho0. coef(:, :, n) is the average from rhon(n) to rhon(n+1), so
    ! it belongs to the point halfway. The last one is outside the plasma and is not used.
    ! ql_plot_interp = 1: linear in rho, constant beyond the first and last point. 0: nearest point
    function at_rho(coef, rho0) result(coef0)
      real(real64), intent(in) :: coef(:, :, :)
      real, intent(in) :: rho0
      real(real64) :: coef0(size(coef, 1), size(coef, 2))
      real :: x, w
      integer :: n
      x = (rho0 - rhon(1))/(rhon(2) - rhon(1)) + 0.5         ! n halfway between rhon(n) and rhon(n+1)
      x = min(max(x, 1.0), real(nnoderho - 1))
      if (ql_plot_interp == 0) then
         coef0 = coef(:, :, nint(x))
      else
         n = max(1, min(int(x), nnoderho - 2))
         w = x - n
         coef0 = (1.0 - w)*coef(:, :, n) + w*coef(:, :, n+1)
      end if
    end function at_rho

    ! in eV, zero where B < 0. b: B in cgs units, u: u_parallel (the .001 avoids 0)
    elemental real function energy_kick(b, u)
      real(real64), intent(in) :: b
      real, intent(in) :: u
      energy_kick = real((xmi/q)*sqrt(2.*max(b, 0._real64)/(abs(u + .001)*vc_cgs))*1.0e-04, real32)
    end function energy_kick
  end subroutine velocity_space_pages

  ! n numbers that are not used
  subroutine skip(n, digits)
    integer, intent(in) :: n
    integer, intent(in), optional :: digits
    real, allocatable :: unused(:)
    allocate(unused(n))
    call get_reals(unused, digits)
  end subroutine skip

  integer function new_file(name) result(unit)
    character(len=*), intent(in) :: name
    open(newunit=unit, file=name, status='unknown', form='formatted')
  end function new_file

  ! One line on standard output and in out15
  subroutine say(text)
    character(len=*), intent(in) :: text
    write(6, '(1x, a)') text
    if (.not. plot_only) write(15, '(1x, a)') text
  end subroutine say

end module fieldws_mod
