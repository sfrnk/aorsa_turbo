! Sum over the toroidal modes, and the files with quasilinear coefficients for CQL3D.
!
! Each mode was calculated for the same antenna current. In the sum its fields have the Fourier
! coefficient of the current in the straps as factor (antenna_weight), its powers the square. Then
! all powers are scaled to prfin. Only rank 0 calls these routines:
!
!   call sum_ql(nphi, is, vc, rho, uperp, upara, c)    for each mode and species with a CQL3D distribution
!   call sum_mode(k, nphi, p, p_total, current, spa)   for each mode
!   call sum_finish(name)                              after the last one
!   call write_ql(is, vc, rho, uperp, upara, c)        the coefficients of one mode
!
! aorsa2d.nc has all quantities by mode, with the factors mode_weight and sum_scale. Their sum is left
! to python/aorsa_io.py. Here only the powers are added for the printed table, and the coefficients.

module mode_sum

  use, intrinsic :: iso_fortran_env, only: int32, real64
  use nc_out, only: put
  use species_io, only: power_table
  use aorsa2din_mod, only: nphi_number, nphi_array, phase_array, nstrap, xlt, wd, rant, prfin
  implicit none
  private
  public :: sum_mode, sum_ql, sum_finish, write_ql

  real, parameter :: pi = 3.141592654
  real, parameter :: xi0 = 57.385758                         ! antenna current of each mode (A)
  complex, parameter :: zi = (0.0, 1.0)

  type ql_sum_t
     real :: vc
     real, allocatable :: rho(:), uperp(:), upara(:), c(:, :, :, :)
  end type ql_sum_t
  type(ql_sum_t), save :: ql(6)
  real, save :: powers(0:6, 3) = 0.0, pabs = 0.0, driven = 0.0
  character(len=*), parameter :: title(3) = [character(len=42) :: 'Species absorption from Estar dot J:', &
       'Species absorption from Wdot:', 'Species absorption from quasilinear Wdot:']

contains

  ! Mode number k of the input, nphi. p: power by species (W) from E*.J, wdot and the quasilinear
  ! coefficients. total: power from E*.J, also of points that the averages leave out
  subroutine sum_mode(k, nphi, p, total, current, spa)
    integer, intent(in) :: k, nphi
    real, intent(in) :: p(0:6, 3), total, current, spa
    complex :: weight
    real :: w
    weight = antenna_weight(nphi)
    w = abs(weight)**2
    call put('mode_weight', weight, 'mode', &
         'factor of the fields of this mode in the sum, without exp(i nphi phi) and sum_scale', ' ')
    powers = powers + w*p
    pabs = pabs + w*total
    driven = driven + w*current
    if (k == 1) write(6, '(/a/a)') ' Toroidal modes, before scaling to prfin', &
         '       nphi  factor of power    power (W)  current (A)  single pass'
    write(6, '(i11, 1p, e17.4, 3e13.4)') nphi, w, total, current, spa
  end subroutine sum_mode

  subroutine sum_finish
    real :: scale, total
    integer :: i, is, first, last
    first = min(-50, minval(nphi_array(1:nphi_number)))
    last = max(50, maxval(nphi_array(1:nphi_number)))
    call put('antenna_n', [(i, i = first, last)], 'antenna_n', 'toroidal mode numbers of antenna_weight', ' ')
    call put('antenna_weight', [(antenna_weight(i), i = first, last)], 'antenna_n', &
         'antenna spectrum: mode_weight for all mode numbers', ' ')
    scale = 1.0
    if (pabs /= 0.0 .and. prfin /= 0.0) scale = prfin/pabs
    call put('sum_scale', scale, ' ', 'factor of the powers of the sum over the modes, from prfin', ' ')
    write(6, '(/a, i0, a)') ' Sum over the ', nphi_number, ' toroidal modes'
    write(6, '(a, 1p, e12.4, a)') '   factor of the powers ', scale, ' (from prfin)'
    write(6, '(a, 1p, e12.4, a)') '   power absorbed       ', scale*pabs, ' W'
    write(6, '(a, 1p, e12.4, a)') '   driven current       ', scale*driven, ' A'
    do i = 1, 3
       total = sum(powers(:, i))
       if (total /= 0.0) call power_table([6], trim(title(i)), scale*powers(:, i), 100.*powers(:, i)/total, &
            scale*total, 100.)
    end do
    do is = 1, size(ql)
       if (.not. allocated(ql(is)%c)) cycle
       call write_ql(is, ql(is)%vc, ql(is)%rho, ql(is)%uperp, ql(is)%upara, scale*ql(is)%c)
       deallocate(ql(is)%c)
    end do
  end subroutine sum_finish

  ! Coefficients c(u_perp, u_par, rho, B C E F) of ion species is. vc: velocity at u = 1 in cm/s
  subroutine sum_ql(nphi, is, vc, rho, uperp, upara, c)
    integer, intent(in) :: nphi, is
    real, intent(in) :: vc, rho(:), uperp(:), upara(:), c(:, :, :, :)
    real :: w
    w = abs(antenna_weight(nphi))**2
    if (.not. allocated(ql(is)%c)) then
       ql(is) = ql_sum_t(vc, rho, uperp, upara, w*c)
    else
       ql(is)%c = ql(is)%c + w*c
    end if
  end subroutine sum_ql

  ! File out_cql3d.coef1 for species 1, in the format CQLRDC01 of CQL3D_turbo (docs/rdc_binary_format.md
  ! there): cgs units, without record markers, reals of 8 bytes
  subroutine write_ql(is, vc, rho, uperp, upara, c)
    integer, intent(in) :: is
    real, intent(in) :: vc, rho(:), uperp(:), upara(:), c(:, :, :, :)
    integer :: u
    open(newunit=u, file='out_cql3d.coef'//achar(48 + is), access='stream', form='unformatted', status='replace')
    write(u) 'CQLRDC01'
    write(u) int([size(uperp), size(upara), size(rho), 0], int32)
    write(u) real([vc, upara(1), upara(size(upara))], real64)
    write(u) real(rho, real64), real(uperp, real64), real(upara, real64)
    write(u) real(c, real64)
    close(u)
  end subroutine write_ql

  ! Fourier coefficient of the current in the straps, per current of one mode
  complex function antenna_weight(nphi) result(cn)
    integer, intent(in) :: nphi
    integer, parameter :: n = 2048
    real :: phi
    integer :: k
    cn = 0.0
    do k = 1, n
       phi = (k - 1)*(2.0*pi/n)
       cn = cn + antenna_current(rant*phi)*exp(-zi*nphi*phi)
    end do
    cn = cn/n*xi0/xlt
  end function antenna_weight

  ! Current at the distance z along the wall, relative to that of one strap: 1 within the width of
  ! a strap, with its phase
  complex function antenna_current(z) result(current)
    real, intent(in) :: z
    real :: z_strap, zmax, distance
    integer :: n
    zmax = rant*(2.0*pi)
    current = 0.0
    do n = 1, nstrap
       z_strap = -wd*(real(nstrap) - 1.)/2. + (n - 1)*wd
       if (z_strap < 0.0) z_strap = z_strap + zmax
       if (z_strap > zmax) z_strap = z_strap - zmax
       distance = z - z_strap
       if (z_strap == 0.0) distance = min(z, zmax - z)
       if (abs(distance) <= xlt/2.) current = current + exp(zi*(phase_array(n)*pi/180.))
    end do
  end function antenna_current

end module mode_sum
