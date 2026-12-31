! Output by species that the main program and the sum over toroidal modes have in common.
! Species: 0 electrons, 1 to 6 ions, 7 slowing-down ions.
module species_io
  use text_io, only : put_reals
  implicit none
  private
  public :: power_table, write_ql_grid, write_ql

contains

  ! Table of the absorbed power, one line per species in p, on every unit in units
  subroutine power_table(units, title, p, percent, total, percent_total)
    integer, intent(in) :: units(:)
    character(*), intent(in) :: title
    real, intent(in) :: p(0:), percent(0:), total, percent_total
    character(*), parameter :: row = '(3x, a33, " = ", 1e12.5, " Watts ", " = ", f10.4, " %       ")'
    character(15), parameter :: name(0:7) = [character(15) :: 'electrons', 'majority ions', 'minority ions', &
         '3rd ion species', '4th ion species', '5th ion species', '6th ion species', 'slowing species']
    character(33) :: text
    integer :: i, is

    do i = 1, size(units)
       write (units(i), '(" ")')
       write (units(i), '(1x, a)') title
       do is = 0, ubound(p, 1)
          text = 'power absorbed by ' // name(is)
          write (units(i), row) adjustr(text), p(is), percent(is)
       end do
       text = 'total power absorbed'
       write (units(i), row) adjustr(text), total, percent_total
    end do
  end subroutine power_table

  ! Head of a file with quasilinear coefficients: sizes, velocities (one per species in the file)
  ! and the grids
  subroutine write_ql_grid(unit, vc, umin, umax, rhon, uperp, upara)
    integer, intent(in) :: unit
    real, intent(in) :: vc(:), umin, umax, rhon(:), uperp(:), upara(:)
    integer :: i

    write (unit, '(i10)') size(uperp), size(upara), size(rhon)
    do i = 1, size(vc)                                       ! no line if no species
       write (unit, '(1p,e18.10)') vc(i)
    end do
    write (unit, '(1p,6e18.10)') umin, umax
    call put_reals(unit, rhon, 10)
    call put_reals(unit, uperp, 10)
    call put_reals(unit, upara, 10)
  end subroutine write_ql_grid

  ! Coefficients B, C, E and F of one species, and its mass
  subroutine write_ql(unit, c, xm)
    integer, intent(in) :: unit
    real, intent(in) :: c(:, :, :, :), xm
    integer :: k

    do k = 1, 4
       call put_reals(unit, c(:, :, :, k), 10)
    end do
    write (unit, '(1p,6e18.10)') xm
  end subroutine write_ql

end module species_io
