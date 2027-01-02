! Table that the main program and the sum over toroidal modes have in common.
! Species: 0 electrons, 1 to 6 ions.
module species_io
  implicit none
  private
  public :: power_table

contains

  ! Table of the absorbed power, one line per species in p, on every unit in units
  subroutine power_table(units, title, p, percent, total, percent_total)
    integer, intent(in) :: units(:)
    character(*), intent(in) :: title
    real, intent(in) :: p(0:), percent(0:), total, percent_total
    character(*), parameter :: row = '(3x, a33, " = ", 1e12.5, " Watts ", " = ", f10.4, " %       ")'
    character(15), parameter :: name(0:6) = [character(15) :: 'electrons', 'majority ions', 'minority ions', &
         '3rd ion species', '4th ion species', '5th ion species', '6th ion species']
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

end module species_io
