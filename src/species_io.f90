! Names of the species and the table of the absorbed power, for the main program and the sum over
! the toroidal modes. Species: 0 electrons, 1 to 6 ions.
module species_io
  implicit none
  private
  public :: power_table, species_name

contains

  pure function species_name(is) result(name)
    integer, intent(in) :: is
    character(9) :: name
    name = 'electrons'
    if (is > 0) name = 'ion ' // achar(iachar('0') + is)
  end function species_name

  ! p: absorbed power (W) from E*.J, wdot and the quasilinear coefficients
  subroutine power_table(p)
    real, intent(in) :: p(0:6, 3)
    real :: total(3), percent(3)
    integer :: is, i

    total = sum(p, dim=1)
    percent = 0.0
    where (total /= 0.0) percent = 100.0/total
    write(6, '(/a, t22, 3(a15, a9))') ' Absorbed power', 'E*.J (W)', '%', 'wdot (W)', '%', 'B and C (W)', '%'
    do is = 0, 6
       if (any(p(is, :) /= 0.0)) write(6, '(3x, a, t22, 3(1p, e15.5, 0p, f9.3))') &
            species_name(is), (p(is, i), p(is, i)*percent(i), i = 1, 3)
    end do
    write(6, '(3x, a, t22, 3(1p, e15.5, 9x)/)') 'sum', total
  end subroutine power_table

end module species_io
