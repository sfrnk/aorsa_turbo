! Full-precision dump of results, to compare two builds (test/compare_dump.py).
! aorsa2d.nc is for users. This is written by rank 0 if the environment variable
! AORSA_DUMP gives a file name, otherwise the calls do nothing.
!
! Stream file: for each array its name (32 characters), 1 for real or 2 for
! complex (int32), the number of values (int64) and the values (real64).

module dump_mod

  use, intrinsic :: iso_fortran_env, only: real64, int32, int64

  implicit none
  private
  public :: dump_open, dump_close, dump

  interface dump
     module procedure dump_r1, dump_r2, dump_r3, dump_c2
  end interface dump

  integer, save :: lun = 0

contains

  subroutine dump_open(myid)
    integer, intent(in) :: myid
    character(len=512) :: filename
    integer :: n, ierr
    call get_environment_variable('AORSA_DUMP', filename, n, ierr)
    if (myid /= 0 .or. ierr /= 0 .or. n == 0) return
    open(newunit=lun, file=trim(filename), access='stream', form='unformatted', status='replace')
  end subroutine dump_open

  subroutine dump_close
    if (lun /= 0) close(lun)
    lun = 0
  end subroutine dump_close

  subroutine header(name, kind_of_data, n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: kind_of_data, n
    character(len=32) :: name32
    name32 = name
    write(lun) name32, int(kind_of_data, int32), int(n, int64)
  end subroutine header

  subroutine dump_r1(name, x)
    character(len=*), intent(in) :: name
    real(real64), intent(in) :: x(:)
    if (lun == 0) return
    call header(name, 1, size(x))
    write(lun) x
  end subroutine dump_r1

  subroutine dump_r2(name, x)
    character(len=*), intent(in) :: name
    real(real64), intent(in) :: x(:, :)
    if (lun == 0) return
    call header(name, 1, size(x))
    write(lun) x
  end subroutine dump_r2

  subroutine dump_r3(name, x)
    character(len=*), intent(in) :: name
    real(real64), intent(in) :: x(:, :, :)
    if (lun == 0) return
    call header(name, 1, size(x))
    write(lun) x
  end subroutine dump_r3

  subroutine dump_c2(name, x)
    character(len=*), intent(in) :: name
    complex(real64), intent(in) :: x(:, :)
    if (lun == 0) return
    call header(name, 2, size(x))
    write(lun) x
  end subroutine dump_c2

end module dump_mod
