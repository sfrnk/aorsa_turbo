! The output file aorsa2d.nc. Only rank 0 calls these routines, so every call to put is inside of
! "if (myid == 0)".
!
!   call nc_create('aorsa2d.nc', nmode)        nmode: number of toroidal modes
!   call nc_mode(k)                            from now on: results of mode number k
!   call put('bmod', b, 'R,Z', 'magnitude of B', 'T')
!   call put('wdot', w, 'R,Z,species,mode', 'absorbed power density', 'W/m3')
!   call put('ptot', p, 'mode', 'absorbed power', 'W')
!   call put_attribute('title', 'text')        of the file
!   call nc_close
!   call get_modes('solution.nc', nphi, kx, ky, e1, e2, e3)   the modes of E, from a file of an earlier run
!
! put defines the variable and writes it. The names of the dimensions are in the order of the
! Fortran array (in Python and ncdump the order is reversed). A dimension gets its length from the
! first array that has it, and a later array with another length stops the program. With 'mode' as
! the last dimension the array belongs to the present toroidal mode. Without it, the variable is the
! same for all modes: only the first mode writes it, later calls do nothing. Complex variables
! become two, name_re and name_im.
!
! Format: netCDF-3 with 64-bit offsets, which scipy can read. One variable of one mode can have
! up to 4 GB. Reals have 8 bytes.

module nc_out

  use netcdf
  use, intrinsic :: iso_fortran_env, only: r8 => real64
  implicit none
  private
  public :: nc_create, nc_mode, nc_close, put, put_attribute, get_modes

  integer, save :: ncid = -1, mode = 1
  ! bytes kept free in the header, so that a new variable does not move the data of the others
  integer, parameter :: header = 300000

  interface put
     module procedure put_r0, put_r1, put_r2, put_r3, put_c0, put_c1, put_c2, put_c3, put_i0, put_i1, put_s1
  end interface put

contains

  subroutine nc_create(file, nmode)
    character(len=*), intent(in) :: file
    integer, intent(in) :: nmode
    integer :: dim, old
    call check(nf90_create(file, ior(nf90_clobber, nf90_64bit_offset), ncid), file)
    call check(nf90_set_fill(ncid, nf90_nofill, old), file)
    call check(nf90_def_dim(ncid, 'mode', nmode, dim), 'mode')
    call check(nf90_enddef(ncid, h_minfree=header), file)
    mode = 1
  end subroutine nc_create

  subroutine nc_mode(k)
    integer, intent(in) :: k
    mode = k
  end subroutine nc_mode

  subroutine nc_close
    call check(nf90_close(ncid), 'closing the file')
    ncid = -1
  end subroutine nc_close

  subroutine put_attribute(name, text)
    character(len=*), intent(in) :: name, text
    call check(nf90_redef(ncid), name)
    call check(nf90_put_att(ncid, nf90_global, name, text), name)
    call check(nf90_enddef(ncid), name)
  end subroutine put_attribute

  ! Finds or defines a variable. shp: shape of the array. id = 0: nothing to write. start and
  ! count are for nf90_put_var
  subroutine define(name, xtype, shp, dims, long_name, units, id, start, count)
    character(len=*), intent(in) :: name, dims, long_name, units
    integer, intent(in) :: xtype, shp(:)
    integer, intent(out) :: id, start(:), count(:)
    integer :: dimid(size(shp) + 1), n, i, j, length
    logical :: by_mode
    character(len=:), allocatable :: list, dim

    list = dims//','
    if (dims == ' ') list = ' '
    by_mode = .false.
    n = 0
    start = 1
    count = 1
    if (nf90_inq_varid(ncid, name, id) == nf90_noerr) then
       if (index(','//list, ',mode,') == 0) id = 0
       start(size(shp) + 1) = mode
       count(:size(shp)) = shp
       return
    end if

    call check(nf90_redef(ncid), name)
    do while (index(list, ',') > 0)
       i = index(list, ',')
       dim = trim(adjustl(list(:i-1)))
       list = list(i+1:)
       n = n + 1
       if (n > size(shp) + 1) call stop_at(name, 'has more dimensions than the array')
       by_mode = dim == 'mode'
       if (nf90_inq_dimid(ncid, dim, dimid(n)) /= nf90_noerr) &
            call check(nf90_def_dim(ncid, dim, shp(n), dimid(n)), name)
       if (by_mode) exit
       if (n > size(shp)) call stop_at(name, 'has more dimensions than the array')
       call check(nf90_inquire_dimension(ncid, dimid(n), len=length), name)
       if (length /= shp(n)) call stop_at(name, 'has another length than '//dim)
    end do
    j = n
    if (by_mode) j = n - 1
    if (j /= size(shp)) call stop_at(name, 'has less dimensions than the array')
    call check(nf90_def_var(ncid, name, xtype, dimid(:n), id), name)
    call check(nf90_put_att(ncid, id, 'long_name', long_name), name)
    if (units /= ' ') call check(nf90_put_att(ncid, id, 'units', units), name)
    call check(nf90_enddef(ncid), name)
    if (by_mode) start(n) = mode
    count(:size(shp)) = shp
  end subroutine define

  subroutine put_r0(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    real(r8), intent(in) :: a
    integer :: id, s(1), c(1)
    call define(name, nf90_double, [integer ::], dims, long_name, units, id, s, c)
    if (id /= 0) call check(nf90_put_var(ncid, id, a, s(:count([dims == 'mode']))), name)
  end subroutine put_r0

  subroutine put_r1(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    real(r8), intent(in) :: a(:)
    integer :: id, s(2), c(2)
    call define(name, nf90_double, shape(a), dims, long_name, units, id, s, c)
    if (id /= 0) call check(nf90_put_var(ncid, id, a, s, c), name)
  end subroutine put_r1

  subroutine put_r2(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    real(r8), intent(in) :: a(:, :)
    integer :: id, s(3), c(3)
    call define(name, nf90_double, shape(a), dims, long_name, units, id, s, c)
    if (id /= 0) call check(nf90_put_var(ncid, id, a, s, c), name)
  end subroutine put_r2

  subroutine put_r3(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    real(r8), intent(in) :: a(:, :, :)
    integer :: id, s(4), c(4)
    call define(name, nf90_double, shape(a), dims, long_name, units, id, s, c)
    if (id /= 0) call check(nf90_put_var(ncid, id, a, s, c), name)
  end subroutine put_r3

  subroutine put_c0(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    complex(r8), intent(in) :: a
    call put(name//'_re', real(a), dims, 'real part: '//long_name, units)
    call put(name//'_im', aimag(a), dims, 'imaginary part: '//long_name, units)
  end subroutine put_c0

  subroutine put_c1(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    complex(r8), intent(in) :: a(:)
    call put(name//'_re', real(a), dims, 'real part: '//long_name, units)
    call put(name//'_im', aimag(a), dims, 'imaginary part: '//long_name, units)
  end subroutine put_c1

  subroutine put_c2(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    complex(r8), intent(in) :: a(:, :)
    call put(name//'_re', real(a), dims, 'real part: '//long_name, units)
    call put(name//'_im', aimag(a), dims, 'imaginary part: '//long_name, units)
  end subroutine put_c2

  subroutine put_c3(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    complex(r8), intent(in) :: a(:, :, :)
    call put(name//'_re', real(a), dims, 'real part: '//long_name, units)
    call put(name//'_im', aimag(a), dims, 'imaginary part: '//long_name, units)
  end subroutine put_c3

  subroutine put_i0(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    integer, intent(in) :: a
    integer :: id, s(1), c(1)
    call define(name, nf90_int, [integer ::], dims, long_name, units, id, s, c)
    if (id /= 0) call check(nf90_put_var(ncid, id, a, s(:count([dims == 'mode']))), name)
  end subroutine put_i0

  subroutine put_i1(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, dims, long_name, units
    integer, intent(in) :: a(:)
    integer :: id, s(2), c(2)
    call define(name, nf90_int, shape(a), dims, long_name, units, id, s, c)
    if (id /= 0) call check(nf90_put_var(ncid, id, a, s, c), name)
  end subroutine put_i1

  ! Strings of the same length. dims: the length, then the number of strings
  subroutine put_s1(name, a, dims, long_name, units)
    character(len=*), intent(in) :: name, a(:), dims, long_name, units
    integer :: id, s(3), c(3)
    call define(name, nf90_char, [len(a), size(a)], dims, long_name, units, id, s, c)
    if (id /= 0) call check(nf90_put_var(ncid, id, a, s, c), name)
  end subroutine put_s1

  ! Modes of E_alpha, E_beta and E parallel of toroidal mode nphi, for the input antenna current:
  ! without the factor from prfin. The grid has to be the same
  subroutine get_modes(file, nphi, kx, ky, ealphak, ebetak, ebk)
    character(len=*), intent(in) :: file
    integer, intent(in) :: nphi
    real(r8), intent(in) :: kx(:), ky(:)
    complex(r8), intent(out), dimension(:, :) :: ealphak, ebetak, ebk
    integer :: id, n, k
    integer, allocatable :: modes(:)
    real(r8) :: pscale(1)
    call check(nf90_open(file, nf90_nowrite, id), file)
    call same('kx', kx)
    call same('ky', ky)
    call check(nf90_inquire_dimension(id, variable_dim('nphi'), len=n), file)
    allocate(modes(n))
    call check(nf90_get_var(id, variable('nphi'), modes), file)
    k = findloc(modes, nphi, dim=1)
    deallocate(modes)                                        ! locals are SAVEd here
    if (k == 0) call stop_at(file, 'does not have this toroidal mode')
    call check(nf90_get_var(id, variable('pscale'), pscale, [k], [1]), file)
    call get('ealphak', ealphak)
    call get('ebetak', ebetak)
    call get('ebk', ebk)
    call check(nf90_close(id), file)

  contains

    integer function variable(name)
      character(len=*), intent(in) :: name
      call check(nf90_inq_varid(id, name, variable), file//', '//name)
    end function variable

    integer function variable_dim(name)
      character(len=*), intent(in) :: name
      integer :: dims(1)
      call check(nf90_inquire_variable(id, variable(name), dimids=dims), file//', '//name)
      variable_dim = dims(1)
    end function variable_dim

    subroutine same(name, k)
      character(len=*), intent(in) :: name
      real(r8), intent(in) :: k(:)
      real(r8) :: old(size(k))
      integer :: length
      call check(nf90_inquire_dimension(id, variable_dim(name), len=length), file)
      if (length /= size(k)) call stop_at(file, 'has another number of modes in '//name)
      call check(nf90_get_var(id, variable(name), old), file)
      if (any(abs(old - k) > 1.e-6*maxval(abs(k)))) call stop_at(file, 'is for another box: '//name)
    end subroutine same

    subroutine get(name, a)
      character(len=*), intent(in) :: name
      complex(r8), intent(out) :: a(:, :)
      real(r8), dimension(size(a, 1), size(a, 2)) :: re, im
      call check(nf90_get_var(id, variable(name//'_re'), re, [1, 1, k], [shape(re), 1]), file)
      call check(nf90_get_var(id, variable(name//'_im'), im, [1, 1, k], [shape(im), 1]), file)
      a = cmplx(re, im, r8)/sqrt(pscale(1))
    end subroutine get
  end subroutine get_modes

  subroutine check(status, name)
    integer, intent(in) :: status
    character(len=*), intent(in) :: name
    if (status /= nf90_noerr) call stop_at(name, trim(nf90_strerror(status)))
  end subroutine check

  subroutine stop_at(name, text)
    character(len=*), intent(in) :: name, text
    write(6, *) 'ERROR: netCDF file, ', name, ': ', text
    error stop 'nc_out'
  end subroutine stop_at

end module nc_out
