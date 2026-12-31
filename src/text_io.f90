! Fast text files, after tt_mod_totext in TORIC.
!
!   call put_reals(unit, a)               the characters of write(unit, '(1p,6e12.4)') a
!   call put_reals(unit, a, 10)           ... '(1p,6e18.10)'
!   call put_reals(unit, a, 14, 8)        ... '(1p,8e22.14)'
!   call put_vtk(unit, a)                 ... '(6e17.4)'
!
!   call vtk_head(unit, 'title', x, y)    first lines of a VTK file with fields on the grid x, y
!   call vtk_scalar(unit, 'name', a)      one field. short = .true. in both: fewer digits
!
!   call get_open('file')                 read a whole file into memory, one file at a time
!   call get_reals(a)                     as read(unit, '(1p,6e12.4)') a; also a, b, c (scalars)
!   call get_reals(a, 10)                 as read(unit, '(1p,6e18.10)') a
!   call get_reals(a, 14, 8)              as read(unit, '(1p,8e22.14)') a
!   call get_integers(i, j, ...)          as read(unit, '(10i10)') i, j, ... (up to 5), or an array
!   call get_close
!
! a: any array of real or complex, 4 or 8 bytes, of rank 1 to 3. A value is scaled to an
! integer with the digits of the mantissa. Where rounding could change the last digit, and for
! unusual exponents, write and read are used, so the result is always the same.

module text_io

  use, intrinsic :: iso_fortran_env, only: r4 => real32, r8 => real64, r16 => real128, i8 => int64
  use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
  implicit none
  private
  public :: put_reals, put_vtk, put_fixed, vtk_head, vtk_scalar, get_open, get_reals, get_integers, get_close

  integer, parameter :: ndec = 125, chunk = 256              ! chunk: lines per task of a thread
  integer :: id
  real(r16), parameter :: p10q(-ndec:ndec) = [(10._r16**id, id = -ndec, ndec)]
  real(r8), parameter :: p10(-ndec:ndec) = real(p10q, r8)
  real(r8), parameter :: p10lo(-ndec:ndec) = real(p10q - p10, r8)
  integer(i8), parameter :: i10(0:16) = [(10_i8**id, id = 0, 16)]
  character(len=2), parameter :: pair(0:99) = [(achar(48 + id/10)//achar(48 + mod(id, 10)), id = 0, 99)]
  character(len=1), parameter :: newline = achar(10)

  character(len=1), allocatable, save :: file(:)             ! contents of the file that is read
  integer(i8), save :: pos = 0
  character(len=200), save :: file_name = ' '

  interface put_reals
     module procedure put_r8_1, put_r8_2, put_r8_3, put_c8_1, put_c8_2, put_r4_1, put_r4_2, put_r4_3, &
          put_c4_1, put_c4_2, put_c8_3
  end interface put_reals

  interface put_vtk
     module procedure vtk_r8_2, vtk_r4_2
  end interface put_vtk

  interface vtk_head
     module procedure vtk_head_r8, vtk_head_r4
  end interface vtk_head

  interface vtk_scalar
     module procedure vtk_scalar_r8, vtk_scalar_r8_3, vtk_scalar_r4
  end interface vtk_scalar

  interface put_fixed
     module procedure fixed_r8, fixed_r4
  end interface put_fixed

  interface get_reals
     module procedure get_r4_0, get_r8_0, &
          get_r4_1, get_r4_2, get_r4_3, get_c4_2, get_c4_3, get_r8_1, get_r8_2, get_r8_3, get_c8_2
  end interface get_reals

  interface get_integers
     module procedure get_i_0, get_i_1
  end interface get_integers

contains

  ! --- number to text ---

  ! x with nd digits behind the point, right-adjusted in text. lead: digits in front of the
  ! point, 1 (scale factor 1p) or 0
  subroutine to_text(x, nd, lead, text)
    real(r8), intent(in) :: x
    integer, intent(in) :: nd, lead
    character(len=*), intent(out) :: text
    real(r8) :: a, y, r
    integer(i8) :: bits, m
    integer :: ie, k, l, n, w, q
    w = len(text)
    n = nd + lead                                            ! digits
    bits = transfer(x, bits)
    ie = int(ibits(bits, 52, 11)) - 1023
    text = ' '
    if (abs(ie) > 320) then
       if (ibits(bits, 0, 63) == 0) then
          m = 0; k = lead - 1
       else
          call by_write(x, nd, lead, text); return
       end if
    else
       k = floor(ie*0.30102999566398_r8)
       a = abs(x)
       do                                                    ! at most twice
          l = n - 1 - k
          y = a*p10(l)
          if (y < i10(n)) exit
          k = k + 1
       end do
       if (n <= 11) then                                     ! error of y: below 3e-5
          m = int(y, i8)
          r = y - real(m, r8)
       else
          call product(a, l, y, r)
          m = int(y, i8)
          r = (y - real(m, r8)) + r
       end if
       if (abs(r - 0.5_r8) < 1e-4_r8) then                   ! (nearly) a tie
          call by_write(x, nd, lead, text); return
       end if
       if (r > 0.5_r8) m = m + 1
       if (m >= i10(n)) then
          m = m/10; k = k + 1
       end if
    end if
    k = k + 1 - lead                                         ! exponent that is written
    text(w-1:w) = pair(abs(k))
    text(w-3:w-2) = merge('E-', 'E+', k < 0)
    q = w - 4                                                ! last digit
    do l = 1, nd/2
       text(q-1:q) = pair(int(mod(m, 100_i8)))
       m = m/100; q = q - 2
    end do
    if (mod(nd, 2) == 1) then
       text(q:q) = achar(48 + int(mod(m, 10_i8)))
       m = m/10; q = q - 1
    end if
    text(q-1:q) = achar(48 + int(m))//'.'
    if (bits < 0) text(q-2:q-2) = '-'
  end subroutine to_text

  ! y + r = a*10**l with twice the precision (Dekker). volatile: the compiler must not combine
  ! or reorder these operations, or r is wrong
  subroutine product(a, l, y, r)
    real(r8), intent(in) :: a
    integer, intent(in) :: l
    real(r8), intent(out) :: y, r
    real(r8), volatile :: p, t, d, ah, al, bh, bl, e
    p = a*p10(l)
    t = 134217729*a; d = t - a; ah = t - d; al = a - ah
    t = 134217729*p10(l); d = t - p10(l); bh = t - d; bl = p10(l) - bh
    e = ah*bh; e = e - p
    t = ah*bl; e = e + t
    t = al*bh; e = e + t
    t = al*bl; e = e + t
    y = p; r = e + a*p10lo(l)
  end subroutine product

  pure subroutine by_write(x, nd, lead, text)
    real(r8), intent(in) :: x
    integer, intent(in) :: nd, lead
    character(len=*), intent(out) :: text
    character(len=24) :: f
    write(f, '(a,i0,a,i0,a,i0,a)') '(', lead, 'p,e', len(text), '.', nd, ')'
    write(text, f) x
  end subroutine by_write

  subroutine put_core(unit, n, a, nd, per, lead, w)
    integer, intent(in) :: unit, n, nd, per, lead, w
    real(r8), intent(in) :: a(n)
    character(len=:), allocatable :: text
    integer :: length
    length = n*w + (n + per - 1)/per
    allocate(character(len=max(length, 1)) :: text)
    call put_lines(n, a, nd, per, lead, w, text)
    write(unit, '(a)') text(1:length - 1)                    ! the end of the record is the last newline
  end subroutine put_core

  subroutine put_lines(n, a, nd, per, lead, w, text)
    integer, intent(in) :: n, nd, per, lead, w
    real(r8), intent(in) :: a(n)
    character(len=1), intent(inout) :: text(*)
    integer :: l, p, m, nlines
    nlines = (n + per - 1)/per
    !$omp parallel do private(m, p) schedule(static) if (nlines > chunk)
    do l = 0, nlines - 1
       m = min(per, n - l*per)
       p = l*(per*w + 1)
       if (w == 12) then                                     ! constants make it faster
          call put_line(m, a(l*per+1), 4, 1, 12, text(p+1))
       else
          call put_line(m, a(l*per+1), nd, lead, w, text(p+1))
       end if
       text(p + m*w + 1) = newline
    end do
  end subroutine put_lines

  subroutine put_line(m, a, nd, lead, w, text)
    integer, intent(in) :: m, nd, lead, w
    real(r8), intent(in) :: a(m)
    character(len=w), intent(inout) :: text(m)
    integer :: j
    do j = 1, m
       call to_text(a(j), nd, lead, text(j))
    end do
  end subroutine put_line

  subroutine put_any(unit, n, a, digits, perline)
    integer, intent(in) :: unit, n
    real(r8), intent(in) :: a(n)
    integer, intent(in), optional :: digits, perline
    integer :: nd, per
    nd = 4; per = 6
    if (present(digits)) nd = digits
    if (present(perline)) per = perline
    call put_core(unit, n, a, nd, per, 1, nd + 8)
  end subroutine put_any

  subroutine put_r8_1(unit, a, digits, perline)
    integer, intent(in) :: unit
    real(r8), intent(in), contiguous :: a(:)
    integer, intent(in), optional :: digits, perline
    call put_any(unit, size(a), a, digits, perline)
  end subroutine put_r8_1
  subroutine put_r8_2(unit, a, digits, perline)
    integer, intent(in) :: unit
    real(r8), intent(in), contiguous :: a(:, :)
    integer, intent(in), optional :: digits, perline
    call put_any(unit, size(a), a, digits, perline)
  end subroutine put_r8_2
  subroutine put_r8_3(unit, a, digits, perline)
    integer, intent(in) :: unit
    real(r8), intent(in), contiguous :: a(:, :, :)
    integer, intent(in), optional :: digits, perline
    call put_any(unit, size(a), a, digits, perline)
  end subroutine put_r8_3
  subroutine put_c8_1(unit, a, digits, perline)
    integer, intent(in) :: unit
    complex(r8), intent(in), contiguous, target :: a(:)
    integer, intent(in), optional :: digits, perline
    real(r8), pointer, contiguous :: p(:)
    call c_f_pointer(c_loc(a), p, [2*size(a)])
    call put_any(unit, 2*size(a), p, digits, perline)
  end subroutine put_c8_1
  subroutine put_c8_2(unit, a, digits, perline)
    integer, intent(in) :: unit
    complex(r8), intent(in), contiguous, target :: a(:, :)
    integer, intent(in), optional :: digits, perline
    real(r8), pointer, contiguous :: p(:)
    call c_f_pointer(c_loc(a), p, [2*size(a)])
    call put_any(unit, 2*size(a), p, digits, perline)
  end subroutine put_c8_2
  subroutine put_c8_3(unit, a, digits, perline)
    integer, intent(in) :: unit
    complex(r8), intent(in), contiguous, target :: a(:, :, :)
    integer, intent(in), optional :: digits, perline
    real(r8), pointer, contiguous :: p(:)
    call c_f_pointer(c_loc(a), p, [2*size(a)])
    call put_any(unit, 2*size(a), p, digits, perline)
  end subroutine put_c8_3
  subroutine put_r4_1(unit, a, digits, perline)
    integer, intent(in) :: unit
    real(r4), intent(in) :: a(:)
    integer, intent(in), optional :: digits, perline
    call put_reals(unit, real(a, r8), digits, perline)
  end subroutine put_r4_1
  subroutine put_r4_2(unit, a, digits, perline)
    integer, intent(in) :: unit
    real(r4), intent(in) :: a(:, :)
    integer, intent(in), optional :: digits, perline
    call put_reals(unit, real(a, r8), digits, perline)
  end subroutine put_r4_2
  subroutine put_r4_3(unit, a, digits, perline)
    integer, intent(in) :: unit
    real(r4), intent(in) :: a(:, :, :)
    integer, intent(in), optional :: digits, perline
    call put_reals(unit, real(a, r8), digits, perline)
  end subroutine put_r4_3
  subroutine put_c4_1(unit, a, digits, perline)
    integer, intent(in) :: unit
    complex(r4), intent(in) :: a(:)
    integer, intent(in), optional :: digits, perline
    call put_reals(unit, cmplx(a, kind=r8), digits, perline)
  end subroutine put_c4_1
  subroutine put_c4_2(unit, a, digits, perline)
    integer, intent(in) :: unit
    complex(r4), intent(in) :: a(:, :)
    integer, intent(in), optional :: digits, perline
    call put_reals(unit, cmplx(a, kind=r8), digits, perline)
  end subroutine put_c4_2

  subroutine vtk_r8_2(unit, a)
    integer, intent(in) :: unit
    real(r8), intent(in), contiguous :: a(:, :)
    call put_core(unit, size(a), a, 4, 6, 0, 17)
  end subroutine vtk_r8_2
  subroutine vtk_r4_2(unit, a)
    integer, intent(in) :: unit
    real(r4), intent(in) :: a(:, :)
    call vtk_r8_2(unit, real(a, r8))
  end subroutine vtk_r4_2

  subroutine vtk_head_core(unit, title, nx, ny, x1, y1, dx, dy, short)
    integer, intent(in) :: unit, nx, ny
    character(len=*), intent(in) :: title
    real(r8), intent(in) :: x1, y1, dx, dy
    logical, intent(in), optional :: short
    character(len=16) :: f_origin
    f_origin = '(a, 2f12.3, i8)'
    if (present(short)) then
       if (short) f_origin = '(a, 2f9.3, i8)'
    end if
    write(unit, '(a)') '# vtk DataFile Version 2.0', title, 'ASCII', 'DATASET STRUCTURED_POINTS'
    write(unit, '(a, 3i8)') 'DIMENSIONS', nx, ny, 1
    write(unit, f_origin) 'ORIGIN', x1, y1, 0
    write(unit, '(a, 2f9.5, i8)') 'SPACING', dx, dy, 1
    write(unit, '(a, i10)') 'POINT_DATA', nx*ny
  end subroutine vtk_head_core
  subroutine vtk_head_r8(unit, title, x, y, short)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: title
    real(r8), intent(in) :: x(:), y(:)
    logical, intent(in), optional :: short
    call vtk_head_core(unit, title, size(x), size(y), x(1), y(1), x(2) - x(1), y(2) - y(1), short)
  end subroutine vtk_head_r8
  subroutine vtk_head_r4(unit, title, x, y, short)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: title
    real(r4), intent(in) :: x(:), y(:)
    logical, intent(in), optional :: short
    call vtk_head_core(unit, title, size(x), size(y), real(x(1), r8), real(y(1), r8), &
         real(x(2) - x(1), r8), real(y(2) - y(1), r8), short)
  end subroutine vtk_head_r4

  subroutine vtk_scalar_r8(unit, name, a, short)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    real(r8), intent(in), contiguous :: a(:, :)
    logical, intent(in), optional :: short
    integer :: w
    w = 17
    if (present(short)) w = merge(16, 17, short)
    write(unit, '(a)') 'SCALARS '//name//' float 1', 'LOOKUP_TABLE default'
    call put_core(unit, size(a), a, 4, 6, 0, w)
  end subroutine vtk_scalar_r8
  subroutine vtk_scalar_r8_3(unit, name, a, short)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    real(r8), intent(in), contiguous :: a(:, :, :)
    logical, intent(in), optional :: short
    integer :: w
    w = 17
    if (present(short)) w = merge(16, 17, short)
    write(unit, '(a)') 'SCALARS '//name//' float 1', 'LOOKUP_TABLE default'
    call put_core(unit, size(a), a, 4, 6, 0, w)
  end subroutine vtk_scalar_r8_3
  subroutine vtk_scalar_r4(unit, name, a, short)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: name
    real(r4), intent(in) :: a(:, :)
    logical, intent(in), optional :: short
    call vtk_scalar_r8(unit, name, real(a, r8), short)
  end subroutine vtk_scalar_r4

  ! 6f12.4
  subroutine fixed_r8(unit, a)
    integer, intent(in) :: unit
    real(r8), intent(in) :: a(:)
    character(len=12*size(a) + (size(a) + 5)/6) :: text
    integer :: k, p
    p = 0
    do k = 1, size(a)
       call fixed_text(a(k), text(p+1:p+12))
       p = p + 12
       if (mod(k, 6) == 0 .or. k == size(a)) then
          text(p+1:p+1) = newline; p = p + 1
       end if
    end do
    write(unit, '(a)') text(1:p-1)
  end subroutine fixed_r8
  subroutine fixed_r4(unit, a)
    integer, intent(in) :: unit
    real(r4), intent(in) :: a(:)
    call fixed_r8(unit, real(a, r8))
  end subroutine fixed_r4

  subroutine fixed_text(x, text)
    real(r8), intent(in) :: x
    character(len=12), intent(out) :: text
    real(r8) :: y
    integer :: m, l
    y = abs(x)*1e4_r8
    m = -1
    if (y > 10 .and. y < 9e8_r8) m = int(y)                  ! room for the sign
    if (m < 0 .or. abs(y - m - 0.5_r8) < 1e-5_r8) then       ! tiny, large or (nearly) a tie
       write(text, '(f12.4)') x; return
    end if
    if (y - m > 0.5_r8) m = m + 1
    text = ''
    text(11:12) = pair(mod(m, 100)); m = m/100
    text(9:10) = pair(mod(m, 100)); m = m/100
    text(8:8) = '.'
    l = 7
    do
       text(l:l) = achar(48 + mod(m, 10)); m = m/10; l = l - 1
       if (m == 0) exit
    end do
    if (x < 0) text(l:l) = '-'
  end subroutine fixed_text

  ! --- text to number ---

  subroutine get_open(name)
    character(len=*), intent(in) :: name
    integer :: u
    integer(i8) :: n
    open(newunit=u, file=name, status='old', access='stream', form='unformatted', action='read')
    inquire(unit=u, size=n)
    if (allocated(file)) deallocate(file)
    allocate(file(n))
    read(u) file
    close(u)
    pos = 0; file_name = name
  end subroutine get_open

  subroutine get_close
    if (allocated(file)) deallocate(file)
  end subroutine get_close

  subroutine wrong_format
    print *, 'unexpected format in ', trim(file_name), ' near character ', pos
    error stop 1
  end subroutine wrong_format

  ! One field of w characters with nd digits behind the point
  function to_real(text, nd) result(x)
    character(len=*), intent(in) :: text
    integer, intent(in) :: nd
    real(r8) :: x
    integer :: w, i, k, d
    integer(i8) :: m
    real(r8) :: e
    logical :: ok
    w = len(text)
    ok = text(w-3:w-3) == 'E' .and. text(w-4-nd:w-4-nd) == '.'
    m = iachar(text(w-5-nd:w-5-nd)) - 48
    ok = ok .and. m >= 0 .and. m <= 9
    do i = w - 3 - nd, w - 4
       d = iachar(text(i:i)) - 48
       ok = ok .and. d >= 0 .and. d <= 9
       m = 10*m + d
    end do
    if (.not. ok) then
       read(text, *) x
       return
    end if
    k = 10*(iachar(text(w-1:w-1)) - 48) + iachar(text(w:w)) - 48
    if (text(w-2:w-2) == '-') k = -k
    k = k - nd
    if (k >= 0 .and. k <= 22) then                           ! correctly rounded
       x = real(m, r8)*p10(k)
    else if (k < 0 .and. k >= -22) then
       x = real(m, r8)/p10(-k)
    else
       call product(real(m, r8), k, x, e)
       x = x + e
    end if
    if (text(w-6-nd:w-6-nd) == '-') x = -x
  end function to_real

  subroutine get_core(n, a, digits, perline)
    integer, intent(in) :: n
    real(r8), intent(out) :: a(n)
    integer, intent(in), optional :: digits, perline
    integer :: nd, w, l, m, nlines, per
    integer(i8) :: p, last
    logical :: ok
    nd = 4; per = 6
    if (present(digits)) nd = digits
    if (present(perline)) per = perline
    w = nd + 8
    nlines = (n + per - 1)/per
    last = pos + int(n, i8)*w + max(nlines, 1)
    if (.not. allocated(file)) call wrong_format
    if (last > size(file, kind=i8)) call wrong_format
    ok = .true.
    !$omp parallel do private(m, p) schedule(static) reduction(.and.: ok) if (nlines > chunk)
    do l = 0, nlines - 1
       m = min(per, n - l*per)
       p = pos + int(l, i8)*(per*w + 1)
       if (l < nlines - 1) ok = ok .and. file(p + m*w + 1) == newline
       if (w == 12) then                                     ! constants make it faster
          call get_line(m, a(l*per+1), 4, 12, file(p+1))
       else
          call get_line(m, a(l*per+1), nd, w, file(p+1))
       end if
    end do
    if (.not. ok) call wrong_format
    pos = last - 1
    call next_line
  end subroutine get_core

  subroutine next_line                                       ! skip the rest of the line
    do while (pos < size(file, kind=i8))
       pos = pos + 1
       if (file(pos) == newline) return
    end do
    call wrong_format
  end subroutine next_line

  subroutine get_line(m, a, nd, w, text)
    integer, intent(in) :: m, nd, w
    real(r8), intent(out) :: a(m)
    character(len=w), intent(in) :: text(m)
    integer :: j
    do j = 1, m
       a(j) = to_real(text(j), nd)
    end do
  end subroutine get_line

  subroutine get_r8_0(a, b, c, digits)
    real(r8), intent(out) :: a
    real(r8), intent(out), optional :: b, c
    integer, intent(in), optional :: digits
    real(r8) :: t(3)
    call get_core(1 + count([present(b), present(c)]), t, digits)
    a = t(1)
    if (present(b)) b = t(2)
    if (present(c)) c = t(3)
  end subroutine get_r8_0
  subroutine get_r4_0(a, b, c, digits)
    real(r4), intent(out) :: a
    real(r4), intent(out), optional :: b, c
    integer, intent(in), optional :: digits
    real(r8) :: t(3)
    call get_core(1 + count([present(b), present(c)]), t, digits)
    a = real(t(1), r4)
    if (present(b)) b = real(t(2), r4)
    if (present(c)) c = real(t(3), r4)
  end subroutine get_r4_0
  subroutine get_r4_1(a, digits, perline)
    real(r4), intent(out) :: a(:)
    integer, intent(in), optional :: digits, perline
    real(r8), allocatable :: t(:)
    allocate(t(size(a, 1)))
    call get_reals(t, digits, perline)
    a = real(t, r4)
  end subroutine get_r4_1
  subroutine get_r4_2(a, digits, perline)
    real(r4), intent(out) :: a(:, :)
    integer, intent(in), optional :: digits, perline
    real(r8), allocatable :: t(:, :)
    allocate(t(size(a, 1), size(a, 2)))
    call get_reals(t, digits, perline)
    a = real(t, r4)
  end subroutine get_r4_2
  subroutine get_r4_3(a, digits, perline)
    real(r4), intent(out) :: a(:, :, :)
    integer, intent(in), optional :: digits, perline
    real(r8), allocatable :: t(:, :, :)
    allocate(t(size(a, 1), size(a, 2), size(a, 3)))
    call get_reals(t, digits, perline)
    a = real(t, r4)
  end subroutine get_r4_3
  subroutine get_c4_2(a, digits, perline)
    complex(r4), intent(out) :: a(:, :)
    integer, intent(in), optional :: digits, perline
    complex(r8), allocatable :: t(:, :)
    allocate(t(size(a, 1), size(a, 2)))
    call get_reals(t, digits, perline)
    a = cmplx(t, kind=r4)
  end subroutine get_c4_2
  subroutine get_c4_3(a, digits, perline)
    complex(r4), intent(out) :: a(:, :, :)
    integer, intent(in), optional :: digits, perline
    complex(r8), allocatable :: t(:, :)
    allocate(t(size(a, 1), size(a, 2)*size(a, 3)))
    call get_reals(t, digits, perline)
    a = reshape(cmplx(t, kind=r4), shape(a))
  end subroutine get_c4_3
  subroutine get_r8_1(a, digits, perline)
    real(r8), intent(out), contiguous :: a(:)
    integer, intent(in), optional :: digits, perline
    call get_core(size(a), a, digits, perline)
  end subroutine get_r8_1
  subroutine get_r8_2(a, digits, perline)
    real(r8), intent(out), contiguous :: a(:, :)
    integer, intent(in), optional :: digits, perline
    call get_core(size(a), a, digits, perline)
  end subroutine get_r8_2
  subroutine get_r8_3(a, digits, perline)
    real(r8), intent(out), contiguous :: a(:, :, :)
    integer, intent(in), optional :: digits, perline
    call get_core(size(a), a, digits, perline)
  end subroutine get_r8_3
  subroutine get_c8_2(a, digits, perline)
    complex(r8), intent(out), contiguous, target :: a(:, :)
    integer, intent(in), optional :: digits, perline
    real(r8), pointer, contiguous :: p(:)
    call c_f_pointer(c_loc(a), p, [2*size(a)])
    call get_core(2*size(a), p, digits, perline)
  end subroutine get_c8_2

  subroutine get_i_0(i1, i2, i3, i4, i5)
    integer, intent(out) :: i1
    integer, intent(out), optional :: i2, i3, i4, i5
    integer :: n, k, v(5), ios
    character(len=50) :: line
    n = 1 + count([present(i2), present(i3), present(i4), present(i5)])
    if (.not. allocated(file)) call wrong_format
    k = 0
    do while (k < 50 .and. pos + k < size(file, kind=i8))
       if (file(pos+k+1) == newline) exit
       k = k + 1
       line(k:k) = file(pos+k)
    end do
    read(line(1:k), '(5i10)', iostat=ios) v(1:n)
    if (ios /= 0) call wrong_format
    pos = pos + k
    call next_line
    i1 = v(1)
    if (present(i2)) i2 = v(2)
    if (present(i3)) i3 = v(3)
    if (present(i4)) i4 = v(4)
    if (present(i5)) i5 = v(5)
  end subroutine get_i_0

  subroutine get_i_1(a)
    integer, intent(out) :: a(:)
    integer :: k, l, n
    character(len=10) :: field
    do k = 1, size(a)
       if (.not. allocated(file)) call wrong_format
       if (pos + 11 > size(file, kind=i8)) call wrong_format
       do l = 1, 10
          field(l:l) = file(pos+l)
       end do
       read(field, '(i10)', iostat=n) a(k)
       if (n /= 0) call wrong_format
       pos = pos + 10
       if (mod(k, 10) == 0 .or. k == size(a)) call next_line
    end do
  end subroutine get_i_1

end module text_io
