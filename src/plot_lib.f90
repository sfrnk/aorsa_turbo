! Pages of the plot files (PGPLOT or giza). Compiled with 4-byte default reals.
!
!   call open_plot('name', height, width)               name.ps, or name.pdf with giza
!   call plot_line(title, ylab, x, y, rule)             one curve, against rho unless xlab is given
!   call plot_pair(title, xlab, ylab, ylab2, x, y1, y2) two curves on the same axis
!   call plot_re_im(title, xlab, ylab, ylab2, x, z)     the same for real and imaginary part
!   call plot_species(title, xlab, ylab, x, y, ...)     electrons and ions 1 to 6: y(:, 0:6)
!   call plot_curves(...)                               any number of curves: what the four above use
!   call plot_two_axes(title, xlab, ylab, ylab2, x, y1, y2, r1, r2)   axes left and right
!   call plot_q(x, q, xiota, btau, qmax)                q, 1/q and poloidal field in the midplane
!   call plot_contour(title, xlab, ylab, x, y, f, nlevel, ...)        contours, with the plasma edge
!
! For other pages: open_page, right_axis, draw, legend. y_range gives the limits of the y axis.
! Curves and fields that are zero everywhere get no page.

module plot_lib

  use, intrinsic :: iso_fortran_env, only: real32
  implicit none
  private
  public :: open_plot, plot_line, plot_pair, plot_re_im, plot_species, plot_curves, plot_two_axes, &
       plot_q, plot_contour, open_page, right_axis, draw, legend, y_range

  integer, parameter, public :: nblack = 1, nred = 2, ngreen = 3, nblue = 4, ncyan = 5, &
       nmagenta = 6, nyellow = 7, norange = 8

  interface y_range
     module procedure y_range1, y_range2
  end interface y_range

contains

  ! Start a plot file. height: of the characters, width: of the lines
  subroutine open_plot(name, height, width)
    character(len=*), intent(in) :: name
    real, intent(in), optional :: height
    integer, intent(in), optional :: width
    integer, external :: pgbeg
#ifdef GIZA
    if (pgbeg(0, name//'.pdf', 1, 1) /= 1) then
#else
    if (pgbeg(0, name//'.ps/vcps', 1, 1) /= 1) then
#endif
       write(6, *) 'PGBEG failed to open the plot file ', name
       stop
    end if
    if (present(height)) call pgsch(height)
    if (present(width)) call pgslw(width)
  end subroutine open_plot

  ! --- curves ---

  ! Limits of the y axis for a curve or several curves y(:, k)
  !   'exact'      the range of the data
  !   'bottom'     10 % more below, if the minimum is negative
  !   'top'        10 % more above
  !   'padded'     both
  !   'from zero'  0 to 10 % above the maximum
  ! narrow: allow a range of less than 1e-3
  function y_range1(y, rule, narrow) result(r)
    real, intent(in) :: y(:)
    character(len=*), intent(in) :: rule
    logical, intent(in), optional :: narrow
    real :: r(2)
    logical :: wide
    r = [minval(y), maxval(y)]
    select case (rule)
    case ('exact')
    case ('bottom', 'top', 'padded')
       if (rule /= 'bottom') r(2) = r(2) + 0.1*abs(r(2))
       if (rule /= 'top' .and. r(1) <= 0.0) r(1) = r(1)*1.1
    case ('from zero')
       r = [0.0, r(2) + 0.1*abs(r(2))]
    case default
       write(6, *) 'plot_lib: unknown rule ', rule
       stop
    end select
    wide = .true.
    if (present(narrow)) wide = .not. narrow
    if (wide .and. abs(r(1) - r(2)) < 1e-3) r(2) = r(1) + 1e-3
  end function y_range1

  function y_range2(y, rule, narrow) result(r)
    real, intent(in) :: y(:, :)
    character(len=*), intent(in) :: rule
    logical, intent(in), optional :: narrow
    real :: r(2)
    r = y_range1(reshape(y, [size(y)]), rule, narrow)
  end function y_range2

  ! New page with a frame. yopt: options of PGBOX for the y axis; 'BNST' leaves the right side
  ! open for right_axis. The left label is black, at a distance of 2.2 from the axis;
  ! with color it has that colour, at a distance of offset (default 2).
  subroutine open_page(title, xlab, ylab, xr, yr, yopt, color, offset)
    character(len=*), intent(in) :: title, xlab, ylab, yopt
    real, intent(in) :: xr(2), yr(2)
    integer, intent(in), optional :: color
    real, intent(in), optional :: offset
    real :: d
    call pgpage
    call pgsvp(0.15, 0.85, 0.15, 0.85)
    call pgswin_g(xr, yr)
    call pgbox('BCNST', 0.0, 0, yopt, 0.0, 0)
    call pgsci(nblack)
    d = 2.2
    if (present(color)) d = 2.0
    if (present(offset)) d = offset
    call pgmtxt('b', 3.2, 0.5, 0.5, xlab)
    call pgmtxt('t', 2.0, 0.5, 0.5, title)
    if (present(color)) call pgsci(color)
    call pgmtxt('l', d, 0.5, 0.5, ylab)
  end subroutine open_page

  ! Second y axis, on the right side of the page. Later curves use its scale.
  ! The ticks have the line style of the last curve
  subroutine right_axis(ylab, xr, yr, color, offset)
    character(len=*), intent(in) :: ylab
    real, intent(in) :: xr(2), yr(2)
    integer, intent(in) :: color
    real, intent(in) :: offset
    call pgswin_g(xr, yr)
    call pgsci(nblack)
    call pgbox(' ', 0.0, 0, 'CMST', 0.0, 0)
    call pgsci(color)
    call pgmtxt('r', offset, 0.5, 0.5, ylab)
  end subroutine right_axis

  ! Colour and style stay set
  subroutine draw(x, y, color, style)
    real, intent(in) :: x(:), y(:)
    integer, intent(in) :: color, style                      ! style 1: solid, 2: dashed, 3: dash-dot
    call pgsci(color)
    call pgsls(style)
    call pgline(size(y), x, y)
  end subroutine draw

  ! Curves y(:, k) in the colours color(k), on one axis with the limits yr.
  !   names       legend; a curve with a blank name is not listed
  !   ylab_color  see open_page
  !   ylab2       label on the right side
  !   xr          limits of the x axis, instead of the first and last x
  !   logarithmic y is log10 of the data
  !   empty_page  make a page also if all y are 0
  subroutine plot_curves(title, xlab, ylab, x, y, color, yr, names, ylab_color, ylab2, xr, logarithmic, empty_page)
    character(len=*), intent(in) :: title, xlab, ylab
    real, intent(in) :: x(:), y(:, :), yr(2)
    integer, intent(in) :: color(:)
    character(len=*), intent(in), optional :: names(:), ylab2
    integer, intent(in), optional :: ylab_color
    real, intent(in), optional :: xr(2)
    logical, intent(in), optional :: logarithmic, empty_page
    character(len=6) :: yopt
    real :: xlim(2)
    integer :: k
    if (.not. present(empty_page)) then
       if (all_zero(title, minval(y), maxval(y))) return
    end if
    xlim = [x(1), x(size(y, 1))]
    if (present(xr)) xlim = xr
    yopt = 'BCNST'
    if (present(logarithmic)) yopt = 'LBCNST'
    call open_page(title, xlab, ylab, xlim, yr, yopt, ylab_color)
    if (present(ylab2)) call pgmtxt('r', 2.0, 0.5, 0.5, ylab2)
    do k = 1, size(y, 2)
       call draw(x, y(:, k), color(k), 1)
    end do
    if (present(names)) call legend(names, color, spread(1, 1, size(names)))
    call pgsci(nblack)
  end subroutine plot_curves

  ! One curve, black against rho, or blue against xlab
  subroutine plot_line(title, ylab, x, y, rule, xlab)
    character(len=*), intent(in) :: title, ylab, rule
    real, intent(in) :: x(:), y(:)
    character(len=*), intent(in), optional :: xlab
    real :: c(size(y), 1)
    c(:, 1) = y
    if (present(xlab)) then
       call plot_curves(title, xlab, ylab, x, c, [nblue], y_range(y, rule))
    else
       call plot_curves(title, 'rho', ylab, x, c, [nblack], y_range(y, rule))
    end if
  end subroutine plot_line

  ! Two curves on one axis, blue and red. names: for the legend, instead of the labels
  subroutine plot_pair(title, xlab, ylab, ylab2, x, y1, y2, names)
    character(len=*), intent(in) :: title, xlab, ylab, ylab2
    real, intent(in) :: x(:), y1(:), y2(:)
    character(len=*), intent(in), optional :: names(2)
    character(len=32) :: lab(2)
    real :: c(size(y1), 2)
    c(:, 1) = y1
    c(:, 2) = y2
    lab(1) = ylab
    lab(2) = ylab2
    if (present(names)) lab = names
    call plot_curves(title, xlab, ylab, x, c, [nblue, nred], y_range(c, 'top', narrow=.true.), names=lab, &
         ylab_color=nblack, ylab2=ylab2)
  end subroutine plot_pair

  subroutine plot_re_im(title, xlab, ylab, ylab2, x, z)
    character(len=*), intent(in) :: title, xlab, ylab, ylab2
    real, intent(in) :: x(:)
    complex, intent(in) :: z(:)
    call plot_pair(title, xlab, ylab, ylab2, x, real(z), aimag(z))
  end subroutine plot_re_im

  ! Electrons and ions 1 to 6. from_zero: y axis from 0 (this one has other colours for ions 4 to 6)
  subroutine plot_species(title, xlab, ylab, x, y, from_zero)
    character(len=*), intent(in) :: title, xlab, ylab
    real, intent(in) :: x(:), y(:, 0:)
    logical, intent(in) :: from_zero
    character(len=12), parameter :: species(0:6) = [character(len=12) :: 'electrons', 'majority', 'minority', &
         'species 3', 'species 4', 'species 5', 'species 6']
    character(len=12) :: names(0:6)
    real :: r(2)
    integer :: color(0:6), is
    names = species
    do is = 0, 6                                             ! only curves that are not zero
       if (all(y(:, is) == 0.0)) names(is) = ' '
    end do
    if (from_zero) then
       color = [nred, ncyan, nblue, ngreen, nyellow, nmagenta, norange]
       r = [0.0, (maxval(y) + 0.1)*1.1]                      ! 0.1: all y may be negative
       if (r(2) /= r(2)) then
          write(6, *) 'NaN in the plot ', title
          return
       end if
    else
       color = [nred, ncyan, nblue, ngreen, nmagenta, norange, nyellow]
       r = y_range(y, 'exact', narrow=.true.)
    end if
    call plot_curves(title, xlab, ylab, x, y, color, r, names=names)
  end subroutine plot_species

  ! y1 (blue) with the limits r1 on the left, y2 (green) with r2 on the right. r2 = 0: no y2
  subroutine plot_two_axes(title, xlab, ylab, ylab2, x, y1, y2, r1, r2)
    character(len=*), intent(in) :: title, xlab, ylab, ylab2
    real, intent(in) :: x(:), y1(:), y2(:), r1(2), r2(2)
    character(len=32) :: names(2)
    character(len=5) :: yopt
    real :: xr(2)
    logical :: second
    if (all_zero(title, minval(y1), maxval(y1))) return
    second = any(r2 /= 0.0)
    yopt = 'BNST'
    if (.not. second) yopt = 'BCNST'
    names(1) = ylab
    names(2) = ' '
    xr = [x(1), x(size(y1))]
    call open_page(title, xlab, ylab, xr, r1, yopt, nblue)
    call draw(x, y1, nblue, 1)
    if (second) then
       names(2) = ylab2
       call right_axis(ylab2, xr, r2, ngreen, 2.0)
       call draw(x, y2, ngreen, 1)
    end if
    call legend(names, [nblue, ngreen], [1, 1])
    call pgsci(nblack)
  end subroutine plot_two_axes

  subroutine plot_q(x, q, xiota, btau, qmax)
    real, intent(in) :: x(:), q(:), xiota(:), btau(:), qmax
    real :: xr(2)
    xr = [minval(x), maxval(x)]
    call open_page('q profile in midplane', 'R (m)', 'q midplane', xr, [0.0, qmax], 'BNST', nred)
    call draw(x, q, nred, 1)
    call draw(x, xiota, nblue, 2)
    call right_axis('btau', xr, [0.0, maxval(btau)], ngreen, 2.0)
    call draw(x, btau, ngreen, 3)
    call legend([character(len=10) :: 'q', 'iota = 1/q', 'btau'], [nred, nblue, ngreen], [1, 2, 3])
    call pgsci(nblack)
    call pgsls(1)
  end subroutine plot_q

  logical function all_zero(title, fmin, fmax)
    character(len=*), intent(in) :: title
    real, intent(in) :: fmin, fmax
    all_zero = fmin == 0.0 .and. fmax == 0.0
    if (all_zero) write(6, *) 'no plot, all values are 0: ', trim(title)
  end function all_zero

  ! One row above the plot box, below the title: a short line with colour ici(i) and style
  ! ils(i), then lab(i). Blank labels are skipped. Viewport, window, colour, line style and
  ! character height are restored.
  subroutine legend(lab, ici, ils)
    character(len=*), intent(in) :: lab(:)
    integer, intent(in) :: ici(:), ils(:)
    real, parameter :: seg = 0.04, gap = 0.02
    integer :: i, ic0, ls0, nact
    real :: vx1, vx2, vy1, vy2, wx1, wx2, wy1, wy2, ch0, tw, th, total, x, y
    nact = count(len_trim(lab) > 0)
    if (nact == 0) return
    call pgqvp(0, vx1, vx2, vy1, vy2)
    call pgqwin(wx1, wx2, wy1, wy2)
    call pgqci(ic0)
    call pgqls(ls0)
    call pgqch(ch0)
    call pgsch(0.7)
    call pgsvp(0.0, 1.0, 0.0, 1.0)
    call pgswin(0.0, 1.0, 0.0, 1.0)
    total = 0.0
    do i = 1, size(lab)
       if (len_trim(lab(i)) == 0) cycle
       call pglen(0, trim(lab(i)), tw, th)
       total = total + seg + 0.3*gap + tw
    end do
    total = total + gap*(nact - 1)
    y = vy2 + 0.022
    x = max(0.5*(vx1 + vx2) - 0.5*total, 0.01)
    do i = 1, size(lab)
       if (len_trim(lab(i)) == 0) cycle
       call pgsci(ici(i))
       call pgsls(ils(i))
       call pgmove(x, y)
       call pgdraw(x + seg, y)
       call pgsls(1)
       call pgsci(1)
       call pglen(0, trim(lab(i)), tw, th)
       call pgtext(x + seg + 0.3*gap, y - 0.008, trim(lab(i)))
       x = x + seg + 0.3*gap + tw + gap
    end do
    call pgsch(ch0)
    call pgsvp(vx1, vx2, vy1, vy2)
    call pgswin(wx1, wx2, wy1, wy2)
    call pgsci(ic0)
    call pgsls(ls0)
  end subroutine legend

  ! --- contours ---

  ! Contours of f(:, :) at nlevel levels between its minimum and maximum, coloured by level.
  ! One level: at 1e-3 (where f changes sign).
  !   scale      factor for x in the plot
  !   quotient   for one level: at the minimum + range/quotient instead of 1e-3
  !   whole      levels at 1, 2, ... nlevel
  !   fill       'page': the plot fills the page. 'last': it has the shape of the last plot.
  !              Without: the same scale in x and y
  !   edge       draw the contour edge = edge_level(:) in black, by default 1 (edge is rho).
  !   edge_at_first_level: use the first level of f instead of edge_level
  subroutine plot_contour(title, xlab, ylab, x, y, f, nlevel, scale, quotient, whole, fill, edge, edge_level, &
       edge_at_first_level)
    character(len=*), intent(in) :: title, xlab, ylab
    real, intent(in) :: x(:), y(:), f(:, :)
    integer, intent(in) :: nlevel
    real, intent(in), optional :: scale, quotient, edge(:, :), edge_level(:)
    logical, intent(in), optional :: whole, edge_at_first_level
    character(len=*), intent(in), optional :: fill
    character(len=32) :: xlab2
    character(len=4) :: form
    real :: xs(size(x)), xr(2), yr(2), tr(6), fmin, fmax, level(nlevel)
    integer :: i, nx
    logical :: whole_
    nx = size(f, 1)
    fmin = minval(f(2:nx-1, :))
    fmax = maxval(f(2:nx-1, :))
    fmin = min(fmin, f(2, 1))
    fmax = max(fmax, f(2, 1))
    if (all_zero(title, fmin, fmax)) return

    xs = x
    xlab2 = xlab
    if (present(scale)) then
       xs = x*scale
       if (scale /= 1.0) write(xlab2, '(a25, "*", f6.2)') trim(adjustl(xlab)), scale
    end if
    call grid_to_page(xs, y, xr, yr, tr)

    level = [(fmin + (i - 0.5)*(abs(fmax - fmin)/nlevel), i = 1, nlevel)]
    if (nlevel == 1) then
       level = 1.0e-3
       if (present(quotient)) level = fmin + abs(fmax - fmin)/quotient
    end if
    whole_ = .false.
    if (present(whole)) whole_ = whole
    if (whole_) then
       level = [(real(i), i = 1, nlevel)]
       fmin = level(1)
       fmax = level(nlevel)
    end if

    call pgsci(nblack)
    form = ' '
    if (present(fill)) form = fill
    select case (form)
    case (' ')
       call pgenv_g(xr, yr, 1)
    case ('page')
       call pgenv_g(xr, yr, 0)
    case ('last')
       call pgpage
       call pgswin_g(xr, yr)
       call pgbox('BCNST', 0.0, 0, 'BCNST', 0.0, 0)
    end select
    call colored_contours(f, level, tr, fmin, fmax)
    call pgsci(nblack)
    call pglab(xlab2, ylab, title)

    if (.not. present(edge)) return
    call pgvstd
    call pgwnad_g(xr, yr)
    call pgbox('BCNST', 0.0, 0, 'BCNST', 0.0, 0)
    if (present(edge_at_first_level)) then
       call contour_lines(edge, level(1:1), tr)
    else if (present(edge_level)) then
       call contour_lines(edge, edge_level, tr)
    else
       call contour_lines(edge, [1.0], tr)
    end if
  end subroutine plot_contour

  ! Limits of x and y, and the transformation from the indices of f to x and y for PGCONT
  subroutine grid_to_page(x, y, xr, yr, tr)
    real, intent(in) :: x(:), y(:)
    real, intent(out) :: xr(2), yr(2), tr(6)
    real :: dx, dy
    dx = x(2) - x(1)
    dy = y(2) - y(1)
    tr = [x(1) - dx, dx, 0.0, y(1) - dy, 0.0, dy]
    xr = [minval(x), maxval(x)]
    yr = [minval(y), maxval(y)]
  end subroutine grid_to_page

  subroutine contour_lines(f, level, tr)
    real, intent(in), contiguous :: f(:, :)
    real, intent(in) :: level(:), tr(6)
    call pgcont(f, size(f, 1), size(f, 2), 1, size(f, 1), 1, size(f, 2), level, size(level), tr)
  end subroutine contour_lines

  ! Each level in its own colour, and a colour bar for fmin to fmax on the right side. If the
  ! data change sign, the colours go from blue over light grey (0) to red, otherwise from dark
  ! blue over cyan and yellow to red. They use the colour indices from icbase; the standard 16
  ! are not changed. Viewport, window, colour and line style are restored.
  subroutine colored_contours(f, level, tr, fmin, fmax)
    real, intent(in) :: f(:, :), level(:), tr(6), fmin, fmax
    integer, parameter :: icbase = 20, ncol = 64
    real, parameter :: cl(5) = [0.0, 0.25, 0.5, 0.75, 1.0], cr(5) = [0.05, 0.0, 0.2, 1.0, 0.85], &
         cg(5) = [0.1, 0.7, 0.8, 0.85, 0.05], cb(5) = [0.55, 0.85, 0.2, 0.0, 0.0]
    real, parameter :: dl(3) = [0.0, 0.5, 1.0], dr(3) = [0.1, 0.92, 0.75], dg(3) = [0.25, 0.92, 0.1], &
         db(3) = [0.8, 0.92, 0.1]
    integer :: i, ic0, ls0, ilo, ihi
    real :: wlo, whi, t, vx1, vx2, vy1, vy2, wx1, wx2, wy1, wy2
    if (any(shape(f) < 2) .or. fmax <= fmin) return
    call pgqci(ic0)
    call pgqls(ls0)
    call pgqvp(0, vx1, vx2, vy1, vy2)
    call pgqwin(wx1, wx2, wy1, wy2)
    call pgqcir(ilo, ihi)
    call pgscir(icbase, icbase + ncol - 1)
    if (fmin < 0.0 .and. fmax > 0.0) then
       wlo = -max(abs(fmin), abs(fmax))
       whi = -wlo
       call pgctab(dl, dr, dg, db, 3, 1.0, 0.5)
    else
       wlo = fmin
       whi = fmax
       call pgctab(cl, cr, cg, cb, 5, 1.0, 0.5)
    end if
    call pgsls(1)
    if (size(level) == 1) then                               ! one contour, such as a cutoff: no colour bar
       call pgsci(nyellow)
       call contour_lines(f, level, tr)
    else
       do i = 1, size(level)
          t = (level(i) - wlo)/(whi - wlo)
          t = min(max(t, 0.0), 1.0)
          call pgsci(icbase + nint(t*(ncol - 1)))
          call contour_lines(f, level(i:i), tr)
       end do
       call pgsci(1)
       call pgscir(icbase, icbase + ncol - 1)
       call pgwedg('RI', 1.0, 4.0, wlo, whi, ' ')
       call pgsvp(vx1, vx2, vy1, vy2)
       call pgswin(wx1, wx2, wy1, wy2)
    end if
    call pgscir(ilo, ihi)
    call pgsci(ic0)
    call pgsls(ls0)
  end subroutine colored_contours

  ! --- windows ---

  ! PGSWIN, PGWNAD and PGENV with a range of some width. For a range without width and for
  ! limits that are not finite, giza takes 0 to 1 instead, which ruins the plot.

  subroutine pgswin_g(xr, yr)
    real, intent(in) :: xr(2), yr(2)
    real :: a(2), b(2)
    a = widened(xr, 'pgswin x')
    b = widened(yr, 'pgswin y')
    call pgswin(a(1), a(2), b(1), b(2))
  end subroutine pgswin_g

  subroutine pgwnad_g(xr, yr)
    real, intent(in) :: xr(2), yr(2)
    real :: a(2), b(2)
    a = widened(xr, 'pgwnad x')
    b = widened(yr, 'pgwnad y')
    call pgwnad(a(1), a(2), b(1), b(2))
  end subroutine pgwnad_g

  subroutine pgenv_g(xr, yr, just)
    real, intent(in) :: xr(2), yr(2)
    integer, intent(in) :: just
    real :: a(2), b(2)
    a = widened(xr, 'pgenv x')
    b = widened(yr, 'pgenv y')
    call pgenv(a(1), a(2), b(1), b(2), just, 0)
  end subroutine pgenv_g

  function widened(a, tag) result(b)
    real, intent(in) :: a(2)
    character(len=*), intent(in) :: tag
    real :: b(2), d
    b = a
    if (any(a /= a) .or. any(abs(a) > huge(a))) then
       write(6, '(2a)') ' pgplot: non-finite window limit in ', tag
       b = [0.0, 1.0]
       return
    end if
    d = maxval(abs(a))
    if (abs(a(2) - a(1)) <= 1.0e-6*d .or. a(1) == a(2)) then
       if (d == 0.0) d = 1.0
       b = [a(1) - 0.05*d, a(2) + 0.05*d]
    end if
  end function widened

end module plot_lib
