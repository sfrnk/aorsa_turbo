!     Plots of k_perp of the slow and the fast wave (disper.ps) from the
!     file Ono_disp, for root = 'slow' or 'fast'. Compiled with 4-byte
!     default reals.
!     yplot: y of the cut in m

      subroutine disp_ono(yplot)

      use text_io
      use plot_lib
      use aorsa2din_mod, only: eqtype

      implicit none

      real, intent(in):: yplot
      integer:: nnodex, nnodey, jmid, i, jplot
      real:: rhoplasm, scalex
      real, allocatable:: capr(:), y(:), rho(:,:), xkprl(:,:), zero(:)
      complex, allocatable:: xkperp2_slow(:,:), xkperp2_fast(:,:)
      complex, allocatable:: P(:,:), slow(:), fast(:)

      call get_open('Ono_disp')
      call get_integers(nnodex, nnodey, jmid)
      allocate(capr(nnodex), y(nnodey), rho(nnodex, nnodey),
     &   xkprl(nnodex, nnodey), xkperp2_slow(nnodex, nnodey),
     &   xkperp2_fast(nnodex, nnodey), P(nnodex, nnodey))
      call get_reals(rhoplasm)
      call get_reals(capr)
      call get_reals(y)
      call get_reals(xkperp2_slow)
      call get_reals(xkperp2_fast)
      call get_reals(rho)
      call get_reals(xkprl)
      call get_reals(P)
      call get_close

      jplot = (yplot - y(1)) / (y(2) - y(1)) + 1
      write(6, *) "jplot = ", jplot
      write(6, *) "yplot = ", yplot

      scalex = 1.0
      if (eqtype == 'mirror') scalex = 10.0
      zero = 0.0 * capr

      call open_plot('disper', height=1.5)

      call field2d('Re(k^{2}) - slow root', real(xkperp2_slow))
      call field2d('k_{parallel}', xkprl)
      call field2d('Re(P)', real(P))
      call field2d('Im(P)', aimag(P))
      call field2d('Im(k^{2}) - slow root', aimag(xkperp2_slow))

!     k_perp**2 and k_perp along R at yplot
      slow = xkperp2_slow(:, jplot)
      fast = xkperp2_fast(:, jplot)
      call roots('fast and slow roots', 'kperp2 (m^{-2})',
     &   real(slow), real(fast), y_range(real(slow), 'exact', .true.))

!     The frame of the page after a plot of roots was blue. Kept
      slow = csqrt(slow)
      fast = csqrt(fast)
      call pgsci(nblue)
      if (any(real(fast) /= 0.0)) call plot_curves(
     &   'fast and slow roots', 'R (m)', 'kperp (m^{-1})', capr,
     &   reshape([real(slow), real(fast), zero], [nnodex, 3]),
     &   [nred, nblue, nblack],
     &   [minval(real(fast)), 2.0 * maxval(real(fast))])
      call plot_curves('fast root', 'R (m)', 'kperp^{2} (m^{-2})', capr,
     &   real(xkperp2_fast(:, jplot:jplot)), [nblue],
     &   y_range(real(xkperp2_fast(:, jplot)), 'exact', .true.))

      call field2d('Re(k^{2}) - fast root', real(xkperp2_fast))
      call field2d('Im(k^{2}) - fast root', aimag(xkperp2_fast))

      do i = 1, nnodex
         write(6, '(i10, 1p,5e15.5)') i, capr(i), fast(i)
      end do
      call both_signs('Re(k) - fast and slow roots',
     &   1.1 * maxval(real(slow)))
      call both_signs('Re(k) - fast and slow (blowup)', 2000.0)

      call field2d('Re(k) - slow root', real(csqrt(xkperp2_slow)))

      call pgclos

      contains

!     Contours in the poloidal plane. The black line is not the edge of
!     the plasma, but the contour of rho at the first level of f
      subroutine field2d(title, f)
      character(len=*), intent(in):: title
      real, intent(in):: f(:,:)
      call plot_contour(title, 'R (m)*10', 'Z (m)', capr, y, f, 100,
     &   scale=scalex, edge=rho, edge_at_first_level=.true.)
      end subroutine field2d

!     Slow root in red, fast root in blue
      subroutine roots(title, ylab, y1, y2, yr)
      character(len=*), intent(in):: title, ylab
      real, intent(in):: y1(:), y2(:), yr(2)
      if (all(y1 == 0.0)) return
      call plot_curves(title, 'R (m)', ylab, capr,
     &   reshape([y1, y2], [nnodex, 2]), [nred, nblue], yr)
      end subroutine roots

!     Both roots of k_perp**2, + and -
      subroutine both_signs(title, ymax)
      character(len=*), intent(in):: title
      real, intent(in):: ymax
      if (all(real(slow) == 0.0)) return
      call plot_curves(title, 'R (m)', 'Re(k) (m-1)', capr,
     &   reshape([real(slow), -real(slow), real(fast), -real(fast),
     &   zero], [nnodex, 5]), [nred, nred, nblue, nblue, nblack],
     &   [-ymax, ymax])
      end subroutine both_signs

      end subroutine disp_ono
