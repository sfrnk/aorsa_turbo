! Distribution function of an ion species from an output file of CQL3D.
!
!   call cql3d_read(isp, file, xm, enorm_factor, uperp, upara, n_psi, rho, vc, df_perp, df_par)
!
! f(theta, u, rho) is normalized to density 1 and interpolated onto the grid of AORSA, uperp and
! upara. df_perp and df_par are its derivatives in u_perp and u_par. Only rank 0 calls this, the
! main program sends the results to the others. The distribution is also written to aorsa2d.nc.
!
! u is the velocity (in CQL3D momentum per mass) over vc. With enorm_factor = 0, vc is that of CQL3D.
! Otherwise it belongs to enorm_factor times the largest mean energy, which can resolve f better.
! Species 1 may go beyond the grid of CQL3D, where f = 0, species 2 not.

module cql3d_input

  use netcdf
  use nc_out, only: put
  use text_io, only: put_reals
  implicit none
  private
  public :: cql3d_read

  real, parameter :: pi = 3.141592654, clight = 299792458., e = 1.60218e-19

contains

  subroutine cql3d_read(isp, file, xm, enorm_factor, uperp, upara, n_psi, rho, vc, df_perp, df_par)
    integer, intent(in) :: isp                     ! number of the general species in the file, 1 or 2
    character(len=*), intent(in) :: file
    real, intent(in) :: xm, enorm_factor           ! mass (kg)
    real, intent(out) :: uperp(:), upara(:)
    integer, intent(out) :: n_psi                  ! number of flux surfaces
    real, intent(out) :: rho(:), vc, df_perp(:, :, :), df_par(:, :, :)
    real, allocatable :: f(:, :, :), dfdu(:, :, :), dfdth(:, :, :), f_new(:, :, :), fcart(:, :, :)
    real, allocatable :: u(:), theta(:, :), wperp(:), wpar(:), density(:)
    integer, allocatable :: ntheta(:)
    real :: vc_cql3d(1), ratio, ugiv, thgiv, fth, fu
    integer :: nu, nth, n, m, i, j, k

    call read_file(isp, file, u, theta, ntheta, rho, n_psi, f, wperp, wpar, vc_cql3d)
    nth = size(f, 1)
    nu = size(f, 2)
    vc = new_vc(isp, xm, enorm_factor, vc_cql3d(1), maxval(wperp), maxval(wpar))
    ratio = vc/vc_cql3d(1)

    ! density 1, and derivatives at the points of CQL3D. They are 0 at both ends
    allocate(density(n_psi), f_new(nth, nu, n_psi), dfdu(nth, nu, n_psi), dfdth(nth, nu, n_psi))
    f_new = 0.0
    dfdu = 0.0
    dfdth = 0.0
    do k = 1, n_psi
       n = ntheta(k)
       density(k) = integral(u, theta(:n, k), f(:n, :, k))
       f(:n, :, k) = f(:n, :, k)/density(k)
       do i = 2, nu - 1
          dfdu(:n, i, k) = (f(:n, i+1, k) - f(:n, i-1, k))/(u(i+1) - u(i-1))
       end do
       do j = 2, n - 1
          dfdth(j, :, k) = (f(j+1, :, k) - f(j-1, :, k))/(theta(j+1, k) - theta(j-1, k))
       end do
       do i = 1, nu
          if (u(i)*ratio > u(nu)) cycle
          call cell(u(i)*ratio, u, m, fu)
          f_new(:n, i, k) = (f(:n, m, k) + (f(:n, next(m, nu), k) - f(:n, m, k))*fu)*ratio**3
       end do
    end do

    ! grid of AORSA
    uperp = [(real(i - 1)/real(size(uperp) - 1), i = 1, size(uperp))]
    upara = [(-1.0 + 2.*(real(i - 1)/real(size(upara) - 1)), i = 1, size(upara))]
    allocate(fcart(size(uperp), size(upara), n_psi))
    fcart = 0.0
    df_perp = 0.0
    df_par = 0.0
    do k = 1, n_psi
       n = ntheta(k)
       do j = 1, size(upara)
          do i = 1, size(uperp)
             ugiv = sqrt((uperp(i)**2 + upara(j)**2)*ratio**2)
             if (ugiv > u(nu)) cycle
             thgiv = atan2(uperp(i), upara(j))
             fcart(i, j, k) = at(f(:n, :, k))*ratio**3
             if (ugiv == 0) cycle
             fu = at(dfdu(:n, :, k))
             fth = at(dfdth(:n, :, k))
             if (i > 1) df_perp(i, j, k) = (cos(thgiv)/ugiv*fth + sin(thgiv)*fu)*ratio**4
             df_par(i, j, k) = (-sin(thgiv)/ugiv*fth + cos(thgiv)*fu)*ratio**4
          end do
       end do
    end do
    where (abs(fcart) < 1.0e-99) fcart = 0.0
    where (abs(df_perp) < 1.0e-99) df_perp = 0.0
    where (abs(df_par) < 1.0e-99) df_par = 0.0

    write(6, '(/a, i0, 2a)') ' CQL3D distribution of ion species ', isp, ' from ', trim(file)
    write(6, '(4(i6, a))') n_psi, ' flux surfaces,', nth, ' pitch angles,', nu, ' velocities'
    write(6, '(1p, 2(a, e12.4))') '   vc (m/s): ', vc_cql3d(1), ' in CQL3D, here ', vc
    write(6, '(a, 2f10.4)') '   largest mean energy across and along B (keV): ', maxval(wperp), maxval(wpar)
    density = [(cylinder(uperp, upara, fcart(:, :, k)), k = 1, n_psi)]
    write(6, '(a, 2f10.6/)') '   density on the grid of AORSA over that of CQL3D, from and to: ', &
         minval(density), maxval(density)
    call write_results
    call write_old

  contains

    ! Linear interpolation at ugiv, thgiv
    real function at(g)
      real, intent(in) :: g(:, :)                  ! theta, u
      real :: zeta, eta, a, b, c, d
      integer :: m, l, m1, l1
      call cell(ugiv, u, m, zeta)
      call cell(thgiv, theta(:n, k), l, eta)
      m1 = next(m, nu)
      l1 = next(l, n)
      a = g(l, m)
      b = g(l, m1) - g(l, m)
      c = g(l1, m) - g(l, m)
      d = g(l1, m1) + g(l, m) - g(l, m1) - g(l1, m)
      at = a + b*zeta + c*eta + d*zeta*eta
    end function at

    ! Names in aorsa2d.nc: cql1_ or cql2_
    subroutine write_results
      character(len=:), allocatable :: c
      c = 'cql'//achar(48 + isp)//'_'
      call put(c//'rho', rho(1:n_psi), c//'rho', 'rho of the flux surfaces of CQL3D', ' ')
      call put(c//'vc', vc_cql3d(1), ' ', 'velocity at u = 1 in CQL3D', 'm/s')
      call put(c//'u', u, c//'u', 'velocity over vc of this species in AORSA', ' ')
      call put(c//'ntheta', ntheta, c//'rho', 'number of pitch angles', ' ')
      call put(c//'theta', theta, c//'theta,'//c//'rho', 'pitch angle at the midplane, the first ntheta are used', &
           'rad')
      call put(c//'f', f_new, c//'theta,'//c//'u,'//c//'rho', 'distribution function, density 1', ' ')
      call put(c//'fcart', fcart, 'uperp,upara,'//c//'rho', 'distribution function on the grid of AORSA, density 1', &
           ' ')
      call put(c//'wperp', wperp, c//'rho', 'mean energy across B', 'keV')
      call put(c//'wpar', wpar, c//'rho', 'mean energy along B', 'keV')
    end subroutine write_results

    ! Text files for the plots
    subroutine write_old
      integer :: lun
      open(newunit=lun, file=merge('out237', 'out238', isp == 1), form='formatted')
      write(lun, '(10i10)') nu
      write(lun, '(10i10)') n_psi
      write(lun, '(1p, 6e12.4)') vc_cql3d(1)*100.
      call put_reals(lun, u)
      write(lun, '(10i10)') ntheta
      write(lun, '(1p, 6e12.4)') (theta(:ntheta(k), k), k = 1, n_psi)
      call put_reals(lun, [(f_new(:ntheta(k), :, k), k = 1, n_psi)])
      write(lun, '(10i10)') size(uperp)
      write(lun, '(10i10)') size(upara)
      write(lun, '(10i10)') n_psi
      call put_reals(lun, uperp)
      call put_reals(lun, upara)
      call put_reals(lun, fcart)
      write(lun, '(1p, 6e12.4)') wperp
      write(lun, '(1p, 6e12.4)') wpar
      close(lun)
      open(newunit=lun, file=merge('cql3d.out   ', 'cql3d_f2.out', isp == 1), form='formatted')
      write(lun, '(//i10///(1p, 6e18.10))') n_psi, rho(1:n_psi)
      close(lun)
    end subroutine write_old
  end subroutine cql3d_read

  ! Cell x(i) <= x0 < x(i+1) and the position in it. At the end of x: the last point, and the cell
  ! below it
  subroutine cell(x0, x, i, part)
    real, intent(in) :: x0, x(:)
    integer, intent(out) :: i
    real, intent(out) :: part
    integer :: k, m, n
    n = size(x)
    i = 1
    k = n
    do while (k - i > 1)
       m = (k + i)/2
       if (x(m) <= x0) then
          i = m
       else
          k = m
       end if
    end do
    if (x0 >= x(n)) i = n
    part = (x0 - x(i))/(x(next(i, n)) - x(i))
  end subroutine cell

  pure integer function next(i, n)
    integer, intent(in) :: i, n
    next = merge(i + 1, i - 1, i < n)
  end function next

  ! vc of AORSA for this species (m/s)
  real function new_vc(isp, xm, factor, vc_cql3d, wperp, wpar) result(vc)
    integer, intent(in) :: isp
    real, intent(in) :: xm, factor, vc_cql3d, wperp, wpar
    real :: energy, limit                          ! keV
    energy = (wperp + wpar)*factor
    if (isp == 1) then                             ! relativistic for species 1 only
       limit = xm*clight**2*(sqrt(vc_cql3d**2/clight**2 + 1) - 1)/e/1000.
    else
       limit = .5*xm*vc_cql3d**2/e/1000.
    end if
    vc = sqrt(2.0*energy*1000.*e/xm)
    if (factor == 0.0 .or. isp == 1 .and. energy == limit .or. isp /= 1 .and. energy > limit) vc = vc_cql3d
  end function new_vc

  ! f over velocity space, in spherical coordinates
  real function integral(u, theta, f) result(total)
    real, intent(in) :: u(:), theta(:), f(:, :)    ! f(theta, u)
    integer :: i, j
    total = 0.0
    do i = 1, size(u) - 1
       do j = 1, size(theta) - 1
          total = total + (u(i+1) - u(i))*(theta(j+1) - theta(j)) &
               *(u(i)**2*sin(theta(j))*f(j, i) + u(i+1)**2*sin(theta(j))*f(j, i+1) &
               + u(i)**2*sin(theta(j+1))*f(j+1, i) + u(i+1)**2*sin(theta(j+1))*f(j+1, i+1))/4.0
       end do
    end do
    total = total*2.0*pi
  end function integral

  ! and in cylindrical coordinates
  real function cylinder(x, y, f) result(total)
    real, intent(in) :: x(:), y(:), f(:, :)
    integer :: i, j
    total = 0.0
    do j = 1, size(y) - 1
       do i = 1, size(x) - 1
          total = total + (x(i+1) - x(i))*(y(j+1) - y(j)) &
               *(x(i)*(f(i, j) + f(i, j+1)) + x(i+1)*(f(i+1, j) + f(i+1, j+1)))/4.0
       end do
    end do
    total = total*2.0*pi
  end function cylinder

  ! --- file of CQL3D ---

  subroutine read_file(isp, file, u, theta, ntheta, rho, n_psi, f, wperp, wpar, vc)
    integer, intent(in) :: isp
    character(len=*), intent(in) :: file
    real, allocatable, intent(out) :: u(:), theta(:, :), f(:, :, :), wperp(:), wpar(:)
    integer, allocatable, intent(out) :: ntheta(:)
    real, intent(out) :: rho(:), vc(1)             ! vc in m/s
    integer, intent(out) :: n_psi
    integer :: ncid, nu, nth, status
    status = nf90_open(trim(file), nf90_nowrite, ncid)
    if (status /= nf90_noerr) call stop_reading(file, trim(nf90_strerror(status)))
    if (isp > length('gen_species_dim')) call stop_reading(file, 'it has no general species 2')
    nu = length('xdim')
    nth = length('ydim')
    n_psi = length('rdim')
    if (n_psi > size(rho)) call stop_reading(file, 'more flux surfaces than n_psi_dim in size_mod.f90')
    vc = get('vnorm', 1)*1.0e-02
    u = get('x', nu)
    theta = reshape(get('y', nth*n_psi), [nth, n_psi])
    ntheta = nint(get('iy_', n_psi))
    rho = 0.0
    rho(:n_psi) = get('rya', n_psi)
    f = reshape(get('f', nth*nu*n_psi), [nth, nu, n_psi])
    wperp = get('wperp', n_psi)
    wpar = get('wpar', n_psi)
    status = nf90_close(ncid)

  contains

    integer function length(name)
      character(len=*), intent(in) :: name
      integer :: id
      if (nf90_inq_dimid(ncid, name, id) /= nf90_noerr) call stop_reading(file, 'it has no dimension '//name)
      status = nf90_inquire_dimension(ncid, id, len=length)
    end function length

    ! Variable with n_values values: species isp at the last time step. Files with one general species do not have that dimension
    ! for most variables. f has only the last time step, or some of them
    function get(name, n_values) result(a)
      character(len=*), intent(in) :: name
      integer, intent(in) :: n_values
      real :: a(n_values)
      integer :: id, n, i, dims(nf90_max_var_dims), first(nf90_max_var_dims), count(nf90_max_var_dims)
      character(len=nf90_max_name) :: dim
      if (nf90_inq_varid(ncid, name, id) /= nf90_noerr) call stop_reading(file, 'it has no variable '//name)
      status = nf90_inquire_variable(ncid, id, ndims=n, dimids=dims)
      first = 1
      count = 1
      do i = 1, n
         status = nf90_inquire_dimension(ncid, dims(i), dim, count(i))
         select case (dim)
         case ('gen_species_dim')
            first(i) = isp
            count(i) = 1
         case ('tdim', 'tsavedim')
            first(i) = count(i)
            count(i) = 1
         end select
      end do
      if (product(count(:n)) /= n_values) call stop_reading(file, 'unexpected size of '//name)
      status = nf90_get_var(ncid, id, a, first(:n), count(:n))
      if (status /= nf90_noerr) call stop_reading(file, name//': '//trim(nf90_strerror(status)))
    end function get
  end subroutine read_file

  subroutine stop_reading(file, text)
    character(len=*), intent(in) :: file, text
    write(6, *) 'ERROR: CQL3D file ', trim(file), ': ', text
    error stop 'cql3d_input'
  end subroutine stop_reading

end module cql3d_input
