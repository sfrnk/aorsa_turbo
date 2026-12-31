!> Rotation matrix from the lab frame (x, y, phi) to (alpha, beta, b), where b is parallel to B.
!! The rows of u are the unit vectors alpha, beta and b.
module rotation_mod
  implicit none
  private
  public :: rotation, rotation_derivatives

contains

  !> The matrix for the unit vector b
  function rotation(b) result(u)
    real, intent(in) :: b(3)
    real :: u(3, 3), s

    s = sqrt(1.0 - b(1)**2)
    u(1, :) = [s, -b(1)*b(2)/s, -b(1)*b(3)/s]
    u(2, :) = [0.0, b(3)/s, -b(2)/s]
    u(3, :) = b
  end function rotation

  !> Its derivatives from the field and its derivatives. The last index is x, y, xx, yy, xy
  function rotation_derivatives(field, dfield) result(du)
    real, intent(in) :: field(3), dfield(3, 5)
    real :: du(3, 3, 5)
    real :: b(3), db(3, 5), bmod, dbmod(5), s, ds(5), u(3, 3)
    ! second derivative k is that in directions d1(k) and d2(k)
    integer, parameter :: d1(3:5) = [1, 2, 1], d2(3:5) = [1, 2, 2]
    integer :: k, m, n

    bmod = sqrt(sum(field**2))
    b = field/bmod
    u = rotation(b)
    s = u(1, 1)
    do k = 1, 2
       dbmod(k) = sum(b*dfield(:, k))
       db(:, k) = b*(dfield(:, k)/field - dbmod(k)/bmod)
       ds(k) = -b(1)/s*db(1, k)
    end do
    do k = 3, 5
       m = d1(k); n = d2(k)
       dbmod(k) = sum(db(:, n)*dfield(:, m)) + sum(b*dfield(:, k))
       db(:, k) = db(:, m)*db(:, n)/b + b*(-dfield(:, m)*dfield(:, n)/field**2 + dfield(:, k)/field &
            + dbmod(m)*dbmod(n)/bmod**2 - dbmod(k)/bmod)
       ds(k) = ds(m)*(db(1, n)/b(1) - ds(n)/s) - b(1)/s*db(1, k)
    end do

    du(1, 1, :) = ds
    du(1, 2, :) = of_product(u(1, 2), [1, 2])
    du(1, 3, :) = of_product(u(1, 3), [1, 3])
    du(2, 1, :) = 0.0
    du(2, 2, :) = of_product(u(2, 2), [3])
    du(2, 3, :) = of_product(u(2, 3), [2])
    du(3, :, :) = db

  contains

    !> Derivatives of an element that is the product of the components c of b, divided by s
    function of_product(e, c) result(de)
      real, intent(in) :: e
      integer, intent(in) :: c(:)
      real :: de(5)

      do k = 1, 2
         de(k) = e*(sum(db(c, k)/b(c)) - ds(k)/s)
      end do
      do k = 3, 5
         m = d1(k); n = d2(k)
         de(k) = de(m)*de(n)/e + e*(sum(db(c, k)/b(c)) - ds(k)/s) &
              - e*(sum(db(c, m)*db(c, n)/b(c)**2) - ds(m)*ds(n)/s**2)
      end do
    end function of_product
  end function rotation_derivatives
end module rotation_mod
