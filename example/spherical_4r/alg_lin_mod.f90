module alg_lin_mod
  use config_mod
  use dualzn_mod
  implicit none

  private

  public :: rot_mat_dzn, cross_dzn, vtangent_dzn, norm_dzn
  public :: normalize_dzn

  public :: real_rot_mat, real_cross, real_vtangent, real_norm
  public :: real_normalize

  public :: linspace

contains

  !Generate linearly spaced vector
  !a: initial point
  !b: final point
  !n: mumber of points
  function linspace(a, b, n) result(fr)
    implicit none
    real(8), intent(in) :: a, b
    integer, intent(in) :: n
    real(8), allocatable :: fr(:)
    real(8) :: dx
    integer :: k

    if (n <= 0) then
       allocate(fr(0))
       return
    end if

    allocate(fr(n))

    if (n == 1) then
       fr(1) = a
       return
    end if

    dx = (b - a) / real(n - 1, kind=8)

    do k = 1, n
       fr(k) = a + (k - 1) * dx
    end do
  end function linspace


  !active (dualzn) rotation matrix of angle th about the unit vector ejeu
  function rot_mat_dzn(th, eje) result(fr)
    type(dualzn), intent(in) :: th
    type(dualzn), intent(in), dimension(3) :: eje
    type(dualzn), dimension(3,3) :: fr
    type(dualzn), dimension(3) :: ejeu
    type(dualzn) :: n1, n2, n3

    !making 'eje' a unit vector
    ejeu = eje/sqrt(sum(eje*eje))

    n1 = ejeu(1); n2 = ejeu(2); n3 = ejeu(3)

    fr(1,:) = [1 + (n2**2 + n3**2)*(cos(th) - 1), n1*n2 - n1*n2*     &
         cos(th) - n3*sin(th), n1*n3 - n1*n3*cos(th) + n2*sin(th)]

    fr(2,:) = [n1*n2 - n1*n2*cos(th) + n3*sin(th), 1 + (n1**2 +      &
         n3**2)*(cos(th) - 1), n2*n3 - n2*n3*cos(th) - n1*sin(th)]

    fr(3,:) = [n1*n3 - n1*n3*cos(th) - n2*sin(th), n2*n3 - n2*n3*    &
         cos(th) + n1*sin(th), 1 + (n1**2 + n2**2)*(cos(th) - 1)]
  end function rot_mat_dzn

  !making a dual vector of norm 1
  function normalize_dzn(x) result(fr)
    type(dualzn), intent(in), dimension(:) :: x
    type(dualzn), dimension(size(x)) :: fr

    fr = x/norm_dzn(x)
  end function normalize_dzn

  !norm of a vector
  function norm_dzn(x) result(fr)
    type(dualzn), intent(in), dimension(:) :: x
    type(dualzn) :: fr

    fr = sqrt(sum(x*x))
  end function norm_dzn


  !----
  function vtangent_dzn(v,w) result(fr)
    type(dualzn), intent(in), dimension(:) :: v, w
    type(dualzn), dimension(size(v)) :: fr
    type(dualzn), dimension(size(v)) :: vu


    vu = normalize_dzn(v)
    fr = normalize_dzn(w - sum(w*vu)*vu)
  end function vtangent_dzn


  !cross product of two dual vectors
  function cross_dzn(x,y) result(f_r)
    type(dualzn), dimension(3), intent(in) :: x, y
    type(dualzn), dimension(3)             :: f_r

    f_r = [x(2)*y(3) - x(3)*y(2), x(3)*y(1) - x(1)*y(3), x(1)*y(2)-  &
         x(2)*y(1)]
  end function cross_dzn

  !active (real) rotation matrix of angle th about the unit vector ejeu
  function real_rot_mat(th,ejeu) result(f_rotar)
    real(prec), intent(in) :: th
    real(prec), intent(in), dimension(3) :: ejeu
    real(prec), dimension(3,3) :: f_rotar
    real(prec) :: n1, n2, n3

    n1 = ejeu(1); n2 = ejeu(2); n3 = ejeu(3)

    f_rotar(1,:) = [1 + (n2**2 + n3**2)*(cos(th) - 1 ), n1*n2 -        &
         n1*n2*cos(th) - n3*sin(th), n1*n3 - n1*n3*cos(th) + n2*sin(th)]

    f_rotar(2,:) = [n1*n2 - n1*n2*cos(th) + n3*sin(th), 1 + (n1**2 +   &
         n3**2)*(cos(th) - 1), n2*n3 - n2*n3*cos(th) - n1*sin(th)]

    f_rotar(3,:) = [n1*n3 - n1*n3*cos(th) - n2*sin(th), n2*n3 - n2*n3* &
         cos(th) + n1*sin(th), 1 + (n1**2 + n2**2)*(-1 + cos(th))]
  end function real_rot_mat

   !for making a unit real vector
  function real_normalize(x) result(f_uni)
    real(prec), intent(in), dimension(:) :: x
    real(prec), dimension(size(x)) :: f_uni

    f_uni = x/real_norm(x)
  end function real_normalize

  !norm of real vectors
  function real_norm(x) result(f_r)
    real(prec), intent(in), dimension(:) :: x
    real(prec) :: f_r

    f_r = sqrt(sum(x*x))
  end function real_norm

  !real unitary tangent vector in x1 to the spherical geodesic from x1
  !to x2. x1 and x2 must have the same magnitude
  function real_vtangent(x1,x2) result(f_vt)
    real(prec), intent(in), dimension(3) :: x1, x2
    real(prec), dimension(3) :: f_vt

    real(prec), dimension(3) :: x1u, P

    x1u = real_normalize(x1)
    !P = dot_product(x2,x1u)*x1u
    P = sum(x2*x1u)*x1u
    f_vt = real_normalize(x2 - P)
  end function real_vtangent

  !cross product of two real vectors
  function real_cross(x,y) result(f_r)
    real(prec), dimension(3), intent(in) :: x, y
    real(prec), dimension(3) :: f_r

    f_r = [x(2)*y(3) - x(3)*y(2), x(3)*y(1) - x(1)*y(3), x(1)*y(2)-  &
         x(2)*y(1)]
  end function real_cross
end module alg_lin_mod
