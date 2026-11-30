program spherical_4r
  use, intrinsic :: iso_fortran_env, only: error_unit
  use config_mod, only: prec, max_order_dualzn
  use dualzn_mod, only: dualzn, initialize_dualzn, sum, operator(+), operator(*)
  use mechanisms_mod, only: fCouplerBase
  implicit none

  integer, parameter :: order = 8
  real(prec), parameter :: pi = acos(-1.0_prec)
  real(prec), parameter :: eta1 = pi/2, phi1 = 0, psi = 0
  real(prec), parameter :: alpha1 = pi/2, alpha2 = pi/6, alpha3 = pi/2, alpha4 = pi/2
  real(prec), parameter :: beta = 0, gamma = 0
  real(prec), parameter :: design(9) = [eta1, phi1, psi, alpha1, alpha2, alpha3, alpha4, beta, gamma]
  type(dualzn) :: theta(1), e(3,3), edot(3,3), omega(3)
  type(dualzn), allocatable :: base(:,:)
  integer :: axis, component, n

  if (max_order_dualzn < order) then
    write(error_unit, '(a)') 'spherical_4r requires a compiled capacity of at least 8. Run:'
    write(error_unit, '(a)') '  fpm run --example spherical_4r --flag "-DMAX_ORDER_DUALZN=8"'
    stop 1
  end if

  ! Theta(t) at the evaluation point, with constant speed of 1 rad/s.
  call initialize_dualzn(theta, order)
  theta(1)%f(0) = 3*pi/4
  theta(1)%f(1) = 1.0_prec
  base = fCouplerBase(theta, design)

  ! The geometry returns basis vectors by row. Store them as columns.
  ! Differentiation shifts the ordinary derivatives by one component.
  call initialize_dualzn(e, order-1)
  call initialize_dualzn(edot, order-1)
  do axis = 1, 3
    do component = 1, 3
      e(component,axis)%f(0:order-1) = base(axis,component)%f(0:order-1)
      edot(component,axis)%f(0:order-1) = base(axis,component)%f(1:order)
    end do
  end do

  ! Angular velocity in the fixed frame from the moving orthonormal basis.
  omega = sum(edot(:,2)*e(:,3))*e(:,1) + sum(edot(:,3)*e(:,1))*e(:,2) &
        + sum(edot(:,1)*e(:,2))*e(:,3)

  ! K_n is the (n-1)th time derivative of omega.
  print '(a)', 'n K_x K_y K_z'
  do n = 1, order
    print '(i1,3(1x,es25.17e3))', n, real(omega%f(n-1), prec)
  end do
end program spherical_4r
