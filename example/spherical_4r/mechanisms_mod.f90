
module mechanisms_mod
  use, intrinsic :: ieee_arithmetic
  use config_mod
  use dualzn_mod
  use alg_lin_mod
  implicit none

  private

  public :: Var4RS, real_Var4RS, fOscillaBase, fCouplerBase

contains

  !base ortonormal derecha anclada al osciladoracoplador en un mecanismo
  !esferico 4R
  !q es el grado de libertad como vector: q = [th]
  !par=design_vect, el vector de dise~o del mecanismo
  !design_vect=[eta1,phi1,psi,alpha1,alpha2,alpha3,alpha4,beta,gamma]
  function fCouplerBase(q,par) result(fr)
    type(dualzn), intent(in), dimension(:) :: q
    real(prec), intent(in), dimension(:) :: par
    type(dualzn), allocatable, dimension(:,:) :: fr

    real(prec), dimension(3) :: x1, x4
    type(dualzn),dimension(3) :: r2, r3, rg, T23, T43
    type(dualzn),dimension(3) :: e1, e2, e3
    type(dualzn) :: th4
    integer :: order

    order = q(1)%ord
    !th = q(1)
    call Var4RS(q(1),par,x1,r2,r3,rg,x4,T23,T43,th4)

    e3 = normalize_dzn(r2)
    e1 = T23
    e2 = cross_dzn(e3,e1)
    allocate(fr(3,3))
    fr(1,:) = e1
    fr(2,:) = e2
    fr(3,:) = e3
  end function fCouplerBase

  !base ortonormal derecha anclada al oscilador en un mecanismo
  !esferico 4R
  !q es el grado de libertad como vector: q = [th]
  !par=design_vect, el vector de dise~o del mecanismo
  !design_vect=[eta1,phi1,psi,alpha1,alpha2,alpha3,alpha4,beta,gamma]
  function fOscillaBase(q,par) result(fr)
    type(dualzn), intent(in), dimension(:) :: q
    real(prec), intent(in), dimension(:) :: par
    type(dualzn), allocatable, dimension(:,:) :: fr

    real(prec), dimension(3) :: x1, x4
    type(dualzn),dimension(3) :: r2, r3, rg, T23, T43, x4d
    type(dualzn),dimension(3) :: e1, e2, e3
    type(dualzn) :: th4
    integer :: order

    order = q(1)%ord
    call Var4RS(q(1),par,x1,r2,r3,rg,x4,T23,T43,th4)

    e1 = T43
    x4d = xto_dzn(x4,order)
    e3 = normalize_dzn(x4d)
    e2 = cross_dzn(e3,e1)
    allocate(fr(3,3))
    fr(1,:) = e1
    fr(2,:) = e2
    fr(3,:) = e3
  end function fOscillaBase


  !Var4RS is a subroutine for computing some important quantities of
  !the spherical 4R mechanism
  !th: input angle
  !design_vect: design variable vector (excluding th)
  !rg: coupler point curve of the spherical 4R mechanism
  !r2, r3, x1, x4, T1, th4, are defined in the paper
  !design_vect=[eta1,phi1,psi,alpha1,alpha2,alpha3,alpha4,beta,gamma]
  subroutine Var4RS(th,design_vect,x1,r2,r3,rg,x4,T23,T43,th4)
    type(dualzn), intent(in) :: th
    real(prec), intent(in), dimension(9) :: design_vect
    type(dualzn), dimension(3), intent(out) :: rg,r2,r3,T23,T43
    real(prec), dimension(3), intent(out) :: x1, x4
    type(dualzn), intent(out) :: th4

    real(prec), parameter :: zero = 0.0_prec
    real(prec), parameter :: one = 1.0_prec
    real(prec), parameter :: eps = epsilon(one)*10.0_prec
    real(prec), parameter :: pi = 2.0_prec*asin(one)
    real(prec), parameter, dimension(3) :: e3 =  [zero, zero, one]
    type(dualzn), dimension(3) :: x1_d, x1r2_d, x4r3_d, n23,  x4_d
    type(dualzn), dimension(3) :: rcp_b, rcp_bg
    type(dualzn) :: beta_d, gamma_d, pix_d
    real(prec), dimension(3) :: T14, n14, x1p, x1aux, T1
    real(prec) :: eta1, phi1, psi, alpha1, alpha2, alpha3, alpha4
    real(prec) :: beta, gamma
    real(prec) :: eta_aux
    type(dualzn) :: A, B, C
    real(prec) :: disc, NaN
    logical :: logicval
    real(prec),dimension(3) :: NaNvec
    integer :: order
    real(prec), dimension(3) :: rvecx
    type(dualzn), dimension(3) :: dvecx

    NaN = ieee_value(zero, ieee_quiet_nan)
    order = th%ord

    eta1   = design_vect(1)
    phi1   = design_vect(2)
    psi    = design_vect(3)
    alpha1 = design_vect(4)
    alpha2 = design_vect(5)
    alpha3 = design_vect(6)
    alpha4 = design_vect(7)
    beta   = design_vect(8)
    gamma  = design_vect(9)

    if(eta1 == zero) then
       eta_aux = eps
    elseif(eta1 == pi) then
       eta_aux = pi - eps
    else
       eta_aux = eta1
    end if

    A = sin(alpha2)*sin(alpha4)*sin(th)
    B = cos(alpha2)*sin(alpha4)*sin(alpha1) - sin(alpha2)*sin(alpha4)* &
         cos(alpha1)*cos(th)

    C = cos(alpha2)*cos(alpha4)*cos(alpha1) + sin(alpha2)*cos(alpha4)* &
         sin(alpha1)*cos(th) - cos(alpha3)

    th4 = 2.0_prec*atan((-A - sqrt(A**2 + B**2 - C**2))/(C - B))
    x1  = [cos(phi1)*sin(eta_aux), sin(phi1)*sin(eta_aux), cos(eta_aux)]

    x1p = [x1(1), x1(2), zero]
    x1aux = matmul(real_rot_mat(Pi/10.0_prec,e3),x1p) !arbitrary pi/10
    T1 = real_vtangent(x1p,x1aux) !is a unit vector

    T14 = matmul(real_rot_mat(psi,x1),T1)
    n14 = real_normalize(real_cross(x1,T14))
    x4  = matmul(real_rot_mat(alpha1,n14),x1)

    x1_d = xto_dzn(x1,order)
    x4_d = xto_dzn(x4,order)

    x1r2_d = xto_dzn(matmul(real_rot_mat(alpha2, n14),x1),order)

    r2 = matmul(rot_mat_dzn(th, x1_d), x1r2_d)

    rvecx = -n14
    x4r3_d  = xto_dzn(matmul(real_rot_mat(alpha4, rvecx),x4),order)

    dvecx = -x4_d
    r3  = matmul(rot_mat_dzn(th4, dvecx), x4r3_d)
    n23 = normalize_dzn(cross_dzn(r2, r3))

    beta_d = xto_dzn(beta,order)
    rcp_b = matmul(rot_mat_dzn(beta_d, n23),r2)
    gamma_d = xto_dzn(gamma,order)
    rcp_bg = matmul(rot_mat_dzn(beta_d + gamma_d, n23), r2)
    pix_d = xto_dzn(pi/2.0_prec,order)
    disc = real(A%f(0)**2 + B%f(0)**2 - C%f(0)**2, kind=prec)


    if(disc < zero) then
       logicval = .FALSE.
    else
       logicval = abs(acos(sum(r2%f(0)*r3%f(0))) - alpha3) <= eps
    end if

    if(logicval) then
       rg = matmul(rot_mat_dzn(pix_d, rcp_b),rcp_bg)
    else
       NaNvec = NaN
       rg = xto_dzn(NaNvec,order)
    end if

    T23 = vtangent_dzn(r2, r3)
    T43 = vtangent_dzn(x4_d, r3)
  end subroutine Var4RS


  !real_Var4RS, subroutine for computing some important quantities of
  !the spherical 4R mechanism
  !th: input angle
  !design_vect: design variable vector (excluding th)
  !rg: coupler point curve of the spherical 4R mechanism
  !r2, r3, x1, x4, T1, th4, are defined in the paper
  !design_vect=[eta1,phi1,psi,alpha1,alpha2,alpha3,alpha4,beta,gamma]
  subroutine real_Var4RS(th,design_vect,x1,r2,r3,rg,x4,T23,T43,th4)
    real(prec), intent(in) :: th
    real(prec), intent(in), dimension(9) :: design_vect
    real(prec), dimension(3), intent(out) :: x1,x4,rg,r2,r3,T23,T43
    real(prec), intent(out) :: th4

    real(prec), parameter :: zero = 0.0_prec, one = 1.0_prec
    real(prec), parameter :: eps = epsilon(one)*10.0_prec
    real(prec), parameter :: pi = 2.0_prec*asin(one), pix = pi/2.0_prec
    real(prec), parameter, dimension(3) :: e3 = [zero, zero, one]

    real(prec), dimension(3) :: x1r2, x4r3, n23, rcp_b, rcp_bg
    real(prec), dimension(3) :: T14, n14, x1p, x1aux, T1, rvecx
    real(prec) :: eta1, phi1, psi, alpha1, alpha2, alpha3, alpha4
    real(prec) :: beta, gamma
    real(prec) :: eta_aux, A, B, C, disc, NaN
    logical :: logicval


    NaN = ieee_value(zero, ieee_quiet_nan)

    eta1   = design_vect(1)
    phi1   = design_vect(2)
    psi    = design_vect(3)
    alpha1 = design_vect(4)
    alpha2 = design_vect(5)
    alpha3 = design_vect(6)
    alpha4 = design_vect(7)
    beta   = design_vect(8)
    gamma  = design_vect(9)

    if(eta1 == zero) then
       eta_aux = eps
    elseif(eta1 == pi) then
       eta_aux = pi - eps
    else
       eta_aux = eta1
    end if

    A = sin(alpha2)*sin(alpha4)*sin(th)
    B = cos(alpha2)*sin(alpha4)*sin(alpha1) - sin(alpha2)*sin(alpha4)* &
         cos(alpha1)*cos(th)

    C = cos(alpha2)*cos(alpha4)*cos(alpha1) + sin(alpha2)*cos(alpha4)* &
         sin(alpha1)*cos(th) - cos(alpha3)

    th4 = 2.0_prec*atan((-A - sqrt(A**2 + B**2 - C**2))/(C - B))
    x1  = [cos(phi1)*sin(eta_aux), sin(phi1)*sin(eta_aux), cos(eta_aux)]

    x1p = [x1(1), x1(2), zero]
    x1aux = matmul(real_rot_mat(Pi/10.0_prec,e3),x1p) !arbitrary pi/10
    T1 = real_vtangent(x1p,x1aux) !is a unit vector

    T14 = matmul(real_rot_mat(psi,x1),T1)
    n14 = real_normalize(real_cross(x1,T14))
    x4  = matmul(real_rot_mat(alpha1,n14),x1)

    x1r2 = matmul(real_rot_mat(alpha2, n14),x1)

    r2 = matmul(real_rot_mat(th, x1), x1r2)

    rvecx = -n14
    x4r3 = matmul(real_rot_mat(alpha4, rvecx),x4)

    rvecx = -x4
    r3  = matmul(real_rot_mat(th4, rvecx), x4r3)
    n23 = real_normalize(real_cross(r2, r3))

    rcp_b = matmul(real_rot_mat(beta, n23),r2)
    rcp_bg = matmul(real_rot_mat(beta + gamma, n23), r2)
    disc = A**2 + B**2 - C**2


    if(disc < zero) then
       logicval = .FALSE.
    else
       logicval = abs(acos(sum(r2*r3)) - alpha3) <= eps
    end if

    if(logicval) then
       rg = matmul(real_rot_mat(pix, rcp_b),rcp_bg)
    else
       rg = NaN
    end if

    T23 = real_vtangent(r2, r3)
    T43 = real_vtangent(x4, r3)
  end subroutine real_Var4RS
end module mechanisms_mod
