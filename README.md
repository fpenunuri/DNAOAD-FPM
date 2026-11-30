# DNAOAD-FPM

DNAOAD-FPM implements complex dual numbers in modern Fortran for automatic differentiation through a user-selected order. A numerical routine can return a dual number and pass it to the next routine, carrying the value and its derivatives through the calculation.

## Build and run

From the project root, use the [Fortran Package Manager (fpm)](https://fpm.fortran-lang.org/) and a Fortran compiler. For example, run the included order-five calculation with either compiler:

```bash
FPM_FC=gfortran fpm run ex1
FPM_FC=ifx fpm run ex1
```

The default build uses complex components of kind `real64` and supports orders 0 through 5. Select a larger capacity at compile time for the order-ten example:

```bash
FPM_FC=gfortran fpm run --flag "-DMAX_ORDER_DUALZN=10" ex2
```

To select higher precision on a compiler supporting `real128`, add `-DUSE_REAL128` to the same flag string. The third example uses directional derivatives, gradients, Jacobians and Hessians:

```bash
FPM_FC=gfortran fpm run ex3
```

## Differentiate an expression

Seed the independent variable with first derivative one. Ordinary derivatives of all active orders are available from a single evaluation:

```fortran
program composition
  use config_mod, only: prec
  use dualzn_mod, only: dualzn, initialize_dualzn, sin, exp
  implicit none
  type(dualzn) :: x, y
  integer :: k

  call initialize_dualzn(x, 4)
  x%f(0) = 0.5_prec
  x%f(1) = 1.0_prec
  y = exp(sin(x))
  do k = 0, y%ord
     print *, k, y%f(k)
  end do
end program composition
```

Here `y%f(0)` is the function value and `y%f(k)` is its ordinary derivative of order `k` at 0.5. Divide by `k!` when constructing a Taylor polynomial.

## Documentation and paper

- [Module and interface reference](docs/README.md)
- [Runnable Fortran examples](app/)
- [Preprint on arXiv](https://doi.org/10.48550/arXiv.2501.04159)
- [Standalone DNAOAD repository](https://github.com/fpenunuri/DNAOAD)
