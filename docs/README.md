# DNAOAD-FPM module reference

For build commands and a complete first example, see the [project README](../README.md).

## Precision and capacity

[`config_mod`](../src/config_mod.F90) exports two integer parameters. `prec` selects the real kind of each part of a complex component (default `real64`, or `real128` with `-DUSE_REAL128`). `max_order_dualzn` gives the compiled capacity (default 5, configurable with `-DMAX_ORDER_DUALZN=N`). Recompile the library and its client with consistent settings when changing either parameter.

## Dual numbers

[`dualzn_mod`](../src/dualzn_mod.f90) exports the type `dualzn`. For an object `x`, `x%ord` is the active order and `x%f(0:x%ord)` holds its active complex components. Seed a variable at `x0` by initializing the desired order, setting component zero to `x0` and, for orders of at least one, setting component one to unity. With this seed the output components are ordinary derivatives with respect to that variable. Use equal active orders when combining dual operands.

| Call | Meaning |
|---|---|
| `call initialize_dualzn(x,n)` | Set the active order and zero components 0 through n. Requires an order from zero through the compiled capacity. Read only active components. |
| `f_part(x,k)` | Read active component k with index checking. |
| `call f_set_part(x,y,k)` | Set active component k to a value y of type `complex(prec)`, with index checking. |
| `xto_dzn(x,n)` | Convert a supported numeric value to a constant dual of order n. For a dual input, copy the common active components and zero any added orders. |
| `xto_complex(x)` | Convert a supported integer, real or complex value to `complex(prec)`. To extract the value of a dual, use `f_part(x,0)`. |

These procedures are elemental and can also be used on arrays. Assignment between objects of type `dualzn` uses ordinary Fortran assignment. To initialize a constant dual from a scalar, specify its order explicitly, for example `x = xto_dzn(2.0_prec, 4)`.

### Arithmetic and elementary functions

- Arithmetic operators: unary and binary `+` and `-`, multiplication, division and exponentiation.
- Equality operators: `==` and `/=` for two dual operands. Equality compares the active orders and all active components exactly.
- Trigonometric and hyperbolic functions: `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`.
- Other functions: `exp`, `log`, `sqrt`, `conjg`, `inv`, `absx`. For a dual input, `inv` computes the reciprocal and `absx` multiplies every active component by the branch factor `z/sqrt(z*z)`, where `z` is the value component. This expression requires a nonzero denominator.

Use the overloaded functions directly in expressions such as `exp(sin(x))`. Internally, functions using generic composition obtain the derivatives of the outer function and combine them with the inner derivatives using one shared table of partial Bell polynomials per composition. The helper `compose_dual` is private.

### Array operations

- `sum` and `product`: reduce a rank-one or rank-two dual array to a scalar, or reduce a rank-two dual array along one dimension.
- `matmul`: supports matrix–matrix products involving dual matrices. Matrix–vector and vector–matrix overloads accept a rank-two dual matrix and a conformable vector. See the interfaces in the module for the supported operand kinds.

## Differential operators

[`diff_mod`](../src/diff_mod.f90) provides the following public calls. In the table, q is a point, u and v are directions (all rank-one arrays of `complex(prec)`), and n is the number of outputs of a vector-valued function.

| Call | Result |
|---|---|
| `d1fscalar(f,v,q)` | First directional derivative of a scalar function along v. |
| `d2fscalar(f,v,q)` | Second directional derivative along v. |
| `d2fscalar(f,u,v,q)` | Mixed second directional derivative along u and v. |
| `d1fvector(f,v,q,n)` | Jacobian–vector product with n components. |
| `gradient(f,q)` | Gradient of a scalar function, with one entry per input. |
| `Hessian(f,q)` | Hessian of a scalar function. |
| `Jacobian(f,q,n)` | Jacobian of a vector function, with n rows and one column per input. |

Supply a function accepting an assumed-shape rank-one `type(dualzn), intent(in)` argument. A scalar callback returns one `dualzn`; a vector callback returns an allocatable rank-one array of `dualzn`. First-order operators require a compiled capacity of at least one and second-order operators require at least two. [Example 3](../app/ex3.f90) shows calls using the example callbacks in [test_functions_mod](../src/test_functions_mod.f90).
