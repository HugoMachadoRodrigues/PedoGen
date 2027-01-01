# Surface erosion operator

Erosion lowers the soil surface at `e_rate` (m yr-1): on the fixed grid,
measured from the surface, the column moves up by `e_rate dt` in a step,
the top of the surface layer leaves and parent material enters at the
base. Each layer takes the share `f = e_rate dt / dz` of the layer below
(upwind, conservative): `x_i' = (1 - f) x_i + f x_{i+1}`, with the
parent material below the last layer; sub-steps keep `f` at most 1/2.
See `design/design.md`, section 6.5.

## Usage

``` r
pg_erosion_operator(e_rate, grid, dt)

pg_erosion_apply(op, x, parent)
```

## Arguments

- e_rate:

  Tensor of length `B`: erosion rate (m yr-1).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- dt:

  Step (yr), a number or a `[B, 1]` tensor.

- op:

  A `pg_erosion_operator()`.

- x:

  `[B, N]` tensor of a state variable (per m3).

- parent:

  Tensor of length `B`: its value in the parent material.

## Value

A list for `pg_erosion_apply()`.

A list: the new `x` and `eroded`, the amount that left the surface (per
m2).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_erosion_operator.html>

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_erosion_apply.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
e <- torch::torch_tensor(1e-3, dtype = torch::torch_float64())
op <- pg_erosion_operator(e, g, dt = 10)
x <- torch::torch_tensor(matrix(seq(20, 1), 1), dtype = torch::torch_float64())
pg_erosion_apply(op, x, parent = torch::torch_zeros(1, dtype = torch::torch_float64()))$x
#> torch_tensor
#> Columns 1 to 8 19.8000  18.8000  17.8000  16.8000  15.8000  14.8000  13.8000  12.8000
#> 
#> Columns 9 to 16 11.8000  10.8000   9.8000   8.8000   7.8000   6.8000   5.8000   4.8000
#> 
#> Columns 17 to 20  3.8000   2.8000   1.8000   0.8000
#> [ CPUDoubleType{1,20} ]
```
