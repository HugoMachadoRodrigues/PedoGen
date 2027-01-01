# Implicit operator for vertical diffusion (bioturbation)

Builds the backward-Euler operator for `dC/dt = d/dz (D(z) dC/dz)` with
`D(z) = D0 exp(-z / zb)` and zero flux at the surface and the base of
the column. The finite-volume operator `L` is symmetric with columns
summing to zero, so `A = I - dt L` conserves mass exactly and is stable
for any `dt`. The inverse is formed once per simulation because `D` does
not change in time.

## Usage

``` r
pg_diffusion_operator(D0, zb, grid, dt)
```

## Arguments

- D0, zb:

  Tensors of length `B` (m2 yr-1, m).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- dt:

  Time step (yr).

## Value

A `[B, N, N]` tensor `A^-1`; apply with
[`pg_apply_transport()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_diffusion_operator.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
op <- pg_diffusion_operator(torch::torch_tensor(1e-3, dtype = torch::torch_float64()),
                            torch::torch_tensor(0.3, dtype = torch::torch_float64()), g, dt = 100)
x <- torch::torch_zeros(1, g$n, dtype = torch::torch_float64())
x[1, 1] <- 1
y <- pg_apply_transport(op, x)
# mass is conserved
c(before = as.numeric(x$sum()), after = as.numeric(y$sum()))
#> before  after 
#>      1      1 
```
