# Operator for tillage (mixing of the ploughed layer)

Ploughing homogenises the layer above `z_till` once a step. Each layer
takes the share `s_i` of its thickness that lies above `z_till` (0 to 1)
from the mean of the ploughed layer and keeps the rest:
`x_i' = (1 - s_i) x_i + s_i sum_j s_j x_j / sum_j s_j`. The columns of
the operator sum to one, so mass is conserved, and it is piecewise
linear in `z_till`. With `z_till = 0` it is the identity. See
`design/design.md`, section 6.5.

## Usage

``` r
pg_tillage_operator(z_till, grid)
```

## Arguments

- z_till:

  Tensor of length `B`: depth of the ploughed layer (m).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

## Value

A `[B, N, N]` tensor; apply with
[`pg_apply_transport()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_tillage_operator.html>

## Examples

``` r
g <- pg_grid(0.5, 0.05)
op <- pg_tillage_operator(torch::torch_tensor(0.2, dtype = torch::torch_float64()), g)
```
