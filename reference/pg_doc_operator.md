# Downward transport and sorption of dissolved organic carbon

Dissolved carbon produced in a layer (at its midpoint) moves down and is
sorbed as it goes: the share left after a distance `x` is
`exp(-x / lambda_doc)`. Element `[b, i, j]` is the share of what layer
`j` produces that is sorbed in layer `i` (`i >= j`), integrated exactly
over the layer; the last row (`i = N + 1`) is the share that passes the
base of the column, times `dz`. Applied to a production in kg C m-3, the
first `N` rows give kg C m-3 sorbed and the last kg C m-2 lost (see
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)).

## Usage

``` r
pg_doc_operator(lambda_doc, grid)
```

## Arguments

- lambda_doc:

  Tensor of length `B` (m).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

## Value

A `[B, N + 1, N]` tensor.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_doc_operator.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
M <- pg_doc_operator(torch::torch_tensor(0.3, dtype = torch::torch_float64()), g)
# each source layer: sorbed below plus leached out sum to one
as.numeric(M[1, 1:10, 1]$sum() + M[1, 11, 1] / 0.1)
#> [1] 1
```
