# Downward transport and sorption of dissolved organic carbon

Dissolved carbon produced in a layer (at its midpoint) moves down and is
sorbed as it goes: the share left after a distance `x` is
`exp(-x / lambda_doc)`. Element `[b, i, j]` is the share of what layer
`j` produces that is sorbed in layer `i` (`i >= j`), integrated exactly
over the layer; the last column of the result (`i = N + 1`) is the share
that passes the base of the column. Applied to a production in kg C m-3,
the first `N` rows give kg C m-3 sorbed, the last kg C m-2 lost, once
multiplied by `dz` (see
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

## Examples

``` r
g <- pg_grid(1, 0.1)
M <- pg_doc_operator(torch::torch_tensor(0.3, dtype = torch::torch_float64()), g)
#> Error in pg_doc_operator(torch::torch_tensor(0.3, dtype = torch::torch_float64()),     g): could not find function "pg_doc_operator"
# each source layer: sorbed below plus leached out sum to one
as.numeric(M[1, , 1]$sum())
#> Error: object 'M' not found
```
