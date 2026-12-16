# Vertical distribution of carbon input

Share of the total input received by each layer, per unit volume, for an
exponential root/litter profile with e-folding depth `lambda`,
integrated exactly over each layer and normalised over the column, so
that `sum(w) * dz = 1`.

## Usage

``` r
pg_carbon_input_profile(lambda, grid)
```

## Arguments

- lambda:

  Tensor of length `B` (m).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

## Value

A `[B, N]` tensor (m-1).

## Examples

``` r
g <- pg_grid(1, 0.05)
w <- pg_carbon_input_profile(torch::torch_tensor(0.15, dtype = torch::torch_float64()), g)
# the shares integrate to one over the column
sum(as.numeric(w)) * g$dz
#> [1] 1
```
