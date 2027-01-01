# Weights that average grid layers over observed horizons

Observed horizons have arbitrary limits; the model works on a fixed
grid. Each row of the returned matrix holds the share of a horizon that
falls in each layer, so `W %*% state` gives the horizon means of a
simulated variable. Because the operator is linear it is differentiable
and respects the measurement support of each horizon.

## Usage

``` r
pg_horizon_weights(grid, top, bottom)
```

## Arguments

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- top, bottom:

  Horizon limits (m), same length.

## Value

A `length(top)` x `grid$n` matrix whose rows sum to one (for horizons
inside the column).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_horizon_weights.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
pg_horizon_weights(g, top = c(0, 0.15), bottom = c(0.15, 0.6))
#>           [,1]      [,2]      [,3]      [,4]      [,5]      [,6] [,7] [,8] [,9]
#> [1,] 0.6666667 0.3333333 0.0000000 0.0000000 0.0000000 0.0000000    0    0    0
#> [2,] 0.0000000 0.1111111 0.2222222 0.2222222 0.2222222 0.2222222    0    0    0
#>      [,10]
#> [1,]     0
#> [2,]     0
```
