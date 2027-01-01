# Weathering rate of primary minerals in each layer

`kw(z, T) = kw * exp(-Ea / R * (1 / T - 1 / Tref)) * exp(-z / zw)`, with
`Tref = 10 degC`.

## Usage

``` r
pg_weathering_rate(p, forcing, grid)
```

## Arguments

- p:

  A `pg_params` list.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

## Value

A `[B, N]` tensor of rates (yr-1).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_weathering_rate.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
f <- pg_forcing(temp = c(5, 25), perc = 0.3, B = 2)
pg_weathering_rate(pg_params(B = 2), f, g)[, 1]
#> torch_tensor
#> 1e-05 *
#>  1.2032
#>  6.8576
#> [ CPUDoubleType{2} ]
```
