# Carbon stock of simulated profiles

Carbon stock of simulated profiles

## Usage

``` r
pg_stock(x, grid = x$grid)
```

## Arguments

- x:

  A `pg_sim` object or a state list.

- grid:

  Grid, needed when `x` is a state list.

## Value

Tensor of length `B`: total SOC stock (kg C m-2).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_stock.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
sim <- pg_simulate(pg_params(B = 2), g, years = c(100, 1e4), steps = 50)
pg_stock(sim)
#> torch_tensor
#>   4.2480
#>  11.8500
#> [ CPUDoubleType{2} ]
```
