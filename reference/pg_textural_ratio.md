# Textural gradient of simulated profiles

Ratio between the maximum clay content below the eluvial zone and the
mean clay content of the surface layer. Values above about 1.2-1.8
(depending on clay content and classification system) indicate a
textural B horizon (argic / B textural).

## Usage

``` r
pg_textural_ratio(x, grid = x$grid, surface = 0.2)
```

## Arguments

- x:

  A `pg_sim` object or a state list.

- grid:

  Grid, needed when `x` is a state list.

- surface:

  Thickness of the surface layer (m).

## Value

Tensor of length `B`, differentiable.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_textural_ratio.html>

## Examples

``` r
g <- pg_grid(1.5, 0.05)
sim <- pg_simulate(pg_params(B = 2), g, years = c(1e3, 1e5), steps = 100,
                   forcing = pg_forcing(perc = 0.5))
pg_textural_ratio(sim)
#> torch_tensor
#>   1.2323
#>  17.2486
#> [ CPUDoubleType{2} ]
```
