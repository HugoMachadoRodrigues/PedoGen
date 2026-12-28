# Mineral mass of simulated profiles

Mineral mass of simulated profiles

## Usage

``` r
pg_mineral_mass(x, grid = x$grid)
```

## Arguments

- x:

  A `pg_sim` object or a state list.

- grid:

  Grid, needed when `x` is a state list.

## Value

Tensor of length `B`: primary minerals (with the slow ones) plus clay
(kg m-2).

## Examples

``` r
g <- pg_grid(1, 0.05)
sim <- pg_simulate(pg_params(), g, years = 1e4, dt = 100)
# mineral mass lost by weathering (kg m-2)
pg_mineral_mass(pg_initial_state(g), g) - pg_mineral_mass(sim)
#> torch_tensor
#>  35.8225
#> [ CPUDoubleType{1} ]
```
