# One time step of clay illuviation

One time step of clay illuviation

## Usage

``` r
pg_illuviation_step(Cl, op, grid)
```

## Arguments

- Cl:

  Clay, `[B, N]` (kg m-3).

- op:

  Operators from
  [`pg_illuviation_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

## Value

A list with the new `Cl` and `leached`, the clay mass leaving the base
of the column during the step, length `B` (kg m-2).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_illuviation_step.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
op <- pg_illuviation_operator(pg_params(), pg_forcing(perc = 0.5), g, dt = 10)
s <- pg_initial_state(g, clay = 100)
for (i in 1:100) s$Cl <- pg_illuviation_step(s$Cl, op, g)$Cl
round(as.numeric(s$Cl), 1)
#>  [1]  67.8  76.5  83.8  89.7  94.4  98.0 100.7 102.7 104.0 104.9 105.4 105.6
#> [13] 105.6 105.5 105.3 105.0 104.7 104.3 103.9 103.6
```
