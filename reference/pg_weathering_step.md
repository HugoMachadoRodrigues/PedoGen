# One time step of weathering

Primary minerals decay exactly over the step; a fraction `y` of the
weathered mass becomes clay and the rest leaves the column in solution.

## Usage

``` r
pg_weathering_step(P, Cl, rate, p, dt)
```

## Arguments

- P, Cl:

  Primary minerals and clay, `[B, N]` (kg m-3).

- rate:

  `[B, N]` rates from
  [`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md).

- p:

  A `pg_params` list.

- dt:

  Time step (yr).

## Value

A list with the new `P`, `Cl`, and `dissolved`, the mass lost in
solution during the step, and `weathered`, the mass of primary minerals
weathered, `[B, N]` (kg m-3).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_weathering_step.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
p <- pg_params()
s <- pg_initial_state(g, clay = 50, primary = 400)
rate <- pg_weathering_rate(p, pg_forcing(), g)
w <- pg_weathering_step(s$P, s$Cl, rate, p, dt = 1000)
w$Cl[1, 1:3]
#> torch_tensor
#>  55.8343
#>  55.2865
#>  54.7895
#> [ CPUDoubleType{3} ]
```
