# Depth of the decalcification front

Depth (cm) of the top of the first layer whose calcite (with any sodium
salts) reaches `threshold` % CaCO3 of the fine earth, the content at
which a soil effervesces; `NA` where no layer does.

## Usage

``` r
pg_calcite_front(sim, threshold = 0.5, time = nrow(sim$times), rho = 1400)
```

## Arguments

- sim:

  A `pg_sim` object with calcite.

- threshold:

  CaCO3 (%).

- time:

  Recorded time (row of `sim$times`).

- rho:

  Fine-earth density (kg m-3).

## Value

A numeric vector, one depth per profile (cm).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_calcite_front.html>

## Examples

``` r
g <- pg_grid(2, 0.1)
sim <- pg_simulate(pg_params(), g, years = 2000, steps = 20,
                   forcing = pg_forcing(temp = 10, perc = 0.3, prec = 0.8),
                   state = pg_initial_state(g, calcite = 1400),
                   processes = c("carbon", "leaching", "carbonates", "decalcification"))
pg_calcite_front(sim) # cm
#> [1] 110
```
