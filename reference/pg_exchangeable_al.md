# Exchangeable aluminium of simulated layers

The exchangeable acidity (CEC minus exchangeable bases) is shared
between aluminium and hydrogen; the aluminium fraction rises from 0 to 1
as the pH
([`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md))
falls below `ph_al`: `Al = (CEC - Bx) / (1 + exp((pH - ph_al) / 0.25))`.

## Usage

``` r
pg_exchangeable_al(state, params = NULL)
```

## Arguments

- state:

  A state list (`Cf`, `Cs`, `Cl`, `[B, N]` tensors) or a `pg_sim` object
  (its final state).

- params:

  A
  [`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
  list; taken from the simulation when `state` is a `pg_sim`.

## Value

A `[B, N]` tensor, molc m-3.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_exchangeable_al.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
sim <- pg_simulate(pg_params(), g, years = 1e5, steps = 100, forcing = pg_forcing(perc = 0.8),
                   processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"))
round(as.numeric(pg_exchangeable_al(sim)), 1)
#>  [1] 131.0  97.2  58.9  32.3  20.2  18.0  22.4  32.9  49.7  68.6
```
