# Base saturation of simulated layers

Exchangeable base cations (`Bx`, simulated with the `"leaching"`
process) over the cation exchange capacity
([`pg_cec()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)).

## Usage

``` r
pg_base_saturation(state, params = NULL)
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

A `[B, N]` tensor, fraction between 0 and 1.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_base_saturation.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
sim <- pg_simulate(pg_params(), g, years = 2e4, steps = 100, forcing = pg_forcing(perc = 0.6),
                   processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"))
round(as.numeric(pg_base_saturation(sim)), 2)
#>  [1] 0.02 0.03 0.05 0.06 0.08 0.09 0.10 0.11 0.12 0.13
```
