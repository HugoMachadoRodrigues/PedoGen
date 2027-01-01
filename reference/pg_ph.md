# pH of simulated layers

pH (H2O) from base saturation with a Henderson-Hasselbalch-type
relation, `pH = ph50 + ph_slope * log10(BS / (1 - BS))`, with BS up to
99.5 % and pH limited to 3.5-7.5 (non-calcareous soils); with calcite
(`Cc`, process `"carbonates"`) it tends to `ph_cal`, with weight
`1 - exp(-Cc / 28)` (Cc in molc m-3; 28 is 0.1 % CaCO3); with
exchangeable sodium (process `"sodium"`) it then tends to `ph_na`, with
weight `ESP^8 / (ESP^8 + e_na^8)` (ESP, the sodium share of the CEC).
The parameter `ph_om` (default 0) times the organic share of the CEC is
added to `ph50`. Needs exchangeable bases (`"leaching"` or
`"biocycling"` in
[`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)).

## Usage

``` r
pg_ph(state, params = NULL)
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

A `[B, N]` tensor.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_ph.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
sim <- pg_simulate(pg_params(), g, years = 2e4, steps = 100, forcing = pg_forcing(perc = 0.6),
                   processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"))
round(as.numeric(pg_ph(sim)), 2)
#>  [1] 4.74 4.83 4.91 4.97 5.01 5.05 5.07 5.10 5.12 5.14
```
