# Radiocarbon of the soil carbon

Delta-14C (per mil) of the organic carbon of each layer, from the
radiocarbon the `"radiocarbon"` process of
[`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)
follows in each pool: `1000 (R / C - 1)`, with `R` the sum over the
pools of carbon times fraction modern. The pools start at the fraction
modern 1 (the standard) and take the atmosphere of their time: 1 before
1850, then the record of
[`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)
up to the year of sampling (`pg_forcing(year = )`), when one is given.
Radioactive decay (mean life 8267 yr) ages the carbon that stays: -100
per mil is about 870 years, -500 per mil 5700. Old carbon at depth, the
slow and the deep pools and the carbon inherited from the parent
material (fraction modern `f14_inh` when deposited), gives the negative
values of subsoils; the bomb carbon of the last decades, the positive
values of the topsoil.

## Usage

``` r
pg_radiocarbon(x)
```

## Arguments

- x:

  A `pg_sim` (run with `"radiocarbon"`) or a state list with `Rf` and
  `Rs`.

## Value

A `[B, N]` tensor of Delta-14C (per mil); `NA` where there is no carbon.

## Examples

``` r
g <- pg_grid(1, 0.1)
p <- pg_params(f_doc = 0.04, k_doc = 0.002)
#> Error: Unknown parameter(s): f_doc, k_doc
sim <- pg_simulate(p, g, years = 1e4, steps = 50, forcing = pg_forcing(year = 2000),
                   processes = c("carbon", "bioturbation", "radiocarbon"))
#> Error: `processes` must be among carbon, weathering, iron_oxides, kaolinisation, gibbsite, illuviation, biocycling, leaching, carbonates, sodium, bioturbation, tillage, erosion, colour, redox, decalcification, catena.
round(as.numeric(pg_radiocarbon(sim)))
#> Error in pg_radiocarbon(sim): could not find function "pg_radiocarbon"
```
