# Classify simulated profiles

Runs the soilKey keys on each simulated profile, described as genetic
horizons
([`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md))
with the attributes the model does not simulate taken from `static` (see
[`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)).

## Usage

``` r
pg_classify(
  x,
  systems = c("wrb2022", "sibcs", "usda"),
  diagnostics = c("argic", "B_textural"),
  static = list(),
  site = list(),
  k = 5L,
  min_thickness = 10,
  time = NULL,
  on_missing = "silent"
)
```

## Arguments

- x:

  A `pg_sim` object, a horizon table from
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md),
  or the result of
  [`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)
  (used as is).

- systems:

  Any of `"wrb2022"`, `"sibcs"`, `"usda"`.

- diagnostics:

  Names of soilKey diagnostic functions to report (e.g. `"argic"`,
  `"B_textural"`, `"cambic"`), each called on the pedon.

- static:

  Named list of soilKey horizon attributes (see
  [`soilKey::horizon_column_spec()`](https://hugomachadorodrigues.github.io/soilKey/reference/horizon_column_spec.html)),
  each a single value, a vector with one value per horizon, or a
  function of the horizon table (columns of
  [`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md))
  returning one. When `silt_pct` is given and `sand_pct` is not, sand is
  the remainder to 100 %.

- site:

  Named list of soilKey site attributes added to every pedon, e.g.
  `soil_moisture_regime` and `soil_temperature_regime`, which the USDA
  key reads.

- k, min_thickness, time:

  Passed to
  [`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md).

- on_missing:

  Passed to the soilKey classifiers.

## Value

A data frame with one row per profile: `id`, `age`, for each system the
full `name`, the top level (`wrb2022_rsg`, `sibcs_order`, `usda_order`)
and the evidence grade, and one logical column per diagnostic.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_classify.html>

## Examples

``` r
g <- pg_grid(1.5, 0.05)
sim <- pg_simulate(pg_params(B = 2), g, years = c(500, 5e4), steps = 100,
                   forcing = pg_forcing(perc = 0.5))
pg_classify(sim, systems = "wrb2022", diagnostics = "argic", static = list(silt_pct = 30))
#>     id   age                                                       wrb2022
#> 1 p001   500                                       Regosol (Loamic, Humic)
#> 2 p002 50000 Haplic Luvisol (Loamic, Differentic, Endic, Humic, Profondic)
#>   wrb2022_rsg wrb2022_grade argic
#> 1    Regosols             E FALSE
#> 2    Luvisols             E  TRUE
```
