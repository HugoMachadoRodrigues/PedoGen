# Land-use counterfactuals

Simulates soils under their native vegetation up to the age of
conversion, then continues each one under several land uses from the
same state, in one batch: what the soil would be after `horizon` years
of each use. See `design/design.md`, section 6.5.

## Usage

``` r
pg_counterfactual(
  params,
  grid,
  age,
  land_use = list(native = pg_land_use("native"), cropland = pg_land_use("cropland"),
    pasture = pg_land_use("pasture")),
  horizon = 100,
  forcing = NULL,
  state = NULL,
  processes = c("carbon", "weathering", "illuviation", "bioturbation"),
  steps = 200L,
  dt = 1,
  spinup = 500,
  record_every = NULL
)
```

## Arguments

- params:

  A `pg_params` list for `B` profiles (native vegetation).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- age:

  Age of the soil at conversion (yr), length 1 or `B`.

- land_use:

  A named list of
  [`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
  objects (or a single one). Include `native` to compare with the soil
  left as it was.

- horizon:

  Years under each land use after conversion.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  for the `B` profiles (native vegetation); each land use scales its
  percolation.

- state:

  Optional initial state (parent material), see
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

- processes:

  Processes, see
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).
  `"tillage"` is added after conversion when a land use ploughs.

- steps:

  Steps of the native run (time rescaling, see
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)).

- dt:

  Time step after conversion (yr).

- spinup:

  Years before conversion simulated with the step `dt` (at most half the
  age): the soil at conversion is then the one the short step gives, and
  the native fork does not drift because of the change of step.

- record_every:

  Record the state every this many years after conversion (`NULL`: only
  the final state).

## Value

A list of class `pg_counterfactual`: `native`, the `pg_sim` up to
conversion (its spin-up part); `sim`, the `pg_sim` after it, with
`B * L` profiles (land use by land use); `design`, a data frame giving
the `profile` and `use` of each; `age` and `horizon`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_counterfactual.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
p <- pg_params(I_tot = 0.4, kf = 0.3, ks = 0.002)
cf <- pg_counterfactual(p, g, age = 2000, horizon = 50,
                        land_use = list(native = pg_land_use("native"),
                                        cropland = pg_land_use("cropland")),
                        processes = c("carbon", "weathering", "illuviation", "biocycling",
                                      "leaching", "bioturbation", "tillage"),
                        steps = 50, dt = 5)
summary(cf)
#>   profile      use  age  soc_top soc_total soc_top_change   bs_top   ph_top
#> 1       1   native 2050 25.02707  30.83274      0.1409187 38.05604 5.387574
#> 2       1 cropland 2050 17.45805  22.92287    -30.1450521 41.25324 5.471981
#>   bs_top_change ph_top_change soc_top_vs_ref bs_top_vs_ref ph_top_vs_ref
#> 1     0.3315693   0.003232964        0.00000      0.000000     0.0000000
#> 2     3.5287787   0.087639468      -30.24335      3.197209     0.0844065
```
