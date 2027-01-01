# Taxonomic trajectory of a profile

Simulates one profile at each of `ages` (one batch, each age integrated
in `steps` steps) and classifies every state with
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md):
the sequence of classes a profile passes through as it forms, e.g. from
a Regosol to a Luvisol when the argic horizon appears.

## Usage

``` r
pg_trajectory(
  params,
  grid,
  ages,
  forcing = NULL,
  state = NULL,
  steps = 200L,
  processes = c("carbon", "weathering", "illuviation", "bioturbation"),
  ...
)
```

## Arguments

- params:

  A
  [`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
  list for one profile (`B = 1`).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- ages:

  Ages (yr) at which to classify the profile.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list for one profile.

- state:

  Initial state for one profile, see
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

- steps:

  Steps per simulated age.

- processes:

  Processes to run, see
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

- ...:

  Passed to
  [`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
  (`systems`, `diagnostics`, `static`, `site`, `k`, `min_thickness`,
  `on_missing`).

## Value

The
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
data frame, one row per age, of class `pg_trajectory`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_trajectory.html>

## Examples

``` r
g <- pg_grid(1.5, 0.05)
tr <- pg_trajectory(pg_params(), g, ages = c(500, 5e3, 5e4), forcing = pg_forcing(perc = 0.5),
                    steps = 60, systems = "wrb2022", static = list(silt_pct = 30))
tr[, c("age", "wrb2022_rsg")]
#>     age wrb2022_rsg
#> 1   500    Regosols
#> 2  5000    Regosols
#> 3 50000    Luvisols
```
