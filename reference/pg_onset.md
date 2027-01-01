# Age range of each class along a trajectory

Age range of each class along a trajectory

## Usage

``` r
pg_onset(trajectory, by = "wrb2022_rsg")
```

## Arguments

- trajectory:

  A
  [`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)
  result.

- by:

  Column to summarise, e.g. `"wrb2022_rsg"`, `"sibcs_order"`, `"argic"`.

## Value

A data frame with one row per value of `by`, in order of first
appearance: the youngest (`first_age`) and oldest (`last_age`) age with
that value.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_onset.html>

## Examples

``` r
g <- pg_grid(1.5, 0.05)
tr <- pg_trajectory(pg_params(), g, ages = c(500, 5e3, 5e4), forcing = pg_forcing(perc = 0.5),
                    steps = 60, systems = "wrb2022", static = list(silt_pct = 30))
pg_onset(tr, by = "wrb2022_rsg")
#>      value first_age last_age
#> 1 Regosols       500     5000
#> 2 Luvisols     50000    50000
```
