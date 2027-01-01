# Describe simulated profiles as genetic horizons

A simulation has thin, equal layers; a soil description has a few
genetic horizons. Classification keys compare horizons (e.g. the clay
increase of an argic horizon is tested across at most 15 cm of
transition), so a smooth simulated gradient cut into 5 cm layers can
fail a test that the same profile passes when described by horizons.
This function segments each profile into `k` contiguous horizons by
optimal one-dimensional segmentation (dynamic programming, least
squares) of the standardised log clay and log organic carbon contents,
then averages each horizon.

## Usage

``` r
pg_horizonate(x, k = 5L, min_thickness = 10, time = NULL)
```

## Arguments

- x:

  A `pg_sim` object, or a horizon table from
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  (`spc = FALSE`).

- k:

  Number of horizons per profile.

- min_thickness:

  Minimum horizon thickness (cm).

- time:

  Recorded time used when `x` is a `pg_sim`, see
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md).

## Value

A data frame with one row per horizon: `id`, `horizon` (1 to `k`),
`top`, `bottom` (cm), the mean concentrations of the layers (`soc`,
`primary`, `clay` in kg m-3, `soc_pct`, `clay_pct`; with exchangeable
bases `bases`, `cec`, `cec_cmol`, `bases_cmol`, `bs_pct`, `ph_h2o`, `al`
and `al_cmol`; with clay minerals and iron oxides their masses and the
columns of
[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
derived from them), and `age`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_horizonate.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
sim <- pg_simulate(pg_params(), g, years = 5000, dt = 50)
pg_horizonate(sim, k = 4)
#>     id horizon top bottom        soc  primary      clay    soc_pct clay_pct
#> 1 p001       1   0     30 33.0686868 264.6101  87.99247 2.36204906 6.285177
#> 2 p001       2  30     50  7.5029742 268.1578 106.42135 0.53592673 7.601525
#> 3 p001       3  50     75  1.4534189 274.9410 124.53713 0.10381564 8.895509
#> 4 p001       4  75    100  0.2617774 280.9619 122.81448 0.01869839 8.772463
#>    age
#> 1 5000
#> 2 5000
#> 3 5000
#> 4 5000
```
