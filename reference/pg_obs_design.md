# Observation design for horizon data

Precomputes, for a table of observed horizons, the weights that average
the simulated layers over each horizon (see
[`pg_horizon_weights()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md))
and the profile each horizon belongs to.

## Usage

``` r
pg_obs_design(obs, grid, dtype = torch::torch_float64(), device = "cpu")
```

## Arguments

- obs:

  Data frame with columns `profile` (integer, 1 to B), `top` and
  `bottom` (cm, as in `aqp`) and one column per observed variable
  (`soc`, `clay` or `primary`, kg m-3; `bs`, base saturation, %; `ph`,
  pH in water; `iron`, iron of the oxides as Fe, the
  dithionite-extractable iron, kg m-3; `esp`, exchangeable sodium, % of
  the CEC; `d14c`, the Delta-14C of the organic carbon, per mil; `NA`
  allowed; values at or below 0, or for `d14c` at or below -1000, are
  treated as missing, since errors are on the log scale, of
  `1 + d14c / 1000` for `d14c`; `fine_clay_pct`, fine clay, % of the
  clay, with errors on the log odds: values at or above 100 are treated
  as missing too; `weatherable`, the weatherable over the resistant
  grains, a ratio in any unit: only its changes within a profile are
  compared with those of the primary minerals, so that the parent
  material, a factor of the profile, does not matter, and a profile with
  one value says nothing). `bs` and `ph` need the exchangeable bases of
  the simulation (processes `"leaching"` or `"biocycling"`), `iron` its
  iron oxides (process `"iron_oxides"`), `esp` its exchangeable sodium
  (process `"sodium"`), `d14c` its radiocarbon (process
  `"radiocarbon"`), `fine_clay_pct` its fine clay (process
  `"fine_clay"`).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- dtype, device:

  Torch dtype and device.

## Value

A list of class `pg_obs_design`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_obs_design.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
obs <- data.frame(profile = c(1, 1, 2), top = c(0, 20, 0), bottom = c(20, 60, 30),
                  soc = c(20, 5, 15), clay = c(80, 120, 90))
d <- pg_obs_design(obs, g)
d$vars
#> [1] "soc"  "clay"
```
