# Predict profiles at new sites with a fitted dPL model

The network of the fit gives each site its parameters from its
covariates, and the profiles are simulated to their ages with them.

## Usage

``` r
pg_predict_dpl(
  model,
  obs,
  grid,
  age,
  covariates,
  initial_clay,
  forcing = NULL,
  vars = c("soc", "clay"),
  fixed = NULL,
  initial_iron = NULL
)
```

## Arguments

- model:

  A
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  result.

- obs:

  Horizons to predict, see
  [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md);
  `profile` indexes `age`.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- age:

  Profile ages (yr).

- covariates:

  Covariates of each profile's site: a matrix or data frame with one row
  per profile, columns as in the fit.

- initial_clay:

  Parent-material clay of each profile (kg m-3), before the fitted
  factor: one value or one per profile, or a matrix with one row per
  profile and one column per layer of `grid` for parent material that
  changes with depth (a layered sediment). For a fit with `fit_clay`,
  the clay each profile starts from, with no factor: known, or from
  [`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md).

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list for the profiles.

- vars:

  Variables to predict.

- fixed:

  Parameters known for each profile, as in
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md);
  the carbon input `I_tot` from
  [`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)
  where a topsoil was sampled, with `n_min = 1` for a clay whose carbon
  follows it (`I_ref` is then the input of the fit unless given).

- initial_iron:

  Iron oxides inherited from the parent material of each profile (as Fe,
  kg m-3), as `initial$iron` in
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md);
  `NULL` for none.

## Value

`obs` with columns `pred_<var>` added.

## Details

The exchangeable sodium (`esp`) predicted for a new site is not to be
used to tell sodic soils from others under the same rain. On 1003 pedons
of California, Oregon and Washington left out of the fits it did no
better than chance between neighbours, and added nothing to a prediction
from the rain alone (`design/m5-regional-results.md`, section 47).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_predict_dpl.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
ages <- c(2000, 2000)
truth <- pg_params(ks = c(0.004, 0.001), B = 2)
sim <- pg_simulate(truth, g, years = ages, steps = 20,
                   forcing = pg_forcing(temp = c(20, 5), B = 2))
h <- pg_as_horizons(sim, spc = FALSE)
obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
                  soc = h$soc)
m <- pg_fit_dpl(obs, g, age = ages, site = 1:2, covariates = data.frame(temp = c(20, 5)),
                learn = "ks", forcing = pg_forcing(temp = c(20, 5), B = 2), steps = 20,
                iter = 10, verbose = FALSE)
new <- data.frame(profile = 1, top = c(0, 20), bottom = c(20, 50), soc = NA)
pg_predict_dpl(m, new, g, age = 2000, covariates = data.frame(temp = 12),
               initial_clay = 100, forcing = pg_forcing(temp = 12), vars = "soc")
#>   profile top bottom soc pred_soc
#> 1       1   0     20  NA 49.48138
#> 2       1  20     50  NA 20.13457
```
