# Clay of the parent material of new profiles

For a
[`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
fit with latent parent material (`fit_clay`), the clay a new profile
started from: the most probable value given its covariates (the prior,
with sd `clay_sd` of the log) and the clay of some of its horizons,
which the simulation weathers and moves for the age of the profile. With
the deepest horizon alone, the rest of the profile stays a prediction.
The estimate is by Gauss-Newton steps, one value per profile.

## Usage

``` r
pg_parent_clay(
  model,
  obs,
  grid,
  age,
  covariates,
  forcing = NULL,
  fixed = NULL,
  sigma = 0.15,
  reference = NULL,
  iter = 10
)
```

## Arguments

- model:

  A
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  result.

- obs:

  Horizons that inform the estimate, with `clay` (kg m-3); `profile`
  indexes `age`. A profile without clay gets the value of its
  covariates.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- age:

  Profile ages (yr).

- covariates:

  Covariates of each profile's site: a matrix or data frame with one row
  per profile, columns as in the fit.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list for the profiles.

- fixed:

  Parameters known for each profile, as in
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md);
  the carbon input `I_tot` from
  [`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)
  where a topsoil was sampled, with `n_min = 1` for a clay whose carbon
  follows it (`I_ref` is then the input of the fit unless given).

- sigma:

  Standard deviation of the log clay of a horizon around the simulated
  one. It says how closely the start follows the horizons given. The fit
  informs the start of its own profiles with all their horizons; a
  single horizon is a poorer witness, and a larger value (0.5 on the
  regional KSSL fits) predicts the rest of the profile better. Choose it
  on the training profiles.

- reference:

  The `initial$clay` of the fit (kg m-3). `NULL`: the geometric mean of
  its latent profiles.

- iter:

  Steps.

## Value

The initial clay of each profile (kg m-3), for `initial_clay` of
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_parent_clay.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
ages <- c(2000, 20000)
cov <- data.frame(temp = c(20, 5))
f <- pg_forcing(temp = cov$temp, B = 2)
sim <- pg_simulate(pg_params(B = 2), g, years = ages, steps = 20, forcing = f)
h <- pg_as_horizons(sim, spc = FALSE)
obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top,
                  bottom = h$bottom, clay = h$clay)
m <- pg_fit_dpl(obs, g, age = ages, site = 1:2, covariates = cov, learn = "kw", forcing = f,
                fit_clay = TRUE, steps = 20, iter = 10)
deepest <- obs[obs$bottom == 100, ]
pg_parent_clay(m, deepest, g, age = ages, covariates = cov, forcing = f)
#> [1]  99.9251 100.7821
```
