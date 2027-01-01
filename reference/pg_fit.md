# Fit model parameters to observed profiles

Maximum a posteriori estimation by gradient descent (Adam) through the
whole simulation. Parameters listed in `fit` are estimated; those also
listed in `local` get one value per profile, the others are shared by
all profiles. Profile ages are fixed (`fit_age = FALSE`) or estimated,
one per profile, around a log-normal prior; `fit_age` may also hold some
ages (dated profiles) and estimate the others.

## Usage

``` r
pg_fit(
  obs,
  grid,
  fit,
  local = character(),
  age,
  fit_age = FALSE,
  age_sd = 1,
  start = NULL,
  initial = list(clay = 100, primary = 300),
  fit_initial = character(),
  forcing = NULL,
  steps = 50,
  sigma = 0.1,
  prior_sd = 2,
  iter = 300,
  lr = 0.05,
  processes = c("carbon", "weathering", "illuviation", "bioturbation"),
  verbose = FALSE
)
```

## Arguments

- obs:

  Observed horizons, see
  [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- fit:

  Names of the parameters to estimate.

- local:

  Subset of `fit` estimated separately for each profile.

- age:

  Profile ages (yr), length 1 or B: fixed values, or the prior median
  and the starting point when `fit_age = TRUE`.

- fit_age:

  Estimate ages? One value, or one per profile: `FALSE` holds the age of
  that profile at `age` exactly.

- age_sd:

  Standard deviation of the log-age prior, length 1 or B. A tiny value
  for one profile acts as a dated profile.

- start:

  Starting (and prior centre) parameters, a `pg_params` list with B
  profiles. Defaults to the package defaults. An estimated parameter
  must start above 0 (a share below 1): parameters are estimated on the
  log or logit scale
  ([`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)),
  so one whose default of 0 switches a process off (`f_doc`, `c_inh`,
  `f_min`, ...) needs a start.

- initial:

  Parent material: named list with `clay` and `primary` (kg m-3), each
  of length 1 or B. Fixed values, or the prior median and starting point
  of those listed in `fit_initial`.

- fit_initial:

  Parent-material quantities to estimate (`"clay"`, `"primary"`), shared
  by all profiles (one parent material per fit), with a log-normal prior
  of standard deviation `prior_sd`.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list.

- steps:

  Number of time steps of each simulation (time rescaling).

- sigma:

  Log-scale observation error, a named list or a single number.

- prior_sd:

  Prior standard deviation on the unconstrained scale.

- iter, lr:

  Adam iterations and learning rate.

- processes:

  Processes to simulate, see
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

- verbose:

  Print progress.

## Value

A list of class `pg_fit` with `estimates` (data frame, one row per
profile, physical scale, including estimated parent material), `age`,
the `loss` trace, the final unconstrained `raw` tensors, and `params`
and `initial`, the fitted model inputs ready for
[`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

## Details

Observation errors are Gaussian on the log scale with standard deviation
`sigma` (per variable), so `0.1` means about 10 % error. Parameter
priors are Gaussian on the unconstrained scale, centred on `start`, with
standard deviation `prior_sd` (2 is weak: a factor of `exp(2)` \~ 7).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit.html>

## Examples

``` r
# synthetic observations from known parameters, then recover kf and ks
g <- pg_grid(1, 0.05)
truth <- pg_params(kf = 0.3, ks = 0.003, B = 2)
sim <- pg_simulate(truth, g, years = c(500, 5000), steps = 20)
h <- pg_as_horizons(sim, spc = FALSE)
obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
                  soc = h$soc)
fit <- pg_fit(obs, g, fit = c("kf", "ks"), age = c(500, 5000), steps = 20, iter = 15,
              lr = 0.1, verbose = FALSE)
fit
#> <pg_fit> 2 parameter(s), final loss 3.167
#>          kf         ks  age
#> 1 0.3973165 0.00316774  500
#> 2 0.3973165 0.00316774 5000
```
