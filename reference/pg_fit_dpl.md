# Learn rates from soil-forming factors across sites (dPL)

Differentiable parameter learning: instead of one parameter set per
site, the unconstrained value of each parameter in `learn` is a function
of site covariates (e.g. climate),
`theta_k(site) = theta_k0 + g_k(x_site)`, where `g` is linear
(`hidden = 0`) or a one-hidden-layer tanh network (`hidden > 0`). The
function is fitted jointly to all profiles of all sites by gradient
descent through the simulator. Parameters in `shared` take one value for
all sites. With `climate = FALSE` the learned parameters are shared too
(no covariate effect): the "global physics" baseline, in which climate
acts only through `forcing`.

## Usage

``` r
pg_fit_dpl(
  obs,
  grid,
  age,
  site,
  covariates,
  learn = c("ks", "kw", "kd", "D0"),
  shared = c("lambda", "zb", "phi"),
  hidden = 0L,
  climate = TRUE,
  initial = list(clay = 100, primary = 300),
  fit_initial = c("clay", "primary"),
  forcing = NULL,
  start = NULL,
  steps = 50,
  sigma = 0.1,
  prior_sd = 2,
  weight_sd = 1,
  site_sd = NULL,
  iter = 300,
  lr = 0.05,
  processes = c("carbon", "weathering", "illuviation", "bioturbation"),
  fit_age = FALSE,
  age_sd = 1,
  age_group = NULL,
  fit_clay = FALSE,
  clay_sd = 1,
  seed = 1L,
  fixed = NULL,
  verbose = FALSE
)
```

## Arguments

- obs:

  Observed horizons of all sites, see
  [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md);
  `profile` runs from 1 to B over all sites.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- age:

  Profile ages (yr), length B.

- site:

  Site of each profile, integer 1 to S, length B.

- covariates:

  Numeric matrix or data frame of site covariates, one row per site (S
  rows). Columns are standardised internally.

- learn:

  Parameters predicted from covariates.

- shared:

  Parameters estimated with one value for all sites.

- hidden:

  Hidden units of `g`; 0 for a linear function.

- climate:

  Use covariates? `FALSE` gives the global-physics baseline.

- initial:

  Parent material: `clay` (length 1 or B; or, for a layered sediment, a
  matrix with one row per profile and one column per layer of `grid`,
  not with `fit_clay`) and `primary` (length 1), kg m-3, and optionally
  `iron` (length 1 or B), the iron oxides inherited from it (as Fe, kg
  m-3; not fitted).

- fit_initial:

  Parent-material quantities to estimate (`"clay"`, `"primary"`), shared
  by all profiles (one parent material per fit), with a log-normal prior
  of standard deviation `prior_sd`.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list.

- start:

  Starting (and prior centre) parameters, a `pg_params` list with B
  profiles. Defaults to the package defaults. An estimated parameter
  must start above 0 (a share below 1): parameters are estimated on the
  log or logit scale
  ([`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)),
  so one whose default of 0 switches a process off (`f_doc`, `c_inh`,
  `f_min`, ...) needs a start.

- steps:

  Number of time steps of each simulation (time rescaling).

- sigma:

  Log-scale observation error, a named list or a single number.

- prior_sd:

  Prior standard deviation on the unconstrained scale.

- weight_sd:

  Prior standard deviation of the weights of `g` (on the unconstrained
  parameter scale per standardised covariate unit).

- site_sd:

  Prior standard deviation of the site deviations (on the unconstrained
  scale), one value or one per `learn` parameter. `NULL` (default) fits
  no site deviations.

- iter, lr:

  Adam iterations and learning rate.

- processes:

  Processes to simulate, see
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

- fit_age:

  Estimate the age of each profile (latent age)? One value, or one per
  profile: `FALSE` holds the age of that profile at `age`.

- age_sd:

  Prior standard deviation of the log age, one value or one per profile
  (with `fit_age`). With `age_group`, that of the shift of the group:
  the same for all latent profiles of a group.

- age_group:

  Group of each profile (length B) whose latent ages share one shift.
  `NULL` (default) estimates one age per profile. Groups of the profiles
  with `fit_age = FALSE` are not used and may be `NA`.

- fit_clay:

  Estimate the initial clay of each profile (latent parent material)?
  One value, or one per profile: `FALSE` starts that profile from
  `initial$clay`. `FALSE` for all (default) uses `initial$clay` times
  the global factor.

- clay_sd:

  Prior standard deviation of the log initial clay of a profile around
  the value given by the covariates (with `fit_clay`).

- seed:

  Seed for the initial weights of a hidden layer (the random state is
  restored afterwards).

- fixed:

  Parameters known for each profile, neither learned nor shared: a named
  list of values on the physical scale, one value or one per profile
  (e.g. the atmospheric deposition `bdep` from the rainfall and the
  distance to the coast,
  [`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)).

- verbose:

  Print progress.

## Value

A list of class `pg_dpl` with the fitted function (`intercept`,
`weights`, covariate `centre` and `scale`), `shared` values,
parent-material factors, per-site parameter `estimates` (physical
scale), the profile ages (`age`; estimated with `fit_age`), with
`age_group` the factor on the prior ages of each group (`age_factor`,
named), with `fit_clay` the initial clay of each profile (`clay0`, kg
m-3), the `loss` trace and the settings needed by
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md),
among them the `transform` of each estimated parameter (a fit saved
before it was recorded is read with the transforms of its time).

## Details

Hierarchical prior: with `site_sd`, each site also gets its own
deviation, `theta_k(site) = theta_k0 + g_k(x_site) + u_k(site)`, with
`u_k ~ N(0, site_sd_k^2)`, constrained to sum to zero over sites so that
the intercept carries the mean across sites. The deviations absorb site
differences that the covariates do not explain (parent material,
stratification), so that `g` only has to carry the trend shared across
sites. A new site has no deviation (its prior mean, 0) in
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md).

Parent material: the initial clay of each profile is `initial$clay`
(e.g. measured in a young profile of its site) times a global factor;
the initial primary-mineral content is global. Both are estimated when
listed in `fit_initial`.

Latent parent material: the deepest horizon of an old soil has gained
clay of its own, so it is no measure of the clay the soil started from,
and a soil that starts from it looks young. With `fit_clay = TRUE` the
initial clay of each profile is estimated with the rates: its logarithm
is that of `initial$clay` times the global factor, plus a linear
function of the covariates (weights with prior sd `weight_sd`), plus a
deviation of the profile with prior sd `clay_sd`. The horizons of the
profile inform it through the simulation, after their own weathering.
With one value of `fit_clay` per profile, those set to `FALSE` (the
soils of a chronosequence, whose youngest member shows the parent
material) start from `initial$clay` exactly. A new profile is predicted
from the clay that
[`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)
estimates for it.

Latent age: with `fit_age = TRUE` the age of each profile is estimated
with the rates, with a Gaussian prior on its logarithm centred on `age`
(sd `age_sd`), as in
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md).
Rates and time trade off (design.md, section 6.1), so the prior sets the
time scale: a profile whose age is known to a factor of two has `age_sd`
= 0.7. With one value of `fit_age` per profile, the ages of the profiles
set to `FALSE` (dated, or held at their prior so that one kind of
observation does not move them) stay at `age` exactly, and the others
are estimated.

Ages tied by group: with many undated profiles, an age for each can fit
what the model gets wrong in that profile, and the dated profiles do not
hold them. With `age_group` (e.g. the landform that gave the prior), the
latent ages of a group move together: the log age of a profile is that
of `age` plus the shift of its group, whose prior is centred on 0 with
sd `age_sd`. The ratios of the ages within a group stay those of `age`.
A new profile of the group is predicted at its prior age times the
`age_factor` of the group.

## References

Tsai, W.-P., Feng, D., Pan, M., et al. (2021). From calibration to
parameter learning: harnessing the scaling effects of big data in
geoscientific modeling. Nature Communications 12, 5988.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit_dpl.html>

## Examples

``` r
# two sites with different temperature; learn ks from temperature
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
m
#> <pg_dpl> linear; learned: ks; shared: lambda, zb, phi; final loss 227
#>   site temp          ks    lambda        zb phi
#> 1    1   20 0.003939172 0.1746843 0.2035064   3
#> 2    2    5 0.001982476 0.1746843 0.2035064   3
```
