# Carbon input of new profiles from their measured carbon

The regional factors of a
[`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
fit do not tell all of the carbon of a soil: much of what they miss is
common to the whole profile, as an input that differs from soil to soil
would make it. Given the carbon of some horizons of a profile, a topsoil
sample as a rule, this is the most probable carbon input of the profile,
with which
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
predicts the horizons below.

## Usage

``` r
pg_topsoil_input(
  model,
  obs,
  grid,
  age,
  covariates,
  initial_clay,
  forcing = NULL,
  fixed = NULL,
  horizons = c("lowest", "all"),
  sigma = 0.5,
  input_sd = 0.7,
  iter = 10
)
```

## Arguments

- model:

  A
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  result.

- obs:

  Horizons that inform the estimate, with `soc` (kg m-3); `profile`
  indexes `age`. A profile without carbon keeps the input of the fit.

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

- fixed:

  Parameters known for each profile, as in
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md).
  An `I_tot` given here is the centre of the prior instead of that of
  the fit.

- horizons:

  Which of the horizons of `obs` with carbon inform the input: the
  `"lowest"` of each profile, or `"all"` of them with the same weight.

- sigma:

  Standard deviation of the log carbon of a horizon around the simulated
  one.

- input_sd:

  Prior standard deviation of the log input.

- iter:

  Steps.

## Value

The carbon input of each profile (kg C m-2 yr-1), for
`fixed = list(I_tot = )` of
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md).

## Details

The input has a log-normal prior around that of the fit, with sd
`input_sd`, and each horizon a log-normal error `sigma`. With `n`
horizons, about `input_sd^2 / (input_sd^2 + sigma^2 / n)` of their mean
error is given to the input and the rest is taken as noise. The estimate
is by Gauss-Newton steps, one value per profile. An input is the
simplest reading of such an error and not a measurement of it: the bulk
density or the laboratory can also raise the carbon of a whole profile.

Only the lowest horizon with carbon of each profile is used
(`horizons = "lowest"`): it is the nearest to the horizons to be
predicted and tells more of them than those above it. On KSSL pedons
left out of the regional fits this gave a smaller error below the sample
than all horizons with the same weight, for samples down to 30 and to 60
cm. The horizons above the lowest are then simulated with a larger
error: keep their measured carbon, or use `horizons = "all"` for an
input that suits the whole sample.

Where the fit has carbon held by the clay (`f_min`), its capacity came
from soils that were all given one input, and a full clay takes up
nothing of a larger one: the subsoil then follows the topsoil too
little. With `fixed = list(n_min = 1)`, here and in
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md),
the capacity follows the input of the profile.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_topsoil_input.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
ages <- c(2000, 8000)
cov <- data.frame(temp = c(20, 5))
f <- pg_forcing(temp = cov$temp, B = 2)
sim <- pg_simulate(pg_params(B = 2), g, years = ages, steps = 20, forcing = f)
h <- pg_as_horizons(sim, spc = FALSE)
obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top,
                  bottom = h$bottom, soc = h$soc)
m <- pg_fit_dpl(obs, g, age = ages, site = 1:2, covariates = cov, learn = "ks", forcing = f,
                steps = 20, iter = 10)
# a new soil at 12 degrees, sampled to 20 cm
new <- data.frame(profile = 1, top = c(0, 20, 50), bottom = c(20, 50, 100), soc = c(40, NA, NA))
forcing <- pg_forcing(temp = 12)
input <- pg_topsoil_input(m, new, g, age = 5000, covariates = data.frame(temp = 12),
                          initial_clay = 100, forcing = forcing)
pg_predict_dpl(m, new, g, age = 5000, covariates = data.frame(temp = 12), initial_clay = 100,
               forcing = forcing, vars = "soc", fixed = list(I_tot = input))
#>   profile top bottom soc   pred_soc
#> 1       1   0     20  40 39.6618311
#> 2       1  20     50  NA 11.4088479
#> 3       1  50    100  NA  0.7934648
```
