# Simulate observed horizons with fitted parameters

Runs the model with the shared parameters and parent material of a
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
result for new profiles, e.g. a profile held out of the fit, and returns
simulated values at its observed horizons.

## Usage

``` r
pg_predict_fit(
  fit,
  obs,
  grid,
  age,
  temp = 15,
  perc = 0.3,
  vars = c("soc", "clay")
)
```

## Arguments

- fit:

  A `pg_fit` object fitted with shared parameters.

- obs:

  Horizons to predict, see
  [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md);
  `profile` indexes `age`.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- age:

  Ages of the profiles in `obs` (yr).

- temp, perc:

  Climate of the new profiles (degC, m yr-1).

- vars:

  Variables to predict.

## Value

`obs` with columns `pred_<var>` added. Parameters fitted for each
profile (`local`) do not carry over: those of the first profile of the
fit are used, with a warning.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_predict_fit.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
truth <- pg_params(kf = 0.3, ks = 0.003, B = 2)
sim <- pg_simulate(truth, g, years = c(500, 5000), steps = 20)
h <- pg_as_horizons(sim, spc = FALSE)
obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
                  soc = h$soc)
fit <- pg_fit(obs, g, fit = "ks", age = c(500, 5000), steps = 20, iter = 10, verbose = FALSE)
new <- data.frame(profile = 1, top = c(0, 20), bottom = c(20, 50), soc = NA)
pg_predict_fit(fit, new, g, age = 2000, vars = "soc")
#>   profile top bottom soc pred_soc
#> 1       1   0     20  NA 55.63863
#> 2       1  20     50  NA 18.71197
```
