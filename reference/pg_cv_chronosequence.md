# Leave-one-profile-out validation on a chronosequence

For each profile: fit shared parameters (and parent material) to the
other profiles with their known ages, predict the held-out profile at
its age, and compare with the classical chronofunction (per-depth
regression of log property on log age across the training profiles).

## Usage

``` r
pg_cv_chronosequence(
  obs,
  ages,
  grid,
  temp = 15,
  perc = 0.3,
  vars = c("soc", "clay"),
  ...
)
```

## Arguments

- obs:

  Observed horizons of the chronosequence, see
  [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md).

- ages:

  Profile ages (yr), indexed by `obs$profile`.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- temp, perc:

  Climate of the chronosequence (degC, m yr-1).

- vars:

  Variables to evaluate.

- ...:

  Passed to
  [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
  (`fit`, `initial`, `fit_initial`, `steps`, `iter`, ...).

## Value

A data frame with one row per held-out profile and variable: root mean
squared log error of the model and of the chronofunction. A horizon at a
depth where no other profile has a value is left out of the error of the
chronofunction only.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_cv_chronosequence.html>

## Examples

``` r
# \donttest{
g <- pg_grid(1, 0.1)
ages <- c(500, 2000, 8000)
sim <- pg_simulate(pg_params(B = 3), g, years = ages, steps = 30)
h <- pg_as_horizons(sim, spc = FALSE)
obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
                  soc = h$soc)
pg_cv_chronosequence(obs, ages, g, vars = "soc", fit = "ks", steps = 30, iter = 10,
                     verbose = FALSE)
#>   profile  age var  n rmsle_model rmsle_chronofunction
#> 1       1  500 soc 10  0.01422519           0.15943477
#> 2       2 2000 soc 10  0.02163242           0.07971738
#> 3       3 8000 soc 10  0.02172423           0.15943477
# }
```
