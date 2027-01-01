# Local identifiability of parameters

Computes the Jacobian of the log observations with respect to the
unconstrained parameters (shared by all profiles) and, optionally, the
log ages (one per profile), at the given parameter values. From it: the
Fisher information `J'J / sigma^2`, its eigen-decomposition
(eigenvectors with near-zero eigenvalues are non-identifiable
combinations), the collinearity index of Brun et al. (2001) and the
posterior standard deviations and correlations under a Gaussian prior
with standard deviation `prior_sd`.

## Usage

``` r
pg_sensitivity(
  params,
  obs,
  grid,
  which,
  age,
  include_age = TRUE,
  vars = c("soc", "clay"),
  sigma = 0.1,
  prior_sd = Inf,
  forcing = NULL,
  steps = 50,
  processes = c("carbon", "weathering", "illuviation", "bioturbation")
)
```

## Arguments

- params:

  Parameter values, a `pg_params` list with B profiles; the parameters
  in `which` must be equal across profiles.

- obs:

  Observed horizons (only `profile`, `top`, `bottom` and the variable
  columns' presence are used), see
  [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- which:

  Parameters to analyse.

- age:

  Profile ages (yr), length 1 or B.

- include_age:

  Treat log ages as unknowns?

- vars:

  Observed variables.

- sigma:

  Log-scale observation error.

- prior_sd:

  Prior standard deviation on the unconstrained scale (`Inf` for none).

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list.

- steps:

  Number of time steps of each simulation (time rescaling).

- processes:

  Processes to simulate, see
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

## Value

A list of class `pg_sensitivity`.

## References

Brun, R., Reichert, P., Kunsch, H. R. (2001). Practical identifiability
analysis of large environmental simulation models. Water Resources
Research 37, 1015-1030.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_sensitivity.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
obs <- data.frame(profile = rep(1:2, each = 3), top = rep(c(0, 20, 50), 2),
                  bottom = rep(c(20, 50, 100), 2), soc = 1, clay = 1)
s <- pg_sensitivity(pg_params(B = 2), obs, g, which = c("kf", "ks", "I_tot"),
                    age = c(1e3, 1e4), steps = 30)
s
#> <pg_sensitivity> 5 unknowns, collinearity index 106
#> Smallest eigenvalue of the Fisher information: 0.000817 
#> Posterior sd (unconstrained scale):
#>         kf         ks      I_tot log_age[1] log_age[2] 
#>     34.700      1.880      3.530      1.450      0.436 
```
