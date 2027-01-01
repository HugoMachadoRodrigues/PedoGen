# Simulated values at observed horizons

Simulated values at observed horizons

## Usage

``` r
pg_observe(x, design, vars = design$vars, params = NULL)
```

## Arguments

- x:

  A `pg_sim` object or a state list.

- design:

  A
  [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md).

- vars:

  Variables to return.

- params:

  Parameters
  ([`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)),
  needed for `bs` and `ph` when `x` is a state list (a `pg_sim` carries
  its own).

## Value

A named list of tensors, one value per observed horizon. Differentiable.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_observe.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
sim <- pg_simulate(pg_params(B = 2), g, years = c(1e3, 1e4), steps = 50)
obs <- data.frame(profile = c(1, 1, 2), top = c(0, 20, 0), bottom = c(20, 60, 30),
                  soc = NA, clay = NA)
pg_observe(sim, pg_obs_design(obs, g))
#> $soc
#> torch_tensor
#>  38.8144
#>   9.1911
#>  33.0687
#> [ CPUDoubleType{3} ]
#> 
#> $clay
#> torch_tensor
#>   93.9566
#>  103.0557
#>   84.5949
#> [ CPUDoubleType{3} ]
#> 
```
