# Move parameters between the physical and the unconstrained scale

`pg_unconstrain()` maps physical parameters to the unconstrained scale
(log, logit, or unchanged for parameters of either sign), on which they
are optimised; `pg_constrain()` maps back. Both are differentiable.

## Usage

``` r
pg_unconstrain(params)

pg_constrain(raw)
```

## Arguments

- params:

  A `pg_params` list (physical scale).

- raw:

  A named list of tensors on the unconstrained scale.

## Value

A named list of tensors.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_unconstrain.html>

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_constrain.html>

## Examples

``` r
p <- pg_params(kf = 0.4)
raw <- pg_unconstrain(p)
raw$kf                      # log(0.4)
#> torch_tensor
#> -0.9163
#> [ CPUDoubleType{1} ]
pg_constrain(raw)$kf        # back to 0.4
#> torch_tensor
#>  0.4000
#> [ CPUDoubleType{1} ]
```
