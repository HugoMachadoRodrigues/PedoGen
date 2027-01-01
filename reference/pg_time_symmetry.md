# Time-scale symmetry direction

The direction in unconstrained parameter space along which profiles do
not change: the rates of the default processes (`I_tot`, `kf`, `ks`,
`D0`, `kw`, `kd`) up by `log(c)`, age down by `log(c)` (see
`design/design.md`, section 6.1). The rates of the other processes, such
as `kk` of kaolinisation, would have to change too and are not included.

## Usage

``` r
pg_time_symmetry(names)
```

## Arguments

- names:

  Unknowns, as in the columns of `pg_sensitivity()$jacobian`.

## Value

A unit vector named by `names`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_time_symmetry.html>

## Examples

``` r
pg_time_symmetry(c("kf", "ks", "lambda", "log_age_1"))
#>         kf         ks     lambda  log_age_1 
#>  0.5773503  0.5773503  0.0000000 -0.5773503 
```
