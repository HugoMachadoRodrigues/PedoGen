# Time-scale symmetry direction

The direction in unconstrained parameter space along which profiles do
not change: all time-dimensional rates up by `log(c)`, age down by
`log(c)` (see `design/design.md`, section 6.1).

## Usage

``` r
pg_time_symmetry(names)
```

## Arguments

- names:

  Unknowns, as in the columns of `pg_sensitivity()$jacobian`.

## Value

A unit vector named by `names`.

## Examples

``` r
pg_time_symmetry(c("kf", "ks", "lambda", "log_age_1"))
#>         kf         ks     lambda  log_age_1 
#>  0.5773503  0.5773503  0.0000000 -0.5773503 
```
