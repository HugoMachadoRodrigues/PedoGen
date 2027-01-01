# Land uses drawn within the published ranges

`n` land uses whose settings are drawn within the ranges of
[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md),
by Latin hypercube sampling (each range cut in `n` equal parts, one draw
in each, the parts of different settings paired at random), to carry the
uncertainty of the settings through
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md).

## Usage

``` r
pg_land_use_draws(use = c("cropland", "pasture"), n = 20, seed = NULL, ...)
```

## Arguments

- use:

  `"cropland"` or `"pasture"`.

- n:

  Number of land uses.

- seed:

  Optional seed (the random state is restored afterwards).

- ...:

  Settings to fix (passed to
  [`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)),
  e.g. `lime`.

## Value

A named list of `n`
[`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
objects (`<use>_1`, ...).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use_draws.html>

## Examples

``` r
d <- pg_land_use_draws("cropland", 5, seed = 1)
vapply(d, `[[`, numeric(1), "decay")
#> cropland_1 cropland_2 cropland_3 cropland_4 cropland_5 
#>   1.035605   1.173223   1.267821   1.181558   1.096260 
```
