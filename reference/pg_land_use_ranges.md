# Published ranges of the land-use settings

The central value, range and source of each setting of the `cropland`
and `pasture` presets of
[`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md):
meta-analyses of paired sites and of tillage experiments, crop
composition and yields, catchment water balances. Settings without a
published value keep the native one, with no range. See
`design/design.md`, section 6.5.

## Usage

``` r
pg_land_use_ranges(use = c("cropland", "pasture"))
```

## Arguments

- use:

  `"cropland"`, `"pasture"` or both.

## Value

A data frame: `use`, `setting`, `central`, `low`, `high`, `unit` and
`source`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use_ranges.html>

## Examples

``` r
pg_land_use_ranges("cropland")[, 1:6]
#>         use     setting central  low high          unit
#> 1  cropland       input    0.80 0.60 1.00             x
#> 2  cropland input_depth    1.00 1.00 1.00             x
#> 3  cropland       decay    1.21 1.00 1.29             x
#> 4  cropland       fauna    0.40 0.34 0.85             x
#> 5  cropland        perc    1.30 1.00 2.00             x
#> 6  cropland        till    0.25 0.20 0.30             m
#> 7  cropland      export    0.19 0.07 0.26 molc m-2 yr-1
#> 8  cropland        lime    0.00 0.00 0.00 molc m-2 yr-1
#> 9  cropland  fertiliser    0.12 0.00 0.19 molc m-2 yr-1
#> 10 cropland     nitrate    0.41 0.21 0.41 molc m-2 yr-1
#> 11 cropland     erosion    0.00 0.00 1.54       mm yr-1
```
