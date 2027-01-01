# Harmonise horizon data to model units

Converts mass percentages to concentrations per volume of soil, the
units of the model: `x [kg m-3] = x [%] / 100 * BD [g cm-3] * 1000`,
times the fine-earth volume fraction `1 - coarse / 100` when a
coarse-fragment column is given (missing values count as no fragments).
Missing bulk density is filled with the median of the profile, then with
the median of all profiles, then with `bd_default`; filled values are
flagged in `bd_filled`.

## Usage

``` r
pg_harmonize(
  horizons,
  profile = "profile",
  oc = "oc_pct",
  clay = "clay_pct",
  bd = "bd",
  coarse = NULL,
  bd_default = 1.4
)
```

## Arguments

- horizons:

  Data frame of horizons.

- profile, oc, clay, bd:

  Column names: profile identifier, organic carbon (%), clay (%), bulk
  density (g cm-3). `oc` or `clay` may be `NULL` when not observed.

- coarse:

  Optional column of coarse fragments (% of volume).

- bd_default:

  Bulk density used when no value is available (g cm-3).

## Value

`horizons` with added columns `soc` and/or `clay` (kg m-3), `bd_used`
and `bd_filled`. An existing `clay` column is replaced.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_harmonize.html>

## Examples

``` r
h <- data.frame(id = c("a", "a", "b"), oc = c(2, 0.5, 1), clay_pct = c(10, 20, 15),
                bd = c(1.2, NA, NA))
pg_harmonize(h, profile = "id", oc = "oc", clay = "clay_pct", bd = "bd")
#>   id  oc clay_pct  bd bd_filled bd_used soc clay
#> 1  a 2.0       10 1.2     FALSE     1.2  24  120
#> 2  a 0.5       20  NA      TRUE     1.2   6  240
#> 3  b 1.0       15  NA      TRUE     1.2  12  180
```
