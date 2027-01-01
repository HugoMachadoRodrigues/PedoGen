# Water-table depth from the drainage class

A mean depth (m) of the water table for each natural drainage class of
the Soil Survey Manual (Soil Science Division Staff 2017, chapter 3),
coded 1 (excessively drained) to 7 (very poorly drained), for
[`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
(`wt`) when the water table was not measured. The classes describe how
long and how near the surface the soil is wet: very poorly drained soils
have free water at or near the surface most of the growing season,
poorly drained ones near it for long periods, somewhat poorly drained
ones at shallow depth for significant periods, moderately well drained
ones within the rooting depth only for short periods; the others are not
wet within 1.5 m. The depths are a coarse reading of these descriptions,
not measurements: with
[`pg_capillary_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md),
`z_cap` fitted on soils described this way absorbs their scale.

## Usage

``` r
pg_drainage_water_table(class)
```

## Arguments

- class:

  Drainage class, 1 to 7 (`NA` gives `NA`).

## Value

Water-table depth (m), one per class.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_drainage_water_table.html>

## Examples

``` r
pg_drainage_water_table(1:7)
#> [1] 6.0 5.0 4.0 1.5 1.0 0.5 0.2
```
