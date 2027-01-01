# Vertical grid of a simulated soil column

Divides the column into `N` layers of constant thickness. Layer `i`
spans `[(i - 1) * dz, i * dz]` metres below the surface.

## Usage

``` r
pg_grid(depth = 2, dz = 0.02)
```

## Arguments

- depth:

  Column depth (m).

- dz:

  Layer thickness (m).

## Value

A list of class `pg_grid` with `dz`, `n`, `depth` and numeric vectors
`top`, `bottom`, `mid` (m).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_grid.html>

## Examples

``` r
g <- pg_grid(depth = 1, dz = 0.05)
g$n
#> [1] 20
```
