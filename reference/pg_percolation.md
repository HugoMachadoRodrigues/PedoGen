# Annual percolation from climate

Precipitation minus Turc's actual evapotranspiration,
`AET = P / sqrt(0.9 + P^2 / L^2)` with `L = 300 + 25 T + 0.05 T^3` (Turc
1954), a classic estimate from annual means only. Below -10 degC `L` is
0: nothing evaporates.

## Usage

``` r
pg_percolation(map, mat, cv = 0)
```

## Arguments

- map:

  Mean annual precipitation (mm).

- mat:

  Mean annual temperature (degC).

- cv:

  Coefficient of variation of the annual precipitation between years (0,
  the default: every year is the mean year).

## Value

Percolation (m yr-1), never negative.

## Details

With `cv` \> 0 the annual precipitation varies between years (lognormal,
coefficient of variation `cv`) and the percolation is the mean over the
years, by Gauss-Hermite quadrature: wet years percolate far more than
the mean year where precipitation barely exceeds evapotranspiration.

## References

Turc, L. (1954). Le bilan d'eau des sols: relations entre les
precipitations, l'evaporation et l'ecoulement. Annales Agronomiques 5,
491-596.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_percolation.html>

## Examples

``` r
pg_percolation(map = c(300, 800, 1500), mat = c(15, 15, 22))
#> [1] 0.003886127 0.203547001 0.459280396
```
