# Radiocarbon of the atmosphere

Delta-14C of the atmospheric CO2 (per mil) in a calendar year: the
annual zonal means compiled by Graven et al. (2017) from 1850 to 2015,
the projection of Sierra (2018) from 2020 to 2025 (the tropics as the
mean of the two hemispheres), linear in between; 0 before 1850 (the
pre-industrial atmosphere, taken as the standard) and the 2025 value
after. The bomb peak of the 1960s doubled the 14C of the air; the
burning of fossil carbon diluted it before and after.

## Usage

``` r
pg_atm14c(year, zone = "NH")
```

## Arguments

- year:

  Calendar years (AD, decimal).

- zone:

  `"NH"` (north of 30 degrees N), `"tropics"` or `"SH"` (south of 30
  degrees S); recycled with `year`.

## Value

Delta-14C (per mil), one per year and zone.

## References

Graven, H. et al. (2017) Compiled records of carbon isotopes in
atmospheric CO2 for historical simulations in CMIP6. Geoscientific Model
Development 10, 4405-4417. Sierra, C. A. (2018) Forecasting atmospheric
radiocarbon decline to pre-bomb values. Radiocarbon 60, 1055-1066. Both
as distributed by the International Soil Radiocarbon Database (Lawrence
et al. 2020, Earth System Science Data 12, 61-76).

## Examples

``` r
pg_atm14c(c(1900, 1963.5, 2000, 2020))
#> Error in pg_atm14c(c(1900, 1963.5, 2000, 2020)): could not find function "pg_atm14c"
pg_atm14c(1963.5, c("NH", "tropics", "SH"))
#> Error in pg_atm14c(1963.5, c("NH", "tropics", "SH")): could not find function "pg_atm14c"
```
