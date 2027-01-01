# Solubility of calcite in the soil water

Calcium carried by water in equilibrium with calcite and the soil air
rises with the cube root of pCO2 and falls with temperature:
`c = c_cal (pCO2 / 0.01)^(1/3) exp(-0.015 (T - 10))` (molc m-3 of
water), `c_cal` being the solubility at 1 % CO2 and 10 degC.

## Usage

``` r
pg_calcite_solubility(pco2, p, forcing)
```

## Arguments

- pco2:

  `[B, N]` soil CO2 (atm), from
  [`pg_soil_co2()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md).

- p:

  A `pg_params` list.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list.

## Value

A `[B, N]` tensor (molc m-3).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_calcite_solubility.html>

## Examples

``` r
# atmospheric, reference and high soil CO2 (atm), at 10 degC
pco2 <- torch::torch_tensor(matrix(c(0.0004, 0.01, 0.05), 1), dtype = torch::torch_float64())
round(as.numeric(pg_calcite_solubility(pco2, pg_params(), pg_forcing(temp = 10))), 2)
#> [1] 1.03 3.00 5.13
```
