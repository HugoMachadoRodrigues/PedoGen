# CO2 of the soil air

Roots and microbes produce CO2 in each layer, which diffuses out at the
surface (zero flux at the base of the column). At steady state the
upward flux at depth `z` is the production below it, and
`pCO2(z) = pCO2_atm + (1 / (n_air D)) int_0^z F(z') dz'`, with `D` the
effective diffusivity of CO2 in the soil (`d_co2`) and `n_air` the molar
density of air. Production is the heterotrophic respiration of the step
plus the respiration of roots, `f_root` times the carbon input
distributed like it. Exact for production constant within each layer.
See `design/design.md`, section 4.10.3.

## Usage

``` r
pg_soil_co2(respired, p, forcing, grid)
```

## Arguments

- respired:

  Heterotrophic respiration, `[B, N]` (kg C m-3 yr-1).

- p:

  A `pg_params` list.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list (temperature, for the density of air).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

## Value

A `[B, N]` tensor: pCO2 at the middle of each layer (atm).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_soil_co2.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
# respiration decreasing with depth (kg C m-3 yr-1)
respired <- torch::torch_tensor(matrix(0.2 * exp(-g$mid / 0.2), 1), dtype = torch::torch_float64())
round(as.numeric(pg_soil_co2(respired, pg_params(), pg_forcing(), g)), 4)
#>  [1] 0.0014 0.0026 0.0033 0.0036 0.0038 0.0039 0.0039 0.0040 0.0040 0.0040
```
