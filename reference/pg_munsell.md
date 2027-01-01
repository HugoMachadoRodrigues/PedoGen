# Munsell value and chroma of simulated layers

Organic matter darkens a soil and masks the colour of its iron oxides;
iron oxides darken it a little and give it its chroma, hematite more
than goethite. With organic carbon `OC` (% of the fine earth) and iron
oxides `Fe` (% Fe2O3 of the fine earth):

## Usage

``` r
pg_munsell(state, params = NULL, hematite = NULL, rho = 1400)
```

## Arguments

- state:

  A state list (`Cf`, `Cs`, and with iron oxides `Fo`) or a `pg_sim`
  object (its final state).

- params:

  A
  [`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
  list; taken from the simulation when `state` is a `pg_sim`.

- hematite:

  Share of the iron oxides that is hematite, length `B` (it grows with
  the temperature and the age); taken from the simulation (with the soil
  age) when `state` is a `pg_sim`, else 0.

- rho:

  Fine-earth density used for percentages (kg m-3).

## Value

A list of two `[B, N]` tensors, `value` and `chroma`.

## Details

`value = v_dark + (v_light - v_dark) exp(-OC / oc_v) exp(-Fe / fe_v)`

`chroma = c_dark + (c_grey + c_fe (1 - exp(-Fe / fe_c)) (1 + a_red red) - c_dark) exp(-OC / oc_c)`

where `red` (0 to 1) is the form of the oxides, from the redness `R`
(hematite plus `w_gt` times goethite, % Fe2O3, as for the hue):
`red = clamp(log(R / 0.3) / log(5 / 0.3), 0, 1)`, 0 at 10YR and 1 at
10R. Without iron oxides and organic matter the matrix is grey
(`c_grey`, a gleyed matrix); with abundant organic matter the chroma
tends to `c_dark` and the value to `v_dark`. The parameters are
calibrated on measured horizons (`dev/v2_run.R`, `design/design.md`,
section 4.10.1). With redox (process `"redox"`), the colour of the
matrix uses the oxides of the matrix (`Fo - Fm`), not those in redox
concentrations.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_munsell.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
sim <- pg_simulate(pg_params(), g, years = 2000, dt = 20)
col <- pg_munsell(sim)
round(as.numeric(col$value[1, 1:4]), 2)
#> [1] 2.68 2.73 2.82 2.96
```
