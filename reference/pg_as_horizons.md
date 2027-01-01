# Convert a simulation to horizon data

Returns the simulated layers as a horizon table with depths in
centimetres, the convention of `aqp`. When `aqp` is installed and
`spc = TRUE`, the result is promoted to a `SoilProfileCollection`.

## Usage

``` r
pg_as_horizons(
  sim,
  time = nrow(sim$times),
  rho = 1400,
  spc = requireNamespace("aqp", quietly = TRUE)
)
```

## Arguments

- sim:

  A `pg_sim` object.

- time:

  Which recorded time to use (row of `sim$times`); defaults to the last
  one.

- rho:

  Fine-earth density used for percentages (kg m-3).

- spc:

  Return a `SoilProfileCollection` (requires `aqp`).

## Value

A data frame or a `SoilProfileCollection` with columns `id`, `top`,
`bottom` (cm), `soc_fast`, `soc_slow`, `soc_deep` (with the deep pool),
`soc_inherited` (with the inherited carbon), `soc_mineral` (with the
carbon held by the clay), `soc`, `d14c` (Delta-14C, per mil, with the
radiocarbon), `primary`, `clay` (kg m-3), `soc_pct`, `clay_pct` (%) and
`age` (yr); with the slow minerals `primary_slow` (kg m-3, part of
`primary`); with the fine clay `fine_clay` (kg m-3) and `fine_clay_pct`
(% of the clay); with kaolinisation and gibbsite `kaolinite`, `gibbsite`
(kg m-3), `kaolinite_frac` (of the clay), `kaolinite_pct` (% of the
clay), `gibbsite_pct` (% of the fine earth) and `ki` (molar SiO2 / Al2O3
of the clay); with iron oxides `iron` (Fe), `hematite` (its share
ripening with the soil age, see `tau_hm`), `goethite` and `redness`
(Fe2O3; hematite plus `w_gt` times goethite) (kg m-3), `fe_dcb_pct` (Fe,
%), `hematite_pct`, `goethite_pct`, `redness_pct` (%) and
`munsell_hue_moist` (from the redness); with base-cation exchangeable
bases (leaching or biocycling) also `bases`, `cec` and `al` (molc m-3),
`bases_cmol`, `cec_cmol` and `al_cmol` (cmolc kg-1), `cec_om` (the part
of `cec` on organic carbon, molc m-3), `bs_pct` (base saturation, %) and
`ph_h2o`
([`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md),
[`pg_exchangeable_al()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md));
with calcite `calcite` (molc m-3) and `caco3_pct` (CaCO3, %, sodium
salts included); with sodium `na` (molc m-3), `na_cmol` (cmolc kg-1) and
`esp_pct` (exchangeable sodium, % of the CEC). With redox (`Fm`),
`iron_conc` (Fe in redox concentrations, kg m-3) and `redox_conc_pct`
(its share of the oxides, a proxy of the area of redoximorphic
features), and the redness and hue are those of the matrix. With the
`"colour"` process, `value_moist` and `chroma_moist`
([`pg_munsell()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md))
and, in Munsell notation, `munsell_value_moist` and
`munsell_chroma_moist`.

## Details

Concentrations are converted to mass percentages with a constant
fine-earth density `rho` (see `design/design.md`, section 4.4.2).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_as_horizons.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
sim <- pg_simulate(pg_params(), g, years = 5000, dt = 50)
head(pg_as_horizons(sim, spc = FALSE))
#>     id top bottom  soc_fast  soc_slow  primary      clay  age       soc
#> 1 p001   0     10 2.9088667 42.083717 264.1673  86.67157 5000 44.992584
#> 2 p001  10     20 1.5112907 32.378133 264.4444  88.79432 5000 33.889423
#> 3 p001  20     30 0.7734212 19.606977 265.2472  93.80710 5000 20.380398
#> 4 p001  30     40 0.3963668  9.821588 266.8639 102.00751 5000 10.217955
#> 5 p001  40     50 0.2033129  4.519266 269.4398 112.30740 5000  4.722579
#> 6 p001  50     60 0.1043349  2.120766 272.6718 121.41956 5000  2.225101
#>     soc_pct clay_pct
#> 1 3.2137560 6.190827
#> 2 2.4206731 6.342451
#> 3 1.4557427 6.700507
#> 4 0.7298539 7.286251
#> 5 0.3373271 8.021957
#> 6 0.1589358 8.672826
```
