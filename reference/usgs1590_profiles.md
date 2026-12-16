# Soil chronosequences of the western United States (USGS Bulletin 1590)

Profiles and horizons of nine soil chronosequences sampled by the USGS
between 1975 and 1983 and compiled digitally by Rogness et al. (2024).
Built by `data-raw/usgs_bulletin_1590.R`: horizons repeated on several
rows were averaged, horizons with `bottom <= top` and horizons
overlapping the previous one were dropped, and profiles without an age
were removed.

## Usage

``` r
usgs1590_profiles

usgs1590_horizons

usgs1590_clay_minerals
```

## Format

`usgs1590_profiles`, one row per profile:

- profile_id:

  Unique identifier, `chronosequence|site|profile`.

- chronosequence, site, profile:

  Names as in the source.

- lat, lon, elevation:

  Location (decimal degrees, m).

- mat, map:

  Mean annual temperature (degC) and precipitation (mm).

- age, age_min, age_max:

  Estimated surface age and its range (yr); `age_min` is floored at
  `age / 10`.

- age_sd_log:

  Standard deviation of log age, the reported range taken as +/- 2
  standard deviations.

- parent_material, parent_notes, soil_taxon:

  As in the source.

`usgs1590_horizons`, one row per horizon:

- profile_id:

  Key to `usgs1590_profiles`.

- top, bottom:

  Horizon limits (cm).

- hzn:

  Horizon designation.

- clay_pct, silt_pct, sand_pct:

  Particle size of the fine earth (%).

- oc_pct:

  Organic carbon (%).

- bd:

  Bulk density (g cm-3).

- coarse_pct:

  Coarse fragments (%).

- zr_pct:

  Total zirconium (%), an immobile element.

- fe_total:

  Total iron (%), by X-ray fluorescence or ICP.

- ca_total, mg_total, na_total, k_total:

  Total calcium, magnesium, sodium and potassium (%), as iron.

- fe_dith:

  Dithionite-extractable iron (mg g-1).

- ph_h2o:

  pH in water (1:1).

- cec_sum:

  Sum of exchangeable cations (cmolc kg-1).

- ca_exch, mg_exch, k_exch, na_exch:

  Exchangeable cations (cmolc kg-1).

- fe_ox, al_ox:

  Oxalate-extractable iron and aluminium.

- ph_h2o_assumed:

  `TRUE` where `ph_h2o` is a pH whose method the release leaves open
  (water or KCl, all of Honcut), taken as pH in water (see
  `data-raw/usgs_bulletin_1590.R`).

- bs_sum_pct:

  Base saturation, the four bases over `cec_sum` (%).

- hue_moist, value_moist, chroma_moist:

  Munsell colour of the moist soil (primary colour); three typos of the
  source are corrected or dropped (see `data-raw/usgs_bulletin_1590.R`).

`usgs1590_clay_minerals`, one row per fraction analysed by X-ray
diffraction (`fraction`: `"clay"` or `"silt+clay"`) of a horizon
(`profile_id`, `top`, `bottom`): abundance of `kaolinite` (with
halloysite), `smectite`, `vermiculite`, `illite`, `mica` and `chlorite`
as 0 (not listed), 1, 2, 3 (+, ++, +++ in the source; percentages of
some chronosequences recoded to the same classes: \< 10, 10-30, \>= 30
%).

An object of class `data.frame` with 765 rows and 30 columns.

An object of class `data.frame` with 316 rows and 10 columns.

## Source

Rogness, N. P., Creamer, C. A., Harden, J. W., Lawrence, C. R., Manies,
K. L., Todd-Brown, K., White, E. L., Burke, R., Busacca, A., Dethier,
D., Reheis, M., Sarna-Wojcicki, A. M., Singer, M. (2024). Soil data
release of U.S. Geological Survey Bulletin 1590, collected across the
Western United States between 1975 and 1983. U.S. Geological Survey data
release, [doi:10.5066/P1LNNTHH](https://doi.org/10.5066/P1LNNTHH) .
Public domain (CC0 1.0).

## Examples

``` r
table(usgs1590_profiles$chronosequence)
#> 
#>                  Basin Colorado alpine gneiss          Cowlitz River 
#>                     11                      8                     11 
#>                 Honcut               Kane fan                 Merced 
#>                     19                     13                     24 
#>         Mountain-front             Transition                Ventura 
#>                     10                     14                      9 
head(usgs1590_horizons)
#>               profile_id top bottom    hzn clay_pct silt_pct sand_pct oc_pct
#> 1 Basin|Rock Creek|RC-20   0      9      A    16.79    33.09    50.12   1.90
#> 2 Basin|Rock Creek|RC-20   9     15   2B1t    27.64    24.49    47.87   1.35
#> 3 Basin|Rock Creek|RC-20  15     32 2B2tca    20.93    14.02    65.05   0.72
#> 4 Basin|Rock Creek|RC-20  32     50 2B3tca     7.37     9.27    83.36   0.48
#> 5 Basin|Rock Creek|RC-20  50    130  3C1ca     5.15     5.25    89.60   0.07
#> 6 Basin|Rock Creek|RC-20 130    330  3C2ca     2.23     3.43    94.34   0.02
#>     bd coarse_pct  zr_pct fe_total ca_total mg_total na_total k_total fe_dith
#> 1 1.58          5 0.02440     2.35    0.979    0.549     1.81     1.9      NA
#> 2 1.65          5 0.02370     3.07    1.040    0.742     1.69     1.9      NA
#> 3 1.75         35 0.01780     3.09    1.240    0.718     2.08     1.9      NA
#> 4 1.63         35 0.02000     2.55    1.290    0.549     2.35     1.8      NA
#> 5 1.85         75 0.01480     2.17    1.350    0.428     1.97     1.5      NA
#> 6 1.80         85 0.00962     1.89    1.630    0.609     2.95     2.0      NA
#>   ph_h2o cec_sum ca_exch mg_exch k_exch na_exch fe_ox al_ox ph_h2o_assumed
#> 1    7.0      NA      NA      NA     NA      NA    NA    NA          FALSE
#> 2    7.4      NA      NA      NA     NA      NA    NA    NA          FALSE
#> 3    7.7      NA      NA      NA     NA      NA    NA    NA          FALSE
#> 4    8.3      NA      NA      NA     NA      NA    NA    NA          FALSE
#> 5    8.6      NA      NA      NA     NA      NA    NA    NA          FALSE
#> 6    8.9      NA      NA      NA     NA      NA    NA    NA          FALSE
#>   bs_sum_pct hue_moist value_moist chroma_moist
#> 1         NA      10YR         4.0            3
#> 2         NA      10YR         3.5            4
#> 3         NA      10YR         4.0            4
#> 4         NA      10YR         5.0            4
#> 5         NA      10YR         5.0            4
#> 6         NA      2.5Y         5.0            3
```
