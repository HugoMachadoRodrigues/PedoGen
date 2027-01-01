# pg_land_use_ranges(): published ranges of the settings

**In one line.** The central value, the range and the source of each
setting of the cropland and pasture presets.

\
[`pg_land_use_ranges`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)`(``"cropland"``)``   ``# use, setting, central, low, high, unit, source`

## The equations

Each setting \\(j\\) has a range \\(\[a_j, b_j\]\\) and a central value
\\(c_j\\), the one in the preset. Read as a uniform prior, the range has

\\\[ \mathbb{E}\[x_j\] = \frac{a_j + b_j}{2}, \qquad \mathrm{sd}\[x_j\]
= \frac{b_j - a_j}{\sqrt{12}}, \qquad r_j = \frac{c_j - a_j}{b_j - a_j}.
\\\]

The position \\(r_j\\) says where the preset sits: 0 at the low end, 1
at the high end, ½ in the middle. To see what a range is worth, move one
setting to each end and keep the others at the preset. With \\(Y\\) the
result against the native soil,

\\\[ \Delta_j^- = Y(c_1, \dots, a_j, \dots) - Y(c), \qquad \Delta_j^+ =
Y(c_1, \dots, b_j, \dots) - Y(c). \\\]

## What it looks like

![One soil of 5000 years, 100 years after conversion to
cropland.](pg_land_use_ranges_files/figure-html/figure-1.png)

One soil of 5000 years, 100 years after conversion to cropland.

## In numbers

| Setting | Unit | Preset | Range | Mean | sd | Carbon (points) | Bases (points) |
|:---|:---|---:|---:|---:|---:|---:|---:|
| Erosion | mm yr⁻¹ | 0.00 | 0 to 1.54 | 0.770 | 0.445 | -17.5 to 0.0 | -0.6 to 0.0 |
| Carbon input | multiplier | 0.80 | 0.6 to 1 | 0.800 | 0.115 | -5.4 to 5.4 | -1.6 to 1.7 |
| Decay | multiplier | 1.21 | 1 to 1.29 | 1.145 | 0.084 | -1.8 to 5.0 | -1.4 to 0.5 |
| Plough depth | m | 0.25 | 0.2 to 0.3 | 0.250 | 0.029 | -2.3 to 2.5 | -0.5 to 0.7 |
| Fauna | multiplier | 0.40 | 0.34 to 0.85 | 0.595 | 0.147 | -0.8 to 0.1 | 0.0 to 0.0 |
| Percolation | multiplier | 1.30 | 1 to 2 | 1.500 | 0.289 | 0.0 to 0.0 | -7.0 to 3.4 |
| Harvest export | molc m⁻² yr⁻¹ | 0.19 | 0.07 to 0.26 | 0.165 | 0.055 | 0.0 to 0.0 | -10.1 to 17.4 |
| Fertiliser | molc m⁻² yr⁻¹ | 0.12 | 0 to 0.19 | 0.095 | 0.055 | 0.0 to 0.0 | -28.2 to 16.4 |
| Nitrate | molc m⁻² yr⁻¹ | 0.41 | 0.21 to 0.41 | 0.310 | 0.058 | 0.0 to 0.0 | 0.0 to 0.0 |

Cropland: ranges and what they change. {.table .table .pedo}

The last two columns are \\(\Delta_j^-\\) and \\(\Delta_j^+\\), from the
lower to the higher. Percolation, export, fertiliser and nitrate do not
touch the carbon in this model. Nitrate changes nothing here because the
soil is dry (100 mm of percolation) and the water, not the setting,
limits it. The preset changes the topsoil carbon by -36.9 %; with
erosion at its high end the change is -54.4 %.

## An example

Every number comes with its source:

\
`r`` ``<-`` `[`pg_land_use_ranges`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)`(``"cropland"``)`\
`r``[``r``$``setting`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`c`](https://rdrr.io/r/base/c.html)`(``"till"``, ``"erosion"``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``"setting"``, ``"central"``, ``"low"``, ``"high"``, ``"unit"``)``]`\
`#>    setting central low high    unit`\
`#> 6     till    0.25 0.2 0.30       m`\
`#> 11 erosion    0.00 0.0 1.54 mm yr-1`\
[`writeLines`](https://rdrr.io/r/base/writeLines.html)`(`[`strwrap`](https://rdrr.io/r/base/strwrap.html)`(``r``$``source``[``r``$``setting`` ``==`` ``"erosion"``]``, ``80``)``)`\
`#> Level fields 0; conventionally tilled fields erode at a median 1.54 mm yr-1`\
`#> (448 measurements), conservation agriculture 0.082, native vegetation 0.013`\
`#> (Montgomery 2007)`

## Checked

| Check                                          |   Result |
|:-----------------------------------------------|---------:|
| Settings where the preset is the central value | 22 of 22 |
| Central values inside their range              | 22 of 22 |
| Settings with a source                         | 22 of 22 |
| Cropland settings with a range                 |  9 of 11 |
| Pasture settings with a range                  |  3 of 11 |

Numerical checks. {.table .table .pedo}

## Limits

A setting with no published multiplier keeps the native value and has no
range: it is unknown, not certain. The ranges are ends reported by
different studies, not confidence intervals of the same level. One
setting at a time says nothing about interactions.

## Where next

[`pg_land_use_draws()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)
samples all the ranges together;
[`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
holds the presets;
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
discusses each value.

## References

The `source` column names the study behind each value. Among them:

- Bolinder MA, Janzen HH, Gregorich EG, Angers DA, VandenBygaart AJ
  (2007). An approach for estimating net primary productivity and annual
  carbon inputs to soil for common agricultural crops in Canada.
  *Agriculture, Ecosystems & Environment* 118, 29–42.
  [doi](https://doi.org/10.1016%2Fj.agee.2006.05.013)
- Briones MJI, Schmidt O (2017). Conventional tillage decreases the
  abundance and biomass of earthworms and alters their community
  structure in a global meta-analysis. *Global Change Biology* 23,
  4396–4419. [doi](https://doi.org/10.1111%2Fgcb.13744)
- Farley KA, Jobbágy EG, Jackson RB (2005). Effects of afforestation on
  water yield: a global synthesis with implications for policy. *Global
  Change Biology* 11, 1565–1576.
  [doi](https://doi.org/10.1111%2Fj.1365-2486.2005.01011.x)
- Montgomery DR (2007). Soil erosion and agricultural sustainability.
  *PNAS* 104, 13268–13272.
  [doi](https://doi.org/10.1073%2Fpnas.0611508104)
- Zhang L, Dawes WR, Walker GR (2001). Response of mean annual
  evapotranspiration to vegetation changes at catchment scale. *Water
  Resources Research* 37, 701–708.
  [doi](https://doi.org/10.1029%2F2000WR900325)
- Zhou M, Butterbach-Bahl K (2014). Assessment of nitrate leaching loss
  on a yield-scaled basis from maize and wheat cropping systems. *Plant
  and Soil* 374, 977–991.
  [doi](https://doi.org/10.1007%2Fs11104-013-1876-9)
