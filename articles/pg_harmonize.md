# pg_harmonize(): horizon percentages to model units

**In one line.** Turns organic carbon and clay in per cent of the mass
into kilograms per cubic metre of soil, and fills missing bulk
densities.

\
[`pg_harmonize`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)`(``horizons``, ``profile``, ``oc``, ``clay``, ``bd``, ``coarse``)`\
`# the same table with soc and clay (kg/m3), bd_used and bd_filled`

## The equations

\\\[ x\\,\[\mathrm{kg\\,m^{-3}}\] =
\frac{c}{100}\\;\cdot\\;1000\\,\rho\\;\cdot\left(1 -
\frac{g}{100}\right). \\\]

A missing bulk density takes the first value there is, from the closest
to the most general:

\\\[ \rho_h = \begin{cases} \rho_h & \text{measured} \\\\
\mathrm{median}\\{\rho_j : j \in \text{same profile}\\} &
\text{else, if the profile has any} \\\\ \mathrm{median}\\{\rho_j :
\text{all horizons}\\} & \text{else, if the table has any} \\\\ \rho_0 &
\text{otherwise.}\end{cases} \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(c\\) | organic carbon or clay (`oc`, `clay`) | % of mass | column |
| \\(\rho\\) | bulk density (`bd`) | g cm⁻³ | column |
| \\(g\\) | coarse fragments (`coarse`), 0 where missing | % of volume | none |
| \\(\rho_0\\) | bulk density of last resort (`bd_default`) | g cm⁻³ | 1.4 |
| \\(x\\) | concentration in the soil (`soc`, `clay`) | kg m⁻³ | returned |

Symbols. {.table .table .pedo}

## What it looks like

![Horizons of the Transition chronosequence, USGS Bulletin
1590.](pg_harmonize_files/figure-html/figure-1.png)

Horizons of the Transition chronosequence, USGS Bulletin 1590.

## In numbers

| Chronosequence | Horizons | Density filled (%) | Bulk density (g cm⁻³) | Stones (%) | Clay (%) | Clay (kg m⁻³) |
|:---|---:|---:|---:|---:|---:|---:|
| Basin | 78 | 1 | 1.56 | 30 | 16 | 152 |
| Colorado alpine gneiss | 27 | 100 | 1.40 | 75 | 8 | 35 |
| Cowlitz River | 66 | 39 | 1.31 | not measured | 24 | 296 |
| Honcut | 163 | 10 | 1.70 | 0 | 22 | 349 |
| Kane fan | 78 | 28 | 1.60 | 28 | 24 | 232 |
| Merced | 151 | 23 | 1.67 | 0 | 10 | 141 |
| Mountain-front | 61 | 25 | 1.75 | 35 | 10 | 108 |
| Transition | 88 | 24 | 1.67 | 40 | 15 | 159 |
| Ventura | 53 | 0 | 1.63 | 0 | 21 | 315 |

Nine chronosequences, medians of their horizons. {.table .table .pedo}

The gneiss soils of Colorado have no bulk density at all, so the default
is used throughout. The stocks computed there are only as good as that
guess.

## Checked

| Check                                                      |    Result |
|:-----------------------------------------------------------|----------:|
| Clay against the equation                                  |     exact |
| Measured densities left as they are                        |       yes |
| Filled in a profile with 1.2 and 1.7 (median 1.45)         |      1.45 |
| Filled in a profile with none (1.2, 1.7 and 1.8 elsewhere) |      1.70 |
| Filled in a table with none (default 1.4)                  |      1.40 |
| Horizons before and after                                  | 88 and 88 |

Numerical checks. {.table .table .pedo}

## Try it

\
`x`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"a"``, ``"a"``, ``"b"``)``, oc_pct ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``0.5``, ``1``)``,`\
`                clay_pct ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``20``, ``15``)``, bd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1.2``, ``NA``, ``NA``)``, stones ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``30``, ``NA``)``)`\
[`pg_harmonize`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)`(``x``, coarse ``=`` ``"stones"``)`\
`#>   profile oc_pct clay_pct  bd stones bd_filled bd_used  soc clay`\
`#> 1       a    2.0       10 1.2      0     FALSE     1.2 24.0  120`\
`#> 2       a    0.5       20  NA     30      TRUE     1.2  4.2  168`\
`#> 3       b    1.0       15  NA     NA      TRUE     1.2 12.0  180`

The error of the density goes straight into the result: \\(\partial \ln
x / \partial \ln \rho = 1\\), so a density 10 % too high gives a stock
10 % too high. Harmonise one site at a time, because the last median is
taken over the whole table.

## Where next

[`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
takes the table from here;
[`vignette("own-profiles")`](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.md)
starts from two CSV files.

## References

- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
