# pg_land_use_draws(): sampling the land-use ranges

**In one line.** Draws \\(n\\) land uses that together cover every
published range evenly, to carry the uncertainty of the settings into
the soil.

\
`# a named list of 20 land uses`\
[`pg_land_use_draws`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)`(``"cropland"``, n ``=`` ``20``, seed ``=`` ``1``)`\
`# the same, with one setting fixed`\
[`pg_land_use_draws`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)`(``"cropland"``, n ``=`` ``20``, seed ``=`` ``1``, erosion ``=`` ``0``)`

## The equations

A Latin hypercube (McKay et al. 1979). The range \\(\[a_j, b_j\]\\) of
setting \\(j\\) is cut in \\(n\\) equal parts, and each part gets one
draw. With \\(\pi_j\\) a random permutation of \\(1, \dots, n\\) and
\\(V\_{ij}\\) uniform on \\((0, 1)\\), all independent:

\\\[ x\_{ij} = a_j + \frac{\pi_j(i) - V\_{ij}}{n}\\,(b_j - a_j), \qquad
i = 1, \dots, n . \\\]

Each \\(x\_{ij}\\) is uniform on its range. Because no part is empty,
three things follow:

\\\[ D_n = \sup_x \big\|\hat F_n(x) - F(x)\big\| \le \frac1n, \qquad
\mathrm{sd}\[\bar x_j\] = \frac{b_j - a_j}{n\sqrt{12\\,n}}, \qquad
\mathrm{sd}\[\rho\_{jk}\] = \frac{1}{\sqrt{n - 1}} . \\\]

\\(D_n\\) is the Kolmogorov-Smirnov distance, of order \\(1/\sqrt n\\)
for independent draws. The mean is \\(n\\) times more precise than with
independent draws. The rank correlation \\(\rho\_{jk}\\) between two
settings has mean zero, but with 20 draws it exceeds ±0.4 for about one
pair in twelve.

## What it looks like

![Bands: 10th to 90th percentiles of 100 draws. Lines: medians. Dashed:
the preset.](pg_land_use_draws_files/figure-html/figure-1.png)

Bands: 10th to 90th percentiles of 100 draws. Lines: medians. Dashed:
the preset.

With erosion drawn from 0 to 1.54 mm yr⁻¹, the median of tilled fields
(Montgomery 2007), the preset, a level field, lies near the edge of the
band. Fix `erosion = 0` and the preset falls inside it. Decide on the
slope before you draw.

## In numbers

The first columns test the draws. The last two rank the settings by
their effect on the carbon after 100 years: the rank correlation
\\(\rho\\), and the coefficient \\(\beta\\) of a linear regression on
all of them, everything standardised. “None” marks a setting that does
not touch the carbon.

| Setting | Mean, given / drawn | sd, given / drawn | \\(D_n\\) | \\(\rho\\) | \\(\beta\\) |
|:---|---:|---:|---:|---:|---:|
| Carbon input | 0.800 / 0.800 | 0.115 / 0.116 | 0.0096 | +0.53 | +0.51 |
| Decay | 1.145 / 1.145 | 0.084 / 0.084 | 0.0100 | -0.03 | -0.29 |
| Fauna | 0.595 / 0.595 | 0.147 / 0.148 | 0.0100 | -0.02 | -0.03 |
| Percolation | 1.500 / 1.500 | 0.289 / 0.290 | 0.0099 | none | none |
| Plough depth (m) | 0.250 / 0.250 | 0.029 / 0.029 | 0.0099 | -0.15 | -0.06 |
| Harvest export (molc m⁻² yr⁻¹) | 0.165 / 0.165 | 0.055 / 0.055 | 0.0100 | none | none |
| Fertiliser (molc m⁻² yr⁻¹) | 0.095 / 0.095 | 0.055 / 0.055 | 0.0099 | none | none |
| Nitrate (molc m⁻² yr⁻¹) | 0.310 / 0.310 | 0.058 / 0.058 | 0.0099 | none | none |
| Erosion (mm yr⁻¹) | 0.770 / 0.771 | 0.445 / 0.447 | 0.0098 | -0.82 | -0.85 |

100 draws of cropland. {.table .table .pedo}

The Kolmogorov-Smirnov test gives a p-value of one for every setting.
That is not luck: it assumes independent draws, and these are more even
than that. Read \\(D_n \le 1/n\\) instead.

Decay looks harmless by \\(\rho\\) and is not by \\(\beta\\). In this
design it is by chance correlated with erosion (\\(\rho\\) = -0.23),
which hides its effect. The regression separates them, with \\(R^2\\) =
0.993.

How many draws are enough? Percentiles of the carbon change, for ten
designs of each size:

| Draws | 10th percentile |      Median | 90th percentile |
|------:|----------------:|------------:|----------------:|
|    10 |     -52.2 ± 1.4 | -45.3 ± 1.3 |     -36.7 ± 2.1 |
|    20 |     -52.4 ± 0.9 | -45.3 ± 0.7 |     -37.1 ± 1.4 |
|    50 |     -52.0 ± 0.9 | -45.5 ± 0.6 |     -37.0 ± 1.3 |

Carbon change (%): mean ± sd over ten designs. {.table .table .pedo}

Twenty draws place the median within about one point. The ends of the
band are less certain.

## An example

\
`d`` ``<-`` `[`pg_land_use_draws`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)`(``"cropland"``, ``5``, seed ``=`` ``1``, erosion ``=`` ``0``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``d``, ``function``(``u``)`` `[`unlist`](https://rdrr.io/r/base/unlist.html)`(``u``[`[`c`](https://rdrr.io/r/base/c.html)`(``"input"``, ``"decay"``, ``"till"``, ``"erosion"``)``]``)``)``, ``3``)`\
`#>         cropland_1 cropland_2 cropland_3 cropland_4 cropland_5`\
`#> input        0.608      0.844      0.787      0.950      0.755`\
`#> decay        1.036      1.173      1.268      1.182      1.096`\
`#> till         0.210      0.267      0.292      0.242      0.234`\
`#> erosion      0.000      0.000      0.000      0.000      0.000`

## Checked

| Check | Result |
|:---|---:|
| Largest \\(D_n\\) over the settings, limit 1/n = 0.01 | 0.00999 |
| Smallest Kolmogorov-Smirnov p-value | 1.000 |
| Parts of the range that hold one draw | 100 to 100 of 100 |
| Rank correlation, 400 designs of 20: mean | +0.004 |
| The same: sd, equation 0.229 | 0.223 |
| The same: share beyond ±0.4, normal law 0.081 | 0.062 |
| sd of the mean input, equation \\((b-a)/(n\sqrt{12n})\\) | 0.001345, 0.001291 |
| Same seed, same draws; random state given back | yes |

Numerical checks. {.table .table .pedo}

## Limits

The uniform law and the independence of the settings are choices, not
findings: the sources give ends, not shapes. The parameters of the soil
itself stay fixed.

## Where next

[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
lists the ranges and their sources;
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
runs the draws as one batch;
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
shows them on a soil with bases.

## References

- McKay MD, Beckman RJ, Conover WJ (1979). A comparison of three methods
  for selecting values of input variables in the analysis of output from
  a computer code. *Technometrics* 21, 239–245.
  [doi](https://doi.org/10.2307%2F1268522)
- Montgomery DR (2007). Soil erosion and agricultural sustainability.
  *PNAS* 104, 13268–13272.
  [doi](https://doi.org/10.1073%2Fpnas.0611508104)
