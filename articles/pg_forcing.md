# pg_forcing(): the climate and the water table

**In one line.** Holds what drives a soil from outside: temperature,
percolation, rain, and the water table when there is one.

\
[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``25``)``, perc ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.2``, ``0.6``)``, B ``=`` ``2``)``   ``# two climates, two soils`

## The equations

The forcing is not fitted. It enters the rates of the model through two
factors, equal to one at 10 °C and at \\(q\_\mathrm{ref}\\):

\\\[ f_T = \exp\\!\left\[-\frac{E_a}{R}\left(\frac{1}{T + 273.15} -
\frac{1}{283.15}\right)\right\], \qquad f_q = \frac{q}{q\_\mathrm{ref}}
. \\\]

Minerals weather at \\(k_w f_T\\), clay is mobilised at \\(k_d f_q\\),
and kaolinite and gibbsite form at a rate proportional to \\(f_T f_q\\).
A water table given in \\(M\\) equal periods, \\(w_1, \dots, w_M\\), is
summarised by its mid-depth and its half-range:

\\\[ \bar w = \tfrac12\left(\max_m w_m + \min_m w_m\right), \qquad a =
\tfrac12\left(\max_m w_m - \min_m w_m\right). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(T\\) | mean annual temperature, `temp` | °C | 15 |
| \\(q\\) | percolation below the roots, `perc`; \\(q\_\mathrm{ref}\\) = 0.3 | m yr⁻¹ | 0.3 |
| \\(P\\) | annual precipitation, `prec` (at least \\(q\\)) | m yr⁻¹ | none |
| \\(c_v\\) | variation of \\(P\\) between years, `prec_cv` | none | none |
| \\(\bar w\\), \\(a\\) | water table: mid-depth `wt`, half-range `wt_amp` | m | none, 0 |
| \\(w_m\\) | water table by period, `wt_months` | m | none |
| \\(E_a\\) | activation energy of weathering, a parameter | kJ mol⁻¹ | 60 |

Symbols. {.table .table .pedo}

## What it looks like

One simulation of 63 soils: the same parent material and the same age
under every combination of nine temperatures and seven percolations.

![63 soils of 20 kyr, from 5 to 25 °C and from 100 to 700 mm of
percolation.](pg_forcing_files/figure-html/figure-1.png)

63 soils of 20 kyr, from 5 to 25 °C and from 100 to 700 mm of
percolation.

The largest ratio is in the coldest, wettest corner: water strips the
topsoil, and little new clay forms there to replace what left.

## In numbers

Four climates and what they do to the rates. The percolation comes from
the rain with
[`pg_percolation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md):

| Climate | \\(T\\) (°C) | Rain (mm yr⁻¹) | \\(q\\) (mm yr⁻¹) | Weathering, \\(f_T\\) | Clay moved, \\(f_q\\) | Kaolinite, \\(f_T f_q\\) |
|:---|---:|---:|---:|---:|---:|---:|
| Boreal | 2 | 600 | 293 | 0.48 | 0.98 | 0.47 |
| Temperate | 10 | 900 | 393 | 1.00 | 1.31 | 1.31 |
| Mediterranean | 16 | 500 | 45 | 1.70 | 0.15 | 0.25 |
| Humid tropical | 25 | 2200 | 826 | 3.60 | 2.75 | 9.92 |

Four example climates and their factors. {.table .table .pedo}

## Checked

| Check | Result |
|:---|---:|
| \\(f_T\\) against the weathering rate of the package | 2.2e-16 |
| \\(f_q\\) against the clay mobilised in a year | 1.5e-12 |
| \\(d\ln k/dT = E_a/(R\\,T^2)\\), by backpropagation | 3.3e-16 |
| Monthly water table, \\(\bar w\\) and \\(a\\) (m) | 1.35 and 1.15, by hand 1.35 and 1.15 |

Numerical checks. {.table .table .pedo}

The factor \\(f_q\\) has no upper limit and \\(f_T\\) knows only the
mean annual temperature: frost, drought and seasons do not enter the
weathering rate.

## An example

A water table that is high in winter and deep in summer, month by month:

\
`f`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` ``0.2``,`\
`                wt_months ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.2``, ``0.2``, ``0.3``, ``0.6``, ``1.2``, ``2.5``, ``2.5``, ``2.5``, ``2.5``, ``1.5``, ``0.6``, ``0.3``)``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``mid_depth ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``f``$``wt``)``, half_range ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``f``$``wt_amp``)``)`\
`#>  mid_depth half_range `\
`#>       1.35       1.15`\
[`names`](https://rdrr.io/r/base/names.html)`(``f``)`\
`#> [1] "temp"      "perc"      "wt"        "wt_amp"    "wt_months"`\
[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.5``, prec ``=`` ``0.4``)``   ``# less rain than percolation`\
`#> Error:`\
`` #> ! `prec` must be at least `perc`. ``

## Where next

[`pg_percolation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)
estimates \\(q\\) from the climate;
[`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)
and
[`pg_illuviation_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)
use the forcing;
[`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)
reads the water table; see
[`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md).

## References

- Jenny H (1941). *Factors of Soil Formation: A System of Quantitative
  Pedology*. McGraw-Hill, New York.
- White AF, Blum AE (1995). Effects of climate on chemical weathering in
  watersheds. *Geochimica et Cosmochimica Acta* 59, 1729–1747.
  [doi](https://doi.org/10.1016%2F0016-7037%2895%2900078-E)
