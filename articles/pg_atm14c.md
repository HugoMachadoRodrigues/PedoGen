# pg_atm14c(): radiocarbon of the air since 1850

**In one line.** The Δ¹⁴C of atmospheric CO₂ in any year, for the north,
the tropics or the south.

\
[`pg_atm14c`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)`(``year``, zone ``=`` ``"NH"``)``   ``# per mil; zone is "NH", "tropics" or "SH"`

## The equation

The record is a table of annual values \\(\Delta_k\\) at mid-year
\\(t_k\\), joined by straight lines:

\\\[ \Delta(t) = \begin{cases} 0 & t \< t_1 = 1850.5\\\\\[2pt\]
\Delta_k +
\dfrac{t-t_k}{t\_{k+1}-t_k}\left(\Delta\_{k+1}-\Delta_k\right) & t_k \le
t \le t\_{k+1}\\\\\[2pt\] \Delta_K & t \> t_K = 2025.5 . \end{cases}
\\\]

The model takes the fraction modern of the carbon input from it, \\(F =
1 + \Delta/1000\\).

| Year | Value |
|:---|:---|
| before 1850.5 | 0, the standard |
| 1850.5 to 2015.5 | annual means, Graven et al. (2017) |
| 2015.5 to 2020.5 | straight line between the two sources |
| 2020.5 to 2025.5 | projection, Sierra (2018); tropics: mean of north and south |
| after 2025.5 | the last value |

Where the values come from. {.table .table .pedo}

The zones are north of 30° N, 30° N to 30° S, and south of 30° S.

## What it looks like

![The bomb peak, and the dilution by fossil carbon before
it.](pg_atm14c_files/figure-html/figure-1.png)

The bomb peak, and the dilution by fossil carbon before it.

Most tests were in the northern hemisphere and put the ¹⁴C there first;
the south follows, later and lower. Within a decade the zones are alike.
After the peak the excess leaves the air for the ocean and the
biosphere, and fossil CO₂ dilutes what remains.

## In numbers

| Year | North | Tropics | South |
|-----:|------:|--------:|------:|
| 1900 |    -3 |      -6 |    -9 |
| 1950 |   -25 |     -25 |   -25 |
| 1955 |    -8 |      -6 |   -11 |
| 1960 |   212 |     200 |   186 |
| 1964 |   836 |     672 |   521 |
| 1970 |   529 |     519 |   506 |
| 1980 |   264 |     272 |   275 |
| 1990 |   152 |     155 |   148 |
| 2000 |    88 |      91 |    87 |
| 2010 |    42 |      44 |    44 |
| 2020 |     0 |       4 |     8 |

Δ¹⁴C of the air at mid-year (‰). {.table .table .pedo}

The peak and the pace of the decline, from a regression of
\\(\ln\Delta\\) on time over 1970 to 2000, \\(\Delta \propto
e^{-t/\tau}\\):

| Zone    | Peak year | Peak (‰) | \\(F\\) at the peak | \\(\tau\\) (yr) | \\(R^2\\) |
|:--------|----------:|---------:|--------------------:|----------------:|----------:|
| North   |      1964 |      836 |                1.84 |            16.9 |     0.997 |
| Tropics |      1965 |      698 |                1.70 |            17.3 |     0.997 |
| South   |      1965 |      637 |                1.64 |            16.9 |     0.997 |

Peak and decline by zone. {.table .table .pedo}

The excess fell by 1/e in about 17 years, against 8267 for radioactive
decay: it was moved, not lost. That fast pulse is what makes ¹⁴C a
tracer of soil carbon that turns over in years to decades (Trumbore
2000).

## Checked

| Check                                                   |         Result |
|:--------------------------------------------------------|---------------:|
| Halfway between two mid-years, against their mean       |          exact |
| Tropics after 2020, against the mean of north and south |          exact |
| Before 1850, all zones (‰)                              |              0 |
| In 2100, against the value of 2025.5                    |          exact |
| Step at 1850.5: north, tropics, south (‰)               | -2.3, -4, -5.8 |

Numerical checks. {.table .table .pedo}

The last row is a small jump from 0, the pre-industrial standard, to the
first value of the record.

## Try it

\
[`pg_atm14c`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)`(`[`c`](https://rdrr.io/r/base/c.html)`(``1900``, ``1963.5``, ``2000``, ``2020``)``)`\
`#> [1]  -2.900000 718.300000  91.200000   1.603802`\
[`pg_atm14c`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)`(``1963.5``, `[`c`](https://rdrr.io/r/base/c.html)`(``"NH"``, ``"tropics"``, ``"SH"``)``)`\
`#> [1] 718.3 474.3 330.6`

## Limits

The values from 2020 are a projection, and those after 2025 a constant.
Hua et al. (2022) compiled the measured record for 1950 to 2019; the
package does not use it.

## Where next

Give the year of sampling to `pg_forcing(year = , zone = )` and
[`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)
returns the soil with its bomb carbon; see
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md).

## References

The two sources are read as distributed by the International Soil
Radiocarbon Database (Lawrence et al. 2020).

- Graven H, Allison CE, Etheridge DM, et al. (2017). Compiled records of
  carbon isotopes in atmospheric CO₂ for historical simulations in
  CMIP6. *Geoscientific Model Development* 10, 4405–4417.
  [doi](https://doi.org/10.5194%2Fgmd-10-4405-2017)
- Hua Q, Turnbull JC, Santos GM, et al. (2022). Atmospheric radiocarbon
  for the period 1950–2019. *Radiocarbon* 64, 723–745.
  [doi](https://doi.org/10.1017%2FRDC.2021.95)
- Lawrence CR, Beem-Miller J, Hoyt AM, et al. (2020). An open-source
  database for the synthesis of soil radiocarbon data: ISRaD version
  1.0. *Earth System Science Data* 12, 61–76.
  [doi](https://doi.org/10.5194%2Fessd-12-61-2020)
- Sierra CA (2018). Forecasting atmospheric radiocarbon decline to
  pre-bomb values. *Radiocarbon* 60, 1055–1066.
  [doi](https://doi.org/10.1017%2FRDC.2018.33)
- Trumbore S (2000). Age of soil organic matter and soil respiration:
  radiocarbon constraints on belowground C dynamics. *Ecological
  Applications* 10, 399–411.
  [doi](https://doi.org/10.1890%2F1051-0761%282000%29010%5B0399%3AAOSOMA%5D2.0.CO%3B2)
