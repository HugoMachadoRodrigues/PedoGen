# pg_obs_design(): get measured horizons ready to compare

**In one line.** Turns a table of horizons into what a fit needs: the
weights of each horizon, the profile it belongs to, and the values that
can be used.

\
`d`` ``<-`` `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, ``grid``)``   ``# obs: profile, top, bottom (cm) and variables`\
`d``$``W``          ``# [horizons, layers]: the weights of pg_horizon_weights()`\
`d``$``profile``    ``# the profile of each horizon, 1 to B`\
`d``$``values``     ``# one tensor per variable, NA where there is nothing to compare`

## The equations

For a horizon \\(h\\) of profile \\(b(h)\\) the simulated counterpart is
a weighted mean of the layers, \\(\hat{y}\_h = \sum_i
W\_{hi}\\,x\_{b(h),i}\\). Errors are then taken on a scale \\(g_v\\)
that suits each variable:

\\\[ r\_{hv} = \frac{g_v(\hat{y}\_{hv}) - g_v(y\_{hv})}{\sigma_v},
\qquad g_v(y) = \begin{cases} \ln y & \text{most variables} \\\\\[2pt\]
\ln(1 + y/1000) & \Delta^{14}\mathrm{C} \\\\\[4pt\] \ln\dfrac{y}{100 -
y} & \text{fine clay.}\end{cases} \\\]

The design marks as missing every value that \\(g_v\\) cannot take. The
residuals themselves are formed by
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md).

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(y\_{hv}\\) | measured value of variable \\(v\\) in horizon \\(h\\) | below | column of `obs` |
| \\(W\_{hi}\\) | share of horizon \\(h\\) in layer \\(i\\) | 1 | computed |
| \\(b(h)\\) | profile of the horizon | index | `obs$profile` |
| \\(\sigma_v\\) | error on the scale of \\(g_v\\), set in [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md) | 1 | 0.1 |

Symbols. {.table .table .pedo}

## What it looks like

![Eleven profiles of the Cowlitz River chronosequence, 0.25 to 1200
kyr.](pg_obs_design_files/figure-html/figure-1.png)

Eleven profiles of the Cowlitz River chronosequence, 0.25 to 1200 kyr.

## In numbers

| Column | Unit | Error scale | Missing when |
|:---|:---|:---|:---|
| `soc`, `clay`, `primary`, `iron` | kg m⁻³ | \\(\ln y\\) | \\(y \le 0\\) |
| `bs`, `esp` | % of the CEC | \\(\ln y\\) | \\(y \le 0\\) |
| `ph` | pH | \\(\ln y\\) | \\(y \le 0\\) |
| `weatherable` | any ratio | \\(\ln y\\), less its profile mean | \\(y \le 0\\) |
| `d14c` | ‰ | \\(\ln(1 + y/1000)\\) | \\(y \le -1000\\) |
| `fine_clay_pct` | % of the clay | \\(\ln\\,\[y/(100-y)\]\\) | \\(y \le 0\\) or \\(y \ge 100\\) |

Variables a design knows. {.table .table .pedo}

In this example the table has 62 horizons, and gives:

| Column | Horizons used | Share (%) | Profiles with a value |
|:-------|--------------:|----------:|----------------------:|
| `soc`  |            27 |        44 |                    11 |
| `clay` |            58 |        94 |                    11 |
| `bs`   |            54 |        87 |                    11 |
| `ph`   |            57 |        92 |                    11 |

Values used in the example. {.table .table .pedo}

## Checked

| Check                                          |    Result |
|:-----------------------------------------------|----------:|
| Sum of the weights of each horizon against one |   1.8e-15 |
| Weights against pg_horizon_weights()           |     exact |
| Clay values above 0 in the table, and used     | 58 and 58 |
| Kept of clay 100, 0, 150                       |         2 |
| Kept of Δ¹⁴C −200, −1000, 50                   |         2 |
| Kept of fine clay 40, 100, 0                   |         1 |

Numerical checks. {.table .table .pedo}

## Try it

\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``2``)``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``20``, ``0``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``20``, ``60``, ``30``)``,`\
`                  soc ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``20``, ``5``, ``NA``)``, clay ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``80``, ``0``, ``90``)``)`\
`d`` ``<-`` `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)``)`\
`` #> Warning: 1 value(s) of `clay` at or below 0 treated as missing. ``\
[`dim`](https://rdrr.io/r/base/dim.html)`(``d``$``W``)`\
`#> [1]  3 10`\
`num``(``d``$``values``$``clay``)`\
`#> [1] 80 NA 90`

A zero cannot be compared on a log scale, so it becomes a missing value,
with a warning. Horizons deeper than the grid are an error: cut them at
the depth of the column first.

## Where next

[`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)
prepares the units before;
[`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)
applies the design to a simulation;
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
calls both.

## References

- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
