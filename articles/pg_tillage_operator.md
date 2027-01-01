# pg_tillage_operator(): the plough mixes the topsoil

**In one line.** The matrix that homogenises the soil above the plough
depth, for any plough depth and any state variable.

\
`op`` ``<-`` `[`pg_tillage_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)`(``z_till``, ``grid``)``   ``# [profiles, layers, layers]`\
[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``op``, ``x``)``                 ``# x after one pass of the plough`

## The equations

A share \\(s_i\\) of layer \\(i\\) lies above the plough depth. That
share takes the mean of the ploughed layer; the rest stays:

\\\[ s_i = \min\\!\left(1, \max\\!\left(0, \frac{z\_\mathrm{till} -
z\_{i}^\mathrm{top}}{\Delta z}\right)\right), \qquad x_i' = (1 -
s_i)\\,x_i + s_i\\,\bar x, \qquad \bar x = \frac{\sum_j s_j x_j}{\sum_j
s_j}. \\\]

As a matrix, with \\(S = \sum_j s_j\\) the number of ploughed layers:

\\\[ x' = \mathbf{T} x, \qquad \mathbf{T} = \mathbf{I} -
\mathrm{diag}(s) + \frac{s\\,s^\top}{S}. \\\]

\\(\mathbf{T}\\) is symmetric and its rows and columns sum to one. The
columns conserve mass; the rows keep a uniform soil uniform, and no
layer can leave the range of the values it started from.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(z\_\mathrm{till}\\) | plough depth, `z_till` | m | 0 (no tillage) |
| \\(z_i^\mathrm{top}\\), \\(\Delta z\\) | top and thickness of layer \\(i\\) | m | from `grid` |
| \\(s_i\\) | share of layer \\(i\\) above the plough depth | 0 to 1 | computed |
| \\(x_i\\) | any state variable: carbon, clay, bases | per m³ | state |

Symbols. {.table .table .pedo}

## What it looks like

![A 22 cm plough on 5 cm layers: the fifth layer is cut at 2 cm of its
5.](pg_tillage_operator_files/figure-html/figure-1.png)

A 22 cm plough on 5 cm layers: the fifth layer is cut at 2 cm of its 5.

## In numbers

With \\(m\\) whole layers and one cut layer of share \\(s\\), the first
pass makes the whole layers equal. After it, each pass multiplies the
difference between the cut layer and the others by

\\\[ \lambda = (1 - s)\\,\frac{m}{m + s}. \\\]

A plough that stops on a layer limit cuts none, and one pass is enough.

| Plough depth (cm) | 0-5 cm before (kg m⁻³) | 0-5 cm after (kg m⁻³) | Change (%) | 15-20 cm after (kg m⁻³) | \\(\lambda\\) |
|---:|---:|---:|---:|---:|---:|
| 18 | 46.2 | 31.5 | -31.9 | 25.7 | 0.33 |
| 20 | 46.2 | 30.0 | -35.1 | 30.0 | none |
| 22 | 46.2 | 28.4 | -38.6 | 28.4 | 0.55 |
| 25 | 46.2 | 26.4 | -42.8 | 26.4 | none |
| 28 | 46.2 | 24.5 | -46.9 | 24.5 | 0.36 |
| 30 | 46.2 | 23.5 | -49.2 | 23.5 | none |

One pass at six plough depths. {.table .table .pedo}

## An example, with its gradient

The operator is piecewise linear in the plough depth, so the depth can
be estimated. While the plough cuts layer \\(c\\), the surface moves
with \\(\partial \bar x / \partial z\_\mathrm{till} = (x_c - \bar x) /
(S\\,\Delta z)\\):

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``0.6``, ``0.05``)`\
`carbon`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``lambda ``=`` ``0.15``)``$``lambda``, ``g``)`` ``*`` ``8`\
`depth`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``z_till ``=`` ``0.22``)``$``z_till``$``requires_grad_``(``TRUE``)`\
`y`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(`[`pg_tillage_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)`(``depth``, ``g``)``, ``carbon``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``y``[``1``, ``1``:``6``]``)``, ``2``)`\
`#> [1] 28.39 28.39 28.39 28.39 18.66  8.73`\
`y``[``1``, ``1``]``$``backward``(``)`\
[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``depth``$``grad``)``   ``# kg C m-3 at the surface per m of plough depth`\
`#> [1] -73.66605`

## Checked

| Check | Result |
|:---|---:|
| Mass before and after 5 passes | 3.3e-16 |
| Largest error of the row and column sums | 1.1e-16 |
| Plough on a layer limit: second pass changes | 1.4e-16 |
| \\(\lambda\\) measured, passes 3 to 4 | 0.5455, equation 0.5455 |
| \\(\lambda\\) as an eigenvalue of \\(\mathbf{T}\\) | 0.5455 |
| Gradient against \\((x_c - \bar x)/(S\\,\Delta z)\\) | 1.0e-15 |

Numerical checks. {.table .table .pedo}

## Limits

One time step is one ploughing, whatever its length: use yearly steps
when tillage is on. The operator moves soil only up and down. On a slope
the plough also moves it downhill (Govers et al. 1994), which is not
represented here.

## Where next

[`pg_aggregate_release()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md)
gives the carbon that the plough exposes,
[`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
sets the depth for a crop, and
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
puts both in a soil.

## References

- Govers G, Vandaele K, Desmet P, Poesen J, Bunte K (1994). The role of
  tillage in soil redistribution on hillslopes. *European Journal of
  Soil Science* 45, 469–478.
  [doi](https://doi.org/10.1111%2Fj.1365-2389.1994.tb00532.x)
