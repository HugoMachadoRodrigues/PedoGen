# pg_textural_ratio(): how strong is the textural B

**In one line.** The largest clay content of the subsoil over the mean
clay content of the topsoil.

\
[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``sim``)``                   ``# one value per soil; 1 means no contrast`\
[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``sim``, surface ``=`` ``0.3``)``    ``# with a topsoil of 30 cm`

## The equation

With \\(n_s = \mathrm{round}(z_s/\Delta z)\\) layers in a topsoil of
thickness \\(z_s\\),

\\\[ R = \frac{\displaystyle\max\_{i \> n_s}
C_i}{\displaystyle\frac{1}{n_s}\sum\_{i \le n_s} C_i}. \\\]

It is a ratio of masses of clay, so the density cancels. It is
differentiable: a change of clay acts through the topsoil layers and the
one layer \\(m\\) that holds the maximum,

\\\[ \frac{\partial R}{\partial C_i} = \begin{cases} -R/(n_s\\,\bar C_s)
& i \le n_s \\\\ 1/\bar C_s & i = m \\\\ 0 &
\text{elsewhere,}\end{cases} \qquad\qquad \sum_i C_i\\,\frac{\partial
R}{\partial C_i} = 0 . \\\]

| Symbol         | Meaning                                    | Unit   | Default  |
|:---------------|:-------------------------------------------|:-------|:---------|
| \\(C_i\\)      | clay of layer \\(i\\)                      | kg m⁻³ | state    |
| \\(z_s\\)      | thickness of the topsoil, `surface`        | m      | 0.2      |
| \\(\bar C_s\\) | mean clay of the topsoil                   | kg m⁻³ | computed |
| \\(m\\)        | layer below the topsoil with the most clay | none   | computed |
| \\(R\\)        | textural ratio                             | none   | computed |

Symbols. {.table .table .pedo}

## What it looks like

![Left: how the ratio is read. Right: how it grows with age and
water.](pg_textural_ratio_files/figure-html/figure-1.png)

Left: how the ratio is read. Right: how it grows with age and water.

## In numbers

When does the ratio pass 1.2, the clay increase of an argillic horizon
where the layer above has 15 to 40 % clay (Soil Survey Staff 2014)? The
time is read from the curves above and from the same soils mixed ten
times less. This topsoil has about 6 % clay, for which the same key asks
for 3 % more clay instead of a ratio, so read 1.2 as a common mark and
not as a diagnosis.

| Percolation (mm yr⁻¹) | Default mixing | Mixing / 10 | \\(R\\) at 10 kyr | \\(R\\) at 100 kyr |
|---:|---:|---:|---:|---:|
| 100 | 11.3 kyr | 5.1 kyr | 1.18 | 2.35 |
| 300 | 1.7 kyr | 1.2 kyr | 1.81 | 7.84 |
| 600 | under 1 kyr | under 1 kyr | 3.11 | 25.84 |

Time to a ratio of 1.2. {.table .table .pedo}

The ratio is only one part of a diagnosis. The definitions also ask how
thick the horizon is, how sharp the increase is and whether there are
clay films, and the minimum changes with the system and with the clay
content.
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
tests them. The defaults were chosen for soils of about 10 kyr: ratios
as large as those of the last column at 600 mm are an extrapolation.

## Checked

| Check                                                 |  Result |
|:------------------------------------------------------|--------:|
| Against the definition, by hand                       | 1.1e-16 |
| A uniform column                                      |       1 |
| Clay ten times larger, same ratio                     | 2.2e-16 |
| Gradient against the formula                          | 3.3e-16 |
| \\(\sum_i C_i\\,\partial R / \partial C_i\\)          | 0.0e+00 |
| Change of \\(R\\) at 10 kyr from 100 to 200 steps (%) |    0.14 |

Numerical checks. {.table .table .pedo}

## An example

Which way to push a soil towards a stronger textural B? The sign of the
gradient says it:

\
`# % change of the ratio for 1 % more of each parameter`\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`for`` ``(``n`` ``in`` `[`c`](https://rdrr.io/r/base/c.html)`(``"kd"``, ``"phi"``, ``"D0"``, ``"kw"``)``)`` ``raw``[[``n``]``]``$``requires_grad_``(``TRUE``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, ``g``, years ``=`` ``1e4``, steps ``=`` ``100``)`\
`r`` ``<-`` `[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``sim``)`\
`r``$``log``(``)``$``backward``(``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``raw``[`[`c`](https://rdrr.io/r/base/c.html)`(``"kd"``, ``"phi"``, ``"D0"``, ``"kw"``)``]``, ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``$``grad``)``)``, ``2``)`\
`#>    kd   phi    D0    kw `\
`#>  0.60 -0.36 -0.16 -0.09`

## Where next

[`pg_illuviation_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)
moves the clay;
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
tests the full definitions;
[`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md)
and
[`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md)
carry on from here.

## References

- Soil Survey Staff (2014). *Keys to Soil Taxonomy*, 12th ed. USDA
  Natural Resources Conservation Service, Washington, DC.
