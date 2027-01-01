# pg_drainage_water_table(): from drainage class to depth

**In one line.** A mean water-table depth for each of the seven natural
drainage classes of a soil description.

\
[`pg_drainage_water_table`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)`(``class``)`\
`# class: 1 (excessively drained) to 7 (very poorly drained); depth in m`

## The mapping

The function is a table, a decreasing step function \\(w(k)\\) from the
class \\(k\\) to a depth in metres:

\\\[ w : \\{1, \dots, 7\\} \to \mathbb{R}^{+}, \qquad w(k) = \big(6,\\;
5,\\; 4,\\; 1.5,\\; 1,\\; 0.5,\\; 0.2\big)\_k , \qquad w(k + 1) \< w(k).
\\\]

The depth then feeds the two functions of a water table, the capillary
rise and the time a layer spends under water:

\\\[ q(k) = q\_\mathrm{cap}\\,e^{-w(k)/z\_\mathrm{cap}}, \qquad s(z, k)
= \frac12 + \frac1\pi \arcsin\\!\left\[\min\\!\left(1, \max\\!\left(-1,
\frac{z - w(k)}{a}\right)\right)\right\]. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(k\\) | drainage class | none | 1 to 7 |
| \\(w\\) | mean depth of the water table | m | the result |
| \\(q\_\mathrm{cap}\\) | rise from a water table at the surface | m yr⁻¹ | 1 |
| \\(z\_\mathrm{cap}\\) | depth over which the rise falls to 1/e | m | 0.5 |
| \\(a\\) | half of the yearly swing, `wt_amp` | m | 0; 0.4 on this page |

Symbols. {.table .table .pedo}

The depths are a coarse reading of the class descriptions in the USDA
Soil Survey Manual. They are not measurements.

## What it looks like

![Only the last four classes bring the water table within reach of
roots.](pg_drainage_water_table_files/figure-html/figure-1.png)

Only the last four classes bring the water table within reach of roots.

## In numbers

| Class | Drained | Depth (m) | Capillary rise (mm yr⁻¹) | Months wet at 50 cm |
|---:|:---|---:|---:|---:|
| 1 | Excessively | 6.0 | \< 0.1 | 0.0 |
| 2 | Somewhat excessively | 5.0 | \< 0.1 | 0.0 |
| 3 | Well | 4.0 | 0.3 | 0.0 |
| 4 | Moderately well | 1.5 | 49.8 | 0.0 |
| 5 | Somewhat poorly | 1.0 | 135.3 | 0.0 |
| 6 | Poorly | 0.5 | 367.9 | 6.1 |
| 7 | Very poorly | 0.2 | 670.3 | 9.4 |

What each class means for the model. {.table .table .pedo}

## Try it

\
[`pg_drainage_water_table`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)`(`[`c`](https://rdrr.io/r/base/c.html)`(``3``, ``5``, ``NA``, ``7``)``)`\
`#> [1] 4.0 1.0  NA 0.2`\
`# straight into the forcing, one profile per class`\
`f`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``wt ``=`` `[`pg_drainage_water_table`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)`(`[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``6``)``)``, wt_amp ``=`` ``0.3``, B ``=`` ``2``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(`[`pg_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)`(``f``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.2``)``)``)``, ``2``)`\
`#>      [,1] [,2] [,3] [,4] [,5]`\
`#> [1,]    0 0.00  0.0 0.00    0`\
`#> [2,]    0 0.27  0.5 0.73    1`\
[`try`](https://rdrr.io/r/base/try.html)`(`[`pg_drainage_water_table`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)`(``8``)``)`\
`` #> Error : `class` must be a drainage class from 1 to 7. ``

Give whole numbers: a value between two classes, such as 3.7, is
refused.

## Checked

| Check                                            |  Result |
|:-------------------------------------------------|--------:|
| Every class is wetter than the one before        |    true |
| Classes outside 1 to 7 refused                   |  3 of 3 |
| A missing class stays missing                    |    true |
| Capillary rise of the table against the equation | 4.4e-16 |

Numerical checks. {.table .table .pedo}

## Where next

Use the depth in
[`pg_capillary_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md)
for salts and in
[`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)
for wetness.
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
and
[`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)
show what a water table does to a soil.

## References

The classes are those of the Soil Survey Manual.

- Soil Science Division Staff (2017). *Soil Survey Manual*. USDA
  Handbook 18. Government Printing Office, Washington, DC.
