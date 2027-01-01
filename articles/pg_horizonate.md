# pg_horizonate(): from thin layers to horizons

**In one line.** It cuts a simulated profile into a few genetic
horizons, at the depths that lose the least of its clay and carbon.

\
[`pg_horizonate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)`(``sim``, k ``=`` ``5``, min_thickness ``=`` ``10``)`\
`# one row per horizon: id, horizon, top, bottom, clay_pct, soc_pct, ...`

## The equations

Each layer \\(i\\) is a point \\(y_i\\) with two coordinates, its log
clay and its log organic carbon, both standardised over the profile. The
boundaries \\(0 = b_0 \< b_1 \< \dots \< b_k = N\\) are those with the
smallest scatter inside the horizons:

\\\[ \min\_{b}\\ \sum\_{j=1}^{k} c(b\_{j-1}+1,\\, b_j), \qquad c(p, q) =
\sum\_{i=p}^{q} \lVert y_i - \bar y\_{p:q} \rVert^2, \qquad b_j -
b\_{j-1} \ge n\_{\min}. \\\]

Trying every cut is slow. The best cut of the first \\(j\\) layers into
\\(m\\) horizons contains the best cut of a shorter part into \\(m-1\\),
which gives a recursion with an exact answer:

\\\[ D_1(j) = c(1, j), \qquad D_m(j) = \min\_{i}\\
\big\[\\,D\_{m-1}(i) + c(i+1,\\, j)\\,\big\]. \\\]

A horizon then takes the mean of its layers. What is not additive is
computed again from those means: the base saturation is \\(100\\,\bar
B/\overline{\mathrm{CEC}}\\), and the pH follows from it.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(k\\) | number of horizons | – | 5 |
| `min_thickness` | thinnest horizon allowed, which sets \\(n\_{\min}\\) | cm | 10 |
| \\(y_i\\) | standardised log clay and log carbon of layer \\(i\\) | – | from `sim` |
| \\(N\\) | number of layers | – | from the grid |

Symbols. {.table .table .pedo}

## What it looks like

![A soil of 100 kyr, from 40 layers of 5 cm to its
horizons.](pg_horizonate_files/figure-html/figure-1.png)

A soil of 100 kyr, from 40 layers of 5 cm to its horizons.

## In numbers

\
`h`` ``<-`` `[`pg_horizonate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)`(``sim``, k ``=`` ``5``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(``h``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"top"``, ``"bottom"``, ``"clay_pct"``, ``"soc_pct"``, ``"bs_pct"``, ``"ph_h2o"``)``]``, ``2``)`\
`#>   top bottom clay_pct soc_pct bs_pct ph_h2o`\
`#> 1   0     40     3.69    1.95   2.59   4.76`\
`#> 2  40     65     6.74    0.22   6.15   4.96`\
`#> 3  65     90    14.84    0.04   8.57   5.04`\
`#> 4  90    145    23.35    0.00  13.37   5.14`\
`#> 5 145    200    15.44    0.00  20.57   5.26`

A classification key compares horizons, so their number can matter. The
WRB argic horizon asks for a clay increase over a short transition:

|       Horizons | Thinnest (cm) | Clay above (%) | Clay below (%) | Step (points) |
|---------------:|--------------:|---------------:|---------------:|--------------:|
| layers of 5 cm |             5 |           17.0 |           19.5 |           2.5 |
|              3 |            60 |            4.9 |           20.7 |          15.9 |
|              4 |            30 |           10.1 |           22.6 |          12.5 |
|              5 |            25 |           14.8 |           23.4 |           8.5 |
|              6 |            20 |           13.7 |           23.7 |          10.1 |
|              7 |            15 |           15.9 |           24.3 |           8.3 |

Largest clay step between neighbours. {.table .table .pedo}

Cut into thin layers the same soil shows only small steps. Report
results for more than one \\(k\\).

## Checked

| Check                                     |  Result |
|:------------------------------------------|--------:|
| Against the best of all 6,545 cuts into 4 |   exact |
| Clay stock, horizons and layers           | 4.4e-16 |
| Carbon stock, horizons and layers         | 7.8e-16 |
| Base saturation against bases over CEC    |   exact |

Numerical checks. {.table .table .pedo}

The means give every layer the same weight, so the stocks are conserved
for layers of equal thickness, which is what a simulation has.

## Where next

[`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)
makes the horizons readable by the classification keys and
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
runs them;
[`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md)
goes from the simulation to the name. The opposite step, a smooth depth
function from horizons, is the equal-area spline of Bishop et
al. (1999).

## References

- Bellman R (1961). On the approximation of curves by line segments
  using dynamic programming. *Communications of the ACM* 4, 284.
  [doi](https://doi.org/10.1145%2F366573.366611)
- Bishop TFA, McBratney AB, Laslett GM (1999). Modelling soil attribute
  depth functions with equal-area quadratic smoothing splines.
  *Geoderma* 91, 27–45.
  [doi](https://doi.org/10.1016%2FS0016-7061%2899%2900003-8)
- Fisher WD (1958). On grouping for maximum homogeneity. *Journal of the
  American Statistical Association* 53, 789–798.
  [doi](https://doi.org/10.1080%2F01621459.1958.10501479)
- IUSS Working Group WRB (2022). *World Reference Base for Soil
  Resources*, 4th ed. International Union of Soil Sciences, Vienna.
