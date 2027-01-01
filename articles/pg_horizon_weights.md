# pg_horizon_weights(): from model layers to horizons

**In one line.** The matrix that averages the regular layers of the
model over horizons of any thickness.

\
`W`` ``<-`` `[`pg_horizon_weights`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md)`(``grid``, ``top``, ``bottom``)``   ``# limits in m; [horizons, layers]`\
`W`` `[`%*%`](https://rdrr.io/r/base/matmult.html)` ``x``                                      ``# the mean of x in each horizon`

## The equations

Each weight is the share of horizon \\(h\\) that lies in layer \\(i\\):

\\\[ W\_{hi} = \frac{\max\\!\left(0,\\ \min(b_h, z_i) - \max(t_h,
z\_{i-1})\right)}{b_h - t_h}, \qquad \sum_i W\_{hi} = 1 . \\\]

The mean of a simulated property over a horizon is then linear in the
layers, and so is its gradient:

\\\[ \hat{x}\_h = \frac{1}{b_h - t_h}\int\_{t_h}^{b_h}
x(z)\\,\mathrm{d}z = \sum_i W\_{hi}\\,x_i, \qquad \frac{\partial
\hat{x}\_h}{\partial x_i} = W\_{hi}. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(t_h\\), \\(b_h\\) | top and bottom of horizon \\(h\\) | m | given |
| \\(z\_{i-1}\\), \\(z_i\\) | top and bottom of layer \\(i\\) | m | from `grid` |
| \\(x_i\\) | property of layer \\(i\\), uniform within it | any | state |
| \\(\hat{x}\_h\\) | mean over horizon \\(h\\) | as \\(x\\) | computed |

Symbols. {.table .table .pedo}

## What it looks like

![Ventura terrace, 80 kyr: the horizons as sampled and layers of 10
cm.](pg_horizon_weights_files/figure-html/figure-1.png)

Ventura terrace, 80 kyr: the horizons as sampled and layers of 10 cm.

## In numbers

| Horizon | Depth (cm) | Layers touched | Largest weight | Mean clay (kg m⁻³) |
|:--------|:-----------|---------------:|---------------:|-------------------:|
| A1      | 0 to 13    |              2 |           0.77 |                324 |
| 2A3     | 13 to 47   |              4 |           0.29 |                347 |
| 2B21t   | 47 to 68   |              3 |           0.48 |                436 |
| 3B22t   | 68 to 100  |              4 |           0.31 |                577 |
| 4B31t   | 100 to 157 |              6 |           0.18 |                503 |
| 5B32t   | 157 to 200 |              5 |           0.23 |                366 |

The six horizons and their weights. {.table .table .pedo}

## Checked

A uniform property must stay uniform, a straight line must give the
value at the middle of a horizon that follows the layers, and the mass
must be kept. For a curve, here \\(e^{-z/0.3}\\), the layers bring an
error that falls with the square of their thickness when horizon and
layer limits agree.

| Check                                         |  Result |
|:----------------------------------------------|--------:|
| Sum of each row against one                   | 6.7e-16 |
| Straight line, against its value at mid-depth | 1.1e-16 |
| Clay in the horizons against the layers       | 2.2e-16 |
| Order of convergence in the layer thickness   |    2.00 |
| A horizon below the column is refused         |     yes |

Numerical checks. {.table .table .pedo}

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``0.5``, dz ``=`` ``0.1``)`\
[`pg_horizon_weights`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md)`(``g``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.15``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.15``, ``0.5``)``)`\
`#>           [,1]      [,2]      [,3]      [,4]      [,5]`\
`#> [1,] 0.6666667 0.3333333 0.0000000 0.0000000 0.0000000`\
`#> [2,] 0.0000000 0.1428571 0.2857143 0.2857143 0.2857143`

The second horizon starts in the middle of the second layer, which
counts half. This respects how a horizon is sampled, as one mixed
sample. Equal-area splines rest on the same idea and go the other way,
from horizon means to a curve.

## Where next

[`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
builds these weights from a table in cm and
[`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)
applies them to a simulation;
[`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md)
fits rates through them.

## References

- Bishop TFA, McBratney AB, Laslett GM (1999). Modelling soil attribute
  depth functions with equal-area quadratic smoothing splines.
  *Geoderma* 91, 27–45.
  [doi](https://doi.org/10.1016%2FS0016-7061%2899%2900003-8)
- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
