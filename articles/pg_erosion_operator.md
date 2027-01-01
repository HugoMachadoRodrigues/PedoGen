# pg_erosion_operator(): lowering the soil surface

**In one line.** The share of each layer that moves up in one step when
erosion lowers the surface, split into sub-steps that keep the scheme
stable.

\
`op`` ``<-`` `[`pg_erosion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)`(``e_rate``, ``grid``, ``dt``)`\
`op``$``f``       ``# [profiles, 1]: share of a layer that moves up in one sub-step`\
`op``$``n_sub``   ``# number of sub-steps, the same for the whole batch`

## The equations

Depth is measured from the surface. When the surface goes down at the
rate \\(e\\), the column moves up through the grid, an advection:

\\\[ \frac{\partial x}{\partial t} = e\\,\frac{\partial x}{\partial z},
\qquad\text{with the exact solution}\qquad x(z, t) = x_0(z + e\\,t).
\\\]

The scheme is upwind: each layer takes a share \\(f\\) of the layer
below, \\(n\\) times per step,

\\\[ x_i' = (1 - f)\\,x_i + f\\,x\_{i+1}, \qquad n = \max\\!\left(1,
\left\lceil \frac{e\\,\Delta t / \Delta z}{1/2} \right\rceil\right),
\qquad f = \frac{e\\,\Delta t}{n\\,\Delta z} \le \tfrac12 . \\\]

After \\(N\\) sub-steps a layer holds what lay \\(K\\) layers below,
with \\(K \sim \mathrm{Binomial}(N, f)\\). The mean gives the right
shift, the variance is an error, a **numerical diffusion**:

\\\[ \Delta z\\,\mathbb{E}\[K\] = e\\,t, \qquad \Delta
z^2\\,\mathrm{Var}\[K\] = 2\\,D\_\mathrm{num}\\,t, \qquad
D\_\mathrm{num} = \tfrac12\\,e\\,\Delta z\\,(1 - f). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(e\\) | erosion rate, `e_rate` | m yr⁻¹ | 0 |
| \\(\Delta t\\), \\(\Delta z\\) | time step and layer thickness | yr, m | from `dt`, `grid` |
| \\(f\\) | share moved in one sub-step (Courant number) | 0 to 0.5 | computed |
| \\(n\\) | sub-steps in a time step | count | computed |
| \\(D\_\mathrm{num}\\) | numerical diffusivity | m² yr⁻¹ | computed |

Symbols. {.table .table .pedo}

## What it looks like

![Left: dashed lines mark the exact depth. Right: points are measured,
lines are the
equation.](pg_erosion_operator_files/figure-html/figure-1.png)

Left: dashed lines mark the exact depth. Right: points are measured,
lines are the equation.

## In numbers

Median erosion rates from Montgomery (2007), on layers of 5 cm with
yearly steps. The spread is \\(\sqrt{2 D\_\mathrm{num} t}\\):

| Land | Rate (mm yr⁻¹) | Shift (cm) | \\(f\\) | Spread (cm) | \\(n\\), step 1 yr | \\(n\\), step 100 yr |
|:---|---:|---:|---:|---:|---:|---:|
| Native vegetation | 0.013 | 0.13 | 0.0003 | 0.8 | 1 | 1 |
| Conservation agriculture | 0.082 | 0.82 | 0.0016 | 2.0 | 1 | 1 |
| Conventional tillage | 1.540 | 15.40 | 0.0308 | 8.6 | 1 | 7 |

The shift and its error over 100 years. {.table .table .pedo}

## An example

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`fast`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``e_rate ``=`` ``1.54e-3``)``$``e_rate`\
`op`` ``<-`` `[`pg_erosion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)`(``fast``, ``g``, dt ``=`` ``100``)``   ``# 15.4 cm in one step`\
[`c`](https://rdrr.io/r/base/c.html)`(``share ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``op``$``f``)``, sub_steps ``=`` ``op``$``n_sub``)`\
`#>     share sub_steps `\
`#>      0.44      7.00`\
[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``op``$``f``)`` ``*`` ``op``$``n_sub`` ``*`` ``g``$``dz`` ``*`` ``100``       ``# the shift, in cm`\
`#> [1] 15.4`

## Checked

| Check | Result |
|:---|---:|
| Largest difference from the binomial law | 5.9e-17 |
| Shift in 100 yr at 1.54 mm yr⁻¹ (cm) | 15.399998, exact 15.4 |
| \\(D\_\mathrm{num}\\), measured against the equation | 2.0e-08 |
| Order of convergence, layers of 1 to 0.5 cm | 0.98 (upwind: 1) |

Numerical checks. {.table .table .pedo}

## Limits

At 1.54 mm yr⁻¹ on 5 cm layers the numerical diffusivity is 3.7 × 10⁻⁵
m² yr⁻¹, about 37 % of the default bioturbation: with fast erosion, use
thin layers. The number of sub-steps follows the largest rate of the
batch, and the result jumps slightly where that number changes. Rates
must not be negative.

## Where next

[`pg_erosion_apply()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)
moves a profile with this operator;
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
compares a level and an eroding field.

## References

- Montgomery DR (2007). Soil erosion and agricultural sustainability.
  *PNAS* 104, 13268–13272.
  [doi](https://doi.org/10.1073%2Fpnas.0611508104)
