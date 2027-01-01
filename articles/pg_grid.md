# pg_grid(): the layers of the soil column

**In one line.** Cuts a soil column into equal layers, the mesh on which
every equation of the model is solved.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``2``, dz ``=`` ``0.02``)``   ``# metres`\
`g``$``n``                                  ``# the number of layers`\
`g``$``top``; ``g``$``bottom``; ``g``$``mid``               ``# the limits and the middle of each layer (m)`

## The equations

A column of depth \\(L\\) has \\(N\\) layers of thickness \\(\Delta
z\\), and \\(L\\) must be a multiple of \\(\Delta z\\):

\\\[ N = \frac{L}{\Delta z}, \qquad z\_{i-\frac12} = (i-1)\\,\Delta z,
\qquad z\_{i+\frac12} = i\\,\Delta z, \qquad z_i =
\left(i-\tfrac12\right)\Delta z . \\\]

A state variable is the mean of its layer, not a value at a point.
Integrating a diffusion equation over a layer turns it into a balance of
two fluxes (finite volumes):

\\\[ x_i = \frac{1}{\Delta z}\int\_{z\_{i-1/2}}^{z\_{i+1/2}} x\\,dz,
\qquad \frac{dx_i}{dt} = \frac{J\_{i-\frac12} - J\_{i+\frac12}}{\Delta
z} + s_i - k\\,x_i, \qquad J\_{i+\frac12} =
-D\\!\left(z\_{i+\frac12}\right)\frac{x\_{i+1}-x_i}{\Delta z} . \\\]

What leaves a layer enters the next, so mass is conserved for any
\\(\Delta z\\). The error is in the gradient, and theory says it shrinks
as \\(\Delta z^2\\).

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(L\\) | depth of the column, `depth` | m | 2 |
| \\(\Delta z\\) | thickness of a layer, `dz` | m | 0.02 |
| \\(N\\) | number of layers, `n` | none | 100 |
| \\(z_i\\) | middle of layer \\(i\\), `mid` | m | computed |
| \\(x_i\\) | mean of a state variable in layer \\(i\\) | kg m⁻³ | state |
| \\(J\\), \\(D\\) | flux between layers, and diffusivity | kg m⁻² yr⁻¹, m² yr⁻¹ | from `params` |
| \\(s_i\\), \\(k\\) | source and decay rate | kg m⁻³ yr⁻¹, yr⁻¹ | from `params` |

Symbols. {.table .table .pedo}

## What it looks like

One case has an exact solution: carbon that enters as \\(s_0
e^{-z/\lambda}\\), decays at \\(k\\) and is mixed by a constant \\(D\\).
At steady state \\(D x'' - kx + s_0 e^{-z/\lambda} = 0\\) with no flux
at the ends, and with \\(\mu = \sqrt{k/D}\\)

\\\[ x(z) = a\\,e^{-z/\lambda} + b\\,e^{-\mu z} + c\\,e^{-\mu(L-z)},
\qquad a = \frac{s_0}{k - D/\lambda^2}, \\\]

where \\(b\\) and \\(c\\) follow from the two ends.

![Left: two grids and the exact solution. Right: the error of five
grids.](pg_grid_files/figure-html/figure-1.png)

Left: two grids and the exact solution. Right: the error of five grids.

## In numbers

The transport matrices have \\(N^2\\) entries per profile, so a finer
grid is paid for quickly:

| \\(\Delta z\\) (cm) | Layers | Matrix entries | Error, constant \\(D\\) (%) | Error, \\(D(z)\\) (%) |
|---:|---:|---:|---:|---:|
| 20.00 | 5 | 25 | 0.5138 | 0.3149 |
| 10.00 | 10 | 100 | 0.1482 | 0.0893 |
| 5.00 | 20 | 400 | 0.0384 | 0.0227 |
| 2.50 | 40 | 1600 | 0.0097 | 0.0057 |
| 1.25 | 80 | 6400 | 0.0024 | 0.0014 |

Error and size of five grids, 1 m column. {.table .table .pedo}

The errors are the root mean square over the layers, as a share of the
surface value. In this profile the carbon falls by half within 59 cm; a
sharper profile needs thinner layers.

## Checked

| Check                                                       |  Result |
|:------------------------------------------------------------|--------:|
| Layers against the depth of the column, \\(N\Delta z / L\\) |   exact |
| Each layer starts where the last one ends (largest gap, m)  | 2.2e-16 |
| Carbon stock against \\(I/k\\), all five grids              | 1.1e-13 |
| Order of the error, constant \\(D\\) (theory: 2)            |    2.00 |
| Order of the error, \\(D\\) falling with depth              |    2.02 |

Numerical checks. {.table .table .pedo}

The stock is right on every grid, even with five layers. The grid
decides only how well the shape is drawn.

## An example

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``1.5``, dz ``=`` ``0.05``)`\
`g`\
`#> <pg_grid> 30 layers of 0.05 m, 0-1.5 m`\
[`head`](https://rdrr.io/r/utils/head.html)`(``g``$``mid``, ``4``)`\
`#> [1] 0.025 0.075 0.125 0.175`\
[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``1``, dz ``=`` ``0.03``)`\
`#> Error:`\
`` #> ! `depth` must be a multiple of `dz` with at least two layers. ``

## Where next

[`pg_horizon_weights()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md)
averages the layers over the horizons of a field description;
[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)
builds the mixing on this grid;
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md)
runs it over thousands of years.

## References

- Elzein A, Balesdent J (1995). Mechanistic simulation of vertical
  distribution of carbon concentrations and residence times in soils.
  *Soil Science Society of America Journal* 59, 1328–1335.
  [doi](https://doi.org/10.2136%2Fsssaj1995.03615995005900050019x)
- Koven CD, Riley WJ, Subin ZM, et al. (2013). The effect of vertically
  resolved soil biogeochemistry and alternate soil C and N models on C
  dynamics of CLM4. *Biogeosciences* 10, 7109–7131.
  [doi](https://doi.org/10.5194%2Fbg-10-7109-2013)
- LeVeque RJ (2002). *Finite Volume Methods for Hyperbolic Problems*.
  Cambridge University Press.
  [doi](https://doi.org/10.1017%2FCBO9780511791253)
