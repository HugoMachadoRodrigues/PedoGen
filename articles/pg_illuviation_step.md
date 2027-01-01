# pg_illuviation_step(): moves clay down, builds the Bt

**In one line.** Takes clay from the upper layers, lets the soil below
filter it and returns the new profile and the clay that left the column.

\
`s`` ``<-`` `[`pg_illuviation_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md)`(``Cl``, ``op``, ``grid``)``   ``# op from pg_illuviation_operator()`\
`s``$``Cl``        ``# clay after the step, [profiles, layers], kg/m3`\
`s``$``leached``   ``# clay that left the base, one value per profile, kg/m2`

## The equations

The operator holds the mobile share \\(m\\) of each layer and the
routing matrix \\(\mathbf{T}\\). The step releases, routes and deposits:

\\\[ M_i = m_i\\,C_i, \qquad F = \mathbf{T}\\,M, \qquad D_i =
F\_{i-1}+M_i-F_i, \qquad F_0 = 0, \\\]

\\\[ C_i^{1} \\;=\\; C_i - M_i + D_i \\;=\\; C_i + F\_{i-1} - F_i,
\qquad \text{leached} = F_N\\,\Delta z . \\\]

A layer gains clay where the flux falls with depth and loses it where
the flux grows. The fluxes cancel in pairs, so the budget closes for any
\\(m\\) and \\(\mathbf{T}\\):

\\\[ \Delta z\sum_i C_i^{1} + F_N\\,\Delta z = \Delta z\sum_i C_i . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(C_i\\) | clay of layer \\(i\\) | kg m⁻³ | state |
| \\(m_i\\) | share of the clay released in the step | 0 to 1 | `op$mobile` |
| \\(\mathbf{T}\\) | share of a release that passes each layer | 0 to 1 | `op$route` |
| \\(M_i\\), \\(D_i\\) | clay released and deposited in layer \\(i\\) | kg m⁻³ | computed |
| \\(F_i\\) | flux that leaves layer \\(i\\) downwards | kg m⁻³ per step | computed |

Symbols. {.table .table .pedo}

## What it looks like

A uniform parent material with 280 kg m⁻³ of clay, 20 % of the fine
earth, stepped 1000 times by 20 years with the default parameters.
Nothing else acts: no weathering and no mixing.

![Illuviation alone, from a uniform parent
material.](pg_illuviation_step_files/figure-html/figure-1.png)

Illuviation alone, from a uniform parent material.

## In numbers

| Age | Clay 0-20 cm (%) | Largest clay (%) | At (cm) | Ratio | Needed for an argillic (%) | Reached | Leached (kg m⁻²) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 20.0 | 20.0 | none | 1.00 | 24.0 | no | 0.0 |
| 1 kyr | 17.4 | 20.7 | 58 | 1.19 | 20.9 | no | 0.7 |
| 2 kyr | 15.2 | 21.3 | 63 | 1.41 | 18.2 | yes | 1.3 |
| 5 kyr | 10.1 | 22.9 | 68 | 2.27 | 13.1 | yes | 3.2 |
| 10 kyr | 5.1 | 24.8 | 73 | 4.85 | 8.1 | yes | 6.2 |
| 20 kyr | 1.3 | 27.4 | 82 | 20.29 | 4.3 | yes | 11.9 |

The textural contrast through time. {.table .table .pedo}

The clay needed is the increase that Soil Taxonomy asks of an argillic
horizon over the eluvial one, here the top 20 cm: 3 points of clay more
when that has less than 15 %, 1.2 times as much when it has 15 to 40 %
(Soil Survey Staff 2014). It is one of the criteria, not all of them.

## Checked

| Check                                                     |         Result |
|:----------------------------------------------------------|---------------:|
| Clay kept plus clay leached after 1000 steps              |        8.9e-16 |
| Loss above = gain below + leached                         |        3.7e-15 |
| One step against \\(C_i + F\_{i-1} - F_i\\)               |        2.2e-16 |
| Change without percolation (kg m⁻³)                       |              0 |
| Steps of 400 and 200 years against 20, largest difference | 3.51 %, 1.63 % |

Numerical checks. {.table .table .pedo}

The release is exact within a step, but clay that settles during a step
cannot move again before the next one. That is why the length of the
step matters a little, and why the difference halves with it.

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`op`` ``<-`` `[`pg_illuviation_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.5``)``, ``g``, dt ``=`` ``20``)`\
`clay`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``280``)``$``Cl`\
`leached`` ``<-`` ``0`\
`for`` ``(``i`` ``in`` ``1``:``250``)`` ``{``               ``# 5000 years`\
`  ``s`` ``<-`` `[`pg_illuviation_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md)`(``clay``, ``op``, ``g``)`\
`  ``clay`` ``<-`` ``s``$``Cl`\
`  ``leached`` ``<-`` ``leached`` ``+`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``s``$``leached``)`\
`}`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``clay``)``)`\
`#>  [1]  62 133 206 266 306 327 336 335 331 324`\
[`c`](https://rdrr.io/r/base/c.html)`(``kept ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``clay``$``sum``(``)``)`` ``*`` ``g``$``dz``, leached ``=`` ``leached``, start ``=`` ``280`` ``*`` ``g``$``depth``)`\
`#>      kept   leached     start `\
`#> 262.60025  17.39975 280.00000`

## Limits

The filter does not depend on the clay already deposited, so a Bt does
not become a better filter as it grows. In a whole soil, bioturbation
works against this process and can erase the contrast.

## Where next

[`pg_illuviation_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)
explains \\(m\\) and \\(\mathbf{T}\\),
[`pg_weathering_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)
supplies new clay and
[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)
mixes it back; see
[`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md).

## References

Opolot et al. (2015) review a model of soil genesis with clay migration
among its processes, and its problems.

- Opolot E, Yu YY, Finke PA (2015). Modeling soil genesis at pedon and
  landscape scales: achievements and problems. *Quaternary
  International* 376, 34–46.
  [doi](https://doi.org/10.1016%2Fj.quaint.2014.02.017)
- Soil Survey Staff (2014). *Keys to Soil Taxonomy*, 12th ed. USDA
  Natural Resources Conservation Service, Washington, DC.
