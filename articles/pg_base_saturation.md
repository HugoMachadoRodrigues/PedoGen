# pg_base_saturation(): how full the exchange complex is

**In one line.** The share of the cation exchange capacity of each layer
that holds base cations (Ca, Mg, K and Na).

\
[`pg_base_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)`(``sim``)``             ``# final state of a simulation run with "leaching"`\
[`pg_base_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)`(``state``, ``params``)``   ``# any state with exchangeable bases, Bx`

## The equations

\\\[ \mathrm{BS}\_i = \frac{B\_{x,i}}{\mathrm{CEC}\_i}. \\\]

The function is this ratio. What gives it its shape is leaching, the
process that moves \\(B_x\\). Water leaves a layer with a concentration
of bases proportional to its base saturation, and the layer below
receives them:

\\\[ \frac{d B\_{x,i}}{dt} = \frac{q\\,c_b}{\Delta
z}\left(\mathrm{BS}\_{i-1} - \mathrm{BS}\_i\right), \qquad
q\\,c_b\\,\mathrm{BS}\_0 = b\_\mathrm{dep}. \\\]

With a constant CEC, no weathering and a saturated start this chain of
layers has an exact solution, with \\(G\\) the gamma distribution
function of shape \\(i\\) and rate 1:

\\\[ \mathrm{BS}\_i(t) = f + (1 - f)\\,\big\[1 - G(\mu t;\\, i)\big\],
\qquad \mu = \frac{q\\,c_b}{\mathrm{CEC}\\,\Delta z}, \qquad f =
\frac{b\_\mathrm{dep}}{q\\,c_b}. \\\]

The front moves down at the speed \\(q\\,c_b/\mathrm{CEC}\\) and leaves
behind it the floor \\(f\\) that the rain can hold.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(B_x\\) | exchangeable bases | mol_(c) m⁻³ | state `Bx` |
| CEC | exchange capacity | mol_(c) m⁻³ | from [`pg_cec()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md) |
| \\(q\\) | percolation | m yr⁻¹ | from `forcing` |
| \\(c_b\\) | bases in the water at full saturation | mol_(c) m⁻³ | 0.1 |
| \\(b\_\mathrm{dep}\\) | bases deposited from the air | mol_(c) m⁻² yr⁻¹ | 0 |

Symbols. {.table .table .pedo}

## What it looks like

![Leaching empties the soil from the top; the rain keeps it from
reaching zero.](pg_base_saturation_files/figure-html/figure-1.png)

Leaching empties the soil from the top; the rain keeps it from reaching
zero.

The uptake by plants (`kb` = 1e-4 yr⁻¹) and `cb` = 0.0562 mol_(c) m⁻³
are those chosen for the USGS chronosequences, not the defaults. The
points are thickness-weighted means of the 11 measured profiles. Most of
them, 10 of 11, lie above the model, which keeps the default minerals
here: read this panel as an illustration of the floor, not as a fit.

## In numbers

The floor \\(f = b\_\mathrm{dep}/(q\\,c_b)\\), in %, for `cb` = 0.0562
mol_(c) m⁻³:

| Deposition (mol_(c) m⁻² yr⁻¹) | 100 mm yr⁻¹ | 200 mm yr⁻¹ | 400 mm yr⁻¹ | 800 mm yr⁻¹ |
|---:|---:|---:|---:|---:|
| 0.001 | 18 | 9 | 4 | 2 |
| 0.002 | 36 | 18 | 9 | 4 |
| 0.005 | 89 | 44 | 22 | 11 |
| 0.01 | 100 | 89 | 44 | 22 |

Lowest base saturation the rain allows (%). {.table .table .pedo}

## Try it

A leaching run without weathering, whose exact solution is known:

\
`gc`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``cb ``=`` ``0.0562``, bdep ``=`` ``0.0065``)`\
`start`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``gc``, clay ``=`` ``100``, primary ``=`` ``0``)`\
`start``$``Bx`` ``<-`` `[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``start``, ``p``)``                       ``# saturated at the start`\
`leach`` ``<-`` ``function``(``steps``)`` ``{`\
`  ``sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``gc``, years ``=`` ``1000``, steps ``=`` ``steps``, state ``=`` ``start``,`\
`                     forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.8``)``, processes ``=`` ``"leaching"``)`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_base_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)`(``sim``)``)`\
`}`\
`f`` ``<-`` ``0.0065`` ``/`` ``(``0.8`` ``*`` ``0.0562``)`\
`mu`` ``<-`` ``0.8`` ``*`` ``0.0562`` ``/`` ``(``40`` ``*`` ``0.1``)``                    ``# CEC 40 molc/m3, layers of 0.1 m`\
`exact`` ``<-`` ``f`` ``+`` ``(``1`` ``-`` ``f``)`` ``*`` ``(``1`` ``-`` `[`pgamma`](https://rdrr.io/r/stats/GammaDist.html)`(``mu`` ``*`` ``1000``, shape ``=`` ``1``:``10``)``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`rbind`](https://rdrr.io/r/base/cbind.html)`(``simulated ``=`` ``leach``(``400``)``, ``exact``)``, ``3``)`\
`#>            [,1]  [,2]  [,3]  [,4]  [,5]  [,6]  [,7]  [,8]  [,9] [,10]`\
`#> simulated 0.145 0.145 0.146 0.148 0.156 0.174 0.206 0.257 0.329 0.417`\
`#> exact     0.145 0.145 0.145 0.148 0.156 0.172 0.204 0.254 0.325 0.414`

## Checked

| Check                                            |       Result |
|:-------------------------------------------------|-------------:|
| Ratio of the bases to the CEC                    |        exact |
| Largest error of 800 steps (fraction of the CEC) |      1.6e-03 |
| Order of convergence in time (backward Euler: 1) |         0.98 |
| Range of all simulated values                    | 0.00 to 0.83 |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)
turns the base saturation into a pH and
[`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)
gives \\(b\_\mathrm{dep}\\) from the climate.
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
adds plants, calcite and sodium.

## References

- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
