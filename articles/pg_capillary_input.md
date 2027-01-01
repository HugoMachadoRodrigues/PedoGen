# pg_capillary_input(): salts from shallow groundwater

**In one line.** The salts that capillary rise from a water table leaves
in each layer during one time step.

\
`x`` ``<-`` `[`pg_capillary_input`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md)`(``p``, ``forcing``, ``grid``, ``dt``)`\
`x``$``total``    ``# [profiles, layers]: all cations, in molc/m3 per step`\
`x``$``sodium``   ``# the part of them that is sodium`

## The equations

The rise falls exponentially with the depth \\(w\\) of the water table.
The water leaves the soil where roots take it up, above the water table,
and its salts stay there:

\\\[ q(w) = q\_\mathrm{cap}\\,e^{-w/z\_\mathrm{cap}}, \qquad S_i =
c\_\mathrm{gw}\\,\Delta t\\;\frac{1}{M}\sum\_{m=1}^{M}
q(w_m)\\,\frac{a\_{im}\\,e^{-z_i/z_r}}{\Delta z\\,\sum_j
a\_{jm}\\,e^{-z_j/z_r}} . \\\]

Here \\(a\_{im}\\) is the share of layer \\(i\\) above the water table
in period \\(m\\) of the year, and the sodium is
\\(f\_\mathrm{gw}\\,S_i\\). Summed over the profile, the weights vanish:

\\\[ \sum_i S_i\\,\Delta z = c\_\mathrm{gw}\\,\Delta t\\;\overline{q(w)}
. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(w_m\\) | depth of the water table | m | `wt` or `wt_months` of `forcing` |
| \\(q\_\mathrm{cap}\\) | rise from a water table at the surface | m yr⁻¹ | 1 |
| \\(z\_\mathrm{cap}\\) | depth over which the rise falls to 1/e | m | 0.5 |
| \\(c\_\mathrm{gw}\\) | cations in the groundwater | mol_(c) m⁻³ | 20 |
| \\(f\_\mathrm{gw}\\) | share of sodium in them | none | 0.5 |
| \\(z_r\\) | depth of the root uptake | m | 0.3 |

Symbols. {.table .table .pedo}

## What it looks like

![A shallow water table is what matters: the rise fades within two
metres.](pg_capillary_input_files/figure-html/figure-1.png)

A shallow water table is what matters: the rise fades within two metres.

Gardner (1958) solved the steady flow upwards from a water table and
showed how fast evaporation falls as the water table deepens. The
exponential used here is a simple form of that fall, the same for every
texture.

## In numbers

The mean of an exponential is larger than the exponential of the mean
(Jensen’s inequality), so a few wet months count more than the mean
depth:

| Water table | Mean depth (m) | Rise, by month (mm) | Rise, at the mean (mm) | Salts, by month (mol_(c) m⁻²) |
|:---|---:|---:|---:|---:|
| 0.3 m for 4 months, then 3 m | 2.1 | 185 | 15 | 3.7 |
| 0.5 m for 6 months, then 2 m | 1.2 | 193 | 82 | 3.9 |
| 1 m all year | 1.0 | 135 | 135 | 2.7 |

Rise in a year, by season and by mean. {.table .table .pedo}

The defaults are orders of magnitude. On soil profiles of California,
Oregon and Washington the fitted rise was much smaller, and the
simulated sodium did not tell sodic soils from their neighbours. Use
this function to see how a profile responds, not to map salinity.

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.25``)`\
`wet_winter`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``wt_months ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0.3``, ``3``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``8``)``)``)`\
`x`` ``<-`` `[`pg_capillary_input`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``wet_winter``, ``g``, dt ``=`` ``100``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`rbind`](https://rdrr.io/r/base/cbind.html)`(``total ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``$``total``)``, sodium ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``$``sodium``)``)``, ``1``)`\
`#>          [,1]  [,2] [,3] [,4] [,5] [,6] [,7] [,8]`\
`#> total  1353.9 120.3  1.4  0.6  0.3  0.1  0.1    0`\
`#> sodium  677.0  60.1  0.7  0.3  0.1  0.1  0.0    0`

## Checked

The gradient of the logarithm of the sum is known too: \\(\partial \ln
S/\partial \ln z\_\mathrm{cap} = w/z\_\mathrm{cap}\\).

| Check                                          |  Result |
|:-----------------------------------------------|--------:|
| Salts of the profile against the equation      |   exact |
| The same for a seasonal water table            | 6.7e-16 |
| Salts left below the water table               |       0 |
| Gradient for z_cap, autograd against w / z_cap |   exact |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_drainage_water_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)
gives a depth when the water table was not measured.
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
runs the process inside a whole soil.

## References

- Gardner WR (1958). Some steady-state solutions of the unsaturated
  moisture flow equation with application to evaporation from a water
  table. *Soil Science* 85, 228–232.
  [doi](https://doi.org/10.1097%2F00010694-195804000-00006)
