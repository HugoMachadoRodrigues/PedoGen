# pg_aggregate_release(): carbon the plough sets free

**In one line.** Moves the carbon occluded in the aggregates of the
ploughed layer from the slow to the fast pool, where it decays within
years.

\
`# the state, with Cf, Cs and Cp updated`\
`state`` ``<-`` `[`pg_aggregate_release`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md)`(``state``, ``p``, ``grid``, ``dt``)`

## The equations

The occluded carbon \\(C_p\\) is a part of the slow pool \\(C_s\\). Let
\\(s_i\\) be the share of layer \\(i\\) that lies above the plough
depth. The plough empties \\(C_p\\) at first order, exactly over the
step:

\\\[ s_i =
\min\\!\left(1,\max\\!\left(0,\frac{z\_\mathrm{till}-z\_{i-1}}{\Delta
z}\right)\right), \qquad R_i =
C\_{p,i}\left(1-e^{-k\_\mathrm{ag}\\,s_i\\,\Delta t}\right), \\\]

\\\[ C_p \leftarrow C_p - R,\qquad C_s \leftarrow C_s - R,\qquad C_f
\leftarrow C_f + R . \\\]

The total \\(C_f + C_s\\) does not change. The loss comes afterwards,
when
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
decays the fast pool.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(z\_\mathrm{till}\\) | depth of the ploughed layer | m | 0 (no tillage) |
| \\(k\_\mathrm{ag}\\) | release rate under the plough | yr⁻¹ | 0.12 |
| \\(f\_\mathrm{ag}\\) | occluded share of the slow carbon | 0 to 1 | 0.35 |
| \\(C_f\\), \\(C_s\\), \\(C_p\\) | fast, slow and occluded carbon | kg C m⁻³ | state |
| \\(R_i\\) | carbon released in layer \\(i\\) | kg C m⁻³ | computed |

Symbols. {.table .table .pedo}

## What it looks like

A soil at steady state is ploughed to 22 cm. The input stays the same,
so the only change is the release. The mixing by the plough itself is
left out.

![Occluded carbon by depth, and the ploughed layer through
time.](pg_aggregate_release_files/figure-html/figure-1.png)

Occluded carbon by depth, and the ploughed layer through time.

## In numbers

How fast the release goes, \\(t_q = -\ln(1-q)/k\_\mathrm{ag}\\), and
what the top 20 cm loses:

| \\(k\_\mathrm{ag}\\) (yr⁻¹) | Half released (yr) | 90 % released (yr) | Carbon lost in 20 yr (%) | Lost in 60 yr (%) |
|---:|---:|---:|---:|---:|
| 0.03 | 23.1 | 76.8 | 11.1 | 21.8 |
| 0.06 | 11.6 | 38.4 | 17.9 | 26.7 |
| 0.12 | 5.8 | 19.2 | 24.6 | 28.5 |
| 0.24 | 2.9 | 9.6 | 28.3 | 29.0 |

Release and loss, top 20 cm. {.table .table .pedo}

The default empties nine tenths in 19 years. It was chosen on the pace
of temperate soils converted to cropland, which reach a new equilibrium
17 years after grassland and 23 years after forest (Poeplau et
al. 2011). So that pace is not an independent test of the model.

## Checked

| Check | Result |
|:---|---:|
| Occluded carbon left, against \\(C_p\\,e^{-k\_\mathrm{ag}s\Delta t}\\) | 4.4e-16 |
| Total carbon of each layer before and after | 2.2e-16 |
| Steps of 4 and 6 years against one of 10 | 4.4e-16 |
| Largest change without tillage (kg C m⁻³) | 0 |

Numerical checks. {.table .table .pedo}

## Try it

The layer from 20 to 25 cm is ploughed over two fifths of its thickness,
so it loses less.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``0.4``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``z_till ``=`` ``0.22``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)`\
`s``$``Cs`` ``<-`` ``s``$``Cs`` ``+`` ``20``                 ``# 20 kg C per m3 of slow carbon`\
`s``$``Cp`` ``<-`` ``s``$``Cs`` ``*`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``p``$``f_ag``)`` ``# of which this is occluded`\
`out`` ``<-`` `[`pg_aggregate_release`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md)`(``s``, ``p``, ``g``, dt ``=`` ``5``)`\
[`rbind`](https://rdrr.io/r/base/cbind.html)`(``before ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``s``$``Cp``)``, after ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``out``$``Cp``)``, ``2``)``)`\
`#>        [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8]`\
`#> before 7.00 7.00 7.00 7.00 7.00    7    7    7`\
`#> after  3.84 3.84 3.84 3.84 5.51    7    7    7`

With radiocarbon in the state, the released carbon takes along the ¹⁴C
of the slow pool.

## Where next

[`pg_tillage_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)
mixes the ploughed layer and
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
puts input, plough and erosion together; see
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md).

## References

- Poeplau C, Don A, Vesterdal L, et al. (2011). Temporal dynamics of
  soil organic carbon after land-use change in the temperate zone.
  *Global Change Biology* 17, 2415–2427.
  [doi](https://doi.org/10.1111%2Fj.1365-2486.2011.02408.x)
