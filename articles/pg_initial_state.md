# pg_initial_state(): the parent material at time zero

**In one line.** The column before any soil forms: uniform clay,
weatherable minerals and, if there is any, calcite, with no carbon.

\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``grid``, clay ``=`` ``100``, primary ``=`` ``300``)``   ``# kg per m3 of soil`\
`s``$``Cl``   ``# clay, a [profiles, layers] tensor; also s$P, s$Cf, s$Cs`

## The equations

Every layer \\(i\\) of every soil \\(b\\) starts with the same value:

\\\[ C\_{bi}(0) = C_0, \qquad P\_{bi}(0) = P_0, \qquad
C^{\mathrm{f}}\_{bi}(0) = C^{\mathrm{s}}\_{bi}(0) = 0, \qquad K\_{bi}(0)
= K\_{0,b}. \\\]

A laboratory gives percentages of mass. With the density \\(\rho\\) of
the fine earth, and 50 g of CaCO₃ per mole of charge,

\\\[ C_0 = \rho\\,\frac{\text{clay}\\,\\%}{100}, \qquad K_0 =
\frac{\rho}{0.050}\\,\frac{\text{CaCO}\_3\\,\\%}{100} . \\\]

The rest, \\(\rho - C_0 - P_0\\), is material that does not weather,
such as quartz. The model does not follow it.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(C_0\\) | clay, `clay` | kg m⁻³ | 100 |
| \\(P_0\\) | weatherable primary minerals, `primary` | kg m⁻³ | 300 |
| \\(K_0\\) | calcite, `calcite` | mol_(c) m⁻³ | 0 |
| \\(C^\mathrm{f}\\), \\(C^\mathrm{s}\\) | fast and slow organic carbon, `Cf` and `Cs` | kg m⁻³ | 0 |
| \\(\rho\\) | density used by [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md) | kg m⁻³ | 1400 |

Symbols. {.table .table .pedo}

## What it looks like

![Left: one parent material, dashed, and its soil. Right: four parent
materials.](pg_initial_state_files/figure-html/figure-1.png)

Left: one parent material, dashed, and its soil. Right: four parent
materials.

## In numbers

What to type for a sediment described in percentages, at a density of
1400 kg m⁻³:

| Share of the mass (%) | `clay` or `primary` (kg m⁻³) | `calcite`, if CaCO₃ (mol_(c) m⁻³) |
|---:|---:|---:|
| 2 | 28 | 559 |
| 5 | 70 | 1399 |
| 10 | 140 | 2797 |
| 20 | 280 | 5595 |
| 40 | 560 | 11190 |

From percentages to the arguments. {.table .table .pedo}

## Checked

| Check                                               |             Result |
|:----------------------------------------------------|-------------------:|
| Mineral mass against \\((C_0 + P_0)\\,L\\)          |              exact |
| Carbon stock at the start (kg m⁻²)                  |                  0 |
| Calcite of 2800 mol_(c) m⁻³, read back as CaCO₃ (%) |              10.00 |
| Clay of 80 kg m⁻³, read back (%)                    | 5.71, by hand 5.71 |
| Without calcite, is there a state `Cc`?             |                 no |

Numerical checks. {.table .table .pedo}

## An example

`clay` and `primary` take one number. For soils on different sediments,
or a sediment in beds, change the tensors:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``100``, B ``=`` ``2``)`\
`s``$``Cl``[``2``, ``6``:``10``]`` ``<-`` ``250``          ``# the second soil has a clayey bed below 50 cm`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``2``)``, ``g``, years ``=`` ``5000``, steps ``=`` ``50``, state ``=`` ``s``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(``sim``$``state``$``Cl``)``)`\
`#>      [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8] [,9] [,10]`\
`#> [1,]   87   89   94  102  112  121  126  125  123   120`\
`#> [2,]   97  100  108  123  150  192  240  268  274   273`

## Where next

`pg_simulate(state = )` starts from it;
[`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)
estimates the clay of the parent material;
[`vignette("own-profiles")`](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.md)
starts from real soils.

## References

- Jenny H (1941). *Factors of Soil Formation: A System of Quantitative
  Pedology*. McGraw-Hill, New York.
