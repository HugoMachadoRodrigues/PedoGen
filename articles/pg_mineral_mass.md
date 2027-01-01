# pg_mineral_mass(): what weathering has left

**In one line.** Adds up the primary minerals and the clay of a soil,
per square metre, to see how much mass has gone.

\
[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``sim``)``           ``# kg per m2, one value per soil`\
[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``state``, ``grid``)``   ``# the same, from a state`

## The equations

\\\[ M_b = \Delta z \sum\_{i=1}^{N} \left( P\_{bi} + P^{\mathrm
s}\_{bi} + C\_{bi} \right). \\\]

Weathering turns a share \\(y\\) of the lost minerals into clay and the
rest leaves in solution. Clay can also leave through the base of the
column. The mass balance is

\\\[ M(0) - M(t) \\;=\\; \underbrace{(1-y)\\,\Delta z\sum_i \int_0^t k_i
P_i\\,dt'}\_{\text{dissolved}} \\;+\\; \underbrace{\int_0^t
F_N\\,dt'}\_{\text{clay leached}} . \\\]

Without mixing and illuviation each layer decays on its own, and the
loss has a closed form:

\\\[ M(0) - M(t) = (1-y)\\,P_0\\,\Delta z \sum\_{i=1}^{N}\left(1 -
e^{-k_i t}\right). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(P\\), \\(P^\mathrm{s}\\) | primary minerals, and the slow ones when they are on | kg m⁻³ | state |
| \\(C\\) | clay | kg m⁻³ | state |
| \\(y\\) | share of the weathered mass that becomes clay | none | 0.5 |
| \\(k_i\\) | weathering rate of layer \\(i\\), [`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md) | yr⁻¹ | computed |
| \\(F_N\\) | clay flux through the base of the column | kg m⁻² yr⁻¹ | computed |
| \\(P_0\\) | primary minerals at the start | kg m⁻³ | 300 |

Symbols. {.table .table .pedo}

## What it looks like

![Left: where 800 kg of minerals go. Right: loss rates in four
climates.](pg_mineral_mass_files/figure-html/figure-1.png)

Left: where 800 kg of minerals go. Right: loss rates in four climates.

## In numbers

| Age | Mass left (kg m⁻²) | Dissolved (kg m⁻²) | Clay leached (kg m⁻²) | Lost (%) | Mean loss (t km⁻² yr⁻¹) |
|:---|---:|---:|---:|---:|---:|
| 1 kyr | 796 | 4.0 | 0.1 | 0.5 | 4.06 |
| 10 kyr | 762 | 37.1 | 0.6 | 4.7 | 3.77 |
| 100 kyr | 589 | 203.1 | 8.2 | 26.4 | 2.11 |
| 1 Myr | 425 | 299.6 | 75.2 | 46.9 | 0.37 |

The mass budget of the default soil. {.table .table .pedo}

1 kg m⁻² per 1000 years is 1 t km⁻² yr⁻¹, the unit of river budgets. The
layers keep their thickness in the model, so the lost mass shows as a
lower density, not as a lower surface.

## Checked

| Check | Result |
|:---|---:|
| \\(M(0) = M(t)\\) + dissolved + leached, at 31 ages | 1.2e-14 |
| Loss against the closed form, four climates | 8.9e-16 |
| With iron oxides, no illuviation: mass missing from the balance (kg m⁻²) | 12.185 |
| Iron held in the oxides (kg m⁻²) | 12.185 |

Numerical checks. {.table .table .pedo}

With the process `"iron_oxides"`, part of the dissolved mass stays in
the soil as iron.
[`pg_mineral_mass()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)
does not count it: add `sum(Fo) * dz` to close the balance. With
illuviation on, add also `sim$iron_leached`, the iron that leaves
through the base with the clay.

## An example

\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``400``)`\
`start`` ``<-`` `[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``sim``$``initial``, ``g``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``start ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``start``)``, now ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``sim``)``)``,`\
`  dissolved ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``dissolved``)``, leached ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``leached``)``)`\
`#>      start        now  dissolved    leached `\
`#> 800.000000 588.702636 203.084423   8.212941`

## Where next

[`pg_weathering_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)
is the step that removes the mass;
[`pg_stock()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)
does the same sum for carbon; see
[`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md).

## References

- Brimhall GH, Dietrich WE (1987). Constitutive mass balance relations
  between chemical composition, volume, density, porosity, and strain in
  metasomatic hydrochemical systems. *Geochimica et Cosmochimica Acta*
  51, 567–587. [doi](https://doi.org/10.1016%2F0016-7037%2887%2990070-6)
- White AF, Blum AE (1995). Effects of climate on chemical weathering in
  watersheds. *Geochimica et Cosmochimica Acta* 59, 1729–1747.
  [doi](https://doi.org/10.1016%2F0016-7037%2895%2900078-E)
