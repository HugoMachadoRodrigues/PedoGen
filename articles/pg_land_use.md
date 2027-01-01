# pg_land_use(): a land use as numbers

**In one line.** Describes a land use by how it changes the processes of
the soil, relative to the native vegetation the soil formed under.

\
[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``)``                                ``# a preset`\
[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``, lime ``=`` ``0.05``, name ``=`` ``"limed"``)``   ``# a preset with one change`

## The equations

A land use \\(u\\) is a vector of eleven settings.
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
turns the native parameters \\(\theta\\) into those of the land use, by
a product or by a sum:

\\\[ \begin{gathered} I\_\mathrm{tot}^u = m_I\\,I\_\mathrm{tot}, \quad
\lambda^u = m\_\lambda\\,\lambda, \quad (k_f^u, k_s^u) = m_k\\,(k_f,
k_s), \quad D_0^u = m_D\\,D_0, \quad q^u = m_q\\,q,\\\\
z\_\mathrm{till}^u = z, \quad h\_\mathrm{exp}^u = h, \quad e^u =
\varepsilon / 1000, \quad b\_\mathrm{dep}^u = b\_\mathrm{dep} + l +
p,\\\\ a\_\mathrm{dep}^u = a\_\mathrm{dep} + \min(n,\\; c_N\\,q^u).
\end{gathered} \\\]

Nitrate leaves only with water, so the drainage limits it: \\(c_N\\) =
1.09 molc m⁻³, that is 15.2 mg N L⁻¹.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(m_I\\) | `input`: carbon input | multiplier | 1 / 0.8 / 0.8 |
| \\(m\_\lambda\\) | `input_depth`: depth of that input | multiplier | 1 / 1 / 1 |
| \\(m_k\\) | `decay`: decay of both carbon pools | multiplier | 1 / 1.21 / 1 |
| \\(m_D\\) | `fauna`: bioturbation | multiplier | 1 / 0.4 / 1 |
| \\(m_q\\) | `perc`: percolation | multiplier | 1 / 1.3 / 1.3 |
| \\(z\\) | `till`: plough depth | m | 0 / 0.25 / 0 |
| \\(h\\) | `export`: Ca, Mg, K in the harvest | molc m⁻² yr⁻¹ | 0 / 0.19 / 0 |
| \\(l\\) | `lime`: lime | molc m⁻² yr⁻¹ | 0 / 0 / 0 |
| \\(p\\) | `fertiliser`: bases in fertiliser | molc m⁻² yr⁻¹ | 0 / 0.12 / 0 |
| \\(n\\) | `nitrate`: nitrate leached | molc m⁻² yr⁻¹ | 0 / 0.41 / 0 |
| \\(\varepsilon\\) | `erosion`: lowering of the surface | mm yr⁻¹ | 0 / 0 / 0 |

Settings: native / cropland / pasture. {.table .table .pedo}

## What it looks like

Each setting of the cropland preset is applied alone, then all together,
to one soil.

![Left: 100 years after conversion. Right: points from the model, line
from the equation.](pg_land_use_files/figure-html/figure-1.png)

Left: 100 years after conversion. Right: points from the model, line
from the equation.

## In numbers

The effects do not add up. With \\(\Delta_k\\) the effect of setting
\\(k\\) alone, the interaction is \\(\Delta\_\mathrm{all} - \sum_k
\Delta_k\\): carbon lost to one cause is no longer there for another.

| Setting      | 0-30 cm (kg m⁻²) | 0-100 cm (kg m⁻²) | 0-30 cm, against native (%) |
|:-------------|-----------------:|------------------:|----------------------------:|
| Native       |            13.23 |             15.80 |                         0.0 |
| Less input   |            12.25 |             14.67 |                        -7.4 |
| Faster decay |            12.29 |             14.68 |                        -7.1 |
| Less fauna   |            13.32 |             15.80 |                         0.7 |
| Ploughing    |             9.62 |             12.20 |                       -27.3 |
| All together |             8.34 |             10.50 |                       -36.9 |
| Interaction  |                  |                   |                         4.1 |

Carbon after 100 years of each setting. {.table .table .pedo}

Ploughing alone acts by exposing the carbon held in aggregates, 35 % of
the slow pool, and by mixing. That share follows fractionation data
(Cotrufo et al. 2019), and its release rate was set on the time paired
sites take to reach a new equilibrium (Poeplau et al. 2011).

## An example

\
`limed`` ``<-`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``, lime ``=`` ``0.05``, erosion ``=`` ``1.54``, name ``=`` ``"limed slope"``)`\
[`unlist`](https://rdrr.io/r/base/unlist.html)`(``limed``[`[`c`](https://rdrr.io/r/base/c.html)`(``"input"``, ``"decay"``, ``"till"``, ``"lime"``, ``"erosion"``)``]``)`\
`#>   input   decay    till    lime erosion `\
`#>    0.80    1.21    0.25    0.05    1.54`

## Checked

Without tillage the long-run stock has a closed form, \\(C^\* =
I\_\mathrm{tot}\\,(1/k_f + h/k_s)\\), so input and decay change it by
exactly \\(m_I / m_k\\).

| Check                                            |  Result |
|:-------------------------------------------------|--------:|
| Native stock against \\(C^\*\\)                  | 1.2e-15 |
| Long-run ratio against \\(m_I / m_k\\) = 0.661   | 1.8e-15 |
| Nitrate against \\(\min(n, c_N q^u)\\)           | 2.2e-16 |
| Decay, fauna and fertiliser reach the parameters |   exact |

Numerical checks. {.table .table .pedo}

## Limits

The presets are level fields: erosion is 0 unless you set it, and tilled
fields erode at a median 1.54 mm yr⁻¹ (Montgomery 2007). There is no
rotation or fallow, and fertiliser is potassium and nitrate only.

## Where next

[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
gives the range and the source of each number;
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
runs the land uses;
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
tells the whole story.

## References

- Cotrufo MF, Ranalli MG, Haddix ML, Six J, Lugato E (2019). Soil carbon
  storage informed by particulate and mineral-associated organic matter.
  *Nature Geoscience* 12, 989–994.
  [doi](https://doi.org/10.1038%2Fs41561-019-0484-6)
- Montgomery DR (2007). Soil erosion and agricultural sustainability.
  *PNAS* 104, 13268–13272.
  [doi](https://doi.org/10.1073%2Fpnas.0611508104)
- Poeplau C, Don A, Vesterdal L, et al. (2011). Temporal dynamics of
  soil organic carbon after land-use change in the temperate zone.
  *Global Change Biology* 17, 2415–2427.
  [doi](https://doi.org/10.1111%2Fj.1365-2486.2011.02408.x)
