# Exchange complex, leaching, biocycling and soil reaction

As soils age, rain washes out the calcium, magnesium, potassium and
sodium that weathering released, and hydrogen and aluminium take their
place on the exchange complex. This is the path from a young, base-rich
soil to an acid one: from Alfisols to Ultisols, from Luvisols to
Acrisols. In dry climates the water stops in the profile, and calcite
and sodium accumulate instead.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`

Functions covered:
[`pg_cec()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md),
[`pg_base_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md),
[`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md),
[`pg_exchangeable_al()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md),
[`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md),
[`pg_soil_co2()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md),
[`pg_calcite_solubility()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md),
[`pg_calcite_front()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md),
[`pg_capillary_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md),
[`pg_drainage_water_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md),
and the opt-in processes `"leaching"`, `"biocycling"`, `"carbonates"`,
`"decalcification"`, `"sodium"` and `"capillary"`. Each function has
[its own
article](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_base_saturation.html).

## The exchange complex

The cation exchange capacity follows the clay and the organic carbon:

\\\[ \mathrm{CEC} = 0.01\left\[a\_\mathrm{clay}\\,(C_l - K_c - G_b) +
a\_\mathrm{kaol} K_c + a\_\mathrm{gib} G_b + a\_\mathrm{om}\\,C\right\]
\quad \[\mathrm{mol_c\\,m^{-3}}\], \\\]

with the activities \\(a\\) in cmol_(c) kg⁻¹ (defaults: 2:1 clay 40,
kaolinite 8, gibbsite 1, organic carbon 300) and \\(C\\) the organic
carbon of all pools. The exchangeable bases \\(B_x\\) (mol_(c) m⁻³) are
a state variable; base saturation is \\(\mathrm{BS} =
B_x/\mathrm{CEC}\\). Both are tensors with one value per layer:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``,`\
`          ``"bioturbation"``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``,`\
`                   processes ``=`` ``proc``)`\
`cec`` ``<-`` `[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``sim``)`\
`bs`` ``<-`` `[`pg_base_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)`(``sim``)`\
`ph`` ``<-`` `[`pg_ph`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)`(``sim``)`

| Depth (cm) | CEC (mol_(c) m⁻³) | Bases (mol_(c) m⁻³) | Base saturation (%) |   pH |
|-----------:|------------------:|--------------------:|--------------------:|-----:|
|       0–10 |             167.3 |                17.6 |                  11 | 5.08 |
|      10–20 |             134.8 |                18.2 |                  13 | 5.15 |
|      20–30 |              96.6 |                17.8 |                  18 | 5.23 |
|      40–50 |              60.2 |                17.4 |                  29 | 5.36 |
|      60–70 |              67.6 |                25.0 |                  37 | 5.43 |
|     90–100 |              71.7 |                34.0 |                  47 | 5.53 |

The exchange complex after 20 kyr. {.table .table .pedo}

## Leaching

Weathering releases \\(y_b\\) mol_(c) of bases per kg of primary
minerals dissolved (default 2, a feldspar-rich rock). The percolating
water \\(q\\) leaves each layer with a base concentration proportional
to its base saturation, \\(c_b\\) at full saturation; what leaves a
layer enters the one below and is adsorbed there:

\\\[ F_i = q\\,c_b\\,\mathrm{BS}\_i, \qquad \frac{dB\_{x,i}}{dt} =
y_b\\,w_i + \frac{F\_{i-1} - F_i}{\Delta z}, \qquad F_0 =
b\_\mathrm{dep}, \\\]

where \\(w_i\\) is the primary-mineral mass weathered and
\\(b\_\mathrm{dep}\\) the atmospheric deposition of bases (dust, sea
salt; mol_(c) m⁻² yr⁻¹). A depletion front moves down with time. Where
weathering no longer supplies bases, the base saturation tends to the
floor that deposition holds:

\\\[ \mathrm{BS} \to \frac{b\_\mathrm{dep}}{q\\,c_b}. \\\]

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`one`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``3e5``, steps ``=`` ``300``,`\
`                   processes ``=`` ``proc``, record_every ``=`` ``5000``)`

![Figure 1. One profile through 300 kyr: the bases leave from the top
down.](bases-ph_files/figure-html/front-plot-1.png)

Figure 1. One profile through 300 kyr: the bases leave from the top
down.

The deposition floor in action: profiles with 800 mm of percolation,
with and without deposition, followed to 1.2 Myr.

\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e4``, ``3e4``, ``1e5``, ``2e5``, ``5e5``, ``1.2e6``)`\
`bdep`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.005``, ``0.015``)`\
`n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`cb`` ``<-`` ``0.0562`\
`q`` ``<-`` ``0.8`\
`s_f`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``cb``, bdep ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``bdep``, each ``=`` ``n``)``,`\
`                             B ``=`` ``3`` ``*`` ``n``)``,`\
`                   ``g``, years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, ``3``)``, steps ``=`` ``200``, processes ``=`` ``proc``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``q``, B ``=`` ``3`` ``*`` ``n``)``)`\
`bs_whole`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``s_f``$``state``$``Bx``$``sum``(``dim ``=`` ``2``)`` ``/`` `[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``s_f``)``$``sum``(``dim ``=`` ``2``)``)`

![Figure 2. Deposition holds a floor under the base saturation of old
soils.](bases-ph_files/figure-html/floor-plot-1.png)

Figure 2. Deposition holds a floor under the base saturation of old
soils.

### Deposition from the climate and the coast

The deposition comes from the climate and the distance to the coast.
[`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)
multiplies the annual precipitation by the concentration of the rain;
the sea salts (Na, Mg) fall with the distance \\(d\\) to the open coast,
and Ca and K are a regional background:

\\\[ c(d) = c\_\mathrm{inland} + c\_\mathrm{coast}\\,e^{-d/L} \quad
\[\mathrm{\mu eq\\,L^{-1}}\], \\\]

\\\[ c\_\mathrm{Na} = 1.74 + 36.7\\,e^{-d/71}, \quad c\_\mathrm{Mg} =
0.63 + 7.6\\,e^{-d/71}, \quad c\_\mathrm{Ca} = 1.81, \quad c\_\mathrm{K}
= 0.51, \\\]

fitted on the volume-weighted means of 17 NADP/NTN stations of Oregon,
Washington and California, 36 to 520 km from the Pacific; leaving one
station out, the sodium is predicted within a factor 1.55. `bdep` is
Ca + Mg + K and `ndep` the sodium (mol_(c) m⁻² yr⁻¹); `dust` and `dry`
add the dry deposition that the rain gauges miss. For the four USGS
chronosequences:

\
`sites`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``site ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Cowlitz River"``, ``"Honcut"``, ``"Merced"``, ``"Ventura"``)``,`\
`                    prec_mm ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1375``, ``570``, ``300``, ``360``)``, coast_km ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``104``, ``190``, ``136``, ``8``)``)`\
`dep`` ``<-`` `[`pg_deposition`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)`(``sites``$``prec_mm``, ``sites``$``coast_km``)`

| Site | Rain (mm/yr) | To the coast (km) | Ca + Mg + K (mmol_(c) m⁻² yr⁻¹) | Na (mmol_(c) m⁻² yr⁻¹) |
|:---|---:|---:|---:|---:|
| Cowlitz River | 1375 | 104 | 6.5 | 14.1 |
| Honcut | 570 | 190 | 2.0 | 2.4 |
| Merced | 300 | 136 | 1.2 | 2.1 |
| Ventura | 360 | 8 | 3.5 | 12.4 |

What the rain brings to four sites. {.table .table .pedo}

At Cowlitz River (1375 mm of rain 104 km from the Pacific) the base
cations of the rain, 0.0065 mol_(c) m⁻² yr⁻¹, hold the base saturation
of the old surfaces; fitted on that base saturation, the deposition was
0.0084, 30 % more than the rain brings (the rain gauges miss the dry
deposition), for a base saturation RMSE of 15.0 % against 16.4 % with
the rain. At the dry sites (Honcut, Merced: 3.8 mm a year percolates at
Merced) the same floor saturates the old profiles, because the leaching
water carries at most \\(c_b\\) whatever the evapotranspiration
concentrates; the scenarios of the package for these sites give them the
sodium of their rain only.

### Two options that stay off

The opt-in `adep` lets the anions deposited with the rain (chloride,
sulphate, nitrate) leave with the water as counter-ions of the bases,
\\(F_i = \mathrm{BS}\_i\\,(q\\,c_b + a\_\mathrm{dep})\\), which lowers
the floor to \\(b\_\mathrm{dep} / (q\\,c_b + a\_\mathrm{dep})\\). Tested
on the USGS chronosequences with the rain values it strips the bases
that weathering supplies at Merced and loses published orders (base
saturation RMSE 12.8 % to 17.6 % at best, orders 24 to 22 of 25), so it
stays 0. The pH of the oldest Honcut profiles (simulated 4.8, measured
5.8) remains too low; the section on biocycling below shows where.

By default every layer is leached by the percolation \\(q\\) below the
root zone. The opt-in `fw` lets a share of the water that roots take up
flush the layers above them first, \\(q_i = q + f_w\\,(w(z_i) - q)\\)
with \\(w(z)\\) the water flux of the section on calcite below. Tested
on the USGS chronosequences, it strips the topsoil instead of the
clay-rich Bt, where the measured base saturation is lowest; `fw` stays
0.

## Biocycling

Roots take up exchangeable bases and litter returns them to the surface.
Uptake falls with depth over \\(z_r\\):

\\\[ k_i = k_b\\,e^{-z_i/z_r}, \qquad
\frac{dB\_{x,i}}{dt}\Big\|\_\mathrm{bio} = -k_i B\_{x,i} + w_i \sum_j
k_j B\_{x,j}\\,\Delta z, \\\]

with \\(w_1 = 1/\Delta z\\) and \\(w_i = 0\\) below: biocycling pumps
bases upward. Uptake is proportional to \\(B_x\\), so a depleted subsoil
feeds little.

### How deep the roots take bases

The depth of the uptake of bases is \\(z_r\\) times `zb_zr` (default 1):
\\(z_r\\) also sets where the roots take up water (section on calcite),
and roots can take up bases deeper. On the USGS chronosequences this is
where the pH of the oldest Honcut profiles goes wrong: measured, it is
6.2-6.9 in the top 60 cm, 4.9-5.4 in the Bt and higher below, the
pattern of roots that bring bases up from depth; simulated, 4.7 at the
surface, and right in the Bt. Taking bases up to 1 m deep (`zb_zr` =
3.3, `kb` = 1e-4) brings the Honcut pH bias from -0.44 to -0.12, but it
saturates the topsoil of the 3 Myr Merced terrace, where hardly any
water percolates (base saturation RMSE 12.0 to 21.5 %). One depth for
every site does not fit; the vegetation differs. The oldest Honcut
profiles are under an oak savanna with blue oak, whose roots reach many
metres; Merced’s sites were chosen in grassland (USGS Bulletins 1590-G
and 1590-A). The package default stays at 1, and the chronosequence
scenarios take bases up to 1 m at Honcut only: the pH bias there falls
from -0.44 to -0.11 and the published orders are unchanged
(`dev/sci_roots.R`, `design/design.md`, section 4.5).

### One coupled step

With long steps, biocycling and leaching cannot be applied one after the
other: a step as long as the residence time of bases in the root zone
would empty the lower root zone into the surface layer before the water
reached it, and the result would depend on the number of steps. The two
are solved together, backward Euler, with saturation inside the step. A
layer that would hold more than its CEC stays at it and passes the
excess \\(e_i \ge 0\\) to the layer below:

\\\[ A\\,x + e_i - e\_{i-1} = r, \qquad x \le \mathrm{CEC}, \qquad e \ge
0, \qquad e\\,(\mathrm{CEC} - x) = 0, \\\]

\\\[ A = I + \Delta t\left(L\_\mathrm{leach} + \mathrm{diag}(k) -
w\\,(k\\,\Delta z)^\top\right). \\\]

\\(A\\) is an M-matrix, so the solution stays non-negative and conserves
bases. This linear complementarity problem is solved by active set, in
2-4 linear solves. With it, 200 steps match 3 200 to 0.4 points of base
saturation at every age of the four USGS chronosequences.

\
`kb`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e-4``, ``1e-3``, ``1e-2``)`\
`s_b`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``kb``, cb ``=`` ``0.0562``, B ``=`` ``3``)``, ``g``,`\
`                   years ``=`` ``1e5``, steps ``=`` ``200``, processes ``=`` ``proc``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``3``)``)`

![Figure 3. Strong uptake keeps the topsoil saturated over a depleted
subsoil.](bases-ph_files/figure-html/biocycling-plot-1.png)

Figure 3. Strong uptake keeps the topsoil saturated over a depleted
subsoil.

On the USGS chronosequences `kb` is chosen with `cb`: every `kb` from
3e-5 to 1e-3 keeps 24 of 25 published soil orders, and base saturation
at the measured horizons is best at 1e-4 (RMSE 13.9 %; 17.4 at 1e-3).
The default stays at 1e-2, the physical order of base uptake by forests;
in the model the bases return within the step and only to the surface,
so a forest-like uptake saturates the root zone more than the measured
profiles show.

| Setting | Value | Chosen on |
|:---|:---|:---|
| `kb` | 1e-4 yr⁻¹ | published orders, then base saturation |
| `cb` | 0.0562 mol_(c) m⁻³ | published orders (24/25; 21/25 leaving one site out) |
| `bdep`, Cowlitz River | 0.0065 mol_(c) m⁻² yr⁻¹ | its rain ([`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)), not fitted |

Settings for the USGS chronosequences. {.table .table .pedo}

## Soil reaction and exchangeable aluminium

pH and exchangeable aluminium are not state variables: they are computed
from the exchange complex, so they are differentiable in the parameters.
[`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)
uses a relation of the Henderson-Hasselbalch form for a weak-acid
exchanger,

\\\[ \mathrm{pH} = \mathrm{pH}\_{50} +
\mathrm{pH}\_\mathrm{om}\\,f\_\mathrm{om} +
s\\,\log\_{10}\frac{\mathrm{BS}}{1 - \mathrm{BS}}, \qquad \mathrm{BS}
\le 99.5\\,\\%, \quad 3.5 \le \mathrm{pH} \le 7.5, \\\]

with \\(\mathrm{pH}\_{50}\\) = 5.55 and \\(s\\) = 0.50 calibrated on 198
non-calcareous horizons of four USGS chronosequences (Rogness et
al. 2024). \\(f\_\mathrm{om}\\) is the organic share of the CEC,
\\(0.01\\,a\_\mathrm{om}\\,C/\mathrm{CEC}\\): if the weak acid groups of
organic matter held their protons more firmly than the clay, an organic
horizon would be more acid at the same base saturation,
\\(\mathrm{pH}\_\mathrm{om} \< 0\\). Fitted on the same horizons the
term has the other sign, +0.4 (RMSE 0.693 against 0.702), and it
predicts worse when one chronosequence is left out, so `ph_om` stays 0
and the relation is the one of the clay. Calcite pulls the pH toward
`ph_cal` = 8.05, with weight \\(1 - e^{-C_c/28}\\) (28 mol_(c) m⁻³ is
0.1 % CaCO₃); exchangeable sodium pulls it toward `ph_na` = 10, with
weight \\(\mathrm{ESP}^8/(\mathrm{ESP}^8 + e\_\mathrm{na}^8)\\), halfway
at `e_na` = 35 % of the CEC.

[`pg_exchangeable_al()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)
splits the exchangeable acidity between Al and H: Al³⁺ hydrolyses and
leaves the exchange complex as the pH rises above about 5.5,

\\\[ \mathrm{Al} = \frac{\mathrm{CEC} - B_x}{1 +
\exp\left\[(\mathrm{pH} - \mathrm{pH}\_\mathrm{Al})/0.25\right\]},
\qquad \mathrm{pH}\_\mathrm{Al} = 5 . \\\]

Both functions take a state and parameters, so they can be evaluated on
a constructed exchange complex:

\
`layers`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.01``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``layers``)`\
`bs`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0.005``, ``1``, length.out ``=`` ``layers``$``n``)`\
`s``$``Bx`` ``<-`` `[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``s``, ``p``)`` ``*`\
`  ``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``bs``, ``1``)``, dtype ``=`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)``)`\
`ph`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_ph`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)`(``s``, ``p``)``)`\
`acidity`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``s``, ``p``)`` ``-`` ``s``$``Bx``)`\
`al_share`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_exchangeable_al`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)`(``s``, ``p``)``)`` ``/`` `[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``acidity``, ``1e-9``)`

![Figure 4. Bases set the pH, and the pH sets the
aluminium.](bases-ph_files/figure-html/ph-curve-plot-1.png)

Figure 4. Bases set the pH, and the pH sets the aluminium.

| Base saturation              |   pH |
|:-----------------------------|-----:|
| 9 %                          | 5.05 |
| 50 %                         | 5.55 |
| 91 %                         | 6.05 |
| 99.5 % and above, no calcite | 6.70 |

Base saturation and pH. {.table .table .pedo}

## Calcite and sodium in dry climates

Where little water percolates, the bases released or deposited above the
CEC move down with the water, which carries at most the calcite
solubility \\(c\_\mathrm{cal}\\) (3 mol_(c) m⁻³) times its flux. The
flux falls with depth as roots take the water up:

\\\[ w(z) = q + \mathrm{E}\\!\left\[(mP - q)^+\\, e^{-z/(m
z_r)}\right\], \\\]

with \\(P\\) the precipitation and \\(m\\) the precipitation of a year
relative to the mean (lognormal, coefficient of variation `prec_cv`): a
wet year wets the soil deeper. In each layer the exchange complex, its
calcite and what arrives from above fill the CEC; the rest goes down, at
most \\(\mathrm{cap}\_i = c\_\mathrm{cal}\\,w_i\\,\Delta t/\Delta z\\):

\\\[ c_i = \min\\!\left(\mathrm{cap}\_i,\\ \max\\!\left(0,\\ c\_{i-1} +
x_i + C\_{c,i} - \mathrm{CEC}\_i\right)\right), \qquad C\_{c,i}
\leftarrow r_i - c_i . \\\]

The surface is washed of calcite, which accumulates where the water
stops: a calcic horizon. Sodium, released by weathering (`f_na` of the
bases) or deposited with the rain and sea spray (`ndep`), is held `s_na`
= 100 times more weakly than Ca and Mg; plants take up Ca, Mg and K but
not sodium. The excess \\(c_i\\) flows through a layer during the step
as through a stirred tank, and leaves with sodium in the share \\(y =
s\\,\mathrm{ESP}/(1 + (s - 1)\\,\mathrm{ESP})\\) of its cations. With
\\(N_i\\) the sodium of the layer (exchangeable and in salts),
\\(m\_{i-1}\\) the sodium arriving from above, \\(s' = s/(1 + (s -
1)\\,\mathrm{ESP}\_0)\\) at the start of the step and \\(k_i =
c_i\\,s'/\mathrm{CEC}\_i\\), the sodium leaving the layer is the exact
solution over the step,

\\\[ \frac{dN_i}{dt} = m\_{i-1} - \frac{c_i\\,s'}{\mathrm{CEC}\_i}\\,N_i
\quad\Rightarrow\quad m_i = \left(1 - \frac{1 - e^{-k_i}}{k_i}\right)
m\_{i-1} + \left(1 - e^{-k_i}\right) N_i , \\\]

at most \\(c\_\mathrm{na}\\) (1 mol_(c) m⁻³) times the water flux:
sodium salts are soluble and do not take the room of calcite. Its steady
state, \\(\mathrm{ESP}/(1 - \mathrm{ESP}) = y/(s\\,(1 - y))\\), does not
depend on the length of the step. Water loaded with salts holds sodium
back: with Gapon exchange the selectivity for Ca and Mg against sodium
falls as the square root of the concentration. `s_na` holds for water at
the leaching concentration \\(c_b\\), which carries \\(C\_\mathrm{ref} =
w\\,c_b\\,\Delta t/\Delta z\\) in the step; water that also carries the
excess is more concentrated, and

\\\[ s = \max\\!\left(1,\\
s\_\mathrm{na}\left(\frac{C\_\mathrm{ref}}{C\_\mathrm{ref} +
c_i}\right)^{g\_\mathrm{na}}\right), \qquad g\_\mathrm{na} = 0.5 . \\\]

On the Merced chronosequence (granitic alluvium, 300 mm of rain) these
keep 6.8 % exchangeable sodium in the non-sodic horizons, against 4.6 %
measured (0.8 % when a long step’s excess emptied every layer it
passed). A coastal, semi-arid profile (360 mm of rain, 15 °C, 8 km from
the sea), with calcium dust and sea salt:

\
`g3`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``3``, ``0.1``)`\
`cv`` ``<-`` ``0.225`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e4``, ``4e4``, ``8e4``)`\
`dep`` ``<-`` `[`pg_deposition`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)`(``360``, ``8``, dust ``=`` ``0.063``)`\
`sim_c`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, bdep ``=`` ``dep``$``bdep``, ndep ``=`` ``0.035``,`\
`                               f_na ``=`` ``0.29``, B ``=`` ``3``)``,`\
`                     ``g3``, years ``=`` ``ages``, steps ``=`` ``150``,`\
`                     state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g3``, B ``=`` ``3``, calcite ``=`` ``237``)``,`\
`                     forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, prec ``=`` ``0.36``, prec_cv ``=`` ``cv``,`\
`                                          perc ``=`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``360``, ``15``, cv ``=`` ``cv``)``,`\
`                                          B ``=`` ``3``)``,`\
`                     processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``proc``, ``"carbonates"``, ``"sodium"``)``)`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim_c``, spc ``=`` ``FALSE``)`

![Figure 5. In a dry climate, calcite and sodium stay below the first
metre.](bases-ph_files/figure-html/calcite-plot-1.png)

Figure 5. In a dry climate, calcite and sodium stay below the first
metre.

The climate, deposition and sodium settings are those chosen for the
Ventura chronosequence (marine sandstone on the California coast): the
base cations of the rain (0.0035 mol_(c) m⁻² yr⁻¹) and 0.063 of calcium
dust, the upper bound of the dust traps of southern California, 0.035
mol_(c) m⁻² yr⁻¹ of sea-salt sodium (8 kg Na ha⁻¹ yr⁻¹; 0.012 from the
rain, the rest dry deposition of sea spray) and a sodium share of 0.29
of the bases released by weathering. The marine sandstone brings calcite
of its own: the youngest Ventura profile holds 0.85 % CaCO₃ more than
its zirconium allows for silicate calcium (237 mol_(c) m⁻³, `calcite` of
[`pg_initial_state()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)).
With both, the 12 calcic horizons of the chronosequence are calcareous.
A dust fitted without the inherited calcite, 0.15, 2.4 times the bound,
made 11, and put up to 26 % CaCO₃ in Bt horizons whose total calcium
allows 3 %. The other rates are the generic defaults, so the profile is
an illustration, not a fit to Ventura.

## Decalcification and soil CO₂

Calcite dissolves as carbonic acid, so the water dissolves more of it
where the soil air is rich in CO₂. With the opt-in process
`"decalcification"` (which needs `"carbonates"`), the solubility is no
longer the constant \\(c\_\mathrm{cal}\\) but follows the soil CO₂ and
the temperature. In an open calcite-CO₂-water system, calcium rises with
the cube root of the CO₂ pressure and falls with warming (Plummer and
Busenberg 1982):

\\\[ c(z) = c\_\mathrm{cal}\\,e^{-0.015\\,(T -
10)}\left(\frac{p\_\mathrm{CO_2}(z)}{0.01}\right)^{1/3}, \\\]

so \\(c\_\mathrm{cal}\\) becomes the solubility at 1 % CO₂ and 10 °C
([`pg_calcite_solubility()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md)).
The CO₂ is produced by respiration: the carbon respired by decomposition
in the step, plus root respiration \\(f\_\mathrm{root}\\) times the
carbon input \\(I\\) of each layer. It diffuses to the atmosphere (0.042
% CO₂) with coefficient \\(D\\) (`d_co2`), with no flux at the base. At
steady state (Cerling 1984),

\\\[ -D\\,\frac{d^2 C}{dz^2} = R_h(z) + f\_\mathrm{root}\\,I(z), \qquad
C(0) = C\_\mathrm{atm}, \quad
\left.\frac{dC}{dz}\right\|\_{\mathrm{base}} = 0, \\\]

solved layer by layer with cumulative sums and turned into a partial
pressure with the ideal gas law
([`pg_soil_co2()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md)).
The depth of the decalcification front, the top of the first layer with
at least 0.5 % CaCO₃ (the content at which a soil effervesces), is
[`pg_calcite_front()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md).

In a humid climate (10 °C, 800 mm), a parent material with 20 % CaCO₃
loses its calcite from the top down. With a constant solubility the
front follows the mass balance \\(c\_\mathrm{cal}\\,q\\,t / C\_{c,0}\\).
With the CO₂ dependence the solubility is below \\(c\_\mathrm{cal}\\)
near the surface, where the CO₂ escapes, and the front is 10-20 %
shallower:

\
`g4`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``3``, ``0.05``)`\
`cc0`` ``<-`` ``20`` ``*`` ``1400`` ``/`` ``(``100`` ``*`` ``0.05``)`` ``# 20 % CaCO3, molc m-3`\
`qh`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``800``, ``10``)``)`\
`humid`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``10``, perc ``=`` ``qh``, prec ``=`` ``0.8``)`\
`start`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g4``, clay ``=`` ``100``, primary ``=`` ``400``, calcite ``=`` ``cc0``)`\
`calc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"leaching"``, ``"carbonates"``,`\
`          ``"bioturbation"``)`\
`front`` ``<-`` ``function``(``processes``)`` ``{`\
`  ``s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``cb ``=`` ``0.1``)``, ``g4``, years ``=`` ``1e4``, steps ``=`` ``100``,`\
`                   forcing ``=`` ``humid``, state ``=`` ``start``, processes ``=`` ``processes``,`\
`                   record_every ``=`` ``10``)`\
`  ``z`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``s``$``times``)``)``, ``function``(``k``)`` `[`pg_calcite_front`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md)`(``s``, time ``=`` ``k``)``)`\
`  `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``year ``=`` ``s``$``times``[``, ``1``]``, depth ``=`` ``z``)`\
`}`\
`constant`` ``<-`` ``front``(``calc``)`\
`from_co2`` ``<-`` ``front``(`[`c`](https://rdrr.io/r/base/c.html)`(``calc``, ``"decalcification"``)``)`

![Figure 6. The decalcification front sinks at the pace of the
water.](bases-ph_files/figure-html/decalcification-plot-1.png)

Figure 6. The decalcification front sinks at the pace of the water.

After 10 kyr the front stands at 170 cm with the constant solubility and
at 145 cm with the one from soil CO₂. The small steps of the lines are
the layers of the grid.

A limit, found on the Kane fan chronosequence (Bighorn Basin, 165 mm of
rain): the water flux falls with depth by root uptake only, so all of
the rain passes the topsoil. In a dry climate most of it evaporates from
the top decimetres, which keeps the carbonate near the surface. The
model takes the calcite there 1-2 m too deep; soil evaporation in the
water flux is the fix, left for later.

## Salts from a shallow water table

Where groundwater is near the surface, capillarity brings it up to the
roots; the water leaves and its salts stay. The process `"capillary"`
adds them. The upward flux falls with the depth of the water table
\\(D\\) (m):

\\\[ q = q\_\mathrm{cap}\\, e^{-D/z\_\mathrm{cap}} \qquad
\[\mathrm{m\\,yr^{-1}}\]. \\\]

The water carries \\(c\_\mathrm{gw}\\) (20 mol_(c) m⁻³) of cations, half
of them sodium by default (\\(f\_\mathrm{gw}\\)), left in the layers
above the water table where roots take up the water. Percolation carries
them down again, so salts build up where the water table is shallow and
the rain too little to wash them out.
[`pg_capillary_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md)
gives what one step adds. A valley floor under 450 mm of rain at 15 °C,
after 10 kyr, with the water table at three depths:

\
`wt`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1.5``, ``2``, ``3``)`\
`sim_w`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, B ``=`` ``3``)``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.1``)``,`\
`                     years ``=`` ``1e4``, steps ``=`` ``200``,`\
`                     forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``450``, ``15``)``,`\
`                                          prec ``=`` ``0.45``, wt ``=`` ``wt``, B ``=`` ``3``)``,`\
`                     processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``proc``, ``"carbonates"``, ``"sodium"``, ``"capillary"``)``)`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim_w``, spc ``=`` ``FALSE``)`

![Figure 7. A shallow water table brings salts faster than rain removes
them.](bases-ph_files/figure-html/capillary-plot-1.png)

Figure 7. A shallow water table brings salts faster than rain removes
them.

A water table at 3 m leaves the soil as the rain makes it; at 1.5 m the
salts reach the subsoil faster than they are washed out.

A water table that moves through the year is given month by month,
`pg_forcing(wt_months = )`: the flux is the mean over the months, so a
few wet months bring up more salt than the mean depth would. Where the
water table was not measured,
[`pg_drainage_water_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)
gives a depth for each drainage class of the soil survey, a coarse
reading of their descriptions. The defaults are orders of magnitude, and
the example is an illustration: fitted on pedons of California, Oregon
and Washington, the rise is much smaller (`design/design.md`, section
6.3).

**Do not use the simulated sodium to tell sodic soils from others under
the same rain.** It was tested on 1003 pedons of the three states left
out of the fits, with the climate, the water table and the salts of the
groundwater read from maps and wells. Of a sodic soil (ESP of 15 % or
more) and another within 25 km under similar rain, the sodic one was
given the larger ESP in 50 to 54 % of the pairs, no better than a coin.
Once the rain was known, the simulated ESP added nothing to the
prediction. What did tell such soils apart is the texture of the
subsoil, finer in the sodic ones, and the percolation and the capillary
rise of the model do not depend on it. Sodium shows here how a profile
responds to its water; whether a given soil is sodic has to be measured
(`design/m5-regional-results.md`, section 47).

## Parameters of this vignette

| Name | Meaning | Process | Default | Unit |
|:---|:---|:---|---:|:---|
| `yb` | Base cations released per kg of weathered primary minerals | leaching | 2 | mol_(c) kg⁻¹ |
| `cb` | Base-cation concentration of percolating water at full base saturation | leaching | 0.1 | mol_(c) m⁻³ |
| `a_clay` | Exchange capacity of clay | leaching | 40 | cmol_(c) kg⁻¹ |
| `a_om` | Exchange capacity of organic carbon | leaching | 300 | cmol_(c) kg⁻¹ |
| `kb` | Root uptake rate of exchangeable bases at the surface | biocycling | 0.01 | yr⁻¹ |
| `zr` | e-folding depth of root uptake | biocycling | 0.3 | m |
| `ph50` | pH (H₂O) at 50 % base saturation | acidity | 5.55 | – |
| `ph_slope` | Change of pH per unit of log10(BS / (1 - BS)) | acidity | 0.5 | – |
| `ph_al` | pH at which half of the exchangeable acidity is aluminium | acidity | 5 | – |
| `bdep` | Atmospheric deposition of base cations (dust, sea salt) onto the surface layer | leaching | 0 | mol_(c) m⁻² yr⁻¹ |
| `c_cal` | Calcite solubility in the soil water (Ca, at soil CO₂): what the percolating water carries | carbonates | 3 | mol_(c) m⁻³ |
| `ph_cal` | pH (water) of a calcareous layer | carbonates | 8.05 | – |
| `f_na` | Share of sodium in the bases released by weathering | sodium | 0.2 | – |
| `s_na` | Mobility of sodium relative to the other bases in the percolating water | sodium | 100 | – |
| `ndep` | Atmospheric deposition of sodium (sea salt) onto the surface layer | sodium | 0 | mol_(c) m⁻² yr⁻¹ |
| `c_na` | Sodium concentration the percolating water carries at most (sodium salts, apart from the calcite limit) | sodium | 1 | mol_(c) m⁻³ |
| `ph_na` | pH (water) of a sodic layer (sodium carbonate in the soil solution) | sodium | 10 | – |
| `e_na` | Exchangeable sodium (share of the CEC) at which the pH is halfway to ph_na | sodium | 0.35 | – |
| `f_exp` | Share of the bases taken up by plants that leaves with the harvest instead of returning with the litter | biocycling | 0 | – |
| `fw` | Share of the water taken up by roots that first carries bases down (0: the percolation below the root zone leaches every layer) | leaching | 0 | – |
| `ph_om` | Shift of ph50 for the organic exchange sites (weak acids counted in the CEC by sum of cations), per unit organic share of the CEC | acidity | 0 | – |
| `g_na` | Exponent of the fall of sodium mobility with the salt concentration of the water carrying the excess bases (Gapon exchange, the default: 0.5; 0: s_na at any concentration) | sodium | 0.5 | – |
| `h_exp` | Base cations (Ca, Mg, K) removed with the harvest, taken from the root zone | leaching | 0 | mol_(c) m⁻² yr⁻¹ |
| `d_co2` | Effective diffusivity of CO₂ in the soil | decalcification | 30 | m² yr⁻¹ |
| `f_root` | Root respiration relative to the carbon input (distributed like it) | decalcification | 1 | – |
| `zb_zr` | e-folding depth of the uptake of bases by roots relative to zr, the depth of the water uptake | biocycling | 1 | – |
| `adep` | Deposition of mobile anions (chloride, sulphate, nitrate of the rain) that leave with the percolating water and carry bases out with them | leaching | 0 | mol_(c) m⁻² yr⁻¹ |
| `q_cap` | Capillary rise from a water table at the surface; it falls as exp(-wt / z_cap) with the depth of the water table | capillary | 1 | m yr⁻¹ |
| `z_cap` | e-folding depth of the capillary rise with the depth of the water table | capillary | 0.5 | m |
| `c_gw` | Cations carried by the groundwater that rises (salts left where it is taken up or evaporates) | capillary | 20 | mol_(c) m⁻³ |
| `f_gw` | Share of sodium in the cations of the groundwater | capillary | 0.5 | – |

Defaults and units. {.table .table .pedo}

## References

- Cerling TE (1984). The stable isotopic composition of modern soil
  carbonate and its relationship to climate. *Earth and Planetary
  Science Letters* 71, 229–240.
  [doi](https://doi.org/10.1016%2F0012-821X%2884%2990089-X)
- Plummer LN, Busenberg E (1982). The solubilities of calcite, aragonite
  and vaterite in CO₂-H₂O solutions between 0 and 90 °C. *Geochimica et
  Cosmochimica Acta* 46, 1011–1040.
  [doi](https://doi.org/10.1016%2F0016-7037%2882%2990056-4)
- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
