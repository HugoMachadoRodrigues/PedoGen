# Weathering, clay formation and illuviation

How primary minerals weather into clay, how water moves the clay down,
and how clay itself loses silica in warm, wet climates.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`

Functions covered:
[`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md),
[`pg_weathering_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md),
[`pg_illuviation_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md),
[`pg_illuviation_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md),
[`pg_mineral_mass()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md),
[`pg_textural_ratio()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md),
and the opt-in processes `"slow_minerals"`, `"fine_clay"`,
`"kaolinisation"` and `"gibbsite"`. Each function has [its own
article](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_weathering_rate.html).

## Weathering of primary minerals

Weatherable primary minerals `P` (feldspars, micas, ferromagnesian
minerals) dissolve at a first-order rate that depends on temperature and
depth. A share \\(y\\) of the weathered mass becomes clay; the rest
leaves in solution:

\\\[ \frac{dP}{dt} = -k_w(z, T)\\,P, \qquad
\frac{dC_l}{dt}\Big\|\_\mathrm{w} = y\\,k_w(z, T)\\,P, \\\]

\\\[ k_w(z, T) = k_w\\,\exp\\!\left\[-\frac{E_a}{R}\left(\frac{1}{T} -
\frac{1}{T\_\mathrm{ref}}\right)\right\] e^{-z/z_w}, \qquad
T\_\mathrm{ref} = 283.15\\ \mathrm{K}. \\\]

The Arrhenius factor uses the mean annual temperature; \\(e^{-z/z_w}\\)
stands for the water and acidity that fall off with depth. Over a step
the decay is exact, \\(P^{n+1} = P^n e^{-k_w\Delta t}\\), so long steps
are safe.
[`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)
returns \\(k_w(z, T)\\) for every layer:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`temps`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``-``5``, ``30``, by ``=`` ``1``)`\
`Ea`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``40``, ``60``, ``80``)`\
`B`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)`\
`rate_t`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``Ea``, ``function``(``E``)`` ``{`\
`  ``p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``Ea ``=`` ``E``, B ``=`` ``B``)`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(``p``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``, B ``=`` ``B``)``, ``g``)``[``, ``1``]``)`\
`}``)`\
`zw`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``1``, ``2``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``zw ``=`` ``zw``, B ``=`` ``3``)`\
`rate_z`` ``<-`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(`[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(``p``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``3``)``, ``g``)``)`

![Figure 1. Weathering speeds up with warmth and fades with
depth.](weathering-clay_files/figure-html/rate-plot-1.png)

Figure 1. Weathering speeds up with warmth and fades with depth.

Half of the primary minerals at the surface are gone after \\(\ln 2 /
k_w(0, T)\\):

| Temperature (°C) | Rate (10⁻⁵ yr⁻¹) | Half-life (kyr) |
|-----------------:|-----------------:|----------------:|
|                0 |             0.79 |              88 |
|               10 |             2.00 |              35 |
|               20 |             4.77 |              15 |
|               27 |             8.47 |               8 |

Half-life of the primary minerals at the surface. {.table .table .pedo}

One step of
[`pg_weathering_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)
moves mass from `P` to clay and to the solution:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``400``)`\
`rate`` ``<-`` `[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(``p``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``)``, ``g``)`\
`w`` ``<-`` `[`pg_weathering_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)`(``s``$``P``, ``s``$``Cl``, ``rate``, ``p``, dt ``=`` ``1000``)`

| Depth (cm) | Primary minerals |  Clay | Dissolved in the step |
|-----------:|-----------------:|------:|----------------------:|
|          5 |           388.33 | 55.83 |                  5.83 |
|         15 |           389.43 | 55.29 |                  5.29 |
|         25 |           390.42 | 54.79 |                  4.79 |
|         35 |           391.32 | 54.34 |                  4.34 |

After one step of 1000 years (kg m⁻³). {.table .table .pedo}

### A slow stock of primary minerals

One stock with one rate sets a ceiling on the clay formed,
\\(y\\,P_0\\), reached once the stock is spent: some 50 kyr at a rate of
10⁻⁴ yr⁻¹. Soils go on gaining clay for much longer, because feldspars
outlast the glass, the amphiboles and the fine grains. With the process
`"slow_minerals"` a second stock (state `Ps`, `p_slow` kg m⁻³ at the
start) weathers at its own rate `kw_slow`, with the yield and the
temperature and depth dependence of the first. Before any transport, the
ceiling rises to the yield of both stocks:

\\\[ \frac{dP_s}{dt} = -\frac{k\_\mathrm{slow}}{k_w}\\,k_w(z, T)\\,P_s,
\qquad C_l(\infty) = C_l(0) + y\\,(P_0 + P\_{s,0}) . \\\]

\
`ages`` ``<-`` ``10``^`[`seq`](https://rdrr.io/r/base/seq.html)`(``3``, ``6.3``, length.out ``=`` ``12``)`\
`clay_of`` ``<-`` ``function``(``processes``)`` ``{`\
`  ``B`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`  ``s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kw ``=`` ``1e-4``, B ``=`` ``B``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``60``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``350``, B ``=`` ``B``)``,`\
`                   processes ``=`` ``processes``)`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``s``$``state``$``Cl``$``mean``(``dim ``=`` ``2``)``)`\
`}`\
`base`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"weathering"``, ``"bioturbation"``)`\
`one_stock`` ``<-`` ``clay_of``(``base``)`\
`two_stocks`` ``<-`` ``clay_of``(`[`c`](https://rdrr.io/r/base/c.html)`(``base``, ``"slow_minerals"``)``)`

![Figure 2. With a slow stock, clay keeps forming after the bulk is
spent.](weathering-clay_files/figure-html/slow-minerals-plot-1.png)

Figure 2. With a slow stock, clay keeps forming after the bulk is spent.

The two stocks can be told apart only by old dated soils, or by an
element of the slow minerals such as sodium: `p_slow` and `kw_slow` come
from the total elements of dated soils
([`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)),
and in a fit on young soils they are better held than estimated.

## Clay illuviation

Water percolating through the profile disperses clay near the surface
and deposits it deeper, where pores are finer and the soil drier. This
builds the textural B horizon (Bt, argic) of Alfisols, Ultisols,
Luvisols and Argissolos. In each step:

1.  **Mobilisation.** Each layer releases a share of its clay, \\(M_i =
    C\_{l,i}\left(1 - e^{-k\_{d,i}\Delta t}\right)\\), with \\(k\_{d,i}
    = k_d \\,(q/q\_\mathrm{ref})\\, e^{-z_i/z_d}\\): strongest at the
    surface and proportional to the percolation \\(q\\)
    (\\(q\_\mathrm{ref}\\) = 0.3 m yr⁻¹). This empties the eluvial
    horizon (E).
2.  **Filtering.** The suspension moves down layer by layer. Each layer
    retains a share \\(r = 1 - e^{-\phi\Delta z}\\) of what passes
    through it (\\(\phi\\), the filter coefficient, m⁻¹). With \\(s =
    1 - r\\) and \\(F_0 = 0\\):

\\\[ F_i = s\\,(F\_{i-1} + M_i), \qquad D_i = F\_{i-1} + M_i - F_i .
\\\]

\\(F_i\\) is the flux leaving layer \\(i\\), \\(D_i\\) the clay
deposited in it, and \\(F_N\\) leaves the column. Because \\(\phi\\) is
constant, the recursion is a fixed lower-triangular map \\(F = T M\\)
with

\\\[ T\_{ij} = s^{\\,i - j + 1}, \quad j \le i, \\\]

built once per simulation by
[`pg_illuviation_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md).
A step is then a batched matrix product: exact and mass-conserving,
\\(\sum_i D_i + F_N = \sum_i M_i\\).

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`op`` ``<-`` `[`pg_illuviation_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.5``)``, ``g``, dt ``=`` ``10``)`

![Figure 3. The two halves of a step: what is mobilised, and where it
goes.](weathering-clay_files/figure-html/operator-plot-1.png)

Figure 3. The two halves of a step: what is mobilised, and where it
goes.

Column \\(j\\) of \\(T\\) reads downwards: the share of the clay
mobilised in layer \\(j\\) that passes the bottom of each layer \\(i\\)
below it. Applying the step alone to a uniform clay profile grows a Bt
whose depth is set by the filter coefficient:

\
`phi`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``3``, ``10``)`\
`op`` ``<-`` `[`pg_illuviation_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``phi ``=`` ``phi``, B ``=`` ``3``)``,`\
`                              `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.5``, B ``=`` ``3``)``, ``g``, dt ``=`` ``10``)`\
`cl`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``100``, B ``=`` ``3``)``$``Cl`\
`lost`` ``<-`` ``0`\
`for`` ``(``i`` ``in`` ``1``:``1000``)`` ``{`\
`  ``st`` ``<-`` `[`pg_illuviation_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md)`(``cl``, ``op``, ``g``)`\
`  ``cl`` ``<-`` ``st``$``Cl`\
`  ``lost`` ``<-`` ``lost`` ``+`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``st``$``leached``)`\
`}`

![Figure 4. A strong filter holds the clay high, a weak one lets it
through.](weathering-clay_files/figure-html/filtering-plot-1.png)

Figure 4. A strong filter holds the clay high, a weak one lets it
through.

| Filter coefficient (m⁻¹) | In the column (kg m⁻²) | Leached (kg m⁻²) | Sum (kg m⁻²) |
|---:|---:|---:|---:|
| 1 | 67.72 | 32.28 | 100 |
| 3 | 87.58 | 12.42 | 100 |
| 10 | 98.76 | 1.24 | 100 |

Where the 100 kg m⁻² of clay went. {.table .table .pedo}

The bases held on the clay and the iron oxides that coat it travel with
the mobilised clay, routed by the same operator
([`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md),
[`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)).

### Fine and coarse clay

A subsoil rich in clay may have received it from above or formed it in
place, and the total clay does not say which. The fine clay (below 0.2
µm) helps: it moves more easily, so the ratio of fine to total clay
falls where clay left and rises where it stopped. With the process
`"fine_clay"` the fine clay (state `Fi`, part of `Cl`) is mobilised at
`kd` and the coarse clay at `r_kd` times it. The parent material has the
share `fi_par` of fine clay, and the clay formed by weathering the share
`fi_new`: with the same share in both, clay formed in place leaves the
ratio as it was.

\\\[ M_i = F\_{i}^{\\,c}\left(1 - e^{-k\_{d,i}\Delta t}\right) +
\left(C\_{l,i} - F\_{i}^{\\,c}\right)\left(1 -
e^{-r\_{kd}\\,k\_{d,i}\Delta t}\right), \\\]

with \\(F^{\\,c}\\) the fine clay.

\
`r_kd`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0.5``, ``0.2``)`\
`s_f`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kd ``=`` ``5e-4``, r_kd ``=`` ``r_kd``, B ``=`` ``3``)``, ``g``,`\
`                   years ``=`` ``2e4``, steps ``=`` ``100``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"weathering"``, ``"illuviation"``, ``"bioturbation"``,`\
`                                 ``"fine_clay"``)``)`

![Figure 5. Fine clay marks where clay left and where it
stopped.](weathering-clay_files/figure-html/fine-clay-plot-1.png)

Figure 5. Fine clay marks where clay left and where it stopped.

With one mobility (\\(r\_{kd}\\) = 1) the clay moves but the share does
not change.

Measured ratios enter a fit as `fine_clay_pct`, beside the clay.

Counts of the grains tell the weathering without the clay. The
weatherable over the resistant grains of the sand or coarse silt enter a
fit as `weatherable`: only their change within a profile is compared
with that of the primary minerals, so the parent material does not have
to be known, but the sediment must be uniform with depth.

## Weathering and illuviation together

Weathering supplies clay, illuviation moves it, bioturbation mixes it
back.
[`pg_textural_ratio()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)
summarises the result: the largest clay content below the eluvial zone
over the mean clay content of the top 20 cm,

\\\[ T_r = \frac{\max\_{z \> 20\\,\mathrm{cm}}
C_l(z)}{\overline{C_l}(0\text{–}20\\,\mathrm{cm})} . \\\]

Values above 1.2 to 1.8, depending on the clay content and the system,
mark a textural B horizon. Simulating the ages as a batch:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``3e3``, ``1e4``, ``3e4``, ``1e5``, ``3e5``)`\
`n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`perc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``0.3``, ``0.6``)`\
`s_q`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3`` ``*`` ``n``)``, ``g``, years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, ``3``)``, steps ``=`` ``200``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``perc``, each ``=`` ``n``)``, B ``=`` ``3`` ``*`` ``n``)``)`\
`D0`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e-5``, ``1e-4``, ``1e-3``)`\
`s_d`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``D0 ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``D0``, each ``=`` ``n``)``, B ``=`` ``3`` ``*`` ``n``)``, ``g``,`\
`                   years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, ``3``)``, steps ``=`` ``200``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``3`` ``*`` ``n``)``)`\
`ratio_q`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``s_q``)``)`\
`ratio_d`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``s_d``)``)`

![Figure 6. Water builds the textural B horizon, fauna hold it
back.](weathering-clay_files/figure-html/texture-plot-1.png)

Figure 6. Water builds the textural B horizon, fauna hold it back.

The default parameters are generic: with them a 300 kyr profile loses
almost all the clay of its topsoil, so the ratio grows without bound.
Site values come from fitting measured chronosequences
([`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md)).

### Mass budget

[`pg_mineral_mass()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)
is the mass of primary minerals plus clay (kg m⁻²). It falls by what
weathering dissolved and what illuviation carried below the column:

\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, dt ``=`` ``500``)`\
`m0`` ``<-`` `[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(`[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)``, ``g``)`\
`m1`` ``<-`` `[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``sim``)`

| At the start |   Now | Dissolved | Clay leached | Not accounted for |
|-------------:|------:|----------:|-------------:|------------------:|
|          800 | 588.7 |     203.1 |          8.2 |            -3e-13 |

Mineral mass over 100 kyr (kg m⁻²). {.table .table .pedo}

## Kaolinite and gibbsite

In warm, wet climates the clay itself loses silica. Two opt-in processes
follow it. Kaolinisation turns 2:1 clay (smectite, vermiculite, illite)
into kaolinite \\(K_c\\); desilication turns kaolinite into gibbsite
\\(G_b\\):

\\\[ \frac{d(C_l - K_c - G_b)}{dt} = -r_k\\,(C_l - K_c - G_b), \qquad
\frac{dK_c}{dt}\Big\|\_\mathrm{gib} = -r_g K_c, \quad \frac{dG_b}{dt} =
0.604\\,r_g K_c, \\\]

\\\[ r\_{k,g} =
k\_{k,gb}\\,\exp\\!\left\[-\frac{E_a}{R}\left(\frac{1}{T} -
\frac{1}{T\_\mathrm{ref}}\right)\right\]\frac{q}{q\_\mathrm{ref}}\\,e^{-z/z_w}.
\\\]

Both share the temperature and depth dependence of weathering and grow
with percolation, the flux that removes the silica. Gibbsite keeps 60.4
% of the mass of the kaolinite it replaces (Al₂Si₂O₅(OH)₄ → 2 Al(OH)₃ +
2 SiO₂). The Ki of the clay, its molar SiO₂/Al₂O₃ ratio, follows from
the three minerals (2:1 clay about 4, kaolinite 2, gibbsite 0):

\\\[ K_i = \frac{8\\,S + 7.75\\,K_c}{2\\,S + 3.875\\,K_c + 6.41\\,G_b},
\qquad S = C_l - K_c - G_b \\\]

(mol kg⁻¹ of SiO₂ and Al₂O₃ in each mineral). Classification keys use
it: latosolic B horizons of the SiBCS need Ki below 2.2, and some
ferralic keys of the WRB below 1.7 (Santos et al. 2018, IUSS Working
Group WRB 2022).

\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e4``, ``3e4``, ``1e5``, ``3e5``, ``1e6``, ``3e6``)`\
`temps`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``20``, ``27``)`\
`n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`B`` ``<-`` ``n`` ``*`` `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kd ``=`` ``5e-5``, phi ``=`` ``5``, kw ``=`` ``1e-5``, B ``=`` ``B``)``, ``g``,`\
`                   years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, ``3``)``, steps ``=`` ``200``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``temps``, each ``=`` ``n``)``, perc ``=`` ``0.6``,`\
`                                        B ``=`` ``B``)``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``800``, B ``=`` ``B``)``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"kaolinisation"``, ``"gibbsite"``,`\
`                                 ``"illuviation"``, ``"bioturbation"``)``)`\
`# the minerals of the clay, summed over the profile`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`h``$``s21`` ``<-`` `[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``h``$``clay`` ``-`` ``h``$``kaolinite`` ``-`` ``h``$``gibbsite``, ``0``)`\
`tot`` ``<-`` `[`aggregate`](https://rdrr.io/r/stats/aggregate.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``s21``, ``kaolinite``, ``gibbsite``, ``clay``)`` ``~`` ``id``, ``h``, ``sum``)`\
`ki`` ``<-`` `[`with`](https://rdrr.io/r/base/with.html)`(``tot``, ``(``8`` ``*`` ``s21`` ``+`` ``7.75`` ``*`` ``kaolinite``)`` ``/`\
`                  ``(``2`` ``*`` ``s21`` ``+`` ``3.875`` ``*`` ``kaolinite`` ``+`` ``6.41`` ``*`` ``gibbsite``)``)`

![Figure 7. The warmer the soil, the sooner its clay loses
silica.](weathering-clay_files/figure-html/kaolinite-plot-1.png)

Figure 7. The warmer the soil, the sooner its clay loses silica.

Clay activity falls as kaolinite replaces 2:1 clay. Kaolinite counts in
the CEC at `a_kaol` (8 cmol_(c) kg⁻¹) and gibbsite at `a_gib` (1)
instead of `a_clay` (40), so the high- and low-activity distinction of
the WRB (24 cmol_(c) kg⁻¹ clay) and the Ta/Tb of the SiBCS become
predictions.

## Parameters of this vignette

| Name | Meaning | Process | Default | Unit |
|:---|:---|:---|---:|:---|
| `kw` | Weathering rate of primary minerals at the surface and at 10 °C | weathering | 2e-05 | yr⁻¹ |
| `Ea` | Apparent activation energy of weathering | weathering | 60 | kJ mol⁻¹ |
| `zw` | e-folding depth of weathering intensity | weathering | 1 | m |
| `y` | Clay yield: weathered mass fraction that becomes clay | weathering | 0.5 | – |
| `kd` | Clay mobilisation rate at the surface and at reference percolation | illuviation | 3e-04 | yr⁻¹ |
| `zd` | e-folding depth of clay mobilisation | illuviation | 0.25 | m |
| `phi` | Filter coefficient for suspended clay | illuviation | 3 | m⁻¹ |
| `kk` | Kaolinisation rate of 2:1 clay at the surface, 10 °C and reference percolation | kaolinisation | 1e-06 | yr⁻¹ |
| `a_kaol` | Exchange capacity of kaolinite | kaolinisation | 8 | cmol_(c) kg⁻¹ |
| `kgb` | Desilication rate of kaolinite to gibbsite at the surface, 10 °C and reference percolation | gibbsite | 2e-07 | yr⁻¹ |
| `a_gib` | Exchange capacity of gibbsite | gibbsite | 1 | cmol_(c) kg⁻¹ |
| `fi_par` | Share of fine clay (below 0.2 micrometres) in the clay of the parent material | fine clay | 0.35 | – |
| `fi_new` | Share of fine clay in the clay formed by weathering | fine clay | 0.35 | – |
| `r_kd` | Mobility of the coarse clay relative to that of the fine clay (kd) | fine clay | 0.25 | – |
| `p_slow` | Slow primary minerals of the parent material (feldspars and the like that outlast the bulk ones), state Ps, in every layer at the start | slow minerals | 650 | kg m⁻³ |
| `kw_slow` | Weathering rate of the slow primary minerals at the surface and at 10 °C | slow minerals | 1e-06 | yr⁻¹ |

Defaults and units. {.table .table .pedo}

## References

- IUSS Working Group WRB (2022). *World Reference Base for Soil
  Resources*, 4th ed. International Union of Soil Sciences, Vienna.
- Santos HG, Jacomine PKT, Anjos LHC, et al. (2018). *Sistema Brasileiro
  de Classificação de Solos*, 5th ed. Embrapa, Brasília.
