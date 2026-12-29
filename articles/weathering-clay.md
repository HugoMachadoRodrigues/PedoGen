# Weathering, clay formation and illuviation

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`f64`` ``<-`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``, ``"#56B4E9"``)`

Functions covered:
[`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md),
[`pg_weathering_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md),
[`pg_illuviation_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md),
[`pg_illuviation_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md),
[`pg_mineral_mass()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md),
[`pg_textural_ratio()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md),
and the opt-in processes `"slow_minerals"`, `"fine_clay"`,
`"kaolinisation"` and `"gibbsite"`.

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
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`range`](https://rdrr.io/r/base/range.html)`(``temps``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``10``)``, log ``=`` ``"y"``,`\
`     xlab ``=`` ``"Mean annual temperature (°C)"``, ylab ``=`` ``"Rate / rate at 10 °C"``)`\
`for`` ``(``k`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``Ea``)``)`` ``{`\
`  ``p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``Ea ``=`` ``Ea``[``k``]``, B ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)``)`\
`  ``r`` ``<-`` ``num``(`[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(``p``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``, B ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)``)``, ``g``)``[``, ``1``]``)`\
`  `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``temps``, ``r`` ``/`` ``num``(``p``$``kw``)``[``1``]`` ``/`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``g``$``mid``[``1``]`` ``/`` ``1``)``, col ``=`` ``pal``[``k``]``, lwd ``=`` ``2``)`\
`}`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` ``1``, v ``=`` ``10``, col ``=`` ``"grey80"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topleft"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"Ea ="``, ``Ea``, ``"kJ/mol"``)``, col ``=`` ``pal``[``1``:``3``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``, cex ``=`` ``0.85``)`\
`zw`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``1``, ``2``)`\
`r`` ``<-`` ``num``(`[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``zw ``=`` ``zw``, B ``=`` ``3``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``3``)``, ``g``)``)`\
`r`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``r``, nrow ``=`` ``3``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``r``)`` ``/`` ``num``(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``$``kw``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``:``3``]``,`\
`        ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``200``, ``0``)``, xlab ``=`` ``"Rate / kw (at 15 °C)"``, ylab ``=`` ``"Depth (cm)"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"zw ="``, ``zw``, ``"m"``)``, col ``=`` ``pal``[``1``:``3``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``, cex ``=`` ``0.85``)`

![Figure 1. Weathering rate relative to 10 °C for three activation
energies (left) and its decrease with depth
(right).](weathering-clay_files/figure-html/rate-1.png)

Figure 1. Weathering rate relative to 10 °C for three activation
energies (left) and its decrease with depth (right).

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

Half of the primary minerals at the surface are gone after \\(\ln 2 /
k_w(0, T)\\):

\
`temps`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``10``, ``20``, ``27``)`\
`g1`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``0.02``, ``0.01``)`\
`r`` ``<-`` ``num``(`[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``zw ``=`` ``1e3``, B ``=`` ``4``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``, B ``=`` ``4``)``, ``g1``)``[``, ``1``]``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temperature_C ``=`` ``temps``, rate_per_yr ``=`` `[`signif`](https://rdrr.io/r/base/Round.html)`(``r``, ``3``)``,`\
`                        half_life_kyr ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`log`](https://rdrr.io/r/base/Log.html)`(``2``)`` ``/`` ``r`` ``/`` ``1000``)``)``,`\
`             col.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Temperature (°C)"``, ``"Surface rate (1/yr)"``, ``"Half-life (kyr)"``)``)`

| Temperature (°C) | Surface rate (1/yr) | Half-life (kyr) |
|-----------------:|--------------------:|----------------:|
|                0 |            7.90e-06 |              88 |
|               10 |            2.00e-05 |              35 |
|               20 |            4.77e-05 |              15 |
|               27 |            8.47e-05 |               8 |

One step of
[`pg_weathering_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)
moves mass from `P` to clay and to the solution:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``400``)`\
`w`` ``<-`` `[`pg_weathering_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)`(``s``$``P``, ``s``$``Cl``, `[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(``p``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``)``, ``g``)``, ``p``, dt ``=`` ``1000``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``depth_cm ``=`` ``g``$``mid`` ``*`` ``100``, P ``=`` ``num``(``w``$``P``)``, clay ``=`` ``num``(``w``$``Cl``)``, dissolved ``=`` ``num``(``w``$``dissolved``)``)``[``1``:``4``, ``]`\
`#>   depth_cm        P     clay dissolved`\
`#> 1        5 388.3313 55.83434  5.834344`\
`#> 2       15 389.4269 55.28654  5.286539`\
`#> 3       25 390.4209 54.78953  4.789534`\
`#> 4       35 391.3225 54.33873  4.338731`

### A slow stock of primary minerals

One stock with one rate sets a ceiling on the clay formed,
\\(y\\,P_0\\), reached once the stock is spent: some 50 kyr at a rate of
10⁻⁴ yr⁻¹. Soils go on gaining clay for much longer, because feldspars
outlast the glass, the amphiboles and the fine grains. With the process
`"slow_minerals"` a second stock (state `Ps`, `p_slow` kg m⁻³ at the
start) weathers at its own rate `kw_slow`, with the yield and the
temperature and depth dependence of the first:

\
`ages`` ``<-`` ``10``^`[`seq`](https://rdrr.io/r/base/seq.html)`(``3``, ``6.3``, length.out ``=`` ``12``)`\
`clay_of`` ``<-`` ``function``(``processes``)`` ``{`\
`  ``B`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`  ``s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kw ``=`` ``1e-4``, B ``=`` ``B``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``60``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``350``, B ``=`` ``B``)``, processes ``=`` ``processes``)`\
`  ``num``(``s``$``state``$``Cl``$``mean``(``dim ``=`` ``2``)``)`\
`}`\
`base`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"weathering"``, ``"bioturbation"``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``ages`` ``/`` ``1000``, `[`cbind`](https://rdrr.io/r/base/cbind.html)`(``clay_of``(``base``)``, ``clay_of``(`[`c`](https://rdrr.io/r/base/c.html)`(``base``, ``"slow_minerals"``)``)``)``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``,`\
`        col ``=`` ``pal``[``1``:``2``]``, log ``=`` ``"x"``, xlab ``=`` ``"Age (kyr)"``, ylab ``=`` ``"Clay (kg m-3)"``, las ``=`` ``1``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topleft"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"one stock"``, ``"with the slow stock"``)``, col ``=`` ``pal``[``1``:``2``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`

![Figure 2. Mean clay of the upper metre with age, with the bulk
minerals alone and with the slow stock beside
them.](weathering-clay_files/figure-html/slow-minerals-1.png)

Figure 2. Mean clay of the upper metre with age, with the bulk minerals
alone and with the slow stock beside them.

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
`op_i`` ``<-`` `[`pg_illuviation_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.5``)``, ``g``, dt ``=`` ``10``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``num``(``op_i``$``mobile``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"s"``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``0``)``, lwd ``=`` ``2``, col ``=`` ``pal``[``2``]``,`\
`     xlab ``=`` ``"Mobilised share per step"``, ylab ``=`` ``"Depth (cm)"``)`\
`Tm`` ``<-`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``op_i``$``route``[``1``, , ``]``)`\
[`image`](https://rdrr.io/r/graphics/image.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``g``$``n``)``, `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``g``$``n``)``, `[`t`](https://rdrr.io/r/base/t.html)`(``Tm``)``[``, ``g``$``n``:``1``]``, col ``=`` `[`hcl.colors`](https://rdrr.io/r/grDevices/palettes.html)`(``50``, ``"YlOrBr"``, rev ``=`` ``TRUE``)``,`\
`      xlab ``=`` ``"Source layer j"``, ylab ``=`` ``"Layer i (top at the top)"``, axes ``=`` ``FALSE``)`\
[`axis`](https://rdrr.io/r/graphics/axis.html)`(``1``)``; `[`axis`](https://rdrr.io/r/graphics/axis.html)`(``2``, at ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``g``$``n``)``, labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``g``$``n``, ``1``)``)`

![Figure 3. Left: share of the clay of each layer mobilised in a 10-year
step. Right: the routing operator T; entry (i, j) is the share of the
clay mobilised in layer j that passes the bottom of layer
i.](weathering-clay_files/figure-html/operator-1.png)

Figure 3. Left: share of the clay of each layer mobilised in a 10-year
step. Right: the routing operator T; entry (i, j) is the share of the
clay mobilised in layer j that passes the bottom of layer i.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

Applying the step alone to a uniform clay profile grows a Bt whose depth
is set by the filter coefficient:

\
`phi`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``3``, ``10``)`\
`op_i`` ``<-`` `[`pg_illuviation_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``phi ``=`` ``phi``, B ``=`` ``3``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.5``, B ``=`` ``3``)``, ``g``, dt ``=`` ``10``)`\
`cl`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``100``, B ``=`` ``3``)``$``Cl`\
`lost`` ``<-`` ``0`\
`for`` ``(``i`` ``in`` ``1``:``1000``)`` ``{`\
`  ``st`` ``<-`` `[`pg_illuviation_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md)`(``cl``, ``op_i``, ``g``)`\
`  ``cl`` ``<-`` ``st``$``Cl`\
`  ``lost`` ``<-`` ``lost`` ``+`` ``num``(``st``$``leached``)`\
`}`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``cl``)``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"s"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``:``3``]``,`\
`        ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``0``)``, xlab ``=`` ``"Clay (kg m-3)"``, ylab ``=`` ``"Depth (cm)"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomleft"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"phi ="``, ``phi``, ``"1/m"``)``, col ``=`` ``pal``[``1``:``3``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`

![Figure 4. Clay after 1000 illuviation steps of 10 years from 100 kg/m3
everywhere, for three filter coefficients. A strong filter stops the
clay close to the eluvial horizon; a weak one lets it reach the
base.](weathering-clay_files/figure-html/filtering-1.png)

Figure 4. Clay after 1000 illuviation steps of 10 years from 100 kg/m3
everywhere, for three filter coefficients. A strong filter stops the
clay close to the eluvial horizon; a weak one lets it reach the base.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``phi ``=`` ``phi``, clay_in_column ``=`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``cl``)``)`` ``*`` ``g``$``dz``, leached ``=`` ``lost``)`\
`#>   phi clay_in_column   leached`\
`#> 1   1       67.72397 32.276035`\
`#> 2   3       87.58292 12.417080`\
`#> 3  10       98.75868  1.241317`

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

\
`r_kd`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``0.5``, ``0.2``)`\
`s_f`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kd ``=`` ``5e-4``, r_kd ``=`` ``r_kd``, B ``=`` ``3``)``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"weathering"``, ``"illuviation"``, ``"bioturbation"``, ``"fine_clay"``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``s_f``$``state``$``Cl``)``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``:``3``]``,`\
`        ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``0``)``, xlab ``=`` ``"Clay (kg m-3)"``, ylab ``=`` ``"Depth (cm)"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomleft"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"r_kd ="``, ``r_kd``)``, col ``=`` ``pal``[``1``:``3``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``100`` ``*`` ``s_f``$``state``$``Fi`` ``/`` ``s_f``$``state``$``Cl``)``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``,`\
`        col ``=`` ``pal``[``1``:``3``]``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``0``)``, xlab ``=`` ``"Fine clay (% of the clay)"``, ylab ``=`` ``""``)`

![Figure 5. Clay (left) and its share of fine clay (right) after 20 kyr,
for three mobilities of the coarse clay relative to the fine clay. With
one mobility (r_kd = 1) the clay moves but the share does not
change.](weathering-clay_files/figure-html/fine-clay-1.png)

Figure 5. Clay (left) and its share of fine clay (right) after 20 kyr,
for three mobilities of the coarse clay relative to the fine clay. With
one mobility (r_kd = 1) the clay moves but the share does not change.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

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
over the mean clay content of the top 20 cm. Values above 1.2-1.8,
depending on the clay content and the system, mark a textural B horizon.
Simulating the ages as a batch:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``3e3``, ``1e4``, ``3e4``, ``1e5``, ``3e5``)`\
`n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`perc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``0.3``, ``0.6``)`\
`s_q`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3`` ``*`` ``n``)``, ``g``, years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, ``3``)``, steps ``=`` ``200``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``perc``, each ``=`` ``n``)``, B ``=`` ``3`` ``*`` ``n``)``)`\
`D0`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e-5``, ``1e-4``, ``1e-3``)`\
`s_d`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``D0 ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``D0``, each ``=`` ``n``)``, B ``=`` ``3`` ``*`` ``n``)``, ``g``, years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, ``3``)``,`\
`                   steps ``=`` ``200``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``3`` ``*`` ``n``)``)`\
`tr_q`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``num``(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``s_q``)``)``, ``n``)`\
`tr_d`` ``<-`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``num``(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``s_d``)``)``, ``n``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``ages`` ``/`` ``1000``, ``tr_q``, log ``=`` ``"xy"``, type ``=`` ``"b"``, pch ``=`` ``19``, lty ``=`` ``1``, col ``=`` ``pal``[``1``:``3``]``,`\
`        xlab ``=`` ``"Age (kyr)"``, ylab ``=`` ``"Textural ratio"``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` ``1.4``, lty ``=`` ``2``, col ``=`` ``"grey50"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topleft"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"q ="``, ``perc``, ``"m/yr"``)``, col ``=`` ``pal``[``1``:``3``]``, lwd ``=`` ``2``, pch ``=`` ``19``, bty ``=`` ``"n"``, cex ``=`` ``0.85``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``ages`` ``/`` ``1000``, ``tr_d``, log ``=`` ``"xy"``, type ``=`` ``"b"``, pch ``=`` ``19``, lty ``=`` ``1``, col ``=`` ``pal``[``4``:``6``]``,`\
`        xlab ``=`` ``"Age (kyr)"``, ylab ``=`` ``"Textural ratio"``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` ``1.4``, lty ``=`` ``2``, col ``=`` ``"grey50"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topleft"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"D0 ="``, `[`format`](https://rdrr.io/r/base/format.html)`(``D0``)``, ``"m2/yr"``)``, col ``=`` ``pal``[``4``:``6``]``, lwd ``=`` ``2``, pch ``=`` ``19``,`\
`       bty ``=`` ``"n"``, cex ``=`` ``0.85``)`

![Figure 6. Textural ratio against age. Left: more percolation, faster
Bt. Right: stronger bioturbation erases
it.](weathering-clay_files/figure-html/texture-1.png)

Figure 6. Textural ratio against age. Left: more percolation, faster Bt.
Right: stronger bioturbation erases it.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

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
`m0`` ``<-`` ``num``(`[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(`[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)``, ``g``)``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``initial ``=`` ``m0``, now ``=`` ``num``(`[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``sim``)``)``,`\
`  dissolved ``=`` ``num``(``sim``$``dissolved``)``, clay_leached ``=`` ``num``(``sim``$``leached``)``,`\
`  closure ``=`` ``m0`` ``-`` ``num``(`[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``sim``)``)`` ``-`` ``num``(``sim``$``dissolved``)`` ``-`` ``num``(``sim``$``leached``)``)`\
`#>       initial           now     dissolved  clay_leached       closure `\
`#>  8.000000e+02  5.887232e+02  2.030814e+02  8.195306e+00 -3.552714e-13`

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
ferralic keys of the WRB below 1.7.

\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e4``, ``3e4``, ``1e5``, ``3e5``, ``1e6``, ``3e6``)`\
`temps`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``20``, ``27``)`\
`n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`B`` ``<-`` ``n`` ``*`` `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kd ``=`` ``5e-5``, phi ``=`` ``5``, kw ``=`` ``1e-5``, B ``=`` ``B``)``, ``g``,`\
`                   years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, ``3``)``, steps ``=`` ``200``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``temps``, each ``=`` ``n``)``, perc ``=`` ``0.6``, B ``=`` ``B``)``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``800``, B ``=`` ``B``)``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"kaolinisation"``, ``"gibbsite"``,`\
`                                 ``"illuviation"``, ``"bioturbation"``)``)`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`h``$``s21`` ``<-`` `[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``h``$``clay`` ``-`` ``h``$``kaolinite`` ``-`` ``h``$``gibbsite``, ``0``)`\
`tot`` ``<-`` `[`aggregate`](https://rdrr.io/r/stats/aggregate.html)`(`[`cbind`](https://rdrr.io/r/base/cbind.html)`(``s21``, ``kaolinite``, ``gibbsite``, ``clay``)`` ``~`` ``id``, ``h``, ``sum``)`\
`ki`` ``<-`` `[`with`](https://rdrr.io/r/base/with.html)`(``tot``, ``(``8`` ``*`` ``s21`` ``+`` ``7.75`` ``*`` ``kaolinite``)`` ``/`` ``(``2`` ``*`` ``s21`` ``+`` ``3.875`` ``*`` ``kaolinite`` ``+`` ``6.41`` ``*`` ``gibbsite``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``ages`` ``/`` ``1000``, `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``ki``, ``n``)``, log ``=`` ``"x"``, type ``=`` ``"b"``, pch ``=`` ``19``, lty ``=`` ``1``, col ``=`` ``pal``[``1``:``3``]``,`\
`        ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``4``)``, xlab ``=`` ``"Age (kyr)"``, ylab ``=`` ``"Ki of the clay"``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2.2``, ``1.7``)``, lty ``=`` ``2``, col ``=`` ``"grey50"``)`\
[`text`](https://rdrr.io/r/graphics/text.html)`(``10``, `[`c`](https://rdrr.io/r/base/c.html)`(``2.2``, ``1.7``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``"2.2"``, ``"1.7"``)``, adj ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``-``0.3``)``, cex ``=`` ``0.75``, col ``=`` ``"grey40"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomleft"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``temps``, ``"°C"``)``, col ``=`` ``pal``[``1``:``3``]``, lwd ``=`` ``2``, pch ``=`` ``19``, bty ``=`` ``"n"``, cex ``=`` ``0.85``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``ages`` ``/`` ``1000``, `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``100`` ``*`` ``tot``$``gibbsite`` ``/`` ``tot``$``clay``, ``n``)``, log ``=`` ``"x"``, type ``=`` ``"b"``, pch ``=`` ``19``,`\
`        lty ``=`` ``1``, col ``=`` ``pal``[``1``:``3``]``, xlab ``=`` ``"Age (kyr)"``, ylab ``=`` ``"Gibbsite (% of the clay)"``)`

![Figure 7. Ki and gibbsite share of the clay of the whole profile
against age at three temperatures, 600 mm of
percolation.](weathering-clay_files/figure-html/kaolinite-1.png)

Figure 7. Ki and gibbsite share of the clay of the whole profile against
age at three temperatures, 600 mm of percolation.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

Clay activity falls as kaolinite replaces 2:1 clay. Kaolinite counts in
the CEC at `a_kaol` (8 cmolc kg⁻¹) and gibbsite at `a_gib` (1) instead
of `a_clay` (40), so the high- and low-activity distinction of the WRB
(24 cmolc kg⁻¹ clay) and the Ta/Tb of the SiBCS become predictions.

## Parameters of this vignette

| name | process | default | unit | description |
|:---|:---|---:|:---|:---|
| kw | weathering | 2.0e-05 | yr-1 | Weathering rate of primary minerals at the surface and at 10 degC |
| Ea | weathering | 6.0e+01 | kJ mol-1 | Apparent activation energy of weathering |
| zw | weathering | 1.0e+00 | m | e-folding depth of weathering intensity |
| y | weathering | 5.0e-01 | \- | Clay yield: weathered mass fraction that becomes clay |
| kd | illuviation | 3.0e-04 | yr-1 | Clay mobilisation rate at the surface and at reference percolation |
| zd | illuviation | 2.5e-01 | m | e-folding depth of clay mobilisation |
| phi | illuviation | 3.0e+00 | m-1 | Filter coefficient for suspended clay |
| kk | kaolinisation | 1.0e-06 | yr-1 | Kaolinisation rate of 2:1 clay at the surface, 10 degC and reference percolation |
| a_kaol | kaolinisation | 8.0e+00 | cmolc kg-1 | Exchange capacity of kaolinite |
| kgb | gibbsite | 2.0e-07 | yr-1 | Desilication rate of kaolinite to gibbsite at the surface, 10 degC and reference percolation |
| a_gib | gibbsite | 1.0e+00 | cmolc kg-1 | Exchange capacity of gibbsite |
| fi_par | fine_clay | 3.5e-01 | \- | Share of fine clay (below 0.2 micrometres) in the clay of the parent material |
| fi_new | fine_clay | 3.5e-01 | \- | Share of fine clay in the clay formed by weathering |
| r_kd | fine_clay | 2.5e-01 | \- | Mobility of the coarse clay relative to that of the fine clay (kd) |
| p_slow | slow_minerals | 6.5e+02 | kg m-3 | Slow primary minerals of the parent material (feldspars and the like that outlast the bulk ones), state Ps, in every layer at the start |
| kw_slow | slow_minerals | 1.0e-06 | yr-1 | Weathering rate of the slow primary minerals at the surface and at 10 degC |
