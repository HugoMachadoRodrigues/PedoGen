# Exchange complex, leaching, biocycling and soil reaction

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`f64`` ``<-`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``, ``"#56B4E9"``)`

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
`"decalcification"`, `"sodium"` and `"capillary"`.

As soils age, rain washes out the calcium, magnesium, potassium and
sodium that weathering released, and hydrogen and aluminium take their
place on the exchange complex. This is the path from a young, base-rich
soil to an acid one: from Alfisols to Ultisols, from Luvisols to
Acrisols. In dry climates the water stops in the profile and calcite and
sodium accumulate instead.

## The exchange complex

The cation exchange capacity follows the clay and the organic carbon:

\\\[ \mathrm{CEC} = 0.01\left\[a\_\mathrm{clay}\\,(C_l - K_c - G_b) +
a\_\mathrm{kaol} K_c + a\_\mathrm{gib} G_b + a\_\mathrm{om}\\,(C_f +
C_s)\right\] \quad \[\mathrm{mol_c\\,m^{-3}}\], \\\]

with the activities \\(a\\) in cmolc kg⁻¹ (defaults: 2:1 clay 40,
kaolinite 8, gibbsite 1, organic carbon 300). The exchangeable bases
\\(B_x\\) (molc m⁻³) are a state variable; base saturation is
\\(\mathrm{BS} = B_x/\mathrm{CEC}\\). Both are tensors with one value
per layer:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``, ``"bioturbation"``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``,`\
`                   processes ``=`` ``proc``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``depth_cm ``=`` ``g``$``mid`` ``*`` ``100``,`\
`           cec ``=`` ``num``(`[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``sim``)``)``, bases ``=`` ``num``(``sim``$``state``$``Bx``)``,`\
`           bs_pct ``=`` ``100`` ``*`` ``num``(`[`pg_base_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)`(``sim``)``)``, ph ``=`` ``num``(`[`pg_ph`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)`(``sim``)``)``)`\
`#>    depth_cm       cec    bases   bs_pct       ph`\
`#> 1         5 167.26264 17.57930 10.51000 5.084914`\
`#> 2        15 134.83817 18.15194 13.46202 5.145952`\
`#> 3        25  96.55886 17.76465 18.39775 5.226531`\
`#> 4        35  70.22829 16.89930 24.06339 5.300453`\
`#> 5        45  60.24466 17.44272 28.95314 5.355075`\
`#> 6        55  61.48218 20.36255 33.11943 5.397391`\
`#> 7        65  67.60376 24.98885 36.96370 5.434092`\
`#> 8        75  73.06745 29.69791 40.64452 5.467771`\
`#> 9        85  74.09718 32.73117 44.17330 5.499159`\
`#> 10       95  71.65497 34.03574 47.49949 5.528263`

## Leaching

Weathering releases \\(y_b\\) molc of bases per kg of primary minerals
dissolved (default 2, a feldspar-rich rock). The percolating water
\\(q\\) leaves each layer with a base concentration proportional to its
base saturation, \\(c_b\\) at full saturation; what leaves a layer
enters the one below and is adsorbed there:

\\\[ F_i = q\\,c_b\\,\mathrm{BS}\_i, \qquad \frac{dB\_{x,i}}{dt} =
y_b\\,w_i + \frac{F\_{i-1} - F_i}{\Delta z}, \qquad F_0 =
b\_\mathrm{dep}, \\\]

where \\(w_i\\) is the primary-mineral mass weathered and
\\(b\_\mathrm{dep}\\) the atmospheric deposition of bases (dust, sea
salt; molc m⁻² yr⁻¹). A depletion front moves down with time. Where
weathering no longer supplies bases, the base saturation tends to the
floor that deposition holds:

\\\[ \mathrm{BS} \to \frac{b\_\mathrm{dep}}{q\\,c_b}. \\\]

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`one`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``3e5``, steps ``=`` ``300``,`\
`                   processes ``=`` ``proc``, record_every ``=`` ``50000``)`\
`cols`` ``<-`` `[`hcl.colors`](https://rdrr.io/r/grDevices/palettes.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``one``$``times``)`` ``+`` ``2``, ``"Blues 3"``, rev ``=`` ``TRUE``)``[``-``(``1``:``2``)``]`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``100``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``200``, ``0``)``, xlab ``=`` ``"Base saturation (%)"``, ylab ``=`` ``"Depth (cm)"``)`\
`for`` ``(``k`` ``in`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``one``$``times``)``)``)`` ``{`\
`  ``d`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``one``, time ``=`` ``k``, spc ``=`` ``FALSE``)`\
`  `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``d``$``bs_pct``, ``(``d``$``top`` ``+`` ``d``$``bottom``)`` ``/`` ``2``, col ``=`` ``cols``[``k``]``, lwd ``=`` ``2``)`\
`}`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``one``$``times``[``, ``1``]`` ``/`` ``1000``, ``"kyr"``)``, col ``=`` ``cols``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`

![Figure 1. Base saturation of one profile recorded every 50 kyr: the
depletion front moves down.](bases-ph_files/figure-html/front-1.png)

Figure 1. Base saturation of one profile recorded every 50 kyr: the
depletion front moves down.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

The deposition floor in action: three profiles with 800 mm of
percolation, with and without deposition, followed to 1.2 Myr.

\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e4``, ``3e4``, ``1e5``, ``2e5``, ``5e5``, ``1.2e6``)`\
`bdep`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.005``, ``0.015``)`\
`n`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`cb`` ``<-`` ``0.0562`\
`q`` ``<-`` ``0.8`\
`s_f`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``cb``, bdep ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``bdep``, each ``=`` ``n``)``, B ``=`` ``3`` ``*`` ``n``)``, ``g``,`\
`                   years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, ``3``)``, steps ``=`` ``200``, processes ``=`` ``proc``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``q``, B ``=`` ``3`` ``*`` ``n``)``)`\
`bs_tot`` ``<-`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``s_f``$``state``$``Bx``)``)`` ``/`` `[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(`[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``s_f``)``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``ages`` ``/`` ``1000``, ``100`` ``*`` `[`matrix`](https://rdrr.io/r/base/matrix.html)`(``bs_tot``, ``n``)``, log ``=`` ``"x"``, type ``=`` ``"b"``, pch ``=`` ``19``, lty ``=`` ``1``,`\
`        col ``=`` ``pal``[``1``:``3``]``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``100``)``, xlab ``=`` ``"Age (kyr)"``, ylab ``=`` ``"Base saturation (%)"``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` ``100`` ``*`` ``bdep``[``-``1``]`` ``/`` ``(``q`` ``*`` ``cb``)``, lty ``=`` ``2``, col ``=`` ``pal``[``2``:``3``]``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topright"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"bdep ="``, ``bdep``, ``"molc/m2/yr"``)``, col ``=`` ``pal``[``1``:``3``]``, lwd ``=`` ``2``, pch ``=`` ``19``, bty ``=`` ``"n"``)`

![Figure 2. Base saturation of the whole profile against age for three
deposition rates; dashed lines are the floors bdep / (q
cb).](bases-ph_files/figure-html/floor-1.png)

Figure 2. Base saturation of the whole profile against age for three
deposition rates; dashed lines are the floors bdep / (q cb).

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

The deposition comes from the climate and the distance to the coast.
[`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)
multiplies the annual precipitation by the concentration of the rain;
the sea salts (Na, Mg) fall with the distance \\(d\\) to the open coast,
and Ca and K are a regional background:

\\\[ c(d) = c\_\mathrm{inland} + c\_\mathrm{coast}\\,e^{-d/L}, \qquad
c\_\mathrm{Na} = 1.74 + 36.7\\,e^{-d/71}, \quad c\_\mathrm{Mg} = 0.63 +
7.6\\,e^{-d/71}, \quad c\_\mathrm{Ca} = 1.81, \quad c\_\mathrm{K} = 0.51
\quad \[\mathrm{\mu eq\\,L^{-1}}\], \\\]

fitted on the volume-weighted means of 17 NADP/NTN stations of Oregon,
Washington and California, 36 to 520 km from the Pacific; leaving one
station out, the sodium is predicted within a factor 1.55. `bdep` is
Ca + Mg + K and `ndep` the sodium (molc m⁻² yr⁻¹); `dust` and `dry` add
the dry deposition that the rain gauges miss. For the four USGS
chronosequences:

\
`sites`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``site ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Cowlitz River"``, ``"Honcut"``, ``"Merced"``, ``"Ventura"``)``,`\
`                    prec_mm ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1375``, ``570``, ``300``, ``360``)``, coast_km ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``104``, ``190``, ``136``, ``8``)``)`\
[`cbind`](https://rdrr.io/r/base/cbind.html)`(``sites``, `[`signif`](https://rdrr.io/r/base/Round.html)`(`[`pg_deposition`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)`(``sites``$``prec_mm``, ``sites``$``coast_km``)``, ``2``)``)`\
`#>            site prec_mm coast_km   bdep   ndep`\
`#> 1 Cowlitz River    1375      104 0.0065 0.0140`\
`#> 2        Honcut     570      190 0.0020 0.0024`\
`#> 3        Merced     300      136 0.0012 0.0021`\
`#> 4       Ventura     360        8 0.0035 0.0120`

At Cowlitz River (1375 mm of rain 104 km from the Pacific) the base
cations of the rain, 0.0065 molc m⁻² yr⁻¹, hold the base saturation of
the old surfaces; fitted on that base saturation, the deposition was
0.0084, 30 % more than the rain brings (the rain gauges miss the dry
deposition), for a base saturation RMSE of 15.0 % against 16.4 % with
the rain. At the dry sites (Honcut, Merced: 3.8 mm a year percolates at
Merced) the same floor saturates the old profiles, because the leaching
water carries at most \\(c_b\\) whatever the evapotranspiration
concentrates; the M6 scenarios give them the sodium of their rain only.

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
`s_b`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``kb``, cb ``=`` ``0.0562``, B ``=`` ``3``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``200``,`\
`                   processes ``=`` ``proc``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``3``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``s_b``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"bs_pct"``, ``"ph_h2o"``)``, labels ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``"kb ="``, `[`format`](https://rdrr.io/r/base/format.html)`(``kb``)``, ``"1/yr"``)``)`

![Figure 3. Base saturation after 100 kyr for three uptake rates. Strong
uptake keeps the topsoil saturated over a depleted
subsoil.](bases-ph_files/figure-html/biocycling-1.png)

Figure 3. Base saturation after 100 kyr for three uptake rates. Strong
uptake keeps the topsoil saturated over a depleted subsoil.

On the USGS chronosequences `kb` is chosen with `cb`: every `kb` from
3e-5 to 1e-3 keeps 24 of 25 published soil orders, and base saturation
at the measured horizons is best at 1e-4 (RMSE 13.9 %; 17.4 at 1e-3).
The default stays at 1e-2, the physical order of base uptake by forests;
in the model the bases return within the step and only to the surface,
so a forest-like uptake saturates the root zone more than the measured
profiles show.

| Setting | Value | Chosen on |
|----|----|----|
| `kb` | 1e-4 yr⁻¹ | published orders, then base saturation |
| `cb` | 0.0562 molc m⁻³ | published orders (24/25; 21/25 leaving one site out) |
| `bdep`, Cowlitz River | 0.0065 molc m⁻² yr⁻¹ | its rain ([`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)), not fitted |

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
non-calcareous horizons of four USGS chronosequences.
\\(f\_\mathrm{om}\\) is the organic share of the CEC,
\\(a\_\mathrm{om}(C_f + C_s)/\mathrm{CEC}\\): if the weak acid groups of
organic matter held their protons more firmly than the clay, an organic
horizon would be more acid at the same base saturation,
\\(\mathrm{pH}\_\mathrm{om} \< 0\\). Fitted on the same horizons the
term has the other sign, +0.4 (RMSE 0.693 against 0.702), and it
predicts worse when one chronosequence is left out, so `ph_om` stays 0
and the relation is the one of the clay. Calcite pulls the pH toward
`ph_cal` = 8.05, with weight \\(1 - e^{-C_c/28}\\) (28 molc m⁻³ is 0.1 %
CaCO₃); exchangeable sodium pulls it toward `ph_na` = 10, with weight
\\(\mathrm{ESP}^8/(\mathrm{ESP}^8 + e\_\mathrm{na}^8)\\), halfway at
`e_na` = 35 % of the CEC.

[`pg_exchangeable_al()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)
splits the exchangeable acidity between Al and H: Al3+ hydrolyses and
leaves the exchange complex as the pH rises above about 5.5,

\\\[ \mathrm{Al} = \frac{\mathrm{CEC} - B_x}{1 +
\exp\left\[(\mathrm{pH} - \mathrm{pH}\_\mathrm{Al})/0.25\right\]},
\qquad \mathrm{pH}\_\mathrm{Al} = 5 . \\\]

Both functions take a state and parameters, so they can be evaluated on
a constructed exchange complex:

\
`gc`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.01``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``gc``)`\
`bs`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0.005``, ``1``, length.out ``=`` ``gc``$``n``)`\
`s``$``Bx`` ``<-`` `[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``s``, ``p``)`` ``*`` ``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``bs``, ``1``)``, dtype ``=`` ``f64``)`\
`ph`` ``<-`` ``num``(`[`pg_ph`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)`(``s``, ``p``)``)`\
`al_share`` ``<-`` ``num``(`[`pg_exchangeable_al`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)`(``s``, ``p``)``)`` ``/`` `[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``num``(`[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``s``, ``p``)`` ``-`` ``s``$``Bx``)``, ``1e-9``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``100`` ``*`` ``bs``, ``ph``, type ``=`` ``"l"``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``]``, xlab ``=`` ``"Base saturation (%)"``, ylab ``=`` ``"pH (H2O)"``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` ``num``(``p``$``ph50``)``, v ``=`` ``50``, col ``=`` ``"grey80"``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``ph``, ``100`` ``*`` ``al_share``, type ``=`` ``"l"``, lwd ``=`` ``2``, col ``=`` ``pal``[``2``]``, xlab ``=`` ``"pH (H2O)"``,`\
`     ylab ``=`` ``"Al (% of the acidity)"``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``v ``=`` ``num``(``p``$``ph_al``)``, col ``=`` ``"grey80"``)`

![Figure 4. pH and the aluminium share of the exchangeable acidity
against base saturation, from pg_ph() and pg_exchangeable_al() on a
constructed exchange
complex.](bases-ph_files/figure-html/ph-curve-1.png)

Figure 4. pH and the aluminium share of the exchangeable acidity against
base saturation, from pg_ph() and pg_exchangeable_al() on a constructed
exchange complex.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

| Base saturation              | pH   |
|------------------------------|------|
| 9 %                          | 5.05 |
| 50 %                         | 5.55 |
| 91 %                         | 6.05 |
| 99.5 % and above, no calcite | 6.70 |

## Calcite and sodium in dry climates

Where little water percolates, the bases released or deposited above the
CEC move down with the water, which carries at most the calcite
solubility \\(c\_\mathrm{cal}\\) (3 molc m⁻³) times its flux. The flux
falls with depth as roots take the water up:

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

at most \\(c\_\mathrm{na}\\) (1 molc m⁻³) times the water flux: sodium
salts are soluble and do not take the room of calcite. Its steady state,
\\(\mathrm{ESP}/(1 - \mathrm{ESP}) = y/(s\\,(1 - y))\\), does not depend
on the length of the step. Water loaded with salts holds sodium back:
with Gapon exchange the selectivity for Ca and Mg against sodium falls
as the square root of the concentration. `s_na` holds for water at the
leaching concentration \\(c_b\\), which carries \\(C\_\mathrm{ref} =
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
`st_c`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g3``, B ``=`` ``3``, calcite ``=`` ``237``)`\
`sim_c`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, bdep ``=`` ``dep``$``bdep``, ndep ``=`` ``0.035``, f_na ``=`` ``0.29``, B ``=`` ``3``)``,`\
`                     ``g3``, years ``=`` ``ages``, steps ``=`` ``150``, state ``=`` ``st_c``,`\
`                     forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``360``, ``15``, cv ``=`` ``cv``)``,`\
`                                          prec ``=`` ``0.36``, prec_cv ``=`` ``cv``, B ``=`` ``3``)``,`\
`                     processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``proc``, ``"carbonates"``, ``"sodium"``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim_c``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"caco3_pct"``, ``"esp_pct"``, ``"ph_h2o"``)``)`

![Figure 5. Calcite, exchangeable sodium and pH of a semi-arid coastal
profile at three ages. Calcite accumulates where the water stops; sodium
below it; the pH follows
both.](bases-ph_files/figure-html/calcite-1.png)

Figure 5. Calcite, exchangeable sodium and pH of a semi-arid coastal
profile at three ages. Calcite accumulates where the water stops; sodium
below it; the pH follows both.

The climate, deposition and sodium settings are those chosen for the
Ventura chronosequence (marine sandstone on the California coast): the
base cations of the rain (0.0035 molc m⁻² yr⁻¹) and 0.063 of calcium
dust, the upper bound of the dust traps of southern California, 0.035
molc m⁻² yr⁻¹ of sea-salt sodium (8 kg Na ha⁻¹ yr⁻¹; 0.012 from the
rain, the rest dry deposition of sea spray) and a sodium share of 0.29
of the bases released by weathering. The marine sandstone brings calcite
of its own: the youngest Ventura profile holds 0.85 % CaCO₃ more than
its zirconium allows for silicate calcium (237 molc m⁻³, `calcite` of
[`pg_initial_state()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)).
With both, the 12 calcic horizons of the chronosequence are calcareous.
A dust fitted without the inherited calcite, 0.15, 2.4 times the bound,
made 11, and put up to 26 % CaCO₃ in Bt horizons whose total calcium
allows 3 %. The other rates are the generic defaults, so the profile is
an illustration, not a fit to Ventura.

## Decalcification and soil CO2

Calcite dissolves as carbonic acid, so the water dissolves more of it
where the soil air is rich in CO2. With the opt-in process
`"decalcification"` (which needs `"carbonates"`), the solubility is no
longer the constant \\(c\_\mathrm{cal}\\) but follows the soil CO2 and
the temperature. In an open calcite-CO2-water system, calcium rises with
the cube root of the CO2 pressure and falls with warming:

\\\[ c(z) = c\_\mathrm{cal}\\,e^{-0.015\\,(T -
10)}\left(\frac{p\_\mathrm{CO_2}(z)}{0.01}\right)^{1/3}, \\\]

so \\(c\_\mathrm{cal}\\) becomes the solubility at 1 % CO2 and 10 °C
([`pg_calcite_solubility()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md)).
The CO2 is produced by respiration: the carbon respired by decomposition
in the step, plus root respiration \\(f\_\mathrm{root}\\) times the
carbon input \\(I\\) of each layer. It diffuses to the atmosphere (0.042
% CO2) with coefficient \\(D\\) (`d_co2`), with no flux at the base. At
steady state,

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
With the CO2 dependence the solubility is below \\(c\_\mathrm{cal}\\)
near the surface, where the CO2 escapes, and the front is 10-20 %
shallower:

\
`g4`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``3``, ``0.05``)`\
`cc0`` ``<-`` ``20`` ``*`` ``1400`` ``/`` ``(``100`` ``*`` ``0.05``)`` ``# 20 % CaCO3, molc m-3`\
`qh`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``800``, ``10``)``)`\
`fh`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``10``, perc ``=`` ``qh``, prec ``=`` ``0.8``)`\
`sth`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g4``, clay ``=`` ``100``, primary ``=`` ``400``, calcite ``=`` ``cc0``)`\
`calc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"leaching"``, ``"carbonates"``, ``"bioturbation"``)`\
`front`` ``<-`` ``function``(``pr``)`` ``{`\
`  ``s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``cb ``=`` ``0.1``)``, ``g4``, years ``=`` ``1e4``, steps ``=`` ``100``, forcing ``=`` ``fh``, state ``=`` ``sth``,`\
`                   processes ``=`` ``pr``, record_every ``=`` ``10``)`\
`  `[`list`](https://rdrr.io/r/base/list.html)`(``t ``=`` ``s``$``times``[``, ``1``]``, z ``=`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``s``$``times``)``)``, ``function``(``k``)`` `[`pg_calcite_front`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md)`(``s``, time ``=`` ``k``)``)``)`\
`}`\
`fc`` ``<-`` ``front``(``calc``)`\
`fd`` ``<-`` ``front``(`[`c`](https://rdrr.io/r/base/c.html)`(``calc``, ``"decalcification"``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``fc``$``t`` ``/`` ``1000``, ``fc``$``z``, type ``=`` ``"l"``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``]``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``200``, ``0``)``,`\
`     xlab ``=`` ``"Age (kyr)"``, ylab ``=`` ``"Decalcification front (cm)"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``fd``$``t`` ``/`` ``1000``, ``fd``$``z``, lwd ``=`` ``2``, col ``=`` ``pal``[``2``]``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``fc``$``t`` ``/`` ``1000``, ``100`` ``*`` ``num``(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``$``c_cal``)`` ``*`` ``qh`` ``*`` ``fc``$``t`` ``/`` ``cc0``, lty ``=`` ``2``, col ``=`` ``"grey40"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"constant solubility"``, ``"solubility from soil CO2"``, ``"mass balance"``)``,`\
`       col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``pal``[``1``:``2``]``, ``"grey40"``)``, lwd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``2``, ``1``)``, lty ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``2``)``, bty ``=`` ``"n"``)`

![Figure 6. Depth of the decalcification front of a humid profile with
20 % CaCO3, with a constant solubility and with the solubility from soil
CO2.](bases-ph_files/figure-html/decalcification-1.png)

Figure 6. Depth of the decalcification front of a humid profile with 20
% CaCO3, with a constant solubility and with the solubility from soil
CO2.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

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

The water carries \\(c\_\mathrm{gw}\\) (20 molc m⁻³) of cations, half of
them sodium by default (\\(f\_\mathrm{gw}\\)), left in the layers above
the water table where roots take up the water. Percolation carries them
down again, so salts build up where the water table is shallow and the
rain too little to wash them out.
[`pg_capillary_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md)
gives what one step adds.

\
`wt`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1.5``, ``2``, ``3``)`\
`sim_w`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, B ``=`` ``3``)``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.1``)``, years ``=`` ``1e4``, steps ``=`` ``200``,`\
`                     forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``450``, ``15``)``, prec ``=`` ``0.45``, wt ``=`` ``wt``, B ``=`` ``3``)``,`\
`                     processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``proc``, ``"carbonates"``, ``"sodium"``, ``"capillary"``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim_w``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"esp_pct"``, ``"ph_h2o"``)``, labels ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``"water table at"``, ``wt``, ``"m"``)``)`

![Figure 7. Exchangeable sodium and pH of a valley floor (450 mm of
rain, 15 °C) after 10 kyr, with the water table at three depths. A water
table at 3 m leaves the soil as the rain makes it; at 1.5 m the salts
reach the subsoil faster than they are washed
out.](bases-ph_files/figure-html/capillary-1.png)

Figure 7. Exchangeable sodium and pH of a valley floor (450 mm of rain,
15 °C) after 10 kyr, with the water table at three depths. A water table
at 3 m leaves the soil as the rain makes it; at 1.5 m the salts reach
the subsoil faster than they are washed out.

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

| name | process | default | unit | description |
|:---|:---|---:|:---|:---|
| yb | leaching | 2.00 | molc kg-1 | Base cations released per kg of weathered primary minerals |
| cb | leaching | 0.10 | molc m-3 | Base-cation concentration of percolating water at full base saturation |
| a_clay | leaching | 40.00 | cmolc kg-1 | Exchange capacity of clay |
| a_om | leaching | 300.00 | cmolc kg-1 | Exchange capacity of organic carbon |
| kb | biocycling | 0.01 | yr-1 | Root uptake rate of exchangeable bases at the surface |
| zr | biocycling | 0.30 | m | e-folding depth of root uptake |
| ph50 | acidity | 5.55 | \- | pH (H2O) at 50 % base saturation |
| ph_slope | acidity | 0.50 | \- | Change of pH per unit of log10(BS / (1 - BS)) |
| ph_al | acidity | 5.00 | \- | pH at which half of the exchangeable acidity is aluminium |
| bdep | leaching | 0.00 | molc m-2 yr-1 | Atmospheric deposition of base cations (dust, sea salt) onto the surface layer |
| c_cal | carbonates | 3.00 | molc m-3 | Calcite solubility in the soil water (Ca, at soil CO2): what the percolating water carries |
| ph_cal | carbonates | 8.05 | \- | pH (water) of a calcareous layer |
| f_na | sodium | 0.20 | \- | Share of sodium in the bases released by weathering |
| s_na | sodium | 100.00 | \- | Mobility of sodium relative to the other bases in the percolating water |
| ndep | sodium | 0.00 | molc m-2 yr-1 | Atmospheric deposition of sodium (sea salt) onto the surface layer |
| c_na | sodium | 1.00 | molc m-3 | Sodium concentration the percolating water carries at most (sodium salts, apart from the calcite limit) |
| ph_na | sodium | 10.00 | \- | pH (water) of a sodic layer (sodium carbonate in the soil solution) |
| e_na | sodium | 0.35 | \- | Exchangeable sodium (share of the CEC) at which the pH is halfway to ph_na |
| f_exp | biocycling | 0.00 | \- | Share of the bases taken up by plants that leaves with the harvest instead of returning with the litter |
| fw | leaching | 0.00 | \- | Share of the water taken up by roots that first carries bases down (0: the percolation below the root zone leaches every layer) |
| ph_om | acidity | 0.00 | \- | Shift of ph50 for the organic exchange sites (weak acids counted in the CEC by sum of cations), per unit organic share of the CEC |
| g_na | sodium | 0.50 | \- | Exponent of the fall of sodium mobility with the salt concentration of the water carrying the excess bases (Gapon exchange, the default: 0.5; 0: s_na at any concentration) |
| h_exp | leaching | 0.00 | molc m-2 yr-1 | Base cations (Ca, Mg, K) removed with the harvest, taken from the root zone |
| d_co2 | decalcification | 30.00 | m2 yr-1 | Effective diffusivity of CO2 in the soil |
| f_root | decalcification | 1.00 | \- | Root respiration relative to the carbon input (distributed like it) |
| zb_zr | biocycling | 1.00 | \- | e-folding depth of the uptake of bases by roots relative to zr, the depth of the water uptake |
| adep | leaching | 0.00 | molc m-2 yr-1 | Deposition of mobile anions (chloride, sulphate, nitrate of the rain) that leave with the percolating water and carry bases out with them |
| q_cap | capillary | 1.00 | m yr-1 | Capillary rise from a water table at the surface; it falls as exp(-wt / z_cap) with the depth of the water table |
| z_cap | capillary | 0.50 | m | e-folding depth of the capillary rise with the depth of the water table |
| c_gw | capillary | 20.00 | molc m-3 | Cations carried by the groundwater that rises (salts left where it is taken up or evaporates) |
| f_gw | capillary | 0.50 | \- | Share of sodium in the cations of the groundwater |
