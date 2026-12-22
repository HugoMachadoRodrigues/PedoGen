# Land-use counterfactuals

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`f64`` ``<-`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#009E73"``, ``"#D55E00"``, ``"#E69F00"``, ``"#0072B2"``, ``"#CC79A7"``, ``"#56B4E9"``)`

Functions covered:
[`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md),
[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md),
[`pg_land_use_draws()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md),
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md),
[`summary.pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/summary.pg_counterfactual.md),
[`pg_tillage_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md).

A soil that formed under forest over thousands of years is cleared,
ploughed or grazed. What would it look like in a century under each land
use, compared with the same soil left under its native vegetation? The
simulator answers this as a counterfactual: one soil, forked at the time
of conversion into one future per land use.

## Describing a land use

[`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
describes a land use by how it changes the processes relative to the
native vegetation. The presets take the central value of each setting in
the published literature; any setting can be overridden.

\
`uses`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``native ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"native"``)``,`\
`             cropland ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``)``,`\
`             pasture ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"pasture"``)``,`\
`             limed ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``, lime ``=`` ``0.05``, name ``=`` ``"limed cropland"``)``)`\
`uses``$``cropland`\
`#> <pg_land_use> cropland`\
`#>   carbon input x0.8 (depth x1), decay x1.21, fauna x0.4, percolation x1.3`\
`#>   tillage 0.25 m, erosion 0 mm yr-1`\
`#>   harvest export 0.19, lime 0, fertiliser 0.12 and nitrate leached 0.41 molc m-2 yr-1`\
`settings`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"input"``, ``"input_depth"``, ``"decay"``, ``"fauna"``, ``"perc"``, ``"till"``, ``"export"``, ``"lime"``,`\
`              ``"fertiliser"``, ``"nitrate"``, ``"erosion"``)`\
`tab`` ``<-`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``uses``, ``function``(``u``)`` `[`unlist`](https://rdrr.io/r/base/unlist.html)`(``u``[``settings``]``)``)``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``tab``, col.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Carbon input x"``, ``"Input depth x"``, ``"Decay x"``, ``"Fauna x"``,`\
`                                ``"Percolation x"``, ``"Tillage (m)"``, ``"Harvest export"``, ``"Lime"``,`\
`                                ``"Fertiliser"``, ``"Nitrate"``, ``"Erosion (mm/yr)"``)``)`

|  | Carbon input x | Input depth x | Decay x | Fauna x | Percolation x | Tillage (m) | Harvest export | Lime | Fertiliser | Nitrate | Erosion (mm/yr) |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| native | 1.0 | 1 | 1.00 | 1.0 | 1.0 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0 |
| cropland | 0.8 | 1 | 1.21 | 0.4 | 1.3 | 0.25 | 0.19 | 0.00 | 0.12 | 0.41 | 0 |
| pasture | 0.8 | 1 | 1.00 | 1.0 | 1.3 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0 |
| limed | 0.8 | 1 | 1.21 | 0.4 | 1.3 | 0.25 | 0.19 | 0.05 | 0.12 | 0.41 | 0 |

Each setting acts on a parameter or the forcing of the fork:

| Setting | Acts on | Meaning |
|----|----|----|
| `input` | \\(I\_\mathrm{tot} \times\\) | Carbon input: crops return less than a forest |
| `input_depth` | \\(\lambda \times\\) | Depth of the input: grass roots are shallower |
| `decay` | \\(k_f, k_s \times\\) | Decay of both pools: tillage breaks aggregates |
| `fauna` | \\(D_0 \times\\) | Bioturbation: ploughing and pesticides reduce the fauna |
| `perc` | \\(q \times\\) | Percolation: crops and grass transpire less than trees |
| `till` | \\(z\_\mathrm{till}\\) | Depth of the ploughed layer, mixed every step |
| `export` | \\(h\_\mathrm{exp}\\) | Ca, Mg and K removed with the harvest (molc m⁻² yr⁻¹) |
| `lime` | \\(b\_\mathrm{dep} +\\) | Liming, added to the base deposition |
| `fertiliser` | \\(b\_\mathrm{dep} +\\) | Bases added with fertiliser, potassium mostly (molc m⁻² yr⁻¹) |
| `nitrate` | \\(a\_\mathrm{dep} +\\) | Nitrate leached, a mobile anion that takes bases with it (molc m⁻² yr⁻¹) |
| `erosion` | \\(e\\) | Lowering of the surface (mm yr⁻¹) |

[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
gives each setting with the range the sources allow and the source.
Settings without a published multiplier (the depth of the input; fauna
and decay under pasture) keep the native value. Harvest export, lime,
fertiliser and nitrate are in molc m⁻² yr⁻¹.

\
`rg`` ``<-`` `[`pg_land_use_ranges`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)`(``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``rg``[``rg``$``use`` ``==`` ``"cropland"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"setting"``, ``"central"``, ``"low"``, ``"high"``, ``"unit"``, ``"source"``)``]``,`\
`             row.names ``=`` ``FALSE``)`

| setting | central | low | high | unit | source |
|:---|---:|---:|---:|:---|:---|
| input | 0.80 | 0.60 | 1.00 | x | Soil carbon input of arable land equal to grassland (Jacobs et al. 2020) to 0.6 with the grain removed (harvest index 0.4-0.5, roots 20 % of NPP of annual crops; Bolinder et al. 2007) |
| input_depth | 1.00 | 1.00 | 1.00 | x | No published multiplier; the plough mixes the input (till) |
| decay | 1.21 | 1.00 | 1.29 | x | Soil CO2 emission +21 % under tillage, +29 % in sandy low-carbon soils, about 0 in clayey carbon-rich ones (Abdalla et al. 2016) |
| fauna | 0.40 | 0.34 | 0.85 | x | Earthworm biomass under the plough 0.34 and abundance 0.42 of no-till (Briones and Schmidt 2017); arable land 0.85 of undisturbed land (Betancur-Corredor et al. 2024) |
| perc | 1.30 | 1.00 | 2.00 | x | Drainage under crops and grass 1.0 (same plant-available water as grassland) to 1.8-2.0 of forest (Zhang et al. 2001; Farley et al. 2005) |
| till | 0.25 | 0.20 | 0.30 | m | Mouldboard ploughing 20-30 cm (extension guidance; dominant class of the DESIRE field survey) |
| export | 0.19 | 0.07 | 0.26 | molc m-2 yr-1 | Ca + Mg + K in harvested grain (Feedipedia): maize 10 t ha-1 0.19 (0.15-0.26), wheat 6 t ha-1 0.13; 0.07 with the K returned as fertiliser (wheat Ca + Mg) |
| lime | 0.00 | 0.00 | 0.00 | molc m-2 yr-1 | No lime (pg_land_use(lime = ) adds it) |
| fertiliser | 0.12 | 0.00 | 0.19 | molc m-2 yr-1 | Potassium fertiliser replacing the K of the grain: 0.12 (maize 10 t ha-1: 0.19 of Ca + Mg + K less 0.07 of Ca + Mg; Feedipedia); 0 without it, 0.19 replacing all the bases exported |
| nitrate | 0.41 | 0.21 | 0.41 | molc m-2 yr-1 | Nitrate leached from fertilised fields: maize 57.4 kg N ha-1 yr-1 (0.41 molc m-2 yr-1), wheat 29.0 (0.21), means of 20 and 12 studies (Zhou and Butterbach-Bahl 2014); it leaves with bases or acidity, at most the drainage times 15.2 mg N L-1 (Tan et al. 2002) |
| erosion | 0.00 | 0.00 | 1.54 | mm yr-1 | Level fields 0; conventionally tilled fields erode at a median 1.54 mm yr-1 (448 measurements), conservation agriculture 0.082, native vegetation 0.013 (Montgomery 2007) |

Under pasture the carbon input is 0.8 (0.6-1.0; grazing lowers total
plant biomass by about a fifth), the percolation that of cropland, and
there is no tillage and no export: the animals return most of the bases
they eat.

### Tillage

Ploughing homogenises the layer above \\(z\_\mathrm{till}\\) once a
step. Each layer takes the share \\(s_i \in \[0, 1\]\\) of its thickness
that lies above \\(z\_\mathrm{till}\\) from the mean of the ploughed
layer and keeps the rest:

\\\[ x_i' = (1 - s_i)\\,x_i + s_i\\,\frac{\sum_j s_j x_j}{\sum_j s_j}.
\\\]

The columns of the operator sum to one, so mass is conserved; it is
piecewise linear in \\(z\_\mathrm{till}\\), hence differentiable, and
the identity when \\(z\_\mathrm{till} = 0\\).

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``0.6``, ``0.05``)`\
`op_t`` ``<-`` `[`pg_tillage_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)`(``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(``0.22``, dtype ``=`` ``f64``)``, ``g``)`\
`x`` ``<-`` ``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``40`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``g``$``mid`` ``/`` ``0.1``)``, ``1``)``, dtype ``=`` ``f64``)`\
`y`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``op_t``, ``x``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``before ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``x``)``)``, after ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``y``)``)``)`\
`#>   before    after `\
`#> 78.97645 78.97645`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``num``(``x``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"s"``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``60``, ``0``)``, lwd ``=`` ``2``, col ``=`` ``"grey50"``,`\
`     xlab ``=`` ``"Carbon (kg m-3)"``, ylab ``=`` ``"Depth (cm)"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``num``(``y``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"s"``, lwd ``=`` ``2``, col ``=`` ``pal``[``2``]``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` ``22``, lty ``=`` ``2``, col ``=`` ``"grey60"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"before"``, ``"after one pass"``)``, col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"grey50"``, ``pal``[``2``]``)``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`

![Figure 1. A carbon profile before and after one pass of a 22-cm
plough. The layer cut by the plough depth is mixed in proportion to the
share above it.](land-use_files/figure-html/tillage-1.png)

Figure 1. A carbon profile before and after one pass of a 22-cm plough.
The layer cut by the plough depth is mixed in proportion to the share
above it.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

### Carbon exposed by the plough

Part of the slow carbon is particulate organic matter occluded in
aggregates. The model follows it as a part \\(C_p\\) of the slow pool:
it receives the share \\(f\_\mathrm{ag}\\) of the carbon humified from
the fast pool and decays at \\(k_s\\) like the rest, so under native
vegetation nothing changes and \\(C_p = f\_\mathrm{ag}\\,C_s\\).
Ploughing breaks the aggregates of the ploughed layer, and the carbon
they held decays like fresh residues: in the share \\(s_i\\) of a layer
above \\(z\_\mathrm{till}\\) it moves to the fast pool at the rate
\\(k\_\mathrm{ag}\\),

\\\[ \frac{dC\_{p,i}}{dt} = f\_\mathrm{ag}\\,S_i - k_s C\_{p,i} -
k\_\mathrm{ag}\\,s_i\\,C\_{p,i}, \qquad \frac{dC\_{f,i}}{dt} = I_i - k_f
C\_{f,i} + k\_\mathrm{ag}\\,s_i\\,C\_{p,i}, \\\]

with \\(S_i = h\\,k_f C\_{f,i}\\) the transfer to the slow pool,
integrated exactly over the step
([`pg_aggregate_release()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md)).
\\(f\_\mathrm{ag} = 0.35\\) is the particulate share of the carbon of
forest and grassland topsoils measured by physical fractionation (about
40 % under grassland, more under ectomycorrhizal forests; Cotrufo et
al. 2019). \\(k\_\mathrm{ag} = 0.12\\) yr⁻¹ empties nine tenths of it in
20 years, the time paired sites take to reach their new equilibrium
after conversion to cropland (17-23 years; Poeplau et al. 2011).

\
`gg`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`pr`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"bioturbation"``)`\
`nat`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``gg``, years ``=`` ``5000``, steps ``=`` ``50``, processes ``=`` ``pr``)`\
`crop_p`` ``<-`` ``function``(``f``)`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``z_till ``=`` ``0.25``, I_tot ``=`` ``0.3`` ``*`` ``0.8``, kf ``=`` ``0.5`` ``*`` ``1.21``,`\
`                                 ks ``=`` ``0.004`` ``*`` ``1.21``, D0 ``=`` ``1e-4`` ``*`` ``0.4``, f_ag ``=`` ``f``)`\
`top30`` ``<-`` ``function``(``sim``)`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``sim``$``history``, ``function``(``st``)`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``st``$``Cf`` ``+`` ``st``$``Cs``)``[``1``:``6``]``)`` ``*`` ``0.05``)`\
`c0`` ``<-`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``nat``$``state``$``Cf`` ``+`` ``nat``$``state``$``Cs``)``[``1``:``6``]``)`` ``*`` ``0.05`\
`with_ag`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``crop_p``(``0.35``)``, ``gg``, years ``=`` ``100``, dt ``=`` ``1``, state ``=`` ``nat``$``state``,`\
`                       processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``pr``, ``"tillage"``)``, record_every ``=`` ``1``)`\
`no_ag`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``crop_p``(``1e-6``)``, ``gg``, years ``=`` ``100``, dt ``=`` ``1``,`\
`                     state ``=`` ``nat``$``state``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Cf"``, ``"Cs"``, ``"P"``, ``"Cl"``)``]``,`\
`                     processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``pr``, ``"tillage"``)``, record_every ``=`` ``1``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``1``:``100``, ``100`` ``*`` ``(``top30``(``with_ag``)`` ``/`` ``c0`` ``-`` ``1``)``, type ``=`` ``"l"``, lwd ``=`` ``2``, col ``=`` ``pal``[``2``]``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``-``40``, ``0``)``,`\
`     xlab ``=`` ``"Years after conversion"``, ylab ``=`` ``"Carbon, 0-30 cm (% change)"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``1``:``100``, ``100`` ``*`` ``(``top30``(``no_ag``)`` ``/`` ``c0`` ``-`` ``1``)``, lwd ``=`` ``2``, col ``=`` ``"grey50"``, lty ``=`` ``2``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``-``32``, ``-``36``)``, col ``=`` ``"grey60"``, lty ``=`` ``3``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomleft"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"with occluded carbon"``, ``"input and decay only"``, ``"paired-site equilibrium"``)``,`\
`       col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``pal``[``2``]``, ``"grey50"``, ``"grey60"``)``, lty ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``, ``3``)``, lwd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``2``, ``1``)``, bty ``=`` ``"n"``, cex ``=`` ``0.85``)`

![Figure 2. Topsoil carbon (0-30 cm) of one soil after conversion to
cropland, with and without the release of the occluded carbon by the
plough.](land-use_files/figure-html/occluded-1.png)

Figure 2. Topsoil carbon (0-30 cm) of one soil after conversion to
cropland, with and without the release of the occluded carbon by the
plough.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

### Harvest export

The harvest removes \\(h\_\mathrm{exp}\\) molc m⁻² yr⁻¹ of Ca, Mg and K
from the root zone, shared among the layers as the uptake of the roots
and at most the exchangeable bases other than sodium of each layer:

\\\[ \frac{dB\_{x,i}}{dt}\Big\|\_\mathrm{harvest} =
-\frac{h\_\mathrm{exp}}{\Delta z}\\, \frac{e^{-z_i/z_r}}{\sum_j
e^{-z_j/z_r}} , \\\]

recorded in the budget `bases_exported`. The cropland value, 0.19, is
the Ca + Mg + K of 10 t ha⁻¹ of maize grain; wheat at 6 t ha⁻¹ takes
0.13, and 0.07 remain when the potassium is returned as fertiliser. (The
parameter `f_exp`, a share of the bases taken up by biocycling, remains:
with the uptake calibrated on the USGS chronosequences it removes a
hundredth of what a harvest takes.)

### Fertiliser and nitrate

A fertilised field gets back part of what the harvest takes, and loses
bases another way. Potassium fertiliser replaces the potassium of the
grain: the cropland preset adds 0.12 molc m⁻² yr⁻¹ to the base
deposition (the 0.19 of maize less its 0.07 of calcium and magnesium).
Nitrogen fertiliser leaves part of its nitrogen as nitrate in the water
that percolates, 57.4 kg N ha⁻¹ yr⁻¹ under maize (0.41 molc m⁻² yr⁻¹)
and 29.0 under wheat, means of 20 and 12 field studies (Zhou and
Butterbach-Bahl 2014). Nitrate is a mobile anion: it leaves with
cations, bases where the soil is saturated, acidity where it is not. It
adds to the mobile anions of the leaching water (\\(a\_\mathrm{dep}\\),
vignette *Exchange complex, leaching, biocycling and soil reaction*),
but only as far as water drains: at most the percolation \\(q\\) times
the nitrate concentration of the drainage of fertilised maize, 15.2 mg N
L⁻¹ (\\(c\_{\mathrm{NO_3}}\\) = 1.09 molc m⁻³; Tan et al. 2002),

\\\[ F_i = \mathrm{BS}\_i\\,\big(q\\,c_b + a\_\mathrm{dep} +
\min(n\_\mathrm{NO_3},\\; q\\,c\_{\mathrm{NO_3}})\big) . \\\]

Where little water drains, little nitrate leaves: at 5 mm a year 0.005
molc m⁻² instead of 0.41.

### Erosion

Erosion lowers the surface by \\(e\\) a year. On the grid, which is
measured from the surface, the column moves up: in a step every layer
takes the share \\(f = e\\,\Delta t/\Delta z\\) of the layer below, the
top of the surface layer leaves and parent material enters at the base,

\\\[ x_i' = (1 - f)\\,x_i + f\\,x\_{i+1}, \qquad x\_{N+1} =
x\_\mathrm{parent} , \\\]

which conserves what it moves (budgets `soil_eroded` and
`carbon_eroded`). Conventionally tilled fields erode at a median 1.54 mm
yr⁻¹, fields under conservation agriculture or perennial cover at 0.082,
native vegetation at 0.013 (448, 47 and 65 measurements; Montgomery
2007). How much a field erodes depends on its slope, which a land use
does not set: the presets take 0, a level field, and `erosion` sets it.

\
`g_e`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`p_e`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``I_tot ``=`` ``0.4``)`\
`ero`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``native ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"native"``)``,`\
`            level ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``, name ``=`` ``"level field"``)``,`\
`            eroding ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``, erosion ``=`` ``1.54``, name ``=`` ``"eroding field"``)``)`\
`cf_e`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(``p_e``, ``g_e``, age ``=`` ``2e4``, land_use ``=`` ``ero``, horizon ``=`` ``100``, steps ``=`` ``100``,`\
`                          dt ``=`` ``1``, spinup ``=`` ``200``, record_every ``=`` ``5``)`\
`` #> Warning: Harvest export needs the `leaching` process; it has no effect. ``\
`` #> Warning: `fertiliser` needs the `leaching` process; it has no effect. ``\
`` #> Warning: `nitrate` needs the `leaching` process; it has no effect. ``\
`t_e`` ``<-`` ``cf_e``$``sim``$``times``[``, ``1``]`\
`soc_e`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_along`](https://rdrr.io/r/base/seq.html)`(``t_e``)``, ``function``(``k``)`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``cf_e``, time ``=`` ``k``)``$``soc_top``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``t_e`` ``-`` ``t_e``[``1``]`` ``+`` ``5``, `[`t`](https://rdrr.io/r/base/t.html)`(``soc_e``)``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``:``3``]``,`\
`        xlab ``=`` ``"Years after conversion"``, ylab ``=`` ``"Carbon, 0-30 cm (kg C m-2)"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomleft"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"native"``, ``"level field"``, ``"eroding field (1.54 mm/yr)"``)``, col ``=`` ``pal``[``1``:``3``]``,`\
`       lwd ``=`` ``2``, bty ``=`` ``"n"``, cex ``=`` ``0.85``)`

![Figure 3. Carbon in the top 30 cm of a ploughed field on level ground
and eroding at the median rate of tilled
fields.](land-use_files/figure-html/erosion-1.png)

Figure 3. Carbon in the top 30 cm of a ploughed field on level ground
and eroding at the median rate of tilled fields.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

In a century the eroding field loses 15 cm of soil, with 42 kg m⁻² of
weatherable minerals and clay and 4.4 kg C m⁻² with it, and the subsoil
that comes up is poorer in carbon.

## Running a counterfactual

[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
simulates the native soil to its age at conversion, then forks it, one
future per land use, in one batch. With long steps the exchange complex
of the native soil is not fully relaxed, so the last `spinup` years
before conversion run with the short step of the forks; otherwise the
native fork would itself drift at the start.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``, ``"bioturbation"``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, I_tot ``=`` ``0.4``)`\
`cf`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(``p``, ``g``, age ``=`` ``2e4``, land_use ``=`` ``uses``, horizon ``=`` ``100``, processes ``=`` ``proc``,`\
`                        forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.4``)``, steps ``=`` ``100``, dt ``=`` ``1``, spinup ``=`` ``200``,`\
`                        record_every ``=`` ``5``)`\
`cf`\
`#> <pg_counterfactual> 1 profile(s) converted at 20000 yr, 100 yr under: native, cropland, pasture, limed`

\
`times`` ``<-`` ``cf``$``sim``$``times``[``, ``1``]`\
`s`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_along`](https://rdrr.io/r/base/seq.html)`(``times``)``, ``function``(``k``)`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``cf``, time ``=`` ``k``)``)`\
`soc`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``s``, ``` `[[` ```, ``"soc_top"``)`\
`bs`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``s``, ``` `[[` ```, ``"bs_top"``)`\
`yrs`` ``<-`` ``times`` ``-`` ``times``[``1``]`` ``+`` ``5`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
`lt`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``, ``2``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``yrs``, `[`t`](https://rdrr.io/r/base/t.html)`(``soc``)``, type ``=`` ``"l"``, lty ``=`` ``lt``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``:``4``]``,`\
`        xlab ``=`` ``"Years after conversion"``, ylab ``=`` ``"Carbon, 0-30 cm (kg C m-2)"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomleft"``, `[`names`](https://rdrr.io/r/base/names.html)`(``uses``)``, col ``=`` ``pal``[``1``:``4``]``, lty ``=`` ``lt``, lwd ``=`` ``2``, bty ``=`` ``"n"``, cex ``=`` ``0.85``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``yrs``, `[`t`](https://rdrr.io/r/base/t.html)`(``bs``)``, type ``=`` ``"l"``, lty ``=`` ``lt``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``:``4``]``,`\
`        xlab ``=`` ``"Years after conversion"``, ylab ``=`` ``"Base saturation, 0-30 cm (%)"``)`

![Figure 4. Carbon stock and base saturation of the top 30 cm in the
century after
conversion.](land-use_files/figure-html/trajectories-1.png)

Figure 4. Carbon stock and base saturation of the top 30 cm in the
century after conversion.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

[`summary()`](https://rdrr.io/r/base/summary.html) gives the state of
each fork at the end of the horizon, its change since conversion, and
its difference from the native fork:

\
`sm`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``cf``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``sm``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"use"``, ``"soc_top"``, ``"soc_top_change"``, ``"soc_top_vs_ref"``, ``"bs_top"``,`\
`                    ``"bs_top_vs_ref"``, ``"ph_top"``, ``"ph_top_vs_ref"``)``]``, digits ``=`` ``2``, row.names ``=`` ``FALSE``,`\
`             col.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Land use"``, ``"C 0-30 cm (kg/m2)"``, ``"Change (%)"``, ``"vs native (%)"``,`\
`                           ``"BS 0-30 cm (%)"``, ``"vs native"``, ``"pH"``, ``"vs native"``)``)`

| Land use | C 0-30 cm (kg/m2) | Change (%) | vs native (%) | BS 0-30 cm (%) | vs native | pH | vs native |
|:---|---:|---:|---:|---:|---:|---:|---:|
| native | 13.21 | 0.00 | 0.00 | 8.75 | 0.00 | 5.05 | 0.00 |
| cropland | 8.33 | -36.92 | -36.92 | 5.04 | -3.71 | 4.90 | -0.15 |
| pasture | 12.24 | -7.38 | -7.38 | 9.10 | 0.36 | 5.06 | 0.01 |
| limed | 8.33 | -36.92 | -36.92 | 14.01 | 5.26 | 5.15 | 0.10 |

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``cf``$``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc_pct"``, ``"bs_pct"``, ``"ph_h2o"``)``, labels ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(``uses``)``, col ``=`` ``pal``[``1``:``4``]``,`\
`     lty ``=`` ``lt``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``0``)``)`

![Figure 5. Profiles of each fork after 100
years.](land-use_files/figure-html/profiles-1.png)

Figure 5. Profiles of each fork after 100 years.

Against the native fork, cropland has 37 % less carbon in the top 30 cm
after a century: 0.8 times the input, 1.21 times the decay and the
occluded carbon of the plough layer exposed (limed cropland, dashed, has
the same carbon); pasture, not ploughed, has 7 % less. Ploughing spreads
what is left evenly over the plough layer. The harvest takes 0.19 molc
m⁻² of bases a year from the root zone, the potassium fertiliser returns
0.12 and the nitrate takes bases out with the water, and the base
saturation of the topsoil under cropland differs from the native one by
-3.7 points and its pH by -0.15. Liming adds bases directly: with 0.05
molc m⁻² yr⁻¹ the pH of the plough layer changes by 0.1 instead of
-0.15.

## Within the published ranges

[`pg_land_use_draws()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)
draws land uses within the ranges of
[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
(a Latin hypercube: every setting covers its range evenly), so that the
uncertainty of the settings is carried through
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
like any other land use:

\
`draws`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`list`](https://rdrr.io/r/base/list.html)`(``native ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"native"``)``)``, `[`pg_land_use_draws`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)`(``"cropland"``, ``10``, seed ``=`` ``1``)``)`\
`cf_d`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(``p``, ``g``, age ``=`` ``2e4``, land_use ``=`` ``draws``, horizon ``=`` ``100``, processes ``=`` ``proc``,`\
`                          forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.4``)``, steps ``=`` ``100``, dt ``=`` ``1``, spinup ``=`` ``200``,`\
`                          record_every ``=`` ``5``)`\
`d_soc`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_along`](https://rdrr.io/r/base/seq.html)`(``times``)``, ``function``(``k``)`` ``{`\
`  ``x`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``cf_d``, time ``=`` ``k``)`\
`  ``x``$``soc_top_vs_ref``[``x``$``use`` ``!=`` ``"native"``]`\
`}``)`\
`c_soc`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``s``, ``function``(``x``)`` ``x``$``soc_top_vs_ref``[``x``$``use`` ``==`` ``"cropland"``]``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``yrs``, `[`t`](https://rdrr.io/r/base/t.html)`(``d_soc``)``, type ``=`` ``"l"``, lty ``=`` ``1``, col ``=`` ``"grey70"``,`\
`        xlab ``=`` ``"Years after conversion"``, ylab ``=`` ``"Carbon, 0-30 cm, vs native (%)"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``yrs``, ``c_soc``, lwd ``=`` ``2``, col ``=`` ``pal``[``2``]``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` ``0``, col ``=`` ``"grey50"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomleft"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"central values"``, ``"drawn within the ranges"``)``, col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``pal``[``2``]``, ``"grey70"``)``,`\
`       lwd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``1``)``, bty ``=`` ``"n"``)`

![Figure 6. Topsoil carbon under cropland against the native fork: the
preset (central values) and ten land uses drawn within the published
ranges.](land-use_files/figure-html/draws-1.png)

Figure 6. Topsoil carbon under cropland against the native fork: the
preset (central values) and ten land uses drawn within the published
ranges.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

## Limitations

Meta-analyses of paired sites report the loss of topsoil carbon after
conversion to cropland: -25 % (95 % CI -34 to -16) from forest and -16
to -19 % from grassland (Beillouin et al. 2023), -35 % within 10 years
and -45 to -53 % later from forest (Wei et al. 2014), new equilibria at
-32 to -36 % after 17-23 years (Poeplau et al. 2011). On the four USGS
chronosequences the published settings with the occluded carbon remove
17-18 % in 10 years, 25-26 % in 20 and 34-38 % in 100
(`design/m6-land-use-results.md`): the size and pace of the Poeplau
equilibria and within the Beillouin interval, below the losses of Wei et
al. Without the occluded carbon the loss was 2-5 % in 10 years and 11-19
% in 100. The release rate was chosen on the time to the new
equilibrium, so the pace is not an independent test; the size, set by
the particulate share measured by fractionation, is. The presets assume
a level field: on a slope, erosion removes the topsoil with its carbon
and bases, and `erosion` sets it. Fertiliser is potassium and nitrate
only: no phosphorus, no ammonium, no rotation. Results should be read as
the direction and size of the changes, with the settings varied over
their published ranges.
