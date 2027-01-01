# Land-use counterfactuals

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`f64`` ``<-`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)`\
`# a tensor as an R vector or matrix`\
`num`` ``<-`` ``function``(``x``)`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``$``cpu``(``)``)`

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
`#>   harvest export 0.19, lime 0, fertiliser 0.12 and nitrate leached 0.41 molc m-2 yr-1`

Each setting acts on a parameter or on the forcing of the fork:

| Setting | Acts on | Meaning | Unit |
|:---|:---|:---|:---|
| `input` | \\(I\_\mathrm{tot}\\,\times\\) | Carbon input: crops return less than a forest | factor |
| `input_depth` | \\(\lambda\\,\times\\) | Depth of the input: grass roots are shallower | factor |
| `decay` | \\(k_f, k_s\\,\times\\) | Decay of both pools: tillage breaks aggregates | factor |
| `fauna` | \\(D_0\\,\times\\) | Bioturbation: ploughing and pesticides reduce the fauna | factor |
| `perc` | \\(q\\,\times\\) | Percolation: crops and grass transpire less than trees | factor |
| `till` | \\(z\_\mathrm{till}\\) | Depth of the ploughed layer, mixed every step | m |
| `export` | \\(h\_\mathrm{exp}\\) | Ca, Mg and K removed with the harvest | molc m⁻² yr⁻¹ |
| `lime` | \\(b\_\mathrm{dep}\\,+\\) | Liming, added to the base deposition | molc m⁻² yr⁻¹ |
| `fertiliser` | \\(b\_\mathrm{dep}\\,+\\) | Bases added with fertiliser, potassium mostly | molc m⁻² yr⁻¹ |
| `nitrate` | \\(a\_\mathrm{dep}\\,+\\) | Nitrate leached, a mobile anion that takes bases with it | molc m⁻² yr⁻¹ |
| `erosion` | \\(e\\) | Lowering of the surface | mm yr⁻¹ |

What each setting changes. {.table .table .pedo}

| Setting       | Native | Cropland | Pasture | Limed cropland | Unit          |
|:--------------|-------:|---------:|--------:|---------------:|:--------------|
| `input`       |      1 |      0.8 |     0.8 |            0.8 | factor        |
| `input_depth` |      1 |        1 |       1 |              1 | factor        |
| `decay`       |      1 |     1.21 |       1 |           1.21 | factor        |
| `fauna`       |      1 |      0.4 |       1 |            0.4 | factor        |
| `perc`        |      1 |      1.3 |     1.3 |            1.3 | factor        |
| `till`        |      0 |     0.25 |       0 |           0.25 | m             |
| `export`      |      0 |     0.19 |       0 |           0.19 | molc m⁻² yr⁻¹ |
| `lime`        |      0 |        0 |       0 |           0.05 | molc m⁻² yr⁻¹ |
| `fertiliser`  |      0 |     0.12 |       0 |           0.12 | molc m⁻² yr⁻¹ |
| `nitrate`     |      0 |     0.41 |       0 |           0.41 | molc m⁻² yr⁻¹ |
| `erosion`     |      0 |        0 |       0 |              0 | mm yr⁻¹       |

The four land uses of this vignette. {.table .table .pedo}

[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
gives each setting with the range the sources allow and the source.
Settings without a published multiplier (the depth of the input; fauna
and decay under pasture) keep the native value.

\
`rg`` ``<-`` `[`pg_land_use_ranges`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)`(``)`

| Setting | Central | Range | Unit | Source |
|:---|---:|---:|:---|:---|
| `input` | 0.8 | 0.6 to 1 | factor | Soil carbon input of arable land equal to grassland (Jacobs et al. 2020) to 0.6 with the grain removed (harvest index 0.4-0.5, roots 20 % of NPP of annual crops; Bolinder et al. 2007) |
| `input_depth` | 1 | – | factor | No published multiplier; the plough mixes the input (till) |
| `decay` | 1.21 | 1 to 1.29 | factor | Soil CO2 emission +21 % under tillage, +29 % in sandy low-carbon soils, about 0 in clayey carbon-rich ones (Abdalla et al. 2016) |
| `fauna` | 0.4 | 0.34 to 0.85 | factor | Earthworm biomass under the plough 0.34 and abundance 0.42 of no-till (Briones and Schmidt 2017); arable land 0.85 of undisturbed land (Betancur-Corredor et al. 2024) |
| `perc` | 1.3 | 1 to 2 | factor | Drainage under crops and grass 1.0 (same plant-available water as grassland) to 1.8-2.0 of forest (Zhang et al. 2001; Farley et al. 2005) |
| `till` | 0.25 | 0.2 to 0.3 | m | Mouldboard ploughing 20-30 cm (extension guidance; dominant class of the DESIRE field survey) |
| `export` | 0.19 | 0.07 to 0.26 | molc m⁻² yr⁻¹ | Ca + Mg + K in harvested grain (Feedipedia): maize 10 t ha⁻¹ 0.19 (0.15-0.26), wheat 6 t ha⁻¹ 0.13; 0.07 with the K returned as fertiliser (wheat Ca + Mg) |
| `lime` | 0 | – | molc m⁻² yr⁻¹ | No lime (pg_land_use(lime = ) adds it) |
| `fertiliser` | 0.12 | 0 to 0.19 | molc m⁻² yr⁻¹ | Potassium fertiliser replacing the K of the grain: 0.12 (maize 10 t ha⁻¹: 0.19 of Ca + Mg + K less 0.07 of Ca + Mg; Feedipedia); 0 without it, 0.19 replacing all the bases exported |
| `nitrate` | 0.41 | 0.21 to 0.41 | molc m⁻² yr⁻¹ | Nitrate leached from fertilised fields: maize 57.4 kg N ha⁻¹ yr⁻¹ (0.41 molc m⁻² yr⁻¹), wheat 29.0 (0.21), means of 20 and 12 studies (Zhou and Butterbach-Bahl 2014); it leaves with bases or acidity, at most the drainage times 15.2 mg N L⁻¹ (Tan et al. 2002) |
| `erosion` | 0 | 0 to 1.54 | mm yr⁻¹ | Level fields 0; conventionally tilled fields erode at a median 1.54 mm yr⁻¹ (448 measurements), conservation agriculture 0.082, native vegetation 0.013 (Montgomery 2007) |

Settings of cropland, with ranges and sources. {.table .table .pedo}

Under pasture the carbon input is 0.8 (0.6 to 1.0; heavy grazing lowers
total plant biomass by 24 %, Cao et al. 2024), the percolation that of
cropland, and there is no tillage and no export: the animals return most
of the bases they eat.

### Tillage

Ploughing homogenises the layer above \\(z\_\mathrm{till}\\) once a
step. Each layer takes the share \\(s_i \in \[0, 1\]\\) of its thickness
that lies above \\(z\_\mathrm{till}\\) from the mean of the ploughed
layer and keeps the rest:

\\\[ x_i' = (1 - s_i)\\,x_i + s_i\\,\frac{\sum_j s_j x_j}{\sum_j s_j}.
\\\]

The columns of the operator sum to one, so mass is conserved; it is
piecewise linear in \\(z\_\mathrm{till}\\), hence differentiable, and
the identity when \\(z\_\mathrm{till} = 0\\). The layer cut by the
plough depth is mixed in proportion to the share above it.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``0.6``, ``0.05``)`\
`op_t`` ``<-`` `[`pg_tillage_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)`(``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(``0.22``, dtype ``=`` ``f64``)``, ``g``)`\
`x`` ``<-`` ``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``40`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``g``$``mid`` ``/`` ``0.1``)``, ``1``)``, dtype ``=`` ``f64``)`\
`y`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``op_t``, ``x``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``before ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``x``)``)``, after ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``y``)``)``)`\
`#>   before    after `\
`#> 78.97645 78.97645`

![Figure 1. A carbon profile before and after one pass of a 22 cm
plough.](land-use_files/figure-html/tillage-figure-1.png)

Figure 1. A carbon profile before and after one pass of a 22 cm plough.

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

with \\(S_i = h\\,k_f C\_{f,i}\\) the transfer to the slow pool. The
release is integrated exactly over the step
([`pg_aggregate_release()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md)):
a step moves \\(C\_{p,i}\\,(1 - e^{-k\_\mathrm{ag} s_i \Delta t})\\).
\\(f\_\mathrm{ag} = 0.35\\) is the particulate share of the carbon of
forest and grassland topsoils measured by physical fractionation (about
40 % under grassland, more under ectomycorrhizal forests; Cotrufo et
al. 2019). \\(k\_\mathrm{ag} = 0.12\\) yr⁻¹ empties nine tenths of it in
20 years, the time paired sites take to reach their new equilibrium
after conversion to cropland (17 to 23 years; Poeplau et al. 2011).

\
`gg`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`pr`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"bioturbation"``)`\
`nat`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``gg``, years ``=`` ``5000``, steps ``=`` ``50``, processes ``=`` ``pr``)`\
`crop_p`` ``<-`` ``function``(``f``)`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``z_till ``=`` ``0.25``, I_tot ``=`` ``0.3`` ``*`` ``0.8``, kf ``=`` ``0.5`` ``*`` ``1.21``,`\
`                                ks ``=`` ``0.004`` ``*`` ``1.21``, D0 ``=`` ``1e-4`` ``*`` ``0.4``, f_ag ``=`` ``f``)`\
`with_ag`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``crop_p``(``0.35``)``, ``gg``, years ``=`` ``100``, dt ``=`` ``1``, state ``=`` ``nat``$``state``,`\
`                       processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``pr``, ``"tillage"``)``, record_every ``=`` ``1``)`\
`no_ag`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``crop_p``(``1e-6``)``, ``gg``, years ``=`` ``100``, dt ``=`` ``1``,`\
`                     state ``=`` ``nat``$``state``[`[`c`](https://rdrr.io/r/base/c.html)`(``"Cf"``, ``"Cs"``, ``"P"``, ``"Cl"``)``]``,`\
`                     processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``pr``, ``"tillage"``)``, record_every ``=`` ``1``)`

![Figure 2. Topsoil carbon after conversion, with and without occluded
carbon.](land-use_files/figure-html/occluded-figure-1.png)

Figure 2. Topsoil carbon after conversion, with and without occluded
carbon.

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
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)),
but only as far as water drains: at most the percolation \\(q\\) times
the nitrate concentration of the drainage of fertilised maize, 15.2 mg N
L⁻¹ (\\(c\_{\mathrm{NO_3}}\\) = 1.09 molc m⁻³; Tan et al. 2002),

\\\[ F_i = \mathrm{BS}\_i\\,\big(q\\,c_b + a\_\mathrm{dep} +
\min(n\_\mathrm{NO_3},\\; q\\,c\_{\mathrm{NO_3}})\big) , \\\]

with \\(F_i\\) the bases leached from layer \\(i\\) (molc m⁻² yr⁻¹),
\\(\mathrm{BS}\_i\\) its base saturation, \\(c_b\\) the concentration of
the soil water and \\(n\_\mathrm{NO_3}\\) the setting `nitrate`. Where
little water drains, little nitrate leaves: at 5 mm a year 0.005 molc
m⁻² instead of 0.41.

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
`t_e`` ``<-`` ``cf_e``$``sim``$``times``[``, ``1``]`\
`soc_e`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_along`](https://rdrr.io/r/base/seq.html)`(``t_e``)``, ``function``(``k``)`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``cf_e``, time ``=`` ``k``)``$``soc_top``)`

![Figure 3. Topsoil carbon of a ploughed field, level and
eroding.](land-use_files/figure-html/erosion-figure-1.png)

Figure 3. Topsoil carbon of a ploughed field, level and eroding.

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
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``,`\
`          ``"bioturbation"``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, I_tot ``=`` ``0.4``)`\
`cf`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(``p``, ``g``, age ``=`` ``2e4``, land_use ``=`` ``uses``, horizon ``=`` ``100``,`\
`                        processes ``=`` ``proc``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.4``)``,`\
`                        steps ``=`` ``100``, dt ``=`` ``1``, spinup ``=`` ``200``, record_every ``=`` ``5``)`

![Figure 4. The topsoil in the century after conversion, by land
use.](land-use_files/figure-html/trajectories-1.png)

Figure 4. The topsoil in the century after conversion, by land use.

[`summary()`](https://rdrr.io/r/base/summary.html) gives the state of
each fork at the end of the horizon, its change since conversion, and
its difference from the native fork:

\
`sm`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``cf``)`

| Land use | Carbon (kg m⁻²) | Change (%) | Against native (%) | Base saturation (%) | Against native (points) | pH | Against native (pH units) |
|:---|---:|---:|---:|---:|---:|---:|---:|
| native | 13.21 | 0.00 | 0.00 | 8.75 | 0.00 | 5.05 | 0.00 |
| cropland | 8.33 | -36.92 | -36.92 | 5.04 | -3.71 | 4.90 | -0.15 |
| pasture | 12.24 | -7.38 | -7.38 | 9.10 | 0.36 | 5.06 | 0.01 |
| limed | 8.33 | -36.92 | -36.92 | 14.01 | 5.26 | 5.15 | 0.10 |

The topsoil (0 to 30 cm) after 100 years. {.table .table .pedo}

![Figure 5. The profile of each fork after 100
years.](land-use_files/figure-html/profiles-1.png)

Figure 5. The profile of each fork after 100 years.

Against the native fork, cropland has 37 % less carbon in the top 30 cm
after a century: 0.8 times the input, 1.21 times the decay and the
occluded carbon of the plough layer exposed (limed cropland, dashed, has
the same carbon); pasture, not ploughed, has 7 % less. Ploughing spreads
what is left evenly over the plough layer.

The harvest takes 0.19 molc m⁻² of bases a year from the root zone, the
potassium fertiliser returns 0.12 and the nitrate takes bases out with
the water. The base saturation of the topsoil under cropland differs
from the native one by -3.7 points and its pH by -0.15. Liming adds
bases directly: with 0.05 molc m⁻² yr⁻¹ the pH of the top 30 cm differs
from the native one by 0.1 instead of -0.15.

The largest change of the bases lies below the plough layer, where the
topsoil averages do not show it: under cropland the layers between about
35 and 75 cm lose nearly all of their exchangeable bases, and their pH
stays at 3.5, the lowest value the model gives. Lime at this rate
reaches only the upper part of them.

## Within the published ranges

[`pg_land_use_draws()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)
draws land uses within the ranges of
[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
(a Latin hypercube, McKay et al. 1979: every setting covers its range
evenly), so that the uncertainty of the settings is carried through
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
like any other land use:

\
`draws`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`list`](https://rdrr.io/r/base/list.html)`(``native ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"native"``)``)``,`\
`           `[`pg_land_use_draws`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)`(``"cropland"``, ``10``, seed ``=`` ``1``)``)`\
`cf_d`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(``p``, ``g``, age ``=`` ``2e4``, land_use ``=`` ``draws``, horizon ``=`` ``100``,`\
`                          processes ``=`` ``proc``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.4``)``,`\
`                          steps ``=`` ``100``, dt ``=`` ``1``, spinup ``=`` ``200``, record_every ``=`` ``5``)`

![Figure 6. Topsoil carbon under cropland, settings drawn within their
ranges.](land-use_files/figure-html/draws-figure-1.png)

Figure 6. Topsoil carbon under cropland, settings drawn within their
ranges.

After a century the ten draws have 36 to 54 % less carbon than the
native fork; the preset has 37 % less. Most draws lose more than the
preset because their erosion lies between 0 and 1.54 mm yr⁻¹, where the
preset, a level field, has none.

## Limitations

Meta-analyses of paired sites report the loss of topsoil carbon after
conversion to cropland:

| Source | From | Time | Change (%) |
|:---|:---|:---|:---|
| Beillouin et al. 2023 | forest | – | -25 (95 % CI -34 to -16) |
| Beillouin et al. 2023 | grassland | – | -16 to -19 |
| Wei et al. 2014 | forest | within 10 years | -35 |
| Wei et al. 2014 | forest | later | -45 to -53 |
| Poeplau et al. 2011 | grassland | new equilibrium, 17 years | -36 |
| Poeplau et al. 2011 | forest | new equilibrium, 23 years | -32 |

Published change of topsoil carbon. {.table .table .pedo}

On the four USGS chronosequences the published settings with the
occluded carbon remove 17 to 18 % in 10 years, 25 to 26 % in 20 and 34
to 38 % in 100 (`design/m6-land-use-results.md`): the size of the
Poeplau equilibria, reached later than 23 years. The losses at 10 and 20
years are within the Beillouin interval and those at 100 years at its
upper end or just past it; all are below the losses of Wei et
al. Without the occluded carbon the loss was 2 to 5 % in 10 years and 11
to 19 % in 100. The release rate was chosen on the time to the new
equilibrium, so the pace is not an independent test; the size, set by
the particulate share measured by fractionation, is.

The presets assume a level field: on a slope, erosion removes the
topsoil with its carbon and bases, and `erosion` sets it. Fertiliser is
potassium and nitrate only: no phosphorus, no ammonium, no rotation.
Results should be read as the direction and size of the changes, with
the settings varied over their published ranges. The arguments of the
simulation are in the article of
[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_counterfactual.html).

## References

- Abdalla K, Chivenge P, Ciais P, Chaplot V (2016). No-tillage lessens
  soil CO2 emissions the most under arid and sandy soil conditions:
  results from a meta-analysis. *Biogeosciences* 13, 3619–3633.
  [doi](https://doi.org/10.5194%2Fbg-13-3619-2016)
- Beillouin D, Corbeels M, Demenois J, et al. (2023). A global
  meta-analysis of soil organic carbon in the Anthropocene. *Nature
  Communications* 14.
  [doi](https://doi.org/10.1038%2Fs41467-023-39338-z)
- Betancur-Corredor B, Zaitsev A, Russell DJ (2024). The impact of
  multiple agricultural land uses in sustaining earthworm communities in
  agroecosystems: a global meta-analysis. *Scientific Reports*
  14, 30160. [doi](https://doi.org/10.1038%2Fs41598-024-81676-5)
- Bolinder MA, Janzen HH, Gregorich EG, Angers DA, VandenBygaart AJ
  (2007). An approach for estimating net primary productivity and annual
  carbon inputs to soil for common agricultural crops in Canada.
  *Agriculture, Ecosystems & Environment* 118, 29–42.
  [doi](https://doi.org/10.1016%2Fj.agee.2006.05.013)
- Briones MJI, Schmidt O (2017). Conventional tillage decreases the
  abundance and biomass of earthworms and alters their community
  structure in a global meta-analysis. *Global Change Biology* 23,
  4396–4419. [doi](https://doi.org/10.1111%2Fgcb.13744)
- Cao F, Li W, Jiang Y, Gan X, Zhao C, Ma J (2024). Effects of grazing
  on grassland biomass and biodiversity: a global synthesis. *Field
  Crops Research* 306, 109204.
  [doi](https://doi.org/10.1016%2Fj.fcr.2023.109204)
- Cotrufo MF, Ranalli MG, Haddix ML, Six J, Lugato E (2019). Soil carbon
  storage informed by particulate and mineral-associated organic matter.
  *Nature Geoscience* 12, 989–994.
  [doi](https://doi.org/10.1038%2Fs41561-019-0484-6)
- Farley KA, Jobbágy EG, Jackson RB (2005). Effects of afforestation on
  water yield: a global synthesis with implications for policy. *Global
  Change Biology* 11, 1565–1576.
  [doi](https://doi.org/10.1111%2Fj.1365-2486.2005.01011.x)
- Jacobs A, Poeplau C, Weiser C, Fahrion-Nitschke A, Don A (2020).
  Exports and inputs of organic carbon on agricultural soils in Germany.
  *Nutrient Cycling in Agroecosystems* 118, 249–271.
  [doi](https://doi.org/10.1007%2Fs10705-020-10087-5)
- McKay MD, Beckman RJ, Conover WJ (1979). A comparison of three methods
  for selecting values of input variables in the analysis of output from
  a computer code. *Technometrics* 21, 239–245.
  [doi](https://doi.org/10.2307%2F1268522)
- Montgomery DR (2007). Soil erosion and agricultural sustainability.
  *PNAS* 104, 13268–13272.
  [doi](https://doi.org/10.1073%2Fpnas.0611508104)
- Poeplau C, Don A, Vesterdal L, et al. (2011). Temporal dynamics of
  soil organic carbon after land-use change in the temperate zone.
  *Global Change Biology* 17, 2415–2427.
  [doi](https://doi.org/10.1111%2Fj.1365-2486.2011.02408.x)
- Tan CS, Drury CF, Reynolds WD, Groenevelt PH, Dadfar H (2002). Water
  and nitrate loss through tiles under a clay loam soil in Ontario after
  42 years of consistent fertilization and crop rotation. *Agriculture,
  Ecosystems & Environment* 93, 121–130.
  [doi](https://doi.org/10.1016%2FS0167-8809%2801%2900359-0)
- Wei X, Shao M, Gale W, Li L (2014). Global pattern of soil carbon
  losses due to the conversion of forests to agricultural land.
  *Scientific Reports* 4, 4062.
  [doi](https://doi.org/10.1038%2Fsrep04062)
- Zhang L, Dawes WR, Walker GR (2001). Response of mean annual
  evapotranspiration to vegetation changes at catchment scale. *Water
  Resources Research* 37, 701–708.
  [doi](https://doi.org/10.1029%2F2000WR900325)
- Zhou M, Butterbach-Bahl K (2014). Assessment of nitrate leaching loss
  on a yield-scaled basis from maize and wheat cropping systems. *Plant
  and Soil* 374, 977–991.
  [doi](https://doi.org/10.1007%2Fs11104-013-1876-9)
