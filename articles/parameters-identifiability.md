# Parameters, gradients and identifiability

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``, ``"#56B4E9"``, ``"#8C510A"``, ``"grey30"``)`

Functions covered:
[`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md),
[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md),
[`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md),
[`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md),
[`pg_constrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md),
[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md),
[`pg_time_symmetry()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md).

## All parameters

[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
lists every parameter with its process, the transform used to fit it,
its default and unit.

\
`tab`` ``<-`` `[`pg_param_table`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``tab``, row.names ``=`` ``FALSE``)`

| name | process | transform | default | unit | description |
|:---|:---|:---|---:|:---|:---|
| I_tot | carbon | log | 3.00e-01 | kg C m-2 yr-1 | Total carbon input to the column |
| lambda | carbon | log | 1.50e-01 | m | e-folding depth of the carbon input profile |
| kf | carbon | log | 5.00e-01 | yr-1 | Decay rate of the fast SOC pool |
| ks | carbon | log | 4.00e-03 | yr-1 | Decay rate of the slow SOC pool |
| h | carbon | logit | 1.50e-01 | \- | Fraction of decayed fast carbon transferred to the slow pool |
| D0 | bioturbation | log | 1.00e-04 | m2 yr-1 | Bioturbation diffusivity at the surface |
| zb | bioturbation | log | 1.50e-01 | m | e-folding depth of bioturbation |
| kw | weathering | log | 2.00e-05 | yr-1 | Weathering rate of primary minerals at the surface and at 10 degC |
| Ea | weathering | log | 6.00e+01 | kJ mol-1 | Apparent activation energy of weathering |
| zw | weathering | log | 1.00e+00 | m | e-folding depth of weathering intensity |
| y | weathering | logit | 5.00e-01 | \- | Clay yield: weathered mass fraction that becomes clay |
| kd | illuviation | log | 3.00e-04 | yr-1 | Clay mobilisation rate at the surface and at reference percolation |
| zd | illuviation | log | 2.50e-01 | m | e-folding depth of clay mobilisation |
| phi | illuviation | log | 3.00e+00 | m-1 | Filter coefficient for suspended clay |
| yb | leaching | log | 2.00e+00 | molc kg-1 | Base cations released per kg of weathered primary minerals |
| cb | leaching | log | 1.00e-01 | molc m-3 | Base-cation concentration of percolating water at full base saturation |
| a_clay | leaching | log | 4.00e+01 | cmolc kg-1 | Exchange capacity of clay |
| a_om | leaching | log | 3.00e+02 | cmolc kg-1 | Exchange capacity of organic carbon |
| kb | biocycling | log | 1.00e-02 | yr-1 | Root uptake rate of exchangeable bases at the surface |
| zr | biocycling | log | 3.00e-01 | m | e-folding depth of root uptake |
| ph50 | acidity | log | 5.55e+00 | \- | pH (H2O) at 50 % base saturation |
| ph_slope | acidity | log | 5.00e-01 | \- | Change of pH per unit of log10(BS / (1 - BS)) |
| ph_al | acidity | log | 5.00e+00 | \- | pH at which half of the exchangeable acidity is aluminium |
| kk | kaolinisation | log | 1.00e-06 | yr-1 | Kaolinisation rate of 2:1 clay at the surface, 10 degC and reference percolation |
| a_kaol | kaolinisation | log | 8.00e+00 | cmolc kg-1 | Exchange capacity of kaolinite |
| kgb | gibbsite | log | 2.00e-07 | yr-1 | Desilication rate of kaolinite to gibbsite at the surface, 10 degC and reference percolation |
| a_gib | gibbsite | log | 1.00e+00 | cmolc kg-1 | Exchange capacity of gibbsite |
| yfe | iron_oxides | logit | 3.00e-02 | \- | Iron (as Fe) released per kg of weathered primary minerals, kept as oxides |
| rfe | iron_oxides | log | 1.00e+00 | \- | Weathering rate of the resistant iron minerals (Fp), relative to the bulk primary minerals |
| rfg | iron_oxides | log | 1.00e+01 | \- | Weathering rate of the fast iron minerals (Fg: volcanic glass, olivine, pyroxene), relative to the bulk primary minerals |
| fmo | iron_oxides | logit | 3.50e-01 | \- | Share of the iron oxides that moves with the mobilised clay (relative to the clay’s mobile fraction) |
| t_hm | iron_oxides | log | 1.40e+01 | degC | Temperature at which hematite and goethite are equally likely at reference percolation |
| hm_perc | iron_oxides | identity | 0.00e+00 | \- | Weight of log(percolation / reference) against hematite (drier soils redder) |
| bdep | leaching | identity | 0.00e+00 | molc m-2 yr-1 | Atmospheric deposition of base cations (dust, sea salt) onto the surface layer |
| w_gt | iron_oxides | logit | 8.00e-02 | \- | Reddening power of goethite relative to hematite (per unit Fe2O3), for the Munsell hue |
| tau_hm | iron_oxides | log | 3.00e+05 | yr | Time scale over which the iron oxides ripen to hematite (ferrihydrite and goethite give way to it) |
| c_cal | carbonates | log | 3.00e+00 | molc m-3 | Calcite solubility in the soil water (Ca, at soil CO2): what the percolating water carries |
| ph_cal | carbonates | identity | 8.05e+00 | \- | pH (water) of a calcareous layer |
| f_na | sodium | logit | 2.00e-01 | \- | Share of sodium in the bases released by weathering |
| s_na | sodium | log | 1.00e+02 | \- | Mobility of sodium relative to the other bases in the percolating water |
| ndep | sodium | identity | 0.00e+00 | molc m-2 yr-1 | Atmospheric deposition of sodium (sea salt) onto the surface layer |
| c_na | sodium | log | 1.00e+00 | molc m-3 | Sodium concentration the percolating water carries at most (sodium salts, apart from the calcite limit) |
| ph_na | sodium | identity | 1.00e+01 | \- | pH (water) of a sodic layer (sodium carbonate in the soil solution) |
| e_na | sodium | logit | 3.50e-01 | \- | Exchangeable sodium (share of the CEC) at which the pH is halfway to ph_na |
| z_till | tillage | identity | 0.00e+00 | m | Depth of the ploughed layer, mixed every step (0: no tillage) |
| f_exp | biocycling | identity | 0.00e+00 | \- | Share of the bases taken up by plants that leaves with the harvest instead of returning with the litter |
| fw | leaching | identity | 0.00e+00 | \- | Share of the water taken up by roots that first carries bases down (0: the percolation below the root zone leaches every layer) |
| ph_om | acidity | identity | 0.00e+00 | \- | Shift of ph50 for the organic exchange sites (weak acids counted in the CEC by sum of cations), per unit organic share of the CEC |
| g_na | sodium | identity | 5.00e-01 | \- | Exponent of the fall of sodium mobility with the salt concentration of the water carrying the excess bases (Gapon exchange, the default: 0.5; 0: s_na at any concentration) |
| h_exp | leaching | identity | 0.00e+00 | molc m-2 yr-1 | Base cations (Ca, Mg, K) removed with the harvest, taken from the root zone |
| v_dark | colour | log | 2.36e+00 | \- | Munsell value (moist) of a horizon rich in organic matter |
| v_light | colour | log | 4.42e+00 | \- | Munsell value (moist) of the mineral matrix without organic matter or iron oxides |
| oc_v | colour | log | 1.78e+00 | % | Organic carbon (% of the fine earth) that darkens the value by a factor e towards v_dark |
| fe_v | colour | log | 7.95e+00 | % | Iron oxides (% Fe2O3 of the fine earth) that darken the value by a factor e |
| c_grey | colour | log | 1.00e+00 | \- | Munsell chroma (moist) of a matrix without iron oxides or organic matter (gleyed) |
| c_dark | colour | log | 2.21e+00 | \- | Munsell chroma (moist) of a horizon rich in organic matter |
| c_fe | colour | log | 2.98e+00 | \- | Chroma given by abundant yellow-brown (goethitic) iron oxides |
| fe_c | colour | log | 3.32e-01 | % | Iron oxides (% Fe2O3 of the fine earth) at which their chroma is reached to 1 - 1/e |
| oc_c | colour | log | 1.04e+00 | % | Organic carbon (% of the fine earth) that masks the chroma of the oxides by a factor e |
| a_red | colour | log | 1.01e+00 | \- | Extra chroma of red (hematitic, 10R) oxides relative to yellow-brown ones |
| k_red | redox | log | 1.00e-03 | yr-1 | Reduction rate of iron oxides in a saturated layer with ample fresh carbon, at 10 degC |
| oc_red | redox | log | 1.00e-02 | kg C m-3 yr-1 | Carbon input at which iron reduction is half its maximum |
| k_ox | redox | log | 1.00e+01 | yr-1 | Oxidation rate of ferrous iron in aerated soil |
| d_fe | redox | log | 1.00e-02 | m2 yr-1 | Dispersion of ferrous iron in the soil water |
| r_fe | redox | log | 3.00e+01 | \- | Retardation of ferrous iron relative to the percolating water (water content times sorption) |
| k_lat | redox | log | 1.00e-02 | yr-1 | Export of ferrous iron by flowing groundwater from a saturated layer |
| d_co2 | decalcification | log | 3.00e+01 | m2 yr-1 | Effective diffusivity of CO2 in the soil |
| f_root | decalcification | log | 1.00e+00 | \- | Root respiration relative to the carbon input (distributed like it) |
| k_creep | catena | log | 3.00e-03 | m2 yr-1 | Soil creep coefficient: soil flux per unit gradient |
| z_creep | catena | log | 2.00e-01 | m | e-folding depth of the creep velocity |
| f_lat | catena | logit | 3.00e-01 | \- | Share of the water entering a profile that flows laterally to the one below |
| z_lat | catena | log | 5.00e-01 | m | e-folding depth of the lateral flow |
| f_ag | carbon | logit | 3.50e-01 | \- | Share of the slow carbon occluded in aggregates (particulate carbon; a part of the slow pool, exposed by the plough) |
| k_ag | tillage | log | 1.20e-01 | yr-1 | Release rate of the aggregate-occluded carbon of the ploughed layer to the fast pool |
| zb_zr | biocycling | log | 1.00e+00 | \- | e-folding depth of the uptake of bases by roots relative to zr, the depth of the water uptake |
| e_rate | erosion | identity | 0.00e+00 | m yr-1 | Erosion rate: lowering of the soil surface, the column moving up and parent material entering at the base |
| adep | leaching | identity | 0.00e+00 | molc m-2 yr-1 | Deposition of mobile anions (chloride, sulphate, nitrate of the rain) that leave with the percolating water and carry bases out with them |

## Where the defaults come from

A default is only as good as its source.
[`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)
says, for every parameter, what kind of source its default has, where it
comes from and for which soils it is appropriate:

- **literature**: a published value;
- **measured**: a relation fitted on measured horizons, not on
  simulations (the pH relation, the colour and hue rules);
- **calibrated**: chosen by simulating the USGS chronosequences and
  comparing with their horizons and published orders;
- **fitted at one site**: a setting fitted on one chronosequence, to be
  checked before it is used elsewhere;
- **order of magnitude**: a generic physical value with no specific
  source, to be fitted or set for a site;
- **off**: 0 or neutral, the option is off unless set.

\
`src`` ``<-`` `[`pg_param_sources`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)`(``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`as.data.frame`](https://rdrr.io/r/base/as.data.frame.html)`(`[`table`](https://rdrr.io/r/base/table.html)`(``Basis ``=`` ``src``$``basis``)``)``, col.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Basis"``, ``"Parameters"``)``)`

| Basis              | Parameters |
|:-------------------|-----------:|
| calibrated         |          2 |
| fitted at one site |          2 |
| literature         |          3 |
| measured           |         17 |
| off                |         11 |
| order of magnitude |         42 |

Most defaults are orders of magnitude: they make a plausible soil, and
the rates that matter for a site are fitted (vignettes *Fitting rates to
measured profiles* and *Learning rates from soil-forming factors*).
Several defaults differ from the values the chronosequence scenarios
use, such as the uptake of bases `kb` and the leaching concentration
`cb`; the `source` column says so.

\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``src``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"name"``, ``"process"``, ``"default"``, ``"basis"``, ``"source"``, ``"valid_for"``)``]``,`\
`             row.names ``=`` ``FALSE``, col.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Parameter"``, ``"Process"``, ``"Default"``, ``"Basis"``,`\
`                                              ``"Source"``, ``"Appropriate for"``)``)`

| Parameter | Process | Default | Basis | Source | Appropriate for |
|:---|:---|---:|:---|:---|:---|
| I_tot | carbon | 3.00e-01 | order of magnitude | No source given in the documentation. Not fitted in M4. | Not assessed |
| lambda | carbon | 1.50e-01 | order of magnitude | No source given in the documentation. M4 fits give 0.35-1.03 m per chronosequence (m4-results.md). | Not assessed |
| kf | carbon | 5.00e-01 | order of magnitude | No source given in the documentation. | Not assessed |
| ks | carbon | 4.00e-03 | order of magnitude | No source given in the documentation. M4 fits give 0.0028-0.0061 yr-1 on four USGS chronosequences (m4-results.md). | Not assessed |
| h | carbon | 1.50e-01 | order of magnitude | No source given in the documentation. | Not assessed |
| D0 | bioturbation | 1.00e-04 | order of magnitude | Chosen so a 10 kyr profile forms a textural B (design.md decision log 2026-12-11). M4 fits give 2e-6 to 1.5e-5 m2 yr-1 (m4-results.md). | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| zb | bioturbation | 1.50e-01 | order of magnitude | Chosen with D0 so a 10 kyr profile forms a textural B (design.md decision log 2026-12-11). M4 fits give 0.02-2.5 m, weakly constrained. | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| kw | weathering | 2.00e-05 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11). M4 fits give 5e-6 to 3e-5 yr-1 (m4-results.md). | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| Ea | weathering | 6.00e+01 | order of magnitude | No source given in the documentation. design.md 4.3 states the default only. | Not assessed |
| zw | weathering | 1.00e+00 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| y | weathering | 5.00e-01 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| kd | illuviation | 3.00e-04 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11). M4 fits give 7e-5 to 4e-4 yr-1 (m4-results.md). | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| zd | illuviation | 2.50e-01 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| phi | illuviation | 3.00e+00 | order of magnitude | Filter coefficient as in SoilGen (design.md 4.4); value chosen for the M2 test profile. M4 fits give 3.2-19.5 m-1 (m4-results.md). | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| yb | leaching | 2.00e+00 | order of magnitude | design.md 4.5 gives 2 molc kg-1 for feldspar-rich rock; no reference cited. Kept fixed in the M6 scenarios. | feldspar-rich parent rock |
| cb | leaching | 1.00e-01 | calibrated | Chosen on the published soil orders of the chronosequences (design.md 4.5, decision log 2026-12-14). The M6 scenarios use 0.0562 instead (m6-kb-results.md). | Western US chronosequences of USGS Bulletin 1590 (M6 scenarios use 0.0562) |
| a_clay | leaching | 4.00e+01 | order of magnitude | No source given in the documentation. Kept fixed in the M6 scenarios (m6-bases-results.md). | Not assessed |
| a_om | leaching | 3.00e+02 | order of magnitude | No source given in the documentation. Kept fixed in the M6 scenarios (m6-bases-results.md). | Not assessed |
| kb | biocycling | 1.00e-02 | order of magnitude | Order of base uptake by forests (design.md 4.6). The M6 scenarios use 1e-4, chosen with cb on the chronosequences (m6-kb-results.md). | Forest-like uptake; 1e-4 for the USGS Bulletin 1590 chronosequences |
| zr | biocycling | 3.00e-01 | order of magnitude | No source given in the documentation. Used unchanged in the M6 scenarios (m6-bases-results.md). | Not assessed |
| ph50 | acidity | 5.55e+00 | measured | Fitted on 198 measured non-calcareous horizons, pH against base saturation (design.md 4.7; m6-calibration-results.md). Better site-specific when data allow. | Non-calcareous horizons of four USGS Bulletin 1590 chronosequences |
| ph_slope | acidity | 5.00e-01 | measured | Fitted with ph50 on 198 measured non-calcareous horizons (design.md 4.7; m6-calibration-results.md). | Non-calcareous horizons of four USGS Bulletin 1590 chronosequences |
| ph_al | acidity | 5.00e+00 | order of magnitude | design.md 4.7: Al3+ hydrolyses and leaves the exchange complex above about pH 5.5; no reference or fit given. | any soil |
| kk | kaolinisation | 1.00e-06 | order of magnitude | No source given in the documentation. design.md 4.4.3 states the default only (half of the 2:1 clay kaolinised in about 0.7 Myr). | Not assessed |
| a_kaol | kaolinisation | 8.00e+00 | order of magnitude | No source given in the documentation. | kaolinitic clay |
| kgb | gibbsite | 2.00e-07 | order of magnitude | Set five times slower than kaolinisation (design.md 4.4.4); no reference cited. | Not assessed |
| a_gib | gibbsite | 1.00e+00 | order of magnitude | No source given in the documentation. | Not assessed |
| yfe | iron_oxides | 3.00e-02 | order of magnitude | Iron of a granite, up to about 0.08 for a basalt (design.md 4.4.5); no reference cited. M6 scripts derive it from measured total Fe. | granitic parent material |
| rfe | iron_oxides | 1.00e+00 | order of magnitude | No source given in the documentation. Fitted settings differ: 0.05 granitic and sedimentary, 0.07 mafic (design.md 4.4.5; m6-calibration-results.md). | Not assessed |
| rfg | iron_oxides | 1.00e+01 | order of magnitude | No source given in the documentation. The mafic setting fitted on Cowlitz River and Honcut uses 3 (design.md 4.4.5). | Not assessed |
| fmo | iron_oxides | 3.50e-01 | calibrated | Fitted on simulated against measured dithionite Fe at Merced and Ventura (design.md 4.4.5; decision log 2026-12-12; m6-calibration-results.md). | Granitic and sedimentary parent materials of USGS Bulletin 1590 (Merced, Ventura) |
| t_hm | iron_oxides | 1.40e+01 | measured | Fitted on observed hue against measured dithionite Fe of 362 horizons, with tau_hm and w_gt (design.md 4.4.5; m6-calibration-results.md). | Western US chronosequences of USGS Bulletin 1590 |
| hm_perc | iron_oxides | 0.00e+00 | off | Default 0: the western US chronosequences do not support a dryness effect, their warm sites being also their dry ones (design.md 4.4.5). | any soil (option off) |
| bdep | leaching | 0.00e+00 | off | Default 0. The M6 scenarios take it from the rain (pg_deposition(), 17 NADP/NTN stations) plus calcium dust at Ventura at the dust-trap bound, 0.063 (design.md 4.5, 4.8). | any soil (option off) |
| w_gt | iron_oxides | 8.00e-02 | measured | Fitted with t_hm and tau_hm on observed hue against measured Fe of all chronosequences (design.md 4.4.5; decision log 2026-12-14). | Western US chronosequences of USGS Bulletin 1590 |
| tau_hm | iron_oxides | 3.00e+05 | measured | Fitted on observed hue and measured dithionite Fe of dated horizons, Honcut reddening with age (design.md 4.4.5; m6-calibration-results.md). | Western US chronosequences of USGS Bulletin 1590 |
| c_cal | carbonates | 3.00e+00 | order of magnitude | No source given in the documentation. design.md 4.8 describes it as Ca at soil CO2. | Not assessed |
| ph_cal | carbonates | 8.05e+00 | measured | Mean pH of the 12 Ventura horizons designated ca (design.md 4.8). | Calcareous horizons; measured at Ventura only |
| f_na | sodium | 2.00e-01 | order of magnitude | No source for 0.2; measured total analyses give Merced 0.35, Ventura 0.29, Cowlitz River 0.23 (design.md 4.9). | Not assessed |
| s_na | sodium | 1.00e+02 | fitted at one site | Scanned on the non-sodic horizons of Merced (45-500), refitted with variable precipitation from 300 (design.md 4.9; decision log 2026-12-14). | Merced chronosequence (USGS Bulletin 1590) |
| ndep | sodium | 0.00e+00 | off | Default 0. M6 uses the sodium of the rain (pg_deposition()) and sea salt fitted at Ventura, 0.035 (design.md 4.9). | any soil (option off) |
| c_na | sodium | 1.00e+00 | fitted at one site | Chosen so the Ventura sea salt leaves the calcite in its calcic horizons, refitted from 1.5 (design.md 4.9; decision log 2026-12-14). | Ventura chronosequence (USGS Bulletin 1590) |
| ph_na | sodium | 1.00e+01 | measured | Fitted on 162 measured non-calcareous horizons from base saturation and sodium (design.md 4.7; m6-sodium-ph-results.md); rests mostly on Merced M31. | USGS Bulletin 1590 horizons; mainly Merced and Ventura |
| e_na | sodium | 3.50e-01 | measured | Fitted with ph_na on 162 measured horizons (design.md 4.7; m6-sodium-ph-results.md); rests on Merced M31 and two Ventura horizons. | USGS Bulletin 1590 horizons; mainly Merced and Ventura |
| z_till | tillage | 0.00e+00 | off | Default 0 (no tillage). The cropland preset uses 0.25 m, mouldboard ploughing 20-30 cm (design.md 6.5; pg_land_use_ranges()). | any soil (option off) |
| f_exp | biocycling | 0.00e+00 | off | Default 0; superseded for land use by h_exp, kept for biocycling (design.md 6.5). | any soil (option off) |
| fw | leaching | 0.00e+00 | off | Default 0; tested on the USGS chronosequences and rejected (design.md 4.5; m6-science-fixes-results.md). | any soil (option off) |
| ph_om | acidity | 0.00e+00 | off | Default 0; fitted value had the wrong sign (+0.4) and was rejected (design.md 4.7; m6-science-fixes-results.md). | any soil (option off) |
| g_na | sodium | 5.00e-01 | literature | Gapon exchange: selectivity falls with the square root of the concentration (design.md 4.9; K_G about 0.0147). | any soil |
| h_exp | leaching | 0.00e+00 | off | Default 0. The cropland preset uses 0.19, Ca + Mg + K of maize grain at 10 t ha-1 from Feedipedia (design.md 6.5). | any soil (option off) |
| v_dark | colour | 2.36e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| v_light | colour | 4.42e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| oc_v | colour | 1.78e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| fe_v | colour | 7.95e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| c_grey | colour | 1.00e+00 | order of magnitude | Fixed at 1, the chroma of a gleyed matrix, in the colour fit (design.md 4.10.1); no reference cited. | any soil |
| c_dark | colour | 2.21e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| c_fe | colour | 2.98e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| fe_c | colour | 3.32e-01 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| oc_c | colour | 1.04e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| a_red | colour | 1.01e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| k_red | redox | 1.00e-03 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. | Not assessed |
| oc_red | redox | 1.00e-02 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. | Not assessed |
| k_ox | redox | 1.00e+01 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. | Not assessed |
| d_fe | redox | 1.00e-02 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. | Not assessed |
| r_fe | redox | 3.00e+01 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. | Not assessed |
| k_lat | redox | 1.00e-02 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. | Not assessed |
| d_co2 | decalcification | 3.00e+01 | order of magnitude | Effective CO2 diffusivity of a moist loam (design.md 4.10.3); no reference cited. | moist loam |
| f_root | decalcification | 1.00e+00 | order of magnitude | Root respiration taken equal to the carbon input (design.md 4.10.3); no reference cited. | Not assessed |
| k_creep | catena | 3.00e-03 | order of magnitude | No source given in the documentation. Checked on a synthetic five-profile hillslope only (design.md 4.10.4). | Not assessed |
| z_creep | catena | 2.00e-01 | order of magnitude | No source given in the documentation. Checked on a synthetic five-profile hillslope only (design.md 4.10.4). | Not assessed |
| f_lat | catena | 3.00e-01 | order of magnitude | No source given in the documentation. Checked on a synthetic five-profile hillslope only (design.md 4.10.4). | Not assessed |
| z_lat | catena | 5.00e-01 | order of magnitude | No source given in the documentation. Checked on a synthetic five-profile hillslope only (design.md 4.10.4). | Not assessed |
| f_ag | carbon | 3.50e-01 | literature | Particulate share of forest and grassland topsoil carbon by fractionation (design.md 4.1; Cotrufo et al. 2019; Willard et al. 2024). | Forest and grassland topsoils (native soils before ploughing) |
| k_ag | tillage | 1.20e-01 | literature | Chosen to empty nine tenths in 20 years, the time to new equilibrium after conversion to cropland (design.md 4.1; Poeplau et al. 2011). | Ploughed layer of soils converted to cropland |
| zb_zr | biocycling | 1.00e+00 | off | Default 1: bases taken up at the depth of the water uptake. Deeper uptake fixes the Honcut pH but saturates the 3 Myr Merced topsoil (design.md 4.5, 4.6; dev/sci_roots.R). | any soil (neutral setting); larger where roots are known to take up bases deep |
| e_rate | erosion | 0.00e+00 | off | Default 0 (no erosion). Land-use settings: tilled fields median 1.54 mm yr-1, conservation agriculture 0.082 (R/landuse.R; Montgomery 2007). | any soil (option off) |
| adep | leaching | 0.00e+00 | off | Default 0; tested as a fix of the Honcut pH bias and rejected (design.md 4.5; NEWS.md). | any soil (option off) |

## Two scales

Parameters are stored on their physical scale, but fitted on an
unconstrained one, so that gradient descent and the network of
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
never step out of the valid range:

| Transform | Physical | Unconstrained |
|----|----|----|
| `log` (rates, depths, positive values) | \\(\theta = e^{u}\\) | \\(u = \ln\theta\\) |
| `logit` (fractions) | \\(\theta = 1/(1 + e^{-u})\\) | \\(u = \ln\dfrac{\theta}{1-\theta}\\) |
| `identity` (either sign) | \\(\theta = u\\) | \\(u = \theta\\) |

[`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
and
[`pg_constrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
move between them, and both are differentiable:

\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kf ``=`` ``0.4``, h ``=`` ``0.2``)`\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``p``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``parameter ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"kf"``, ``"h"``)``, physical ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``num``(``p``$``kf``)``, ``num``(``p``$``h``)``)``,`\
`           unconstrained ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``num``(``raw``$``kf``)``, ``num``(``raw``$``h``)``)``,`\
`           back ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``num``(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``$``kf``)``, ``num``(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``$``h``)``)``)`\
`#>   parameter physical unconstrained back`\
`#> 1        kf      0.4    -0.9162907  0.4`\
`#> 2         h      0.2    -1.3862944  0.2`

A step of size 1 on the unconstrained scale multiplies a rate by \\(e
\approx 2.7\\), whatever its order of magnitude: this is why the
optimiser can fit rates from 10⁻⁶ to 1 yr⁻¹ with one learning rate.

## Gradients of anything

Mark unconstrained parameters with `requires_grad_()`, simulate, reduce
to a number, and call `$backward()`. The gradient on the log scale is an
elasticity: the change of the output for a relative change of the rate.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`which`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"I_tot"``, ``"lambda"``, ``"kf"``, ``"ks"``, ``"D0"``, ``"kw"``, ``"kd"``, ``"phi"``)`\
`elasticity`` ``<-`` ``function``(``fun``)`` ``{`\
`  ``raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`  ``for`` ``(``w`` ``in`` ``which``)`` ``raw``[[``w``]``]``$``requires_grad_``(``TRUE``)`\
`  ``out`` ``<-`` ``fun``(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``)``)`\
`  ``out``$``backward``(``)`\
`  ``# a parameter the output does not depend on has no gradient: its elasticity is 0`\
`  ``grad`` ``<-`` ``function``(``x``)`` ``if`` ``(``torch``::`[`is_undefined_tensor`](https://torch.mlverse.org/docs/reference/is_undefined_tensor.html)`(``x``$``grad``)``)`` ``0`` ``else`` ``num``(``x``$``grad``)`\
`  `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``which``, ``function``(``w``)`` ``grad``(``raw``[[``w``]``]``)``)`` ``/`` ``num``(``out``)`\
`}`\
`el`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(``carbon_stock ``=`` ``elasticity``(``pg_stock``)``,`\
`            textural_ratio ``=`` ``elasticity``(``pg_textural_ratio``)``,`\
`            mineral_mass ``=`` ``elasticity``(``pg_mineral_mass``)``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`round`](https://rdrr.io/r/base/Round.html)`(``el``, ``3``)``, caption ``=`` ``"Elasticities d log(output) / d log(parameter) at 20 kyr."``)`

|                | I_tot | lambda |     kf |     ks |     D0 |     kw |     kd |    phi |
|:---------------|------:|-------:|-------:|-------:|-------:|-------:|-------:|-------:|
| carbon_stock   |     1 |      0 | -0.051 | -0.949 |  0.000 |  0.000 |  0.000 |  0.000 |
| textural_ratio |     0 |      0 |  0.000 |  0.000 | -0.254 | -0.092 |  0.792 | -0.527 |
| mineral_mass   |     0 |      0 |  0.000 |  0.000 |  0.000 | -0.096 | -0.009 |  0.026 |

Elasticities d log(output) / d log(parameter) at 20 kyr. {.table
style="width:99%;"}

The carbon stock responds one-for-one to the input and almost minus
one-for-one to the decay of the slow pool; it ignores the depth and
mixing parameters. The textural ratio rises with clay mobilisation and
falls with mixing and with a stronger filter, which stops the clay
higher up, closer to the eluvial horizon.

## What a profile can tell

[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
computes the Jacobian \\(J\\) of the log observations with respect to
the unconstrained parameters (and optionally the log ages), the Fisher
information \\(J^\top J/\sigma^2\\), its eigen-decomposition, the
collinearity index of Brun et al. (2001),

\\\[\gamma = \frac{1}{\sqrt{\lambda\_\mathrm{min}\left(\tilde J^\top
\tilde J\right)}}, \qquad \tilde J\_{\cdot k} = \frac{J\_{\cdot
k}}{\lVert J\_{\cdot k} \rVert},\\\]

and the posterior standard deviations and correlations under a Gaussian
prior. A collinearity index above 10-15 means the parameters cannot all
be told apart.

The columns of \\(J\\) are sensitivity profiles: how the carbon and clay
of each horizon respond to each parameter.

\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0``, ``140``, by ``=`` ``10``)``, bottom ``=`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``10``, ``150``, by ``=`` ``10``)``,`\
`                  soc ``=`` ``1``, clay ``=`` ``1``)`\
`s`` ``<-`` `[`pg_sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``obs``, ``g``, which ``=`` ``which``, age ``=`` ``2e4``, include_age ``=`` ``FALSE``,`\
`                    steps ``=`` ``100``)`\
`J`` ``<-`` ``s``$``jacobian`\
`n`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``obs``)`\
`depth`` ``<-`` ``(``obs``$``top`` ``+`` ``obs``$``bottom``)`` ``/`` ``2`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1.5``, ``1``)``, las ``=`` ``1``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``J``[``1``:``n``, ``]``, ``depth``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``150``, ``0``)``,`\
`        xlab ``=`` ``"d log carbon / d log parameter"``, ylab ``=`` ``"Depth (cm)"``, main ``=`` ``"Carbon"``,`\
`        font.main ``=`` ``1``, cex.main ``=`` ``0.95``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``v ``=`` ``0``, col ``=`` ``"grey80"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topright"``, ``which``, col ``=`` ``pal``, lwd ``=`` ``2``, bty ``=`` ``"n"``, cex ``=`` ``0.8``, ncol ``=`` ``2``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``J``[``n`` ``+`` ``1``:``n``, ``]``, ``depth``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``150``, ``0``)``,`\
`        xlab ``=`` ``"d log clay / d log parameter"``, ylab ``=`` ``""``, main ``=`` ``"Clay"``, font.main ``=`` ``1``,`\
`        cex.main ``=`` ``0.95``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``v ``=`` ``0``, col ``=`` ``"grey80"``)`

![Figure 1. Sensitivity of log carbon (left) and log clay (right) of
each 10-cm horizon to the log of each parameter, at 20
kyr.](parameters-identifiability_files/figure-html/jacobian-1.png)

Figure 1. Sensitivity of log carbon (left) and log clay (right) of each
10-cm horizon to the log of each parameter, at 20 kyr.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

`kf` has no curve: the fast pool turns over in two years and holds a few
per cent of the carbon, so a profile says nothing about it. `I_tot` and
`ks` have curves of the same shape and opposite sign: a profile
constrains their ratio, not each.

## Rate and time cannot be told apart

Every time-dimensional parameter (carbon input `I_tot`, decay `kf` and
`ks`, bioturbation `D0`, weathering `kw`, mobilisation `kd`) enters the
model only as a product with time. Scaling all of them by \\(c\\) and
the age by \\(1/c\\) leaves every profile unchanged, exactly, also in
the discrete scheme, because each step depends on \\(k\\,\Delta t\\)
only:

\\\[\left(\ln I\_\mathrm{tot}, \ln k_f, \ln k_s, \ln D_0, \ln k_w, \ln
k_d,\\ \ln t\right) \\ \to\\ \left(\ln I\_\mathrm{tot}, \ln k_f, \ln
k_s, \ln D_0, \ln k_w, \ln k_d,\\ \ln t\right) + \epsilon\\,(1, 1, 1, 1,
1, 1, -1).\\\]

\
`rates`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"I_tot"``, ``"kf"``, ``"ks"``, ``"D0"``, ``"kw"``, ``"kd"``)`\
`p1`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`p2`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`for`` ``(``r`` ``in`` ``rates``)`` ``p2``[[``r``]``]`` ``<-`` ``p2``[[``r``]``]`` ``*`` ``3`\
`s1`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p1``, ``g``, years ``=`` ``3e4``, steps ``=`` ``100``)`\
`s2`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p2``, ``g``, years ``=`` ``1e4``, steps ``=`` ``100``)`\
`h1`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``s1``, spc ``=`` ``FALSE``)`\
`h2`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``s2``, spc ``=`` ``FALSE``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``max_difference_soc ``=`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``h1``$``soc`` ``-`` ``h2``$``soc``)``)``, max_difference_clay ``=`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``h1``$``clay`` ``-`` ``h2``$``clay``)``)``)`\
`#>  max_difference_soc max_difference_clay `\
`#>        7.105427e-15        1.534772e-12`

The fast profile at 10 kyr is the slow profile at 30 kyr, to rounding.
In parameter space this is a null direction of the Fisher information,
which
[`pg_time_symmetry()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md)
returns as a unit vector. With the ages unknown, the eigenvector of the
smallest eigenvalue is that direction:

\
`obs3`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``1``:``3``, ``function``(``k``)`` `[`transform`](https://rdrr.io/r/base/transform.html)`(``obs``, profile ``=`` ``k``)``)``)`\
`s_u`` ``<-`` `[`pg_sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3``)``, ``obs3``, ``g``, which ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``rates``, ``"lambda"``, ``"zb"``, ``"phi"``)``,`\
`                      age ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``3e3``, ``3e4``, ``3e5``)``, include_age ``=`` ``TRUE``, steps ``=`` ``100``)`\
`v`` ``<-`` ``s_u``$``eigen``$``vectors``[``, `[`ncol`](https://rdrr.io/r/base/nrow.html)`(``s_u``$``eigen``$``vectors``)``]`\
`sym`` ``<-`` `[`pg_time_symmetry`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md)`(`[`colnames`](https://rdrr.io/r/base/colnames.html)`(``s_u``$``jacobian``)``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`rbind`](https://rdrr.io/r/base/cbind.html)`(``null_eigenvector ``=`` ``v`` ``*`` `[`sign`](https://rdrr.io/r/base/sign.html)`(`[`sum`](https://rdrr.io/r/base/sum.html)`(``v`` ``*`` ``sym``)``)``, time_symmetry ``=`` ``sym``)``, ``3``)`\
`#>                  I_tot    kf    ks    D0    kw    kd lambda zb phi log_age[1]`\
`#> null_eigenvector 0.333 0.333 0.333 0.333 0.333 0.333      0  0   0     -0.333`\
`#> time_symmetry    0.333 0.333 0.333 0.333 0.333 0.333      0  0   0     -0.333`\
`#>                  log_age[2] log_age[3]`\
`#> null_eigenvector     -0.333     -0.333`\
`#> time_symmetry        -0.333     -0.333`\
[`c`](https://rdrr.io/r/base/c.html)`(``cosine ``=`` `[`abs`](https://rdrr.io/r/base/MathFun.html)`(`[`sum`](https://rdrr.io/r/base/sum.html)`(``v`` ``*`` ``sym``)``)``, smallest_eigenvalue ``=`` `[`min`](https://rdrr.io/r/base/Extremes.html)`(``s_u``$``eigen``$``values``)``)`\
`#>              cosine smallest_eigenvalue `\
`#>        1.000000e+00       -1.799753e-12`

From profiles alone the absolute time scale is not identifiable. One
anchor fixes it: a known age (chronosequences, dated surfaces), one
known rate (carbon input from net primary production), or a clock in the
profile (radiocarbon, cosmogenic nuclides). With the three ages known,
the null direction disappears:

\
`s_k`` ``<-`` `[`pg_sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3``)``, ``obs3``, ``g``, which ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``rates``, ``"lambda"``, ``"zb"``, ``"phi"``)``,`\
`                      age ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``3e3``, ``3e4``, ``3e5``)``, include_age ``=`` ``FALSE``, steps ``=`` ``100``, prior_sd ``=`` ``2``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``case ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ages unknown"``, ``"ages known"``)``,`\
`           smallest_eigenvalue ``=`` `[`signif`](https://rdrr.io/r/base/Round.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(`[`min`](https://rdrr.io/r/base/Extremes.html)`(``s_u``$``eigen``$``values``)``, `[`min`](https://rdrr.io/r/base/Extremes.html)`(``s_k``$``eigen``$``values``)``)``, ``3``)``,`\
`           collinearity ``=`` `[`signif`](https://rdrr.io/r/base/Round.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``s_u``$``collinearity``, ``s_k``$``collinearity``)``, ``3``)``)`\
`#>           case smallest_eigenvalue collinearity`\
`#> 1 ages unknown           -1.80e-12     6.03e+07`\
`#> 2   ages known            6.71e-03     8.96e+01`

Posterior standard deviations with the ages known, relative to the prior
(1: the profiles say nothing):

\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(`[`round`](https://rdrr.io/r/base/Round.html)`(``s_k``$``posterior_sd`` ``/`` ``2``, ``2``)``)``)`

| I_tot |   kf |   ks |   D0 |   kw |   kd | lambda |   zb |  phi |
|------:|-----:|-----:|-----:|-----:|-----:|-------:|-----:|-----:|
|  0.15 | 0.98 | 0.14 | 0.09 | 0.04 | 0.08 |      0 | 0.03 | 0.06 |

`kf` stays at its prior, as the sensitivity profiles predicted; the
other rates are informed once the three ages are known. This is why the
package calibrates on chronosequences
([`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md))
and learns shared rates across many sites
([`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)).

## References

Brun, R., Reichert, P., Künsch, H. R. (2001). Practical identifiability
analysis of large environmental simulation models. Water Resources
Research 37, 1015-1030.
