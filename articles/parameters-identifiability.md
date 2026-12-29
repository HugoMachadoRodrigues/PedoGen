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
| f_lit | carbon | logit | 0.00e+00 | \- | Share of the carbon input that enters the surface layer as aboveground litter (the rest follows the roots, e-folding depth lambda); 0: none |
| kz | carbon | log | 0.00e+00 | m-1 | Decrease of the decay rates with depth: kf and ks times exp(-kz z); 0: none |
| b_clay | carbon | log | 0.00e+00 | \- | Mineral protection: the slow decay rate ks times (clay / 200 kg m-3)^-b_clay in each layer; 0: none |
| q_cap | capillary | log | 1.00e+00 | m yr-1 | Capillary rise from a water table at the surface; it falls as exp(-wt / z_cap) with the depth of the water table |
| z_cap | capillary | log | 5.00e-01 | m | e-folding depth of the capillary rise with the depth of the water table |
| c_gw | capillary | log | 2.00e+01 | molc m-3 | Cations carried by the groundwater that rises (salts left where it is taken up or evaporates) |
| f_gw | capillary | logit | 5.00e-01 | \- | Share of sodium in the cations of the groundwater |
| f_doc | carbon | log | 0.00e+00 | \- | Share of the decay of the fast pool leached as dissolved organic carbon and sorbed deeper, in the deep pool Cd; at most 1 - h; 0: no deep pool |
| lambda_doc | carbon | log | 3.00e-01 | m | Distance over which the dissolved organic carbon is sorbed as it moves down: the share left falls as exp(-distance / lambda_doc) |
| k_doc | carbon | log | 1.00e-03 | yr-1 | Decay rate of the deep pool Cd of sorbed dissolved carbon (mean residence 1000 yr) |
| c_inh | carbon | log | 0.00e+00 | kg C m-3 | Organic carbon inherited from the parent material (sediment): in every layer at the start and in the parent material that enters the column, state Ci; 0: none |
| k_inh | carbon | log | 1.00e-04 | yr-1 | Decay rate of the inherited carbon Ci (mean residence 10 000 yr) |
| f14_inh | carbon | logit | 5.00e-01 | \- | Fraction modern of the inherited carbon when the sediment was deposited (0.5: a radiocarbon age of 5700 yr) |
| f_min | carbon | logit | 0.00e+00 | \- | Share of the carbon decomposed in the slow and deep pools that is sorbed on the clay as mineral-associated carbon, state Cm; 0: no mineral pool |
| q_min | carbon | log | 5.00e-02 | kg C kg-1 | Capacity of the clay for mineral-associated carbon: the share of the supply that meets occupied sites displaces what is held or, with x_min, is turned away |
| k_min | carbon | log | 1.00e-05 | yr-1 | Decay rate of the mineral-associated carbon Cm (mean residence 100 000 yr) |
| x_min | carbon | logit | 0.00e+00 | \- | Share of the carbon meeting occupied sites of the clay that is turned away instead of displacing what is held (sorption hysteresis): the same stocks, older held carbon; 0: full exchange; 1: what is held leaves only by its decay |
| n_min | carbon | log | 0.00e+00 | \- | Power of the carbon input on the capacity of the clay, q_min (I_tot / I_ref)^n_min; 1: the held carbon is in proportion to the input; 0: one capacity whatever the input |
| I_ref | carbon | log | 3.00e-01 | kg C m-2 yr-1 | Carbon input at which the capacity of the clay is q_min (with n_min) |
| fi_par | fine_clay | logit | 3.50e-01 | \- | Share of fine clay (below 0.2 micrometres) in the clay of the parent material |
| fi_new | fine_clay | logit | 3.50e-01 | \- | Share of fine clay in the clay formed by weathering |
| r_kd | fine_clay | logit | 2.50e-01 | \- | Mobility of the coarse clay relative to that of the fine clay (kd) |
| p_slow | slow_minerals | log | 6.50e+02 | kg m-3 | Slow primary minerals of the parent material (feldspars and the like that outlast the bulk ones), state Ps, in every layer at the start |
| kw_slow | slow_minerals | log | 1.00e-06 | yr-1 | Weathering rate of the slow primary minerals at the surface and at 10 degC |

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
| literature         |         13 |
| measured           |         20 |
| off                |         19 |
| order of magnitude |         45 |

Most defaults are orders of magnitude: they make a plausible soil, and
the rates that matter for a site are fitted (vignettes *Fitting rates to
measured profiles* and *Learning rates from soil-forming factors*).
Several defaults differ from the values the chronosequence scenarios
use, such as the uptake of bases `kb` and the leaching concentration
`cb`; the `source` column says so. The orders of magnitude were checked
against the literature: most lie within a published range, which
`source` gives; `ks` and `yb` lie outside (the turnover of stable carbon
is a factor 1.5 slower than in ICBM and Century, and the bases of the
parent material lower than in an average granite); the rates per unit of
soil volume (weathering, illuviation, biocycling) have no published
equivalent.

\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``src``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"name"``, ``"process"``, ``"default"``, ``"basis"``, ``"source"``, ``"valid_for"``)``]``,`\
`             row.names ``=`` ``FALSE``, col.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Parameter"``, ``"Process"``, ``"Default"``, ``"Basis"``,`\
`                                              ``"Source"``, ``"Appropriate for"``)``)`

| Parameter | Process | Default | Basis | Source | Appropriate for |
|:---|:---|---:|:---|:---|:---|
| I_tot | carbon | 3.00e-01 | order of magnitude | Published: 0.06-0.30 arable inputs, Ultuna; 0.16-0.17 Rothamsted arable; the default is within it. Andren and Katterer 1997 ICBM, Ecol. Appl. 7:1226-1236, parameters as in SoilR ICBMModel <https://search.r-project.org/CRAN/refmans/SoilR/html/ICBMModel.html>; Coleman et al. 2024 RothC description, Rothamsted URL. ICBM inputs 0.057 to 0.19+0.095 kg C m-2 yr-1; RothC 1.6-1.7 t C ha-1 yr-1. Default at the top of arable values; forest inputs not checked | Not assessed |
| lambda | carbon | 1.50e-01 | order of magnitude | Published: 0.11-0.41 m e-folding depth of roots by biome; global 0.29 m; the default is within it. Jackson et al. 1996 Oecologia 108:389-411, doi 10.1007/BF00333714. e-folding depth = -1/ln beta cm: tundra 0.913 gives 11 cm, temperate coniferous 0.976 gives 41 cm. Roots only; litter input is shallower | Not assessed |
| kf | carbon | 5.00e-01 | order of magnitude | Published: 0.8 young pool ICBM; 0.3 RPM and 10 DPM RothC; 4.9-7.3 Century litter and active; the default is within it. Andren and Katterer 1997 ICBM, Ecol. Appl. 7:1226-1236, parameters as in SoilR ICBMModel <https://search.r-project.org/CRAN/refmans/SoilR/html/ICBMModel.html>; RothC: Coleman et al. 2024 Rothamsted URL. Same two-pool structure as ICBM, whose k1 is 0.8 yr-1 times r 1-1.32. RothC rates are maximal, before modifiers | Not assessed |
| ks | carbon | 4.00e-03 | order of magnitude | Published: 0.006 ICBM old pool; 0.0068 Century passive; 0.02 RothC HUM; the default is outside it. Andren and Katterer 1997 ICBM, Ecol. Appl. 7:1226-1236, parameters as in SoilR ICBMModel <https://search.r-project.org/CRAN/refmans/SoilR/html/ICBMModel.html>; Parton et al. 1987 SSSAJ 51:1173, doi 10.2136/sssaj1987.0361. Default below the published old-pool rates by a factor 1.5; those are reference-condition rates, PedoGen folds climate in. M4 fits 0.0028-0.0061 | Not assessed |
| h | carbon | 1.50e-01 | literature | Published: 0.125 straw to 0.25-0.34 manure ICBM; 0.15-0.24 to BIO+HUM in RothC; the default is within it. Andren and Katterer 1997 ICBM, Ecol. Appl. 7:1226-1236, parameters as in SoilR ICBMModel <https://search.r-project.org/CRAN/refmans/SoilR/html/ICBMModel.html>; RothC Coleman et al. 2024. RothC share to BIO+HUM is 1/1+x, x = 1.67 1.85+1.60 exp -0.0786 clay: 0.15 at 0 % clay, 0.24 at 50 %. ICBM h is the same quantity | Not assessed |
| D0 | bioturbation | 1.00e-04 | literature | Chosen so a 10 kyr profile forms a textural B (design.md decision log 2026-12-11). M4 fits give 2e-6 to 1.5e-5 m2 yr-1 (m4-results.md). Published: 0.39-2.12 cm2 yr-1 = 0.4e-4 to 2.1e-4 m2 yr-1; the default is within it. Astete et al. 2015 Soil Science 180:2-9, doi 10.1097/SS.0000000000000109. Mean biodiffusion coefficients for earthworms, ants and termites; 1 cm2 yr-1 = 1e-4 m2 yr-1 | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| zb | bioturbation | 1.50e-01 | order of magnitude | Chosen with D0 so a 10 kyr profile forms a textural B (design.md decision log 2026-12-11). M4 fits give 0.02-2.5 m, weakly constrained. No published value of the same quantity found in the literature review of 2026-12-16. None found. Same exponential form used by VSOIL after Jagercikova et al. 2014; their fitted depths were not accessible | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| kw | weathering | 2.00e-05 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11). M4 fits give 5e-6 to 3e-5 yr-1 (m4-results.md). No published value of the same quantity found in the literature review of 2026-12-16. Palandri and Kharaka 2004 USGS OFR 2004-1068, <https://pubs.usgs.gov/of/2004/1068/>. Published rates are per unit mineral surface area; conversion needs specific surface area, so not done | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| Ea | weathering | 6.00e+01 | literature | Published: 51-62.5 kJ mol-1 for watershed weathering; 38-80 for single silicates; the default is within it. White and Blum 1995 GCA, doi <https://doi.org/10.1016/0016-7037%2895%2900078-E>; White et al. 1999 GCA, doi <https://doi.org/10.1016/S0016-7037%2899%2900250-1>; Palandri and Kharaka 2004 USGS OFR 2004-. Si and Na fluxes 59.4 and 62.5; columns 56 and 61, watersheds Si 51. Neutral Ea albite 69.8, K-feldspar 38, forsterite 79. Kaolinisation shares Ea: no source | Not assessed |
| zw | weathering | 1.00e+00 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. No published value of the same quantity found in the literature review of 2026-12-16. None found. No published e-folding depth of bulk weathering intensity found | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| y | weathering | 5.00e-01 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. No published value of the same quantity found in the literature review of 2026-12-16. None found. No published clay yield of weathered primary minerals found | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| kd | illuviation | 3.00e-04 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11). M4 fits give 7e-5 to 4e-4 yr-1 (m4-results.md). No published value of the same quantity found in the literature review of 2026-12-16. None found. SoilGen uses event-based splash detachment, not an annual first-order rate | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| zd | illuviation | 2.50e-01 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. No published value of the same quantity found in the literature review of 2026-12-16. None found. No comparable depth found | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| phi | illuviation | 3.00e+00 | order of magnitude | Filter coefficient as in SoilGen (design.md 4.4); value chosen for the M2 test profile. M4 fits give 3.2-19.5 m-1 (m4-results.md). Published: 2 m-1 reference filter coefficient at 0.1 m h-1 pore water velocity; not the same quantity, so not comparable. Opolot, Yu and Finke 2015 Quat. Int., doi 10.1016/j.quaint.2014.02.017, citing Foth and Ellis 1996 and Jarvis et al. 1999. SoilGen value from Jarvis et al. 1999; it varies with velocity, so it is not directly the annual PedoGen value. M4 fits 3.2-19.5 | Holocene loamy soil at 15 degC and 0.3 m yr-1 percolation (textural B test profile) |
| yb | leaching | 2.00e+00 | order of magnitude | design.md 4.5 gives 2 molc kg-1 for feldspar-rich rock; no reference cited. Kept fixed in the M6 scenarios. Published: 3.1 molc kg-1 average granite; about 7-11 basalt; the default is outside it. Blatt and Tracy 1996 average granite, 2485 analyses, as in <https://en.wikipedia.org/wiki/Granite>; basalt Philpotts and Ague 2009 via <https://en.wikipedia.org/wiki/Basalt>. Ca, Mg, Na, K oxides of whole rock converted to molc kg-1. Default is below granite; holds only if part of the bases stays in unweathered K-feldspar or mica | feldspar-rich parent rock |
| cb | leaching | 1.00e-01 | calibrated | Chosen on the published soil orders of the chronosequences (design.md 4.5, decision log 2026-12-14). The M6 scenarios use 0.0562 instead (m6-kb-results.md). | Western US chronosequences of USGS Bulletin 1590 (M6 scenarios use 0.0562) |
| a_clay | leaching | 4.00e+01 | order of magnitude | Published: 19.6 per kg clay by regression; 24-40 semiactive and 40-60 active clay; 1-15 kaolinite, 80-150 smectite; the default is within it. Opolot, Yu and Finke 2015 Quat. Int., doi 10.1016/j.quaint.2014.02.017, citing F; Soil Survey Staff 2014 Keys to Soil Taxonomy 12th ed., <https://www.css.cornell.edu/courses/260/2014_Keys_to_Soil_Taxonomy.pdf>. Foth and Ellis: CEC mmolc kg-1 = 32 + 36.7 OC % + 1.96 clay %. Taxonomy ratios CEC7 per % clay x 100. Default is the semiactive to active boundary | Not assessed |
| a_om | leaching | 3.00e+02 | literature | Published: 367 per kg OC by regression; 172-860 per kg OC from 100-500 per kg humus; the default is within it. Opolot, Yu and Finke 2015 Quat. Int., doi 10.1016/j.quaint.2014.02.017, citing F; Brady and Weil 2002 Table 8.1 as given by CTAHR Maui Soil, <https://www3.ctahr.hawaii.edu/MauiSoil/a_factor_mineralogy.aspx>. Foth and Ellis 36.7 mmolc kg-1 per % OC = 367 cmolc per kg C. Humus 100-500 per kg OM times 1.72 OM per OC | Not assessed |
| kb | biocycling | 1.00e-02 | order of magnitude | Order of base uptake by forests (design.md 4.6). The M6 scenarios use 1e-4, chosen with cb on the chronosequences (m6-kb-results.md). No published value of the same quantity found in the literature review of 2026-12-16. None read. Forest uptake fluxes are in kg ha-1 yr-1; converting needs the exchangeable stock. A primary uptake table could not be accessed | Forest-like uptake; 1e-4 for the USGS Bulletin 1590 chronosequences |
| zr | biocycling | 3.00e-01 | literature | Published: 0.29 m global mean root e-folding depth; 0.11-0.41 m by biome; the default is within it. Jackson et al. 1996 Oecologia 108:389-411, doi 10.1007/BF00333714. Global beta 0.966 gives -1/ln 0.966 = 29 cm. Root biomass profile used as proxy for water uptake depth | Not assessed |
| ph50 | acidity | 5.55e+00 | measured | Fitted on 198 measured non-calcareous horizons, pH against base saturation (design.md 4.7; m6-calibration-results.md). Better site-specific when data allow. | Non-calcareous horizons of four USGS Bulletin 1590 chronosequences |
| ph_slope | acidity | 5.00e-01 | measured | Fitted with ph50 on 198 measured non-calcareous horizons (design.md 4.7; m6-calibration-results.md). | Non-calcareous horizons of four USGS Bulletin 1590 chronosequences |
| ph_al | acidity | 5.00e+00 | order of magnitude | design.md 4.7: Al3+ hydrolyses and leaves the exchange complex above about pH 5.5; no reference or fit given. Published: exchangeable and soluble Al small above pH 5.2-5.5 water; the default is within it. HU Berlin tropical soils pages citing Brady and Weil 2002 and Marschner 1995, <https://www.bodenkunde-projekte.hu-berlin.de/tropics/pcboku10.agrar.hu-berlin.de/cocoon/tropen/al_tox.html>. Threshold where Al becomes negligible, not the 50 % point; with the 0.25 width the default gives 12 % Al at pH 5.5 | any soil |
| kk | kaolinisation | 1.00e-06 | order of magnitude | No published value of the same quantity found in the literature review of 2026-12-16. None found. Literature gives smectite or feldspar to kaolinite reaction rates per mineral surface area, not a first-order rate of soil 2:1 clay | Not assessed |
| a_kaol | kaolinisation | 8.00e+00 | literature | Published: 1-15; the default is within it. Brady and Weil 2002 Table 8.1 as given by CTAHR Maui Soil, <https://www3.ctahr.hawaii.edu/MauiSoil/a_factor_mineralogy.aspx>. Kaolinite CEC range in cmolc kg-1, Brady and Weil 2002 | kaolinitic clay |
| kgb | gibbsite | 2.00e-07 | order of magnitude | Set five times slower than kaolinisation (design.md 4.4.4); no reference cited. No published value of the same quantity found in the literature review of 2026-12-16. None found. No first-order rate of kaolinite to gibbsite in soils found | Not assessed |
| a_gib | gibbsite | 1.00e+00 | literature | Published: 0-5 net negative charge, or anion exchange up to 10; the default is within it. Brady and Weil 2002 Table 8.1 as given by CTAHR Maui Soil, <https://www3.ctahr.hawaii.edu/MauiSoil/a_factor_mineralogy.aspx>. Gibbsite listed as +10 to -5 cmolc kg-1, positive values meaning anion exchange. pH dependent | Not assessed |
| yfe | iron_oxides | 3.00e-02 | order of magnitude | Iron of a granite, up to about 0.08 for a basalt (design.md 4.4.5); no reference cited. M6 scripts derive it from measured total Fe. Published: 0.022 average granite; 0.04-0.11 basalt; the default is within it. Blatt and Tracy 1996 average granite, 2485 analyses, as in <https://en.wikipedia.org/wiki/Granite>; basalt Philpotts and Ague 2009 via <https://en.wikipedia.org/wiki/Basalt>. Fe from Fe2O3 1.22 % and FeO 1.68 % of granite; basalt FeO 5-14 %. Total rock Fe as an upper bound of the labile iron | granitic parent material |
| rfe | iron_oxides | 1.00e+00 | order of magnitude | Published: Neutral log k mol m-2 s-1 for silicates only; no magnetite or ilmenite rate read; not the same quantity, so not comparable. Palandri and Kharaka 2004 USGS OFR 2004-1068, <https://pubs.usgs.gov/of/2004/1068/>. Magnetite and ilmenite are commonly called resistant; their rates were not in the version read. Fitted settings 0.05-0.07 suggest the default is high | Not assessed |
| rfg | iron_oxides | 1.00e+01 | order of magnitude | Published: 0.7-83 times albite: forsterite 83, diopside 28, augite 3.9, enstatite 0.7; the default is within it. Palandri and Kharaka 2004 USGS OFR 2004-1068, <https://pubs.usgs.gov/of/2004/1068/>. Ratio of neutral rate constants per unit area at 25 degC to albite log k -12.56; K-feldspar -12.41. Ignores surface area and glass | Not assessed |
| fmo | iron_oxides | 3.50e-01 | calibrated | Fitted on simulated against measured dithionite Fe at Merced and Ventura (design.md 4.4.5; decision log 2026-12-12; m6-calibration-results.md). | Granitic and sedimentary parent materials of USGS Bulletin 1590 (Merced, Ventura) |
| t_hm | iron_oxides | 1.40e+01 | measured | Fitted on observed hue against measured dithionite Fe of 362 horizons, with tau_hm and w_gt (design.md 4.4.5; m6-calibration-results.md). | Western US chronosequences of USGS Bulletin 1590 |
| hm_perc | iron_oxides | 0.00e+00 | off | Default 0: the western US chronosequences do not support a dryness effect, their warm sites being also their dry ones (design.md 4.4.5). | any soil (option off) |
| bdep | leaching | 0.00e+00 | off | Default 0. The M6 scenarios take it from the rain (pg_deposition(), 17 NADP/NTN stations) plus calcium dust at Ventura at the dust-trap bound, 0.063 (design.md 4.5, 4.8). | any soil (option off) |
| w_gt | iron_oxides | 8.00e-02 | measured | Fitted with t_hm and tau_hm on observed hue against measured Fe of all chronosequences (design.md 4.4.5; decision log 2026-12-14). | Western US chronosequences of USGS Bulletin 1590 |
| tau_hm | iron_oxides | 3.00e+05 | measured | Fitted on observed hue and measured dithionite Fe of dated horizons, Honcut reddening with age (design.md 4.4.5; m6-calibration-results.md). | Western US chronosequences of USGS Bulletin 1590 |
| c_cal | carbonates | 3.00e+00 | order of magnitude | Published: about 1.5-6.7 molc m-3 for 0.1-10 % CO2 at 25 degC; 3.1 at 1 %; the default is within it. aqion calcite dissolution example, <https://aqion.de/sd/166>. 0.53 mM Ca at atmospheric CO2, 25 degC, open system, scaled by the cube root of pCO2 as in design 4.10.3, times 2 for molc. Scaling is mine | Not assessed |
| ph_cal | carbonates | 8.05e+00 | measured | Mean pH of the 12 Ventura horizons designated ca (design.md 4.8). | Calcareous horizons; measured at Ventura only |
| f_na | sodium | 2.00e-01 | order of magnitude | No source for 0.2; measured total analyses give Merced 0.35, Ventura 0.29, Cowlitz River 0.23 (design.md 4.9). Published: 0.39 average granite; about 0.06-0.21 basalt; the default is within it. Blatt and Tracy 1996 average granite, 2485 analyses, as in <https://en.wikipedia.org/wiki/Granite>; basalt Philpotts and Ague 2009 via <https://en.wikipedia.org/wiki/Basalt>. Na2O over the molc of Ca, Mg, Na, K oxides; basalt from CaO 10 %, MgO 5-12 %, alkalis 2-5 % taken as Na2O | Not assessed |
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
| c_grey | colour | 1.00e+00 | literature | Fixed at 1, the chroma of a gleyed matrix, in the colour fit (design.md 4.10.1); no reference cited. Published: chroma 1 or less with value 4 or more, or 2 or less with redox concentrations; the default is within it. Soil Survey Staff 2014 Keys to Soil Taxonomy 12th ed., <https://www.css.cornell.edu/courses/260/2014_Keys_to_Soil_Taxonomy.pdf>. Colour criteria of aquic conditions and reduced matrices | any soil |
| c_dark | colour | 2.21e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| c_fe | colour | 2.98e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| fe_c | colour | 3.32e-01 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| oc_c | colour | 1.04e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| a_red | colour | 1.01e+00 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| k_red | redox | 1.00e-03 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. No published first-order reduction rate of soil iron oxides in comparable form found | Not assessed |
| oc_red | redox | 1.00e-02 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. No comparable half-saturation constant found | Not assessed |
| k_ox | redox | 1.00e+01 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. Published: about 1e5 yr-1 at pH 8; falls 100-fold per pH unit, so about 10 near pH 6; not the same quantity, so not comparable. Pham and Waite 2008 GCA 72:3616, doi 10.1016/j.gca.2008.05.032. Fe2+ half-life of about 3 min at pH 8, rate in OH- squared. Default matches acid soils only; extrapolation by pH is mine | Not assessed |
| d_fe | redox | 1.00e-02 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. Fe2+ diffusion coefficient in water not verified in a source read | Not assessed |
| r_fe | redox | 3.00e+01 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. No published Fe2+ retardation factor for soils found | Not assessed |
| k_lat | redox | 1.00e-02 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. No comparable groundwater export rate found | Not assessed |
| d_co2 | decalcification | 3.00e+01 | order of magnitude | Effective CO2 diffusivity of a moist loam (design.md 4.10.3); no reference cited. Published: 505 m2 yr-1 in free air at 25 degC; soil value is a fraction of it; not the same quantity, so not comparable. Incropera, Fundamentals of Heat and Mass Transfer 6th ed., as in <https://en.wikipedia.org/wiki/Mass_diffusivity>. CO2 in air 0.160 cm2 s-1. Default is 6 % of it, plausible for a moist loam, but no soil Ds/D0 range was verified | moist loam |
| f_root | decalcification | 1.00e+00 | literature | Root respiration taken equal to the carbon input (design.md 4.10.3); no reference cited. Published: 0.85 forest and 1.5 non-forest; 0.1-9 over all studies; the default is within it. Hanson et al. 2000 Biogeochemistry 48:115-146, doi 10.1023/A:1006244819642. Root share of soil respiration 45.8 % forest, 60.4 % non-forest, 10-90 % range; ratio root over heterotrophic, the latter equal to input at steady state | Not assessed |
| k_creep | catena | 3.00e-03 | literature | Published: 0.001-0.01 from scarps; about 0.005 Oregon and N California; 0.017 frost summits; the default is within it. Whipple 2004 MIT OCW 12.163 notes VIII, <https://ocw.mit.edu/courses/12-163-surface-processes-and-landscape-evolution-fall-2004/>. Linear hillslope diffusivity, flux per unit gradient; Heimsath et al. used 50 cm2 yr-1. Roering et al. 1999 used 0.003 in simulations | Not assessed |
| z_creep | catena | 2.00e-01 | order of magnitude | No published value of the same quantity found in the literature review of 2026-12-16. None found. Exponential velocity profiles are used in models but their scaling depth is poorly constrained by data | Not assessed |
| f_lat | catena | 3.00e-01 | order of magnitude | No published value of the same quantity found in the literature review of 2026-12-16. None found. Share of percolation leaving as interflow, scaled by slope in PedoGen; no comparable published share found | Not assessed |
| z_lat | catena | 5.00e-01 | order of magnitude | Published: 0.31 m e-folding depth of Ksat, Sleepers River; not the same quantity, so not comparable. Ducharne et al. 2000 JGR catchment land surface model Part 2, <https://ntrs.nasa.gov/api/citations/20000034092/downloads/20000034092.pdf>. TOPMODEL decay factor 3.26 m-1 from Stieglitz et al. 1997; 1/f = 0.31 m. Analogue only: PedoGen weights the lateral export of bases | Not assessed |
| f_ag | carbon | 3.50e-01 | literature | Particulate share of forest and grassland topsoil carbon by fractionation (design.md 4.1; Cotrufo et al. 2019; Willard et al. 2024). | Forest and grassland topsoils (native soils before ploughing) |
| k_ag | tillage | 1.20e-01 | literature | Chosen to empty nine tenths in 20 years, the time to new equilibrium after conversion to cropland (design.md 4.1; Poeplau et al. 2011). | Ploughed layer of soils converted to cropland |
| zb_zr | biocycling | 1.00e+00 | off | Default 1: bases taken up at the depth of the water uptake. Deeper uptake fixes the Honcut pH but saturates the 3 Myr Merced topsoil (design.md 4.5, 4.6; dev/sci_roots.R). | any soil (neutral setting); larger where roots are known to take up bases deep |
| e_rate | erosion | 0.00e+00 | off | Default 0 (no erosion). Land-use settings: tilled fields median 1.54 mm yr-1, conservation agriculture 0.082 (R/landuse.R; Montgomery 2007). | any soil (option off) |
| adep | leaching | 0.00e+00 | off | Default 0; tested as a fix of the Honcut pH bias and rejected (design.md 4.5; NEWS.md). | any soil (option off) |
| f_lit | carbon | 0.00e+00 | off | Default 0 (all input with the roots). Fitted on the KSSL pedons of California, Oregon and Washington (design.md 6.3 item 8); aboveground litter is a third to a half of the input of forests and grasslands. | any soil (option off) |
| kz | carbon | 0.00e+00 | off | Default 0 (decay the same at all depths). Vertically resolved carbon models use an e-folding depth of decomposition of 0.5 m, kz = 2 m-1 (Koven et al. 2013, Biogeosciences 10:7109-7131); fitted on the KSSL pedons in design.md 6.3 item 8. | any soil (option off) |
| b_clay | carbon | 0.00e+00 | off | Default 0 (decay independent of texture). Stable carbon rises with clay (Hassink 1997, Plant Soil 191:77-87; the texture terms of Century and RothC); fitted on the KSSL pedons in design.md 6.3 item 8. | any soil (option off) |
| q_cap | capillary | 1.00e+00 | order of magnitude | Evaporation from a water table falls steeply with its depth, from the evaporative demand near the surface to a few mm per year below 2-3 m (Gardner 1958, Soil Science 85:228-232); 1 m yr-1 is near the demand of a dry climate (design.md 4.9). | soils over a shallow water table (process capillary, off by default) |
| z_cap | capillary | 5.00e-01 | order of magnitude | With q_cap: 0.14 m yr-1 from a water table at 1 m, 0.02 at 2 m, the order of steady evaporation from loams (Gardner 1958); fitted on the KSSL pedons in design.md 6.3 item 9. | soils over a shallow water table (process capillary, off by default) |
| c_gw | capillary | 2.00e+01 | order of magnitude | 20 molc m-3 is about 2 dS m-1, a slightly saline shallow groundwater; valley-floor groundwater of the San Joaquin Valley reaches several times more (design.md 4.9). | soils over a shallow water table (process capillary, off by default) |
| f_gw | capillary | 5.00e-01 | order of magnitude | Half the cations sodium, as in saline-sodic groundwater of arid basins; fitted on the KSSL pedons in design.md 6.3 item 9. | soils over a shallow water table (process capillary, off by default) |
| f_doc | carbon | 0.00e+00 | off | Default 0 (no deep pool). Dissolved organic carbon leaving the forest floor is of the order of 10-40 g C m-2 yr-1, a few to 15 % of the litter input (Michalzik et al. 2001, Biogeochemistry 52:173-205; Kalbitz et al. 2000, Soil Science 165:277-304); fitted on the KSSL pedons in design.md 6.3 item 10. | all soils (deep carbon, off by default) |
| lambda_doc | carbon | 3.00e-01 | order of magnitude | Most dissolved organic carbon is sorbed by the mineral subsoil within decimetres to a metre below the forest floor (Kaiser and Kalbitz 2012, Soil Biology and Biochemistry 52:29-32); 0.3 m is in that range (design.md 4.1). | all soils (deep carbon, with f_doc) |
| k_doc | carbon | 1.00e-03 | order of magnitude | Subsoil carbon has radiocarbon ages of thousands of years (Trumbore 2000, Ecological Applications 10:399-411; Rumpel and Koegel-Knabner 2011, Plant and Soil 338:143-158); 1e-3 yr-1, a mean residence of 1000 yr, keeps the deep pool of the order of the slow pool when f_doc is a few per cent (design.md 4.1). | all soils (deep carbon, with f_doc) |
| c_inh | carbon | 0.00e+00 | off | Default 0 (no inherited carbon). Alluvial and eolian sediments carry the carbon of the soils they were eroded from, and buried and alluvial subsoils hold carbon thousands of years old (Trumbore 2000, Ecological Applications 10:399-411; Chaopricha and Marin-Spiotta 2014, Soil Biology and Biochemistry 69:251-264); fitted on the KSSL pedons and the ISRaD profiles in design.md 6.3 item 12. | soils on sediments: alluvium, loess, outwash (inherited carbon, off by default) |
| k_inh | carbon | 1.00e-04 | order of magnitude | Carbon that survived erosion, transport and deposition is the stable part of the carbon of the soils upstream; 1e-4 yr-1, a mean residence of 10 000 yr, between the slow pool and the inert organic matter of RothC, which does not decay (Falloon et al. 1998, Soil Biology and Biochemistry 30:1207-1211) (design.md 4.1). The regional fits take 1.4e-5 to 5.6e-5 yr-1, and 6.6e-5 to 4.3e-4 next to the deep pool (design.md 6.3 item 12). | soils on sediments (inherited carbon, with c_inh) |
| f14_inh | carbon | 5.00e-01 | order of magnitude | Eroded soil carbon mixes topsoil and subsoil carbon, of Delta-14C from about -100 to -500 per mil (Trumbore 2000); 0.5, -500 per mil, is the old end (design.md 4.1). The regional fits take 0.3 to 0.98, about the same for each parent material (design.md 6.3 item 12). | soils on sediments (inherited carbon, with c_inh) |
| f_min | carbon | 0.00e+00 | off | Default 0 (no carbon held by the clay). Mineral-associated organic matter forms mostly from the microbial products of decomposition (Cotrufo et al. 2013, Global Change Biology 19:988-995), and old soils hold their oldest carbon on their minerals (Torn et al. 1997, Nature 389:170-173; Masiello et al. 2004, Global Biogeochemical Cycles 18:GB4023); 0.1 is a start, fitted on the KSSL pedons and the ISRaD profiles in design.md 6.3 item 13. The regional fits take 0.03 to 0.27 with ages fixed at their prior and 0.002 to 0.07 with latent ages. | old soils (carbon held by the clay, off by default) |
| q_min | carbon | 5.00e-02 | order of magnitude | The fine fraction of soils holds at most about 0.037 kg C per kg of particles below 20 micrometres above a base of 4 g C per kg soil (Hassink 1997, Plant and Soil 191:77-87); 0.05 kg C per kg clay, about 1 % carbon at 300 kg m-3 of clay, is of that order (design.md 4.1). The regional fits take 0.007 to 0.016 with fixed ages and 0.016 to 0.039 with latent ages (design.md 6.3 item 13). | old soils (carbon held by the clay, with f_min) |
| k_min | carbon | 1.00e-05 | order of magnitude | Below 60 cm, the soils of the region older than 100 kyr hold carbon of Delta-14C -220 to -640 per mil (10th to 90th percentile of 90 horizons of the ISRaD profiles, design.md 6.3 item 12), a mean age of 2000 to 8500 yr for the mixture of all pools; 1e-5 yr-1, a mean residence of 100 000 yr, is slower than any other pool, as the old end of that mixture needs (design.md 4.1). The regional fits take 2.2e-5 to 6.7e-5 yr-1 with fixed ages and 4.9e-7 to 2.1e-5 with latent ages (design.md 6.3 item 13). | old soils (carbon held by the clay, with f_min) |
| x_min | carbon | 0.00e+00 | off | Default 0 (full exchange, the model of design.md 6.3 item 13). Organic matter sorbed on minerals is desorbed far less than it was sorbed (Kaiser and Guggenberger 2000, Organic Geochemistry 31:711-725; Mikutta et al. 2007, Geochimica et Cosmochimica Acta 71:2569-2590), so carbon that meets occupied sites is mostly turned away rather than exchanged. The stocks do not depend on it, only the radiocarbon of the held carbon; fitted on the KSSL pedons and the ISRaD profiles in design.md 6.3 item 15: 0.74 to 0.99 with ages fixed at their prior, 0.015 to 0.019 with latent ages. | old soils (carbon held by the clay, off by default) |
| n_min | carbon | 0.00e+00 | off | Default 0 (one capacity whatever the input, the model of the regional fits). Between the KSSL pedons left out of the fits, the carbon held by the clay follows the input with a power of 0.75 to 1 (design.md 6.3 item 41); in a linear partition between the clay and the dissolved carbon it is 1. | soils whose carbon input differs from that of a fit (off by default) |
| I_ref | carbon | 3.00e-01 | order of magnitude | The default of I_tot; for a fit, the carbon input of the fit, which pg_predict_dpl() takes by itself. | with n_min |
| fi_par | fine_clay | 3.50e-01 | measured | Median of the fine to total clay ratio (below 0.2 and 2 micrometres) of 3039 horizons of 533 KSSL pedons of California, Oregon and Washington, 0.35 (5th to 95th percentile 0.13 to 0.60; design.md 4.4.6). The share of a soil is better taken from its own deepest horizon. | Not assessed |
| fi_new | fine_clay | 3.50e-01 | order of magnitude | The share of the parent material: the clay formed has the mean size of the clay already there. No published value found for the clay formed by weathering (design.md 4.4.6). | Not assessed |
| r_kd | fine_clay | 2.50e-01 | order of magnitude | Fine clay is preferentially moved, which is why a higher fine to total clay ratio in the B horizon is evidence of illuviation in Soil Taxonomy (Soil Survey Staff 2014); no published ratio of the two mobilities found. A quarter is within the range that the clay of the dated soils allows (design.md 4.4.6 and 6.3 item 32). | Not assessed |
| p_slow | slow_minerals | 6.50e+02 | measured | From the total Na, Ca and K of the soils of 3 kyr or less of three USGS chronosequences (Cowlitz River, Merced, Ventura; Bulletin 1590): weathered to kaolinite they form 480 to 522 kg m-3 of clay, less the 152 to 187 that the bulk stock of the regional fits forms, over the yield of 0.5 (design.md 4.4.7 and 6.3 item 35). An upper bound: part of the Ca is in amphibole or calcite and part of the K in mica. | dated soils of California and Washington (Cowlitz River, Merced, Ventura) |
| kw_slow | slow_minerals | 1.00e-06 | measured | Loss of total Na over Zr with age, at the temperature and depth dependence of the model: 2.1e-6 yr-1 at Cowlitz River and 6.5e-7 at Merced (USGS Bulletin 1590), geometric mean 1.2e-6 (design.md 4.4.7 and 6.3 item 35). | dated soils of California and Washington (Cowlitz River, Merced) |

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

\\\[ \gamma = \frac{1}{\sqrt{\lambda\_\mathrm{min}\left(\tilde J^\top
\tilde J\right)}}, \qquad \tilde J\_{\cdot k} = \frac{J\_{\cdot
k}}{\lVert J\_{\cdot k} \rVert}, \\\]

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

\\\[ \left(\ln I\_\mathrm{tot}, \ln k_f, \ln k_s, \ln D_0, \ln k_w, \ln
k_d,\\ \ln t\right) \\ \to\\ \left(\ln I\_\mathrm{tot}, \ln k_f, \ln
k_s, \ln D_0, \ln k_w, \ln k_d,\\ \ln t\right) + \epsilon\\,(1, 1, 1, 1,
1, 1, -1). \\\]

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
`#>        2.131628e-14        8.384404e-13`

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
`#>        1.000000e+00        4.939295e-13`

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
`#> 1 ages unknown            4.94e-13     6.71e+07`\
`#> 2   ages known            2.48e-02     5.26e+01`

Posterior standard deviations with the ages known, relative to the prior
(1: the profiles say nothing):

\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(`[`round`](https://rdrr.io/r/base/Round.html)`(``s_k``$``posterior_sd`` ``/`` ``2``, ``2``)``)``)`

| I_tot |   kf |   ks |   D0 |   kw |   kd | lambda |   zb |  phi |
|------:|-----:|-----:|-----:|-----:|-----:|-------:|-----:|-----:|
|  0.15 | 0.95 | 0.13 | 0.14 | 0.04 | 0.09 |      0 | 0.03 | 0.07 |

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
