# Parameters, gradients and identifiability

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`# a tensor as an R vector or matrix`\
`num`` ``<-`` ``function``(``x``)`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``$``cpu``(``)``)`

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

| Parameter | Process | Meaning | Default | Unit | Transform |
|:---|:---|:---|---:|:---|:---|
| `I_tot` | carbon | Total carbon input to the column | 0.3 | kg C m⁻² yr⁻¹ | log |
| `lambda` | carbon | e-folding depth of the carbon input profile | 0.15 | m | log |
| `kf` | carbon | Decay rate of the fast SOC pool | 0.5 | yr⁻¹ | log |
| `ks` | carbon | Decay rate of the slow SOC pool | 0.004 | yr⁻¹ | log |
| `h` | carbon | Fraction of decayed fast carbon transferred to the slow pool | 0.15 | – | logit |
| `D0` | bioturbation | Bioturbation diffusivity at the surface | 1e-04 | m² yr⁻¹ | log |
| `zb` | bioturbation | e-folding depth of bioturbation | 0.15 | m | log |
| `kw` | weathering | Weathering rate of primary minerals at the surface and at 10 °C | 2e-05 | yr⁻¹ | log |
| `Ea` | weathering | Apparent activation energy of weathering | 60 | kJ mol⁻¹ | log |
| `zw` | weathering | e-folding depth of weathering intensity | 1 | m | log |
| `y` | weathering | Clay yield: weathered mass fraction that becomes clay | 0.5 | – | logit |
| `kd` | illuviation | Clay mobilisation rate at the surface and at reference percolation | 3e-04 | yr⁻¹ | log |
| `zd` | illuviation | e-folding depth of clay mobilisation | 0.25 | m | log |
| `phi` | illuviation | Filter coefficient for suspended clay | 3 | m⁻¹ | log |
| `yb` | leaching | Base cations released per kg of weathered primary minerals | 2 | molc kg⁻¹ | log |
| `cb` | leaching | Base-cation concentration of percolating water at full base saturation | 0.1 | molc m⁻³ | log |
| `a_clay` | leaching | Exchange capacity of clay | 40 | cmolc kg⁻¹ | log |
| `a_om` | leaching | Exchange capacity of organic carbon | 300 | cmolc kg⁻¹ | log |
| `kb` | biocycling | Root uptake rate of exchangeable bases at the surface | 0.01 | yr⁻¹ | log |
| `zr` | biocycling | e-folding depth of root uptake | 0.3 | m | log |
| `ph50` | acidity | pH (H2O) at 50 % base saturation | 5.55 | – | log |
| `ph_slope` | acidity | Change of pH per unit of log10(BS / (1 - BS)) | 0.5 | – | log |
| `ph_al` | acidity | pH at which half of the exchangeable acidity is aluminium | 5 | – | log |
| `kk` | kaolinisation | Kaolinisation rate of 2:1 clay at the surface, 10 °C and reference percolation | 1e-06 | yr⁻¹ | log |
| `a_kaol` | kaolinisation | Exchange capacity of kaolinite | 8 | cmolc kg⁻¹ | log |
| `kgb` | gibbsite | Desilication rate of kaolinite to gibbsite at the surface, 10 °C and reference percolation | 2e-07 | yr⁻¹ | log |
| `a_gib` | gibbsite | Exchange capacity of gibbsite | 1 | cmolc kg⁻¹ | log |
| `yfe` | iron_oxides | Iron (as Fe) released per kg of weathered primary minerals, kept as oxides | 0.03 | – | logit |
| `rfe` | iron_oxides | Weathering rate of the resistant iron minerals (Fp), relative to the bulk primary minerals | 1 | – | log |
| `rfg` | iron_oxides | Weathering rate of the fast iron minerals (Fg: volcanic glass, olivine, pyroxene), relative to the bulk primary minerals | 10 | – | log |
| `fmo` | iron_oxides | Share of the iron oxides that moves with the mobilised clay (relative to the clay’s mobile fraction) | 0.35 | – | logit |
| `t_hm` | iron_oxides | Temperature at which hematite and goethite are equally likely at reference percolation | 14 | °C | log |
| `hm_perc` | iron_oxides | Weight of log(percolation / reference) against hematite (drier soils redder) | 0 | – | identity |
| `bdep` | leaching | Atmospheric deposition of base cations (dust, sea salt) onto the surface layer | 0 | molc m⁻² yr⁻¹ | identity |
| `w_gt` | iron_oxides | Reddening power of goethite relative to hematite (per unit Fe2O3), for the Munsell hue | 0.08 | – | logit |
| `tau_hm` | iron_oxides | Time scale over which the iron oxides ripen to hematite (ferrihydrite and goethite give way to it) | 300000 | yr | log |
| `c_cal` | carbonates | Calcite solubility in the soil water (Ca, at soil CO2): what the percolating water carries | 3 | molc m⁻³ | log |
| `ph_cal` | carbonates | pH (water) of a calcareous layer | 8.05 | – | identity |
| `f_na` | sodium | Share of sodium in the bases released by weathering | 0.2 | – | logit |
| `s_na` | sodium | Mobility of sodium relative to the other bases in the percolating water | 100 | – | log |
| `ndep` | sodium | Atmospheric deposition of sodium (sea salt) onto the surface layer | 0 | molc m⁻² yr⁻¹ | identity |
| `c_na` | sodium | Sodium concentration the percolating water carries at most (sodium salts, apart from the calcite limit) | 1 | molc m⁻³ | log |
| `ph_na` | sodium | pH (water) of a sodic layer (sodium carbonate in the soil solution) | 10 | – | identity |
| `e_na` | sodium | Exchangeable sodium (share of the CEC) at which the pH is halfway to ph_na | 0.35 | – | logit |
| `z_till` | tillage | Depth of the ploughed layer, mixed every step (0: no tillage) | 0 | m | identity |
| `f_exp` | biocycling | Share of the bases taken up by plants that leaves with the harvest instead of returning with the litter | 0 | – | identity |
| `fw` | leaching | Share of the water taken up by roots that first carries bases down (0: the percolation below the root zone leaches every layer) | 0 | – | identity |
| `ph_om` | acidity | Shift of ph50 for the organic exchange sites (weak acids counted in the CEC by sum of cations), per unit organic share of the CEC | 0 | – | identity |
| `g_na` | sodium | Exponent of the fall of sodium mobility with the salt concentration of the water carrying the excess bases (Gapon exchange, the default: 0.5; 0: s_na at any concentration) | 0.5 | – | identity |
| `h_exp` | leaching | Base cations (Ca, Mg, K) removed with the harvest, taken from the root zone | 0 | molc m⁻² yr⁻¹ | identity |
| `v_dark` | colour | Munsell value (moist) of a horizon rich in organic matter | 2.36 | – | log |
| `v_light` | colour | Munsell value (moist) of the mineral matrix without organic matter or iron oxides | 4.42 | – | log |
| `oc_v` | colour | Organic carbon (% of the fine earth) that darkens the value by a factor e towards v_dark | 1.78 | % | log |
| `fe_v` | colour | Iron oxides (% Fe2O3 of the fine earth) that darken the value by a factor e | 7.95 | % | log |
| `c_grey` | colour | Munsell chroma (moist) of a matrix without iron oxides or organic matter (gleyed) | 1 | – | log |
| `c_dark` | colour | Munsell chroma (moist) of a horizon rich in organic matter | 2.21 | – | log |
| `c_fe` | colour | Chroma given by abundant yellow-brown (goethitic) iron oxides | 2.98 | – | log |
| `fe_c` | colour | Iron oxides (% Fe2O3 of the fine earth) at which their chroma is reached to 1 - 1/e | 0.332 | % | log |
| `oc_c` | colour | Organic carbon (% of the fine earth) that masks the chroma of the oxides by a factor e | 1.04 | % | log |
| `a_red` | colour | Extra chroma of red (hematitic, 10R) oxides relative to yellow-brown ones | 1.01 | – | log |
| `k_red` | redox | Reduction rate of iron oxides in a saturated layer with ample fresh carbon, at 10 °C | 0.001 | yr⁻¹ | log |
| `oc_red` | redox | Carbon input at which iron reduction is half its maximum | 0.01 | kg C m⁻³ yr⁻¹ | log |
| `k_ox` | redox | Oxidation rate of ferrous iron in aerated soil | 10 | yr⁻¹ | log |
| `d_fe` | redox | Dispersion of ferrous iron in the soil water | 0.01 | m² yr⁻¹ | log |
| `r_fe` | redox | Retardation of ferrous iron relative to the percolating water (water content times sorption) | 30 | – | log |
| `k_lat` | redox | Export of ferrous iron by flowing groundwater from a saturated layer | 0.01 | yr⁻¹ | log |
| `d_co2` | decalcification | Effective diffusivity of CO2 in the soil | 30 | m² yr⁻¹ | log |
| `f_root` | decalcification | Root respiration relative to the carbon input (distributed like it) | 1 | – | log |
| `k_creep` | catena | Soil creep coefficient: soil flux per unit gradient | 0.003 | m² yr⁻¹ | log |
| `z_creep` | catena | e-folding depth of the creep velocity | 0.2 | m | log |
| `f_lat` | catena | Share of the water entering a profile that flows laterally to the one below | 0.3 | – | logit |
| `z_lat` | catena | e-folding depth of the lateral flow | 0.5 | m | log |
| `f_ag` | carbon | Share of the slow carbon occluded in aggregates (particulate carbon; a part of the slow pool, exposed by the plough) | 0.35 | – | logit |
| `k_ag` | tillage | Release rate of the aggregate-occluded carbon of the ploughed layer to the fast pool | 0.12 | yr⁻¹ | log |
| `zb_zr` | biocycling | e-folding depth of the uptake of bases by roots relative to zr, the depth of the water uptake | 1 | – | log |
| `e_rate` | erosion | Erosion rate: lowering of the soil surface, the column moving up and parent material entering at the base | 0 | m yr⁻¹ | identity |
| `adep` | leaching | Deposition of mobile anions (chloride, sulphate, nitrate of the rain) that leave with the percolating water and carry bases out with them | 0 | molc m⁻² yr⁻¹ | identity |
| `f_lit` | carbon | Share of the carbon input that enters the surface layer as aboveground litter (the rest follows the roots, e-folding depth lambda); 0: none | 0 | – | logit |
| `kz` | carbon | Decrease of the decay rates with depth: kf and ks times exp(-kz z); 0: none | 0 | m⁻¹ | log |
| `b_clay` | carbon | Mineral protection: the slow decay rate ks times (clay / 200 kg m⁻³)^-b_clay in each layer; 0: none | 0 | – | log |
| `q_cap` | capillary | Capillary rise from a water table at the surface; it falls as exp(-wt / z_cap) with the depth of the water table | 1 | m yr⁻¹ | log |
| `z_cap` | capillary | e-folding depth of the capillary rise with the depth of the water table | 0.5 | m | log |
| `c_gw` | capillary | Cations carried by the groundwater that rises (salts left where it is taken up or evaporates) | 20 | molc m⁻³ | log |
| `f_gw` | capillary | Share of sodium in the cations of the groundwater | 0.5 | – | logit |
| `f_doc` | carbon | Share of the decay of the fast pool leached as dissolved organic carbon and sorbed deeper, in the deep pool Cd; at most 1 - h; 0: no deep pool | 0 | – | log |
| `lambda_doc` | carbon | Distance over which the dissolved organic carbon is sorbed as it moves down: the share left falls as exp(-distance / lambda_doc) | 0.3 | m | log |
| `k_doc` | carbon | Decay rate of the deep pool Cd of sorbed dissolved carbon (mean residence 1000 yr) | 0.001 | yr⁻¹ | log |
| `c_inh` | carbon | Organic carbon inherited from the parent material (sediment): in every layer at the start and in the parent material that enters the column, state Ci; 0: none | 0 | kg C m⁻³ | log |
| `k_inh` | carbon | Decay rate of the inherited carbon Ci (mean residence 10 000 yr) | 1e-04 | yr⁻¹ | log |
| `f14_inh` | carbon | Fraction modern of the inherited carbon when the sediment was deposited (0.5: a radiocarbon age of 5700 yr) | 0.5 | – | logit |
| `f_min` | carbon | Share of the carbon decomposed in the slow and deep pools that is sorbed on the clay as mineral-associated carbon, state Cm; 0: no mineral pool | 0 | – | logit |
| `q_min` | carbon | Capacity of the clay for mineral-associated carbon: the share of the supply that meets occupied sites displaces what is held or, with x_min, is turned away | 0.05 | kg C kg⁻¹ | log |
| `k_min` | carbon | Decay rate of the mineral-associated carbon Cm (mean residence 100 000 yr) | 1e-05 | yr⁻¹ | log |
| `x_min` | carbon | Share of the carbon meeting occupied sites of the clay that is turned away instead of displacing what is held (sorption hysteresis): the same stocks, older held carbon; 0: full exchange; 1: what is held leaves only by its decay | 0 | – | logit |
| `n_min` | carbon | Power of the carbon input on the capacity of the clay, q_min (I_tot / I_ref)^n_min; 1: the held carbon is in proportion to the input; 0: one capacity whatever the input | 0 | – | log |
| `I_ref` | carbon | Carbon input at which the capacity of the clay is q_min (with n_min) | 0.3 | kg C m⁻² yr⁻¹ | log |
| `fi_par` | fine_clay | Share of fine clay (below 0.2 micrometres) in the clay of the parent material | 0.35 | – | logit |
| `fi_new` | fine_clay | Share of fine clay in the clay formed by weathering | 0.35 | – | logit |
| `r_kd` | fine_clay | Mobility of the coarse clay relative to that of the fine clay (kd) | 0.25 | – | logit |
| `p_slow` | slow_minerals | Slow primary minerals of the parent material (feldspars and the like that outlast the bulk ones), state Ps, in every layer at the start | 650 | kg m⁻³ | log |
| `kw_slow` | slow_minerals | Weathering rate of the slow primary minerals at the surface and at 10 °C | 1e-06 | yr⁻¹ | log |

All parameters, with their defaults. {.table .table .pedo}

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

![Figure 1. How many defaults rest on each kind of
source.](parameters-identifiability_files/figure-html/sources-1.png)

Figure 1. How many defaults rest on each kind of source.

45 of the 101 defaults are orders of magnitude: they make a plausible
soil, and the rates that matter for a site are fitted
([`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md)
and
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)).
Several defaults differ from the values the chronosequence scenarios
use, such as the uptake of bases `kb` and the leaching concentration
`cb`; the source column says so. The orders of magnitude were checked
against the literature: most lie within a published range, which the
source gives; `ks` and `yb` lie outside (the turnover of stable carbon
is a factor 1.5 slower than in ICBM and Century, and the bases of the
parent material lower than in an average granite); the rates per unit of
soil volume (weathering, illuviation, biocycling) have no published
equivalent.

| Parameter | Default | Basis | Source | Appropriate for |
|:---|---:|:---|:---|:---|
| `I_tot` | 0.3 | order of magnitude | Published: 0.06-0.30 arable inputs, Ultuna; 0.16-0.17 Rothamsted arable; the default is within it. Andren and Katterer 1997 ICBM, Ecol. Appl. 7:1226-1236, parameters as in SoilR ICBMModel [link](https://search.r-project.org/CRAN/refmans/SoilR/html/ICBMModel.html); Coleman et al. 2024 RothC description, Rothamsted URL. ICBM inputs 0.057 to 0.19+0.095 kg C m⁻² yr⁻¹; RothC 1.6-1.7 t C ha⁻¹ yr⁻¹. Default at the top of arable values; forest inputs not checked | Not assessed |
| `lambda` | 0.15 | order of magnitude | Published: 0.11-0.41 m e-folding depth of roots by biome; global 0.29 m; the default is within it. Jackson et al. 1996 Oecologia 108:389-411, [doi](https://doi.org/10.1007/BF00333714). e-folding depth = -1/ln beta cm: tundra 0.913 gives 11 cm, temperate coniferous 0.976 gives 41 cm. Roots only; litter input is shallower | Not assessed |
| `kf` | 0.5 | order of magnitude | Published: 0.8 young pool ICBM; 0.3 RPM and 10 DPM RothC; 4.9-7.3 Century litter and active; the default is within it. Andren and Katterer 1997 ICBM, Ecol. Appl. 7:1226-1236, parameters as in SoilR ICBMModel [link](https://search.r-project.org/CRAN/refmans/SoilR/html/ICBMModel.html); RothC: Coleman et al. 2024 Rothamsted URL. Same two-pool structure as ICBM, whose k1 is 0.8 yr⁻¹ times r 1-1.32. RothC rates are maximal, before modifiers | Not assessed |
| `ks` | 0.004 | order of magnitude | Published: 0.006 ICBM old pool; 0.0068 Century passive; 0.02 RothC HUM; the default is outside it. Andren and Katterer 1997 ICBM, Ecol. Appl. 7:1226-1236, parameters as in SoilR ICBMModel [link](https://search.r-project.org/CRAN/refmans/SoilR/html/ICBMModel.html); Parton et al. 1987 SSSAJ 51:1173, [doi](https://doi.org/10.2136/sssaj1987.03615995005100050015x). Default below the published old-pool rates by a factor 1.5; those are reference-condition rates, PedoGen folds climate in. M4 fits 0.0028-0.0061 | Not assessed |
| `h` | 0.15 | literature | Published: 0.125 straw to 0.25-0.34 manure ICBM; 0.15-0.24 to BIO+HUM in RothC; the default is within it. Andren and Katterer 1997 ICBM, Ecol. Appl. 7:1226-1236, parameters as in SoilR ICBMModel [link](https://search.r-project.org/CRAN/refmans/SoilR/html/ICBMModel.html); RothC Coleman et al. 2024. RothC share to BIO+HUM is 1/1+x, x = 1.67 1.85+1.60 exp -0.0786 clay: 0.15 at 0 % clay, 0.24 at 50 %. ICBM h is the same quantity | Not assessed |
| `D0` | 1e-04 | literature | Chosen so a 10 kyr profile forms a textural B (design.md decision log 2026-12-11). M4 fits give 2e-6 to 1.5e-5 m² yr⁻¹ (m4-results.md). Published: 0.39-2.12 cm² yr⁻¹ = 0.4e-4 to 2.1e-4 m² yr⁻¹; the default is within it. Astete et al. 2015 Soil Science 180:2-9, [doi](https://doi.org/10.1097/SS.0000000000000109). Mean biodiffusion coefficients for earthworms, ants and termites; 1 cm² yr⁻¹ = 1e-4 m² yr⁻¹ | Holocene loamy soil at 15 °C and 0.3 m yr⁻¹ percolation (textural B test profile) |
| `zb` | 0.15 | order of magnitude | Chosen with D0 so a 10 kyr profile forms a textural B (design.md decision log 2026-12-11). M4 fits give 0.02-2.5 m, weakly constrained. No published value of the same quantity found in the literature review of 2026-12-16. None found. Same exponential form used by VSOIL after Jagercikova et al. 2014; their fitted depths were not accessible | Holocene loamy soil at 15 °C and 0.3 m yr⁻¹ percolation (textural B test profile) |
| `kw` | 2e-05 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11). M4 fits give 5e-6 to 3e-5 yr⁻¹ (m4-results.md). No published value of the same quantity found in the literature review of 2026-12-16. Palandri and Kharaka 2004 USGS OFR 2004-1068, [link](https://pubs.usgs.gov/of/2004/1068/). Published rates are per unit mineral surface area; conversion needs specific surface area, so not done | Holocene loamy soil at 15 °C and 0.3 m yr⁻¹ percolation (textural B test profile) |
| `Ea` | 60 | literature | Published: 51-62.5 kJ mol⁻¹ for watershed weathering; 38-80 for single silicates; the default is within it. White and Blum 1995 GCA, [doi](https://doi.org/10.1016/0016-7037%2895%2900078-E); White et al. 1999 GCA, [doi](https://doi.org/10.1016/S0016-7037%2899%2900250-1); Palandri and Kharaka 2004 USGS OFR 2004-1068, [link](https://pubs.usgs.gov/of/2004/1068/). Si and Na fluxes 59.4 and 62.5; columns 56 and 61, watersheds Si 51. Neutral Ea albite 69.8, K-feldspar 38, forsterite 79. Kaolinisation shares Ea: no source | Not assessed |
| `zw` | 1 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. No published value of the same quantity found in the literature review of 2026-12-16. None found. No published e-folding depth of bulk weathering intensity found | Holocene loamy soil at 15 °C and 0.3 m yr⁻¹ percolation (textural B test profile) |
| `y` | 0.5 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. No published value of the same quantity found in the literature review of 2026-12-16. None found. No published clay yield of weathered primary minerals found | Holocene loamy soil at 15 °C and 0.3 m yr⁻¹ percolation (textural B test profile) |
| `kd` | 3e-04 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11). M4 fits give 7e-5 to 4e-4 yr⁻¹ (m4-results.md). No published value of the same quantity found in the literature review of 2026-12-16. None found. SoilGen uses event-based splash detachment, not an annual first-order rate | Holocene loamy soil at 15 °C and 0.3 m yr⁻¹ percolation (textural B test profile) |
| `zd` | 0.25 | order of magnitude | M2 default chosen to form a textural B in 10 kyr (design.md decision log 2026-12-11); no source for the value. No published value of the same quantity found in the literature review of 2026-12-16. None found. No comparable depth found | Holocene loamy soil at 15 °C and 0.3 m yr⁻¹ percolation (textural B test profile) |
| `phi` | 3 | order of magnitude | Filter coefficient as in SoilGen (design.md 4.4); value chosen for the M2 test profile. M4 fits give 3.2-19.5 m⁻¹ (m4-results.md). Published: 2 m⁻¹ reference filter coefficient at 0.1 m h⁻¹ pore water velocity; not the same quantity, so not comparable. Opolot, Yu and Finke 2015 Quat. Int., [doi](https://doi.org/10.1016/j.quaint.2014.02.017), citing Foth and Ellis 1996 and Jarvis et al. 1999. SoilGen value from Jarvis et al. 1999; it varies with velocity, so it is not directly the annual PedoGen value. M4 fits 3.2-19.5 | Holocene loamy soil at 15 °C and 0.3 m yr⁻¹ percolation (textural B test profile) |
| `yb` | 2 | order of magnitude | design.md 4.5 gives 2 molc kg⁻¹ for feldspar-rich rock; no reference cited. Kept fixed in the M6 scenarios. Published: 3.1 molc kg⁻¹ average granite; about 7-11 basalt; the default is outside it. Blatt and Tracy 1996 average granite, 2485 analyses, as in [link](https://en.wikipedia.org/wiki/Granite); basalt Philpotts and Ague 2009 via [link](https://en.wikipedia.org/wiki/Basalt). Ca, Mg, Na, K oxides of whole rock converted to molc kg⁻¹. Default is below granite; holds only if part of the bases stays in unweathered K-feldspar or mica | feldspar-rich parent rock |
| `cb` | 0.1 | calibrated | Chosen on the published soil orders of the chronosequences (design.md 4.5, decision log 2026-12-14). The M6 scenarios use 0.0562 instead (m6-kb-results.md). | Western US chronosequences of USGS Bulletin 1590 (M6 scenarios use 0.0562) |
| `a_clay` | 40 | order of magnitude | Published: 19.6 per kg clay by regression; 24-40 semiactive and 40-60 active clay; 1-15 kaolinite, 80-150 smectite; the default is within it. Opolot, Yu and Finke 2015 Quat. Int., [doi](https://doi.org/10.1016/j.quaint.2014.02.017), citing F; Soil Survey Staff 2014 Keys to Soil Taxonomy 12th ed., [link](https://www.css.cornell.edu/courses/260/2014_Keys_to_Soil_Taxonomy.pdf). Foth and Ellis: CEC mmolc kg⁻¹ = 32 + 36.7 OC % + 1.96 clay %. Taxonomy ratios CEC7 per % clay x 100. Default is the semiactive to active boundary | Not assessed |
| `a_om` | 300 | literature | Published: 367 per kg OC by regression; 172-860 per kg OC from 100-500 per kg humus; the default is within it. Opolot, Yu and Finke 2015 Quat. Int., [doi](https://doi.org/10.1016/j.quaint.2014.02.017), citing F; Brady and Weil 2002 Table 8.1 as given by CTAHR Maui Soil, [link](https://www3.ctahr.hawaii.edu/MauiSoil/a_factor_mineralogy.aspx). Foth and Ellis 36.7 mmolc kg⁻¹ per % OC = 367 cmolc per kg C. Humus 100-500 per kg OM times 1.72 OM per OC | Not assessed |
| `kb` | 0.01 | order of magnitude | Order of base uptake by forests (design.md 4.6). The M6 scenarios use 1e-4, chosen with cb on the chronosequences (m6-kb-results.md). No published value of the same quantity found in the literature review of 2026-12-16. None read. Forest uptake fluxes are in kg ha⁻¹ yr⁻¹; converting needs the exchangeable stock. A primary uptake table could not be accessed | Forest-like uptake; 1e-4 for the USGS Bulletin 1590 chronosequences |
| `zr` | 0.3 | literature | Published: 0.29 m global mean root e-folding depth; 0.11-0.41 m by biome; the default is within it. Jackson et al. 1996 Oecologia 108:389-411, [doi](https://doi.org/10.1007/BF00333714). Global beta 0.966 gives -1/ln 0.966 = 29 cm. Root biomass profile used as proxy for water uptake depth | Not assessed |
| `ph50` | 5.55 | measured | Fitted on 198 measured non-calcareous horizons, pH against base saturation (design.md 4.7; m6-calibration-results.md). Better site-specific when data allow. | Non-calcareous horizons of four USGS Bulletin 1590 chronosequences |
| `ph_slope` | 0.5 | measured | Fitted with ph50 on 198 measured non-calcareous horizons (design.md 4.7; m6-calibration-results.md). | Non-calcareous horizons of four USGS Bulletin 1590 chronosequences |
| `ph_al` | 5 | order of magnitude | design.md 4.7: Al3+ hydrolyses and leaves the exchange complex above about pH 5.5; no reference or fit given. Published: exchangeable and soluble Al small above pH 5.2-5.5 water; the default is within it. HU Berlin tropical soils pages citing Brady and Weil 2002 and Marschner 1995, [link](https://www.bodenkunde-projekte.hu-berlin.de/tropics/pcboku10.agrar.hu-berlin.de/cocoon/tropen/al_tox.html). Threshold where Al becomes negligible, not the 50 % point; with the 0.25 width the default gives 12 % Al at pH 5.5 | any soil |
| `kk` | 1e-06 | order of magnitude | No published value of the same quantity found in the literature review of 2026-12-16. None found. Literature gives smectite or feldspar to kaolinite reaction rates per mineral surface area, not a first-order rate of soil 2:1 clay | Not assessed |
| `a_kaol` | 8 | literature | Published: 1-15; the default is within it. Brady and Weil 2002 Table 8.1 as given by CTAHR Maui Soil, [link](https://www3.ctahr.hawaii.edu/MauiSoil/a_factor_mineralogy.aspx). Kaolinite CEC range in cmolc kg⁻¹, Brady and Weil 2002 | kaolinitic clay |
| `kgb` | 2e-07 | order of magnitude | Set five times slower than kaolinisation (design.md 4.4.4); no reference cited. No published value of the same quantity found in the literature review of 2026-12-16. None found. No first-order rate of kaolinite to gibbsite in soils found | Not assessed |
| `a_gib` | 1 | literature | Published: 0-5 net negative charge, or anion exchange up to 10; the default is within it. Brady and Weil 2002 Table 8.1 as given by CTAHR Maui Soil, [link](https://www3.ctahr.hawaii.edu/MauiSoil/a_factor_mineralogy.aspx). Gibbsite listed as +10 to -5 cmolc kg⁻¹, positive values meaning anion exchange. pH dependent | Not assessed |
| `yfe` | 0.03 | order of magnitude | Iron of a granite, up to about 0.08 for a basalt (design.md 4.4.5); no reference cited. M6 scripts derive it from measured total Fe. Published: 0.022 average granite; 0.04-0.11 basalt; the default is within it. Blatt and Tracy 1996 average granite, 2485 analyses, as in [link](https://en.wikipedia.org/wiki/Granite); basalt Philpotts and Ague 2009 via [link](https://en.wikipedia.org/wiki/Basalt). Fe from Fe2O3 1.22 % and FeO 1.68 % of granite; basalt FeO 5-14 %. Total rock Fe as an upper bound of the labile iron | granitic parent material |
| `rfe` | 1 | order of magnitude | Published: Neutral log k mol m⁻² s⁻¹ for silicates only; no magnetite or ilmenite rate read; not the same quantity, so not comparable. Palandri and Kharaka 2004 USGS OFR 2004-1068, [link](https://pubs.usgs.gov/of/2004/1068/). Magnetite and ilmenite are commonly called resistant; their rates were not in the version read. Fitted settings 0.05-0.07 suggest the default is high | Not assessed |
| `rfg` | 10 | order of magnitude | Published: 0.7-83 times albite: forsterite 83, diopside 28, augite 3.9, enstatite 0.7; the default is within it. Palandri and Kharaka 2004 USGS OFR 2004-1068, [link](https://pubs.usgs.gov/of/2004/1068/). Ratio of neutral rate constants per unit area at 25 °C to albite log k -12.56; K-feldspar -12.41. Ignores surface area and glass | Not assessed |
| `fmo` | 0.35 | calibrated | Fitted on simulated against measured dithionite Fe at Merced and Ventura (design.md 4.4.5; decision log 2026-12-12; m6-calibration-results.md). | Granitic and sedimentary parent materials of USGS Bulletin 1590 (Merced, Ventura) |
| `t_hm` | 14 | measured | Fitted on observed hue against measured dithionite Fe of 362 horizons, with tau_hm and w_gt (design.md 4.4.5; m6-calibration-results.md). | Western US chronosequences of USGS Bulletin 1590 |
| `hm_perc` | 0 | off | Default 0: the western US chronosequences do not support a dryness effect, their warm sites being also their dry ones (design.md 4.4.5). | any soil (option off) |
| `bdep` | 0 | off | Default 0. The M6 scenarios take it from the rain (pg_deposition(), 17 NADP/NTN stations) plus calcium dust at Ventura at the dust-trap bound, 0.063 (design.md 4.5, 4.8). | any soil (option off) |
| `w_gt` | 0.08 | measured | Fitted with t_hm and tau_hm on observed hue against measured Fe of all chronosequences (design.md 4.4.5; decision log 2026-12-14). | Western US chronosequences of USGS Bulletin 1590 |
| `tau_hm` | 300000 | measured | Fitted on observed hue and measured dithionite Fe of dated horizons, Honcut reddening with age (design.md 4.4.5; m6-calibration-results.md). | Western US chronosequences of USGS Bulletin 1590 |
| `c_cal` | 3 | order of magnitude | Published: about 1.5-6.7 molc m⁻³ for 0.1-10 % CO2 at 25 °C; 3.1 at 1 %; the default is within it. aqion calcite dissolution example, [link](https://aqion.de/sd/166). 0.53 mM Ca at atmospheric CO2, 25 °C, open system, scaled by the cube root of pCO2 as in design 4.10.3, times 2 for molc. Scaling is mine | Not assessed |
| `ph_cal` | 8.05 | measured | Mean pH of the 12 Ventura horizons designated ca (design.md 4.8). | Calcareous horizons; measured at Ventura only |
| `f_na` | 0.2 | order of magnitude | No source for 0.2; measured total analyses give Merced 0.35, Ventura 0.29, Cowlitz River 0.23 (design.md 4.9). Published: 0.39 average granite; about 0.06-0.21 basalt; the default is within it. Blatt and Tracy 1996 average granite, 2485 analyses, as in [link](https://en.wikipedia.org/wiki/Granite); basalt Philpotts and Ague 2009 via [link](https://en.wikipedia.org/wiki/Basalt). Na2O over the molc of Ca, Mg, Na, K oxides; basalt from CaO 10 %, MgO 5-12 %, alkalis 2-5 % taken as Na2O | Not assessed |
| `s_na` | 100 | fitted at one site | Scanned on the non-sodic horizons of Merced (45-500), refitted with variable precipitation from 300 (design.md 4.9; decision log 2026-12-14). | Merced chronosequence (USGS Bulletin 1590) |
| `ndep` | 0 | off | Default 0. M6 uses the sodium of the rain (pg_deposition()) and sea salt fitted at Ventura, 0.035 (design.md 4.9). | any soil (option off) |
| `c_na` | 1 | fitted at one site | Chosen so the Ventura sea salt leaves the calcite in its calcic horizons, refitted from 1.5 (design.md 4.9; decision log 2026-12-14). | Ventura chronosequence (USGS Bulletin 1590) |
| `ph_na` | 10 | measured | Fitted on 162 measured non-calcareous horizons from base saturation and sodium (design.md 4.7; m6-sodium-ph-results.md); rests mostly on Merced M31. | USGS Bulletin 1590 horizons; mainly Merced and Ventura |
| `e_na` | 0.35 | measured | Fitted with ph_na on 162 measured horizons (design.md 4.7; m6-sodium-ph-results.md); rests on Merced M31 and two Ventura horizons. | USGS Bulletin 1590 horizons; mainly Merced and Ventura |
| `z_till` | 0 | off | Default 0 (no tillage). The cropland preset uses 0.25 m, mouldboard ploughing 20-30 cm (design.md 6.5; pg_land_use_ranges()). | any soil (option off) |
| `f_exp` | 0 | off | Default 0; superseded for land use by h_exp, kept for biocycling (design.md 6.5). | any soil (option off) |
| `fw` | 0 | off | Default 0; tested on the USGS chronosequences and rejected (design.md 4.5; m6-science-fixes-results.md). | any soil (option off) |
| `ph_om` | 0 | off | Default 0; fitted value had the wrong sign (+0.4) and was rejected (design.md 4.7; m6-science-fixes-results.md). | any soil (option off) |
| `g_na` | 0.5 | literature | Gapon exchange: selectivity falls with the square root of the concentration (design.md 4.9; K_G about 0.0147). | any soil |
| `h_exp` | 0 | off | Default 0. The cropland preset uses 0.19, Ca + Mg + K of maize grain at 10 t ha⁻¹ from Feedipedia (design.md 6.5). | any soil (option off) |
| `v_dark` | 2.36 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `v_light` | 4.42 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `oc_v` | 1.78 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `fe_v` | 7.95 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `c_grey` | 1 | literature | Fixed at 1, the chroma of a gleyed matrix, in the colour fit (design.md 4.10.1); no reference cited. Published: chroma 1 or less with value 4 or more, or 2 or less with redox concentrations; the default is within it. Soil Survey Staff 2014 Keys to Soil Taxonomy 12th ed., [link](https://www.css.cornell.edu/courses/260/2014_Keys_to_Soil_Taxonomy.pdf). Colour criteria of aquic conditions and reduced matrices | any soil |
| `c_dark` | 2.21 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `c_fe` | 2.98 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `fe_c` | 0.332 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `oc_c` | 1.04 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `a_red` | 1.01 | measured | Least squares on 306 measured non-calcareous horizons of five USGS chronosequences (design.md 4.10.1; v2-results.md). | Non-calcareous horizons of five USGS Bulletin 1590 chronosequences |
| `k_red` | 0.001 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. No published first-order reduction rate of soil iron oxides in comparable form found | Not assessed |
| `oc_red` | 0.01 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. No comparable half-saturation constant found | Not assessed |
| `k_ox` | 10 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. Published: about 1e5 yr⁻¹ at pH 8; falls 100-fold per pH unit, so about 10 near pH 6; not the same quantity, so not comparable. Pham and Waite 2008 GCA 72:3616, [doi](https://doi.org/10.1016/j.gca.2008.05.032). Fe2+ half-life of about 3 min at pH 8, rate in OH- squared. Default matches acid soils only; extrapolation by pH is mine | Not assessed |
| `d_fe` | 0.01 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. Fe2+ diffusion coefficient in water not verified in a source read | Not assessed |
| `r_fe` | 30 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. No published Fe2+ retardation factor for soils found | Not assessed |
| `k_lat` | 0.01 | order of magnitude | Chosen, not fitted: no chronosequence of the data is gleyed (design.md 4.10.2). Checked on a synthetic hydrosequence only. No published value of the same quantity found in the literature review of 2026-12-16. None found. No comparable groundwater export rate found | Not assessed |
| `d_co2` | 30 | order of magnitude | Effective CO2 diffusivity of a moist loam (design.md 4.10.3); no reference cited. Published: 505 m² yr⁻¹ in free air at 25 °C; soil value is a fraction of it; not the same quantity, so not comparable. Incropera, Fundamentals of Heat and Mass Transfer 6th ed., as in [link](https://en.wikipedia.org/wiki/Mass_diffusivity). CO2 in air 0.160 cm² s⁻¹. Default is 6 % of it, plausible for a moist loam, but no soil Ds/D0 range was verified | moist loam |
| `f_root` | 1 | literature | Root respiration taken equal to the carbon input (design.md 4.10.3); no reference cited. Published: 0.85 forest and 1.5 non-forest; 0.1-9 over all studies; the default is within it. Hanson et al. 2000 Biogeochemistry 48:115-146, [doi](https://doi.org/10.1023/A:1006244819642). Root share of soil respiration 45.8 % forest, 60.4 % non-forest, 10-90 % range; ratio root over heterotrophic, the latter equal to input at steady state | Not assessed |
| `k_creep` | 0.003 | literature | Published: 0.001-0.01 from scarps; about 0.005 Oregon and N California; 0.017 frost summits; the default is within it. Whipple 2004 MIT OCW 12.163 notes VIII, [link](https://ocw.mit.edu/courses/12-163-surface-processes-and-landscape-evolution-fall-2004/). Linear hillslope diffusivity, flux per unit gradient; Heimsath et al. used 50 cm² yr⁻¹. Roering et al. 1999 used 0.003 in simulations | Not assessed |
| `z_creep` | 0.2 | order of magnitude | No published value of the same quantity found in the literature review of 2026-12-16. None found. Exponential velocity profiles are used in models but their scaling depth is poorly constrained by data | Not assessed |
| `f_lat` | 0.3 | order of magnitude | No published value of the same quantity found in the literature review of 2026-12-16. None found. Share of percolation leaving as interflow, scaled by slope in PedoGen; no comparable published share found | Not assessed |
| `z_lat` | 0.5 | order of magnitude | Published: 0.31 m e-folding depth of Ksat, Sleepers River; not the same quantity, so not comparable. Ducharne et al. 2000 JGR catchment land surface model Part 2, [doi](https://doi.org/10.1029/2000JD900328). TOPMODEL decay factor 3.26 m⁻¹ from Stieglitz et al. 1997; 1/f = 0.31 m. Analogue only: PedoGen weights the lateral export of bases | Not assessed |
| `f_ag` | 0.35 | literature | Particulate share of forest and grassland topsoil carbon by fractionation (design.md 4.1; Cotrufo et al. 2019; Willard et al. 2024). | Forest and grassland topsoils (native soils before ploughing) |
| `k_ag` | 0.12 | literature | Chosen to empty nine tenths in 20 years, the time to new equilibrium after conversion to cropland (design.md 4.1; Poeplau et al. 2011). | Ploughed layer of soils converted to cropland |
| `zb_zr` | 1 | off | Default 1: bases taken up at the depth of the water uptake. Deeper uptake fixes the Honcut pH but saturates the 3 Myr Merced topsoil (design.md 4.5, 4.6; dev/sci_roots.R). | any soil (neutral setting); larger where roots are known to take up bases deep |
| `e_rate` | 0 | off | Default 0 (no erosion). Land-use settings: tilled fields median 1.54 mm yr⁻¹, conservation agriculture 0.082 (R/landuse.R; Montgomery 2007). | any soil (option off) |
| `adep` | 0 | off | Default 0; tested as a fix of the Honcut pH bias and rejected (design.md 4.5; NEWS.md). | any soil (option off) |
| `f_lit` | 0 | off | Default 0 (all input with the roots). Fitted on the KSSL pedons of California, Oregon and Washington (design.md 6.3 item 8); aboveground litter is a third to a half of the input of forests and grasslands. | any soil (option off) |
| `kz` | 0 | off | Default 0 (decay the same at all depths). Vertically resolved carbon models use an e-folding depth of decomposition of 0.5 m, kz = 2 m⁻¹ (Koven et al. 2013, Biogeosciences 10:7109-7131); fitted on the KSSL pedons in design.md 6.3 item 8. | any soil (option off) |
| `b_clay` | 0 | off | Default 0 (decay independent of texture). Stable carbon rises with clay (Hassink 1997, Plant Soil 191:77-87; the texture terms of Century and RothC); fitted on the KSSL pedons in design.md 6.3 item 8. | any soil (option off) |
| `q_cap` | 1 | order of magnitude | Evaporation from a water table falls steeply with its depth, from the evaporative demand near the surface to a few mm per year below 2-3 m (Gardner 1958, Soil Science 85:228-232); 1 m yr⁻¹ is near the demand of a dry climate (design.md 4.9). | soils over a shallow water table (process capillary, off by default) |
| `z_cap` | 0.5 | order of magnitude | With q_cap: 0.14 m yr⁻¹ from a water table at 1 m, 0.02 at 2 m, the order of steady evaporation from loams (Gardner 1958); fitted on the KSSL pedons in design.md 6.3 item 9. | soils over a shallow water table (process capillary, off by default) |
| `c_gw` | 20 | order of magnitude | 20 molc m⁻³ is about 2 dS m⁻¹, a slightly saline shallow groundwater; valley-floor groundwater of the San Joaquin Valley reaches several times more (design.md 4.9). | soils over a shallow water table (process capillary, off by default) |
| `f_gw` | 0.5 | order of magnitude | Half the cations sodium, as in saline-sodic groundwater of arid basins; fitted on the KSSL pedons in design.md 6.3 item 9. | soils over a shallow water table (process capillary, off by default) |
| `f_doc` | 0 | off | Default 0 (no deep pool). Dissolved organic carbon leaving the forest floor is of the order of 10-40 g C m⁻² yr⁻¹, a few to 15 % of the litter input (Michalzik et al. 2001, Biogeochemistry 52:173-205; Kalbitz et al. 2000, Soil Science 165:277-304); fitted on the KSSL pedons in design.md 6.3 item 10. | all soils (deep carbon, off by default) |
| `lambda_doc` | 0.3 | order of magnitude | Most dissolved organic carbon is sorbed by the mineral subsoil within decimetres to a metre below the forest floor (Kaiser and Kalbitz 2012, Soil Biology and Biochemistry 52:29-32); 0.3 m is in that range (design.md 4.1). | all soils (deep carbon, with f_doc) |
| `k_doc` | 0.001 | order of magnitude | Subsoil carbon has radiocarbon ages of thousands of years (Trumbore 2000, Ecological Applications 10:399-411; Rumpel and Koegel-Knabner 2011, Plant and Soil 338:143-158); 1e-3 yr⁻¹, a mean residence of 1000 yr, keeps the deep pool of the order of the slow pool when f_doc is a few per cent (design.md 4.1). | all soils (deep carbon, with f_doc) |
| `c_inh` | 0 | off | Default 0 (no inherited carbon). Alluvial and eolian sediments carry the carbon of the soils they were eroded from, and buried and alluvial subsoils hold carbon thousands of years old (Trumbore 2000, Ecological Applications 10:399-411; Chaopricha and Marin-Spiotta 2014, Soil Biology and Biochemistry 69:251-264); fitted on the KSSL pedons and the ISRaD profiles in design.md 6.3 item 12. | soils on sediments: alluvium, loess, outwash (inherited carbon, off by default) |
| `k_inh` | 1e-04 | order of magnitude | Carbon that survived erosion, transport and deposition is the stable part of the carbon of the soils upstream; 1e-4 yr⁻¹, a mean residence of 10 000 yr, between the slow pool and the inert organic matter of RothC, which does not decay (Falloon et al. 1998, Soil Biology and Biochemistry 30:1207-1211) (design.md 4.1). The regional fits take 1.4e-5 to 5.6e-5 yr⁻¹, and 6.6e-5 to 4.3e-4 next to the deep pool (design.md 6.3 item 12). | soils on sediments (inherited carbon, with c_inh) |
| `f14_inh` | 0.5 | order of magnitude | Eroded soil carbon mixes topsoil and subsoil carbon, of Delta-14C from about -100 to -500 per mil (Trumbore 2000); 0.5, -500 per mil, is the old end (design.md 4.1). The regional fits take 0.3 to 0.98, about the same for each parent material (design.md 6.3 item 12). | soils on sediments (inherited carbon, with c_inh) |
| `f_min` | 0 | off | Default 0 (no carbon held by the clay). Mineral-associated organic matter forms mostly from the microbial products of decomposition (Cotrufo et al. 2013, Global Change Biology 19:988-995), and old soils hold their oldest carbon on their minerals (Torn et al. 1997, Nature 389:170-173; Masiello et al. 2004, Global Biogeochemical Cycles 18:GB4023); 0.1 is a start, fitted on the KSSL pedons and the ISRaD profiles in design.md 6.3 item 13. The regional fits take 0.03 to 0.27 with ages fixed at their prior and 0.002 to 0.07 with latent ages. | old soils (carbon held by the clay, off by default) |
| `q_min` | 0.05 | order of magnitude | The fine fraction of soils holds at most about 0.037 kg C per kg of particles below 20 micrometres above a base of 4 g C per kg soil (Hassink 1997, Plant and Soil 191:77-87); 0.05 kg C per kg clay, about 1 % carbon at 300 kg m⁻³ of clay, is of that order (design.md 4.1). The regional fits take 0.007 to 0.016 with fixed ages and 0.016 to 0.039 with latent ages (design.md 6.3 item 13). | old soils (carbon held by the clay, with f_min) |
| `k_min` | 1e-05 | order of magnitude | Below 60 cm, the soils of the region older than 100 kyr hold carbon of Delta-14C -220 to -640 per mil (10th to 90th percentile of 90 horizons of the ISRaD profiles, design.md 6.3 item 12), a mean age of 2000 to 8500 yr for the mixture of all pools; 1e-5 yr⁻¹, a mean residence of 100 000 yr, is slower than any other pool, as the old end of that mixture needs (design.md 4.1). The regional fits take 2.2e-5 to 6.7e-5 yr⁻¹ with fixed ages and 4.9e-7 to 2.1e-5 with latent ages (design.md 6.3 item 13). | old soils (carbon held by the clay, with f_min) |
| `x_min` | 0 | off | Default 0 (full exchange, the model of design.md 6.3 item 13). Organic matter sorbed on minerals is desorbed far less than it was sorbed (Kaiser and Guggenberger 2000, Organic Geochemistry 31:711-725; Mikutta et al. 2007, Geochimica et Cosmochimica Acta 71:2569-2590), so carbon that meets occupied sites is mostly turned away rather than exchanged. The stocks do not depend on it, only the radiocarbon of the held carbon; fitted on the KSSL pedons and the ISRaD profiles in design.md 6.3 item 15: 0.74 to 0.99 with ages fixed at their prior, 0.015 to 0.019 with latent ages. | old soils (carbon held by the clay, off by default) |
| `n_min` | 0 | off | Default 0 (one capacity whatever the input, the model of the regional fits). Between the KSSL pedons left out of the fits, the carbon held by the clay follows the input with a power of 0.75 to 1 (design.md 6.3 item 41); in a linear partition between the clay and the dissolved carbon it is 1. | soils whose carbon input differs from that of a fit (off by default) |
| `I_ref` | 0.3 | order of magnitude | The default of I_tot; for a fit, the carbon input of the fit, which pg_predict_dpl() takes by itself. | with n_min |
| `fi_par` | 0.35 | measured | Median of the fine to total clay ratio (below 0.2 and 2 micrometres) of 3039 horizons of 533 KSSL pedons of California, Oregon and Washington, 0.35 (5th to 95th percentile 0.13 to 0.60; design.md 4.4.6). The share of a soil is better taken from its own deepest horizon. | Not assessed |
| `fi_new` | 0.35 | order of magnitude | The share of the parent material: the clay formed has the mean size of the clay already there. No published value found for the clay formed by weathering (design.md 4.4.6). | Not assessed |
| `r_kd` | 0.25 | order of magnitude | Fine clay is preferentially moved, which is why a higher fine to total clay ratio in the B horizon is evidence of illuviation in Soil Taxonomy (Soil Survey Staff 2014); no published ratio of the two mobilities found. A quarter is within the range that the clay of the dated soils allows (design.md 4.4.6 and 6.3 item 32). | Not assessed |
| `p_slow` | 650 | measured | From the total Na, Ca and K of the soils of 3 kyr or less of three USGS chronosequences (Cowlitz River, Merced, Ventura; Bulletin 1590): weathered to kaolinite they form 480 to 522 kg m⁻³ of clay, less the 152 to 187 that the bulk stock of the regional fits forms, over the yield of 0.5 (design.md 4.4.7 and 6.3 item 35). An upper bound: part of the Ca is in amphibole or calcite and part of the K in mica. | dated soils of California and Washington (Cowlitz River, Merced, Ventura) |
| `kw_slow` | 1e-06 | measured | Loss of total Na over Zr with age, at the temperature and depth dependence of the model: 2.1e-6 yr⁻¹ at Cowlitz River and 6.5e-7 at Merced (USGS Bulletin 1590), geometric mean 1.2e-6 (design.md 4.4.7 and 6.3 item 35). | dated soils of California and Washington (Cowlitz River, Merced) |

Source of every default. {.table .table .pedo}

## Two scales

Parameters are stored on their physical scale \\(\theta\\), but fitted
on an unconstrained one, \\(u\\), so that gradient descent and the
network of
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
never step out of the valid range:

| Transform | Used for | Physical | Unconstrained | Parameters |
|:---|:---|:---|:---|---:|
| `log` | rates, depths, positive values | \\(\theta = e^{u}\\) | \\(u = \ln\theta\\) | 71 |
| `logit` | fractions | \\(\theta = 1/(1 + e^{-u})\\) | \\(u = \ln\dfrac{\theta}{1-\theta}\\) | 17 |
| `identity` | values of either sign | \\(\theta = u\\) | \\(u = \theta\\) | 13 |

The three transforms. {.table .table .pedo}

[`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
and
[`pg_constrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
move between them, and both are differentiable:

\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kf ``=`` ``0.4``, h ``=`` ``0.2``)`\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``p``)`\
`back`` ``<-`` `[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``parameter ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"kf"``, ``"h"``)``, physical ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``num``(``p``$``kf``)``, ``num``(``p``$``h``)``)``,`\
`           unconstrained ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``num``(``raw``$``kf``)``, ``num``(``raw``$``h``)``)``,`\
`           back ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``num``(``back``$``kf``)``, ``num``(``back``$``h``)``)``)`\
`#>   parameter physical unconstrained back`\
`#> 1        kf      0.4    -0.9162907  0.4`\
`#> 2         h      0.2    -1.3862944  0.2`

A step of size 1 on the unconstrained scale multiplies a rate by \\(e
\approx 2.7\\), whatever its order of magnitude: this is why the
optimiser can fit rates from 10⁻⁶ to 1 yr⁻¹ with one learning rate.

## Gradients of anything

Mark unconstrained parameters with `requires_grad_()`, simulate, reduce
to a number \\(Y\\), and call `$backward()` (reverse-mode automatic
differentiation; Baydin et al. 2015). The gradient on the log scale is
an elasticity, the relative change of the output for a relative change
of the parameter:

\\\[ E_k = \frac{\partial \ln Y}{\partial \ln \theta_k} =
\frac{1}{Y}\\,\frac{\partial Y}{\partial u_k}, \qquad u_k = \ln \theta_k
. \\\]

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`which`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"I_tot"``, ``"lambda"``, ``"kf"``, ``"ks"``, ``"D0"``, ``"kw"``, ``"kd"``, ``"phi"``)`\
`elasticity`` ``<-`` ``function``(``fun``)`` ``{`\
`  ``raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`  ``for`` ``(``w`` ``in`` ``which``)`` ``raw``[[``w``]``]``$``requires_grad_``(``TRUE``)`\
`  ``out`` ``<-`` ``fun``(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``)``)`\
`  ``out``$``backward``(``)`\
`  ``# a parameter the output does not depend on has no gradient: 0`\
`  ``grad`` ``<-`` ``function``(``x``)`` ``if`` ``(``torch``::`[`is_undefined_tensor`](https://torch.mlverse.org/docs/reference/is_undefined_tensor.html)`(``x``$``grad``)``)`` ``0`` ``else`` ``num``(``x``$``grad``)`\
`  `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``which``, ``function``(``w``)`` ``grad``(``raw``[[``w``]``]``)``)`` ``/`` ``num``(``out``)`\
`}`\
`el`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(``"Carbon stock"`` ``=`` ``elasticity``(``pg_stock``)``,`\
`            ``"Textural ratio"`` ``=`` ``elasticity``(``pg_textural_ratio``)``,`\
`            ``"Mineral mass"`` ``=`` ``elasticity``(``pg_mineral_mass``)``)`

![Figure 2. Elasticity of three outputs to eight parameters, at 20
kyr.](parameters-identifiability_files/figure-html/elasticity-figure-1.png)

Figure 2. Elasticity of three outputs to eight parameters, at 20 kyr.

The carbon stock responds one-for-one to the input and almost minus
one-for-one to the decay of the slow pool; it ignores the depth and
mixing parameters. The textural ratio rises with clay mobilisation and
falls with mixing and with a stronger filter, which stops the clay
higher up, closer to the eluvial horizon.

## What a profile can tell

[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
computes the Jacobian \\(J\\) of the log observations with respect to
the unconstrained parameters (and optionally the log ages) and, from it,
the Fisher information \\(F\\), its eigen-decomposition, the posterior
covariance \\(\Sigma\\) under a Gaussian prior and the collinearity
index \\(\gamma\\) of Brun et al. (2001):

\\\[ J\_{jk} = \frac{\partial \ln \hat y_j}{\partial u_k}, \qquad F =
\frac{J^\top J}{\sigma^2}, \qquad \Sigma = \left(F +
\frac{I}{\sigma\_\mathrm{prior}^2}\right)^{-1}, \\\]

\\\[ \gamma = \frac{1}{\sqrt{\lambda\_\mathrm{min}\left(\tilde J^\top
\tilde J\right)}}, \qquad \tilde J\_{\cdot k} = \frac{J\_{\cdot
k}}{\lVert J\_{\cdot k} \rVert}. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\hat y_j\\) | simulated value of observation \\(j\\) (a horizon and a variable) | kg m⁻³ | carbon, clay |
| \\(u_k\\) | parameter \\(k\\), unconstrained | log or logit | `which` |
| \\(\sigma\\) | error of the log observations, `sigma` | log units | 0.1 |
| \\(\sigma\_\mathrm{prior}\\) | width of the prior, `prior_sd` | log or logit | none |
| \\(\lambda\_\mathrm{min}\\) | smallest eigenvalue | 1 | computed |

Symbols. {.table .table .pedo}

With an index of \\(\gamma\\), a change in one parameter can be undone
by the others down to \\(1/\gamma\\) of its effect on the observations:
at 1 the parameters act independently, and the larger \\(\gamma\\), the
less they can be told apart.

The columns of \\(J\\) are sensitivity profiles: how the carbon and clay
of each horizon respond to each parameter.

\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0``, ``140``, by ``=`` ``10``)``,`\
`                  bottom ``=`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``10``, ``150``, by ``=`` ``10``)``, soc ``=`` ``1``, clay ``=`` ``1``)`\
`s`` ``<-`` `[`pg_sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``obs``, ``g``, which ``=`` ``which``, age ``=`` ``2e4``, include_age ``=`` ``FALSE``,`\
`                    steps ``=`` ``100``)`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``s``$``jacobian``)`\
`#> [1] 30  8`

![Figure 3. How each parameter moves the carbon and the clay of each
horizon.](parameters-identifiability_files/figure-html/jacobian-figure-1.png)

Figure 3. How each parameter moves the carbon and the clay of each
horizon.

`kf` has almost no curve: the fast pool turns over in two years and
holds a few per cent of the carbon, so a profile says nothing about it.
`I_tot` and `ks` have carbon curves of nearly the same shape and
opposite sign: a profile constrains their ratio, not each.

## Rate and time cannot be told apart

Every time-dimensional parameter (carbon input `I_tot`, decay `kf` and
`ks`, bioturbation `D0`, weathering `kw`, mobilisation `kd`) enters the
model only as a product with time. Scaling all of them by \\(c\\) and
the age by \\(1/c\\) leaves every profile unchanged, exactly, also in
the discrete scheme, because each step depends on \\(k\\,\Delta t\\)
only:

\\\[ x\\!\left(z;\\ c\\,k,\\ \tfrac{t}{c}\right) = x(z;\\ k,\\ t)
\quad\Longrightarrow\quad J\\,v = 0, \qquad v = \frac{(1, 1, 1, 1, 1, 1,
-1)}{\sqrt 7}, \\\]

with \\(v\\) in the order \\((\ln I\_\mathrm{tot}, \ln k_f, \ln k_s, \ln
D_0, \ln k_w, \ln k_d, \ln t)\\).

\
`rates`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"I_tot"``, ``"kf"``, ``"ks"``, ``"D0"``, ``"kw"``, ``"kd"``)`\
`p1`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`p2`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`for`` ``(``r`` ``in`` ``rates``)`` ``p2``[[``r``]``]`` ``<-`` ``p2``[[``r``]``]`` ``*`` ``3`\
`s1`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p1``, ``g``, years ``=`` ``3e4``, steps ``=`` ``100``)`\
`s2`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p2``, ``g``, years ``=`` ``1e4``, steps ``=`` ``100``)`\
`h1`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``s1``, spc ``=`` ``FALSE``)`\
`h2`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``s2``, spc ``=`` ``FALSE``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``max_difference_soc ``=`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``h1``$``soc`` ``-`` ``h2``$``soc``)``)``,`\
`  max_difference_clay ``=`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`abs`](https://rdrr.io/r/base/MathFun.html)`(``h1``$``clay`` ``-`` ``h2``$``clay``)``)``)`\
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
`unknowns`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``rates``, ``"lambda"``, ``"zb"``, ``"phi"``)`\
`s_u`` ``<-`` `[`pg_sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3``)``, ``obs3``, ``g``, which ``=`` ``unknowns``,`\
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
`s_k`` ``<-`` `[`pg_sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3``)``, ``obs3``, ``g``, which ``=`` ``unknowns``,`\
`                      age ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``3e3``, ``3e4``, ``3e5``)``, include_age ``=`` ``FALSE``, steps ``=`` ``100``,`\
`                      prior_sd ``=`` ``2``)`

| Ages    | Unknowns | Smallest eigenvalue of F | Collinearity index |
|:--------|---------:|-------------------------:|-------------------:|
| Unknown |       12 |                 4.94e-13 |            6.71e+7 |
| Known   |        9 |                   0.0248 |               52.6 |

Three profiles, ages unknown or known. {.table .table .pedo}

![Figure 4. One direction carries no information until the ages are
known.](parameters-identifiability_files/figure-html/null-figure-1.png)

Figure 4. One direction carries no information until the ages are known.

How much the profiles add to the prior, with the ages known, is
\\(\sqrt{\Sigma\_{kk}}/\sigma\_\mathrm{prior}\\): 1 says nothing, 0
everything.

![Figure 5. What three dated profiles say about nine
parameters.](parameters-identifiability_files/figure-html/posterior-1.png)

Figure 5. What three dated profiles say about nine parameters.

`kf` stays at its prior, as the sensitivity profiles predicted; the
other rates are informed once the three ages are known. Three pairs
still trade off: `I_tot` with `ks` (correlation 0.95), `kd` with `phi`
(0.97) and `D0` with `zb` (-0.92); of the first two, the ratio is known
better than each rate. This is why the package calibrates on
chronosequences
([`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md))
and learns shared rates across many sites
([`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)).
More on the indices is in the article of
[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_sensitivity.html).

## References

- Baydin AG, Pearlmutter BA, Radul AA, Siskind JM (2015). Automatic
  differentiation in machine learning: a survey. *arXiv*.
  [doi](https://doi.org/10.48550%2FarXiv.1502.05767)
- Brun R, Reichert P, Künsch HR (2001). Practical identifiability
  analysis of large environmental simulation models. *Water Resources
  Research* 37, 1015–1030. [doi](https://doi.org/10.1029%2F2000WR900350)
