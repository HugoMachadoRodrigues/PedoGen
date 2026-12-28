# Changelog

## PedoGen (development version)

- A slow stock of primary minerals, off by default: with the process
  `"slow_minerals"` a second stock (state `Ps`, `p_slow` at the start)
  weathers at its own rate `kw_slow` beside the bulk minerals, so that
  old soils go on gaining clay after the bulk ones are spent. The
  defaults come from the total sodium, calcium and potassium of dated
  soils.
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  adds `primary_slow`; `primary` and
  [`pg_mineral_mass()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)
  count both stocks. The regional reference does not use it: fitted
  again with it, the model predicts dated soils left out worse.

- Fine and coarse clay, off by default: with the process `"fine_clay"`
  the fine clay (state `Fi`, part of `Cl`) is mobilised at `kd` and the
  rest of the clay at `r_kd` times it. The parent material has the share
  `fi_par` of fine clay and the clay formed by weathering the share
  `fi_new`.
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  adds `fine_clay` and `fine_clay_pct` (% of the clay), and
  [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md),
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  and
  [`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)
  take `fine_clay_pct`, with errors on the log odds. The fine to total
  clay ratio helps to tell clay that moved from clay that formed in
  place.

- Parent material that changes with depth: `initial$clay` of
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  and `initial_clay` of
  [`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
  also take a matrix with one row per profile and one column per layer
  of the grid, for the clay a layered sediment started from. Not with
  `fit_clay`.

- `fit_clay` of
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  estimates the clay of the parent material of each profile with the
  rates, around `initial$clay` and what the covariates explain of it,
  with the prior sd `clay_sd` of its log. Off by default. A profile
  whose own deepest horizon stands for its parent material looks young
  when that horizon has gained clay. The clay each profile starts from
  is returned as `clay0`. For a new profile,
  [`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)
  gives the most probable one from the covariates and the horizons it is
  given;
  [`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
  takes it as `initial_clay`.

- `age_group` of
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  ties the latent ages of the profiles of a group (e.g. a landform): one
  shift of the log age per group, with the prior sd `age_sd`, instead of
  one age per profile. The factor on the prior age of each group is
  returned as `age_factor`, to predict new profiles at the ages the
  rates were learned with.

- The latent ages example of the dPL article fits clay with the carbon
  and frees the ages of the old soils only. The carbon alone does not
  inform an age of 20 kyr, and the ages it seemed to recover came from
  the splitting error of the carbon step (below).

- `fit_age` of
  [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
  and
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  takes one value per profile: the ages of the profiles set to `FALSE`
  stay at `age` exactly (dated profiles, or profiles whose ages one kind
  of observation should not move), and the others are estimated. A tight
  `age_sd` held them only to the size of an optimiser step.

- Sorption hysteresis of the carbon held by the clay, off by default:
  with `x_min` above 0, that share of the carbon meeting occupied sites
  of the clay is turned away instead of displacing what the clay holds.
  The carbon stocks do not depend on it; the held carbon gets older
  (`Rm` with `"radiocarbon"`), as it turns over at `k_min` plus only the
  exchange that is left. Its radiocarbon is exact over a step without
  mixing.

- The carbon pools decay and are mixed by bioturbation in one step,
  solved together
  ([`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md),
  argument `operator` of
  [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)),
  instead of one after the other. The carbon profile no longer depends
  on the length of the step: with 40 steps, the top 5 cm of a soil of
  100 kyr held a third less carbon than with short steps, and nearly
  twice as much at 35-40 cm. The bomb radiocarbon is mixed too, which
  ends Delta-14C values above the atmosphere on old soils. The
  exchangeable bases are mixed in the step that leaches and cycles them.
  **Simulations with `"carbon"` or the bases and `"bioturbation"`
  change**, most with long steps and old soils, and rates fitted before
  should be fitted again.

- Carbon held by the clay, off by default: a share `f_min` of what the
  slow and deep pools decompose is sorbed on the clay, up to the
  capacity `q_min` per kg of clay, displacing what it holds as it fills,
  and decays at `k_min` (state `Cm`, and `Rm` with `"radiocarbon"`).
  [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
  takes `Cm`, and
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  adds a `soc_mineral` column.

- `f_lit` (now on the logit scale), `kz`, `b_clay`, `f_doc` and `c_inh`
  (now on the log scale) are estimated on a scale that keeps a gradient
  near 0, instead of being kept at 0 or above by a clamp. A default of 0
  still switches their process off.
  [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md),
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  and
  [`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
  stop when an estimated parameter starts at 0. A
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  result records the transform of each estimated parameter, and
  [`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
  reads a fit saved before with the transforms of its time, so it
  predicts as it did.

- Carbon inherited from the parent material, off by default: `c_inh` kg
  C m-3 in every layer at the start and in the parent material that
  enters the column (state `Ci`), decaying at `k_inh`, with the fraction
  modern `f14_inh` it was deposited with (state `Ri` with
  `"radiocarbon"`).
  [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
  takes `Ci`, and
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  adds a `soc_inherited` column.

- New process `"radiocarbon"`: the 14C of the carbon pools (states `Rf`,
  `Rs`, `Rd`), with radioactive decay and the atmosphere of
  [`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)
  (Graven et al. 2017, Sierra 2018). The bomb carbon is added up to the
  year of sampling (`pg_forcing(year = , zone = )`).
  [`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)
  gives the Delta-14C of each layer,
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  a `d14c` column, and
  [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
  takes `d14c` observations, with errors on the log of the fraction
  modern.
  [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
  takes the radiocarbon pools (`R`, `f_atm`), and the plough moves
  radiocarbon with the carbon it releases.

- A seasonal water table: `pg_forcing(wt_months = )`, a depth for each
  period of the year. The capillary rise takes the mean of its flux over
  the periods, and `wt` and `wt_amp` follow from the shallowest and
  deepest period. A water table at the surface now leaves its capillary
  salts in the top layer instead of none.
  [`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
  and
  [`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)
  carry the monthly depths.

- A deep carbon pool, off by default: the share `f_doc` of the decay of
  the fast pool leaves as dissolved organic carbon, is sorbed below over
  `lambda_doc`
  ([`pg_doc_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md))
  and decays at `k_doc`; state `Cd`, budget `doc_leached`. Its steady
  profile bends the log carbon profile.

- New process `"capillary"`: salts brought up from a shallow water table
  by capillary rise
  ([`pg_capillary_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md);
  parameters `q_cap`, `z_cap`, `c_gw` and `f_gw`), for the saline and
  sodic soils of valley floors.
  [`pg_drainage_water_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)
  gives a water-table depth for each drainage class.

- Carbon with depth and texture, three new parameters (all 0 by default,
  which leaves the simulation unchanged): `f_lit`, the share of the
  input entering the surface as litter; `kz`, decay slowing with depth;
  `b_clay`, mineral protection of the slow pool by the clay of each
  layer.
  [`pg_carbon_input_profile()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)
  takes `f_lit`,
  [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
  `depth` and `clay`.

- [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
  and
  [`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)
  take the exchangeable sodium percentage (`esp`), with the sodium
  simulated.

- [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  and
  [`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
  take parameters known for each profile (`fixed`, e.g. the deposition
  of bases from
  [`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md))
  and iron oxides inherited from the parent material (`initial$iron`,
  `initial_iron`).

- [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
  and
  [`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)
  take the dithionite iron (`iron`, kg m-3) as an observation, with the
  iron oxides simulated.

- Vignettes detect the torch backend by its files and a test tensor, so
  that they build on r-universe.

- [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md),
  [`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md),
  [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
  and
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  take base saturation (`bs`, %) and pH (`ph`) as observations, with the
  leaching of bases simulated. Values at or below 0 are treated as
  missing, with a warning (errors are on the log scale).

- New vignette *Your own profiles: from a table to a fitted model*: from
  CSV files to a fit with pH and base saturation, the age of an undated
  profile, the future and a change of land use.

- `dev/README.md`: how to reproduce every result, with the data to
  download.

- Ready for CRAN: examples and tests run where the torch backend is not
  installed, faster examples, `Additional_repositories` instead of
  `Remotes`, a `CITATION` that reads without the package installed.

- Open limits tested (`design/design.md`): the depth of the uptake of
  bases at Honcut fitted on its pH (1 m keeps the orders); `yb` from the
  total chemistry of the parent material fits worse than the default;
  smectite and vermiculite follow the parent material, not age.

- Regional fits (`design/design.md`, section 6.3): the carbon input and
  its depth learned from the factors change nothing; pH and base
  saturation constrain the latent age (clay error 0.69 against 0.83 in
  space) but are predicted worse than by the regressions.

- The nitrate of
  [`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
  leaves only as far as water drains: at most the percolation times 15.2
  mg N L-1, the nitrate of the drainage of fertilised maize (Tan et
  al. 2002). At the dry chronosequences cropland no longer loses the
  full 0.41 molc m-2 a year.

- [`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md):
  the 42 defaults that were orders of magnitude checked against the
  literature. 10 now have published values, 9 more lie within a
  published range (given in `source`), `ks` and `yb` lie outside it, and
  16 have no published equivalent.

- The process model against the statistical baselines in time: trained
  on the KSSL pedons, the random forest predicts the clay of the dated
  chronosequences with an error of 1.14 and the regression 1.37, against
  0.64-0.69 for the process models with latent ages
  (`dev/m5r_chrono_baselines.R`). The baselines stay better in space.

- Chronosequence scenarios: bases taken up to 1 m at Honcut, under an
  oak savanna (Honcut pH bias -0.44 to -0.11, orders unchanged).

- Test coverage 94.6 % (`dev/coverage.R`, badge in the README).

- Installation from r-universe, with binaries and soilKey.

- Open limits tested and documented (`design/design.md`): Merced’s
  sodium (within the uncertainty of the rain), clay mineralogy (no
  inherited kaolinite), the depth of Ventura’s calcite (set by the
  variability of the rain).

## PedoGen 0.1.0

First release. PedoGen simulates the formation of a soil profile, from
fresh parent material to millions of years, with every process written
in torch, so that every simulated property is differentiable with
respect to the rates, the climate and the age. This release has:

- the processes: carbon (with aggregate-occluded carbon), bioturbation,
  weathering, clay illuviation, kaolinisation and gibbsite, iron oxides
  and colour, exchangeable bases, leaching and biocycling in one coupled
  step, pH and exchangeable aluminium, calcite and decalcification,
  sodium, redox, the catena, tillage and erosion;
- inversion of rates on measured profiles, and differentiable parameter
  learning of rates from soil-forming factors;
- classification of simulated profiles (WRB, SiBCS, USDA, via soilKey)
  and their taxonomic trajectories;
- land-use counterfactuals with published settings and their ranges;
- the soil data of USGS Bulletin 1590 (four western US chronosequences),
  on which every process is tested;
- eleven vignettes and the design document with every calibration
  decision and its evidence.

The changes made during development follow.

- Land use: fertiliser, nitrate and erosion.
  [`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
  gains `fertiliser` (bases added, potassium mostly; cropland 0.12 molc
  m-2 yr-1), `nitrate` (nitrate leached, a mobile anion that takes bases
  out; cropland 0.41, maize, Zhou and Butterbach-Bahl 2014) and
  `erosion` (mm yr-1; presets 0, a level field; ranges up to the median
  of tilled fields, 1.54, Montgomery 2007). Erosion is a new process
  (`"erosion"`, parameter `e_rate`,
  [`pg_erosion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)):
  the surface is lowered, the column moves up and parent material enters
  at its base, with the budgets `soil_eroded` and `carbon_eroded`.

- [`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md):
  for every parameter, the kind of source of its default (literature,
  measured, calibrated, fitted at one site, order of magnitude, off),
  the source and the soils it suits.

- Ventura’s calcite (`design/design.md`, section 4.8): calcite inherited
  from the marine sandstone (0.85 % CaCO3, from total Ca against Zr in
  the youngest profile) and calcium dust at the upper bound of the dust
  traps (0.063 molc m-2 yr-1) instead of a dust fitted at 2.4 times it.
  All 12 calcic horizons are calcareous (before 11), and the 40-80 kyr
  Bt horizons no longer hold 10-26 % CaCO3, which their total calcium
  does not allow; the pH RMSE at Ventura rises from 0.60 to 0.71.

- `zb_zr` (default 1): roots can take up bases deeper than water. The
  Honcut pH bias is located in the topsoil of the 1.6 Myr profiles,
  where roots bring bases up from depth; deeper uptake fixes it but
  saturates the 3 Myr Merced topsoil, so the default stays
  (`dev/sci_roots.R`, `design/design.md`, section 4.5).

- Aggregate-occluded carbon (`design/design.md`, section 4.1): a part
  `Cp` of the slow pool, followed in the state, which the plough
  releases to the fast pool
  ([`pg_aggregate_release()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md),
  parameters `f_ag` = 0.35 and `k_ag` = 0.12 yr-1). Nothing changes
  without tillage. Under cropland the topsoil now loses 17-18 % of its
  carbon in 10 years and 34-38 % in 100 on the USGS chronosequences
  (before 2-5 and 11-19 %), the size and pace of the paired-site
  meta-analyses.

- Mobile anions of the rain (`adep`, default 0): the leaching water also
  carries, as counter-ions, the anions deposited with the rain. Tested
  as a fix of the Honcut pH bias and rejected (`design/design.md`,
  section 4.5); kept as an option.

- M6 science fixes (`design/m6-science-fixes-results.md`): exchangeable
  sodium at Merced 0.8 -\> 6.8 % (4.6 % measured); the deposition of
  every chronosequence and the iron of the mafic parent materials no
  longer fitted on one site; published orders 24 of 25 kept. Not fixed,
  with numbers in the report: the pH bias (-0.17 -\> -0.16), the base
  saturation with depth, and the land-use carbon losses (11-19 % in 100
  years with published settings against 16-53 % at paired sites).

- [`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md):
  wet deposition of base cations and sodium from the annual
  precipitation and the distance to the coast, fitted on 17 NADP/NTN
  stations of Oregon, Washington and California. The M6 scenarios take
  their deposition from it instead of fitting it on one chronosequence.

- Sodium above the CEC now flows through a layer as through a stirred
  tank over the step (exact solution); it no longer leaves the layer all
  at once when the step’s excess is large (Merced, 250 kyr: 5.2 and 5.1
  % exchangeable sodium at depth with 200 and 800 steps). New parameter
  `g_na` (default 0.5): salt-laden water carries sodium less, as Gapon
  exchange implies (`s_na` falls with the square root of the
  concentration of the excess). Results with the `"sodium"` process
  change.

- Land-use presets take published central values;
  [`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
  lists each setting with its range and source, and
  [`pg_land_use_draws()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)
  draws land uses within the ranges (Latin hypercube) to carry them
  through
  [`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md).
  `export` is now the base cations removed with the harvest (molc m-2
  yr-1, parameter `h_exp`, taken from the root zone; needs `"leaching"`)
  instead of a share of the plant uptake.

- New parameters, off by default, kept for the record of what was
  tested: `fw` (water taken up by roots also leaches the root zone) and
  `ph_om` (organic share of the CEC shifts the pH); both were rejected
  on the USGS chronosequences.

- [`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
  and
  [`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
  follow these changes: the deposition from the rain
  ([`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)),
  the organic term of the pH relation and why it stays 0, the
  stirred-tank routing of sodium with Gapon dilution, the published
  land-use presets with their ranges, draws within the ranges and the
  absolute harvest export.

- Milestone M5 regional (`design/design.md`, section 6.3;
  `design/m5-regional-results.md`; scripts `dev/m5r_*.R`): process rates
  learned from climate, relief and parent material on 1678 KSSL pedons
  of California, Oregon and Washington (via labtaxa), with and without
  latent ages under a landform prior, validated on five spatial folds
  against the M5 chronosequence dPL, the default parameters and two
  regressions, and at known ages on the four USGS chronosequences of the
  region. Summary in
  [`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md).

- [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  gains `fit_age` and `age_sd`: the age of each profile is estimated
  with the rates, under a log-normal prior (as in
  [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md));
  the ages are returned in `$age`. A twin experiment in
  [`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
  recovers ages from a prior three times too old.

- v2 processes, all opt-in in
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)
  (`design/design.md`, section 4.10; checks in `dev/v2_run.R` and
  `design/v2-results.md`):

  - `"colour"`: Munsell value and chroma (moist) from organic carbon and
    iron oxides and their form
    ([`pg_munsell()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md);
    ten new parameters calibrated on measured horizons).
    [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
    reports `value_moist`, `chroma_moist` and their Munsell notation,
    and
    [`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)
    passes them to soilKey.
  - `"redox"`: reduction of iron oxides under a water table, Fe(II)
    transport and redox concentrations (new state `Fm`), integrated
    exactly
    ([`pg_redox_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_redox_operator.md),
    [`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md);
    six new parameters; budget `iron_lost`).
    [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
    gains `wt`, `wt_amp` and `wt_base`; horizons report `iron_conc` and
    `redox_conc_pct`, and soilKey pedons `redoximorphic_features_pct`.
  - `"decalcification"`: calcite solubility from soil CO2 and
    temperature
    ([`pg_soil_co2()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md),
    [`pg_calcite_solubility()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md),
    [`pg_calcite_front()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md);
    new parameters `d_co2`, `f_root`).
  - `"catena"`: profiles chained down a hillslope
    ([`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md),
    `pg_simulate(catena = )`) with lateral water
    ([`pg_catena_water()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)),
    lateral bases and soil creep; new parameters `k_creep`, `z_creep`,
    `f_lat`, `z_lat`; budgets `bases_lateral`, `soil_produced`,
    `soil_buried`, `soil_exported`.

- `pg_initial_state(calcite = )` takes one value per profile.

- The equations and examples of the v2 processes are in
  [`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)
  (value, chroma and redox),
  [`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
  (decalcification) and a new
  [`vignette("hillslope")`](https://hugomachadorodrigues.github.io/PedoGen/articles/hillslope.md)
  (catena); the new functions are in the pkgdown reference, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) labels the
  colour and redox columns.

- Documentation: ten vignettes, one per theme, with the equations of
  every process, figures and tables (getting started; carbon and
  bioturbation; weathering and clay; bases and pH; iron and colour;
  parameters and identifiability; inversion; learning rates;
  classification; land use), a runnable example on every help page, a
  rewritten README and a pkgdown configuration with a grouped reference.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method for
  simulations: depth profiles of any column of
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md),
  one line per profile.

- Milestone M6 (second part): land-use counterfactuals.
  [`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
  simulates soils under their native vegetation to the age of conversion
  and continues each under several land uses from the same state, in one
  batch; [`summary()`](https://rdrr.io/r/base/summary.html) compares
  their topsoil carbon, base saturation and pH, and
  [`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
  classifies every fork.
  [`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
  describes a land use (presets `"native"`, `"cropland"`, `"pasture"`)
  by its carbon input, decay, soil fauna, percolation, tillage, harvest
  export and liming.

- Tillage (`processes = "tillage"`, parameter `z_till`,
  [`pg_tillage_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)):
  the ploughed layer is homogenised every step, conserving mass.

- Harvest export (parameter `f_exp`, with biocycling; budget
  `bases_exported`): a share of the bases taken up by plants leaves the
  column instead of returning with the litter.

- `pg_simulate(start = )`: the age of the soil at the start of a run,
  added to the recorded times.

- With both biocycling and leaching,
  [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)
  now solves them as one step with the base saturation limit inside it
  (a linear complementarity problem, solved by active set). The split
  steps made the topsoil base saturation of old profiles depend on the
  number of steps; results with both processes change, the others do
  not.

- Milestone M6 (first part): taxonomic trajectories.
  [`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)
  describes simulated profiles as genetic horizons;
  [`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)
  turns them into soilKey pedons with simulated and assumed attributes
  and their provenance;
  [`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
  classifies them (WRB 2022, SiBCS, USDA);
  [`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)
  and
  [`pg_onset()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md)
  follow the classes of a profile through time.

- Base-cation leaching (`pg_simulate(processes = "leaching")`, opt-in):
  exchangeable bases released by weathering and leached down the profile
  by percolation;
  [`pg_cec()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)
  and
  [`pg_base_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md).
  New parameters `yb`, `cb`, `a_clay`, `a_om`. Simulated CEC and base
  saturation are reported by
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  and passed to soilKey.

- Biocycling of bases (`pg_simulate(processes = "biocycling")`, opt-in):
  roots take up exchangeable bases and litter returns them at the
  surface. New parameters `kb` and `zr`; budget `bases_cycled`. Bases
  above the CEC now move down to layers with room instead of leaving the
  column.

- Atmospheric deposition of bases into the surface layer (parameter
  `bdep`, default 0; budget `bases_deposited`): a floor of base
  saturation where weathering no longer supplies bases.

- Calcite (`processes = "carbonates"`, with `leaching`; state `Cc`):
  bases above the CEC move down with the water, which carries at most
  the calcite solubility (`c_cal`) times its flux; the flux falls with
  depth as roots take up the water, so calcite settles as a calcic
  horizon. Needs precipitation in the forcing (`pg_forcing(prec = )`).
  Calcareous layers have pH near `ph_cal`; horizons report `calcite` and
  `caco3_pct`, passed to soilKey.

- Exchangeable sodium (`processes = "sodium"`, with `leaching`; states
  `Na` and `Ns`): a share `f_na` of the weathered bases, carried by the
  water `s_na` times faster than the other bases and as salts up to
  `c_na` apart from the calcite limit, deposition `ndep`; budgets
  `sodium_released`, `sodium_deposited`, `sodium_leached`. Horizons
  report `na_cmol` and `esp_pct`; soilKey receives sodium. Sodium raises
  the pH above about `e_na` (35 % of the CEC) toward `ph_na` (10).

- Precipitation that varies between years: `pg_percolation(cv = )`
  averages the Turc percolation over lognormal years, and
  `pg_forcing(prec_cv = )` lets wet years wet the soil deeper and carry
  calcite and sodium salts further down.

- Base saturation enters the pH relation up to 99.5 %, as in its
  calibration.

- The hematite share ripens with soil age (new parameter `tau_hm`, 300
  kyr; `pg_hematite_fraction(age = )`).

- Illuviated clay carries its exchangeable bases (in proportion to the
  clay share of the CEC) when bases are simulated.

- pH (H2O) and exchangeable Al from the simulated exchange complex:
  [`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md),
  [`pg_exchangeable_al()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md),
  parameters `ph50`, `ph_slope`, `ph_al`. Horizons and soilKey pedons
  carry them, with the sum of exchangeable bases.

- Kaolinisation of clay (`pg_simulate(processes = "kaolinisation")`,
  opt-in): 2:1 clay turns into kaolinite (state `Kc`), lowering the CEC
  of old soils. Parameters `kk`, `a_kaol`; horizons report `kaolinite`
  and `kaolinite_frac`.

- Gibbsite (`processes = "gibbsite"`): kaolinite loses silica and turns
  into gibbsite (state `Gb`); parameters `kgb`, `a_gib`. Horizons report
  Ki (SiO2 / Al2O3 of the clay), `kaolinite_pct` and `gibbsite_pct`.

- Iron oxides (`processes = "iron_oxides"`): iron released by weathering
  is kept as oxides (state `Fo`), a share `fmo` of which moves with the
  mobilised clay (default 0.35); the hematite share depends on
  temperature and percolation (`yfe`, `t_hm`). Iron of resistant
  minerals such as magnetite (optional state `Fp`) turns into oxides at
  `rfe` times the weathering rate, that of fast-weathering ones such as
  volcanic glass (optional state `Fg`) at `rfg` times. Horizons report
  `fe_dcb_pct`, `hematite_pct` and a Munsell hue. All passed to soilKey.

- Package data: `usgs1590_horizons` gains pH (water), exchangeable
  cations, base saturation by sum of cations, oxalate Fe and Al, and the
  moist Munsell hue, value and chroma, and total Fe (`fe_total`); new
  `usgs1590_clay_minerals` (X-ray clay mineralogy, 0-3 classes).
  Dithionite Fe recorded as 0 (two Cowlitz River horizons) is missing.
  Base saturation counts missing exchangeable Na as 0 (Cowlitz River has
  none), so Cowlitz River now has base saturation. Honcut pH, recorded
  under a method the release leaves open (water or KCl), is taken as pH
  in water and flagged (`ph_h2o_assumed`). Total Ca, Mg, Na and K
  (`ca_total`, `mg_total`, `na_total`, `k_total`).

- Calibrated defaults from those data: `ph50` = 5.55, `ph_slope` = 0.50,
  `t_hm` = 14 degC; new parameters `hm_perc` (weight of percolation in
  the hematite fraction, default 0) and `w_gt` (reddening power of
  goethite relative to hematite, default 0.08): the Munsell hue follows
  hematite plus `w_gt` times goethite, and horizons report
  `goethite_pct` and `redness_pct`.

- Milestone M5: differentiable parameter learning across sites.
  [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  predicts rates from site covariates (linear or a small network) and
  fits them jointly to all profiles through the simulator;
  [`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
  predicts profiles at sites not used in the fit.
  `pg_fit_dpl(site_sd = )` adds a hierarchical prior: site deviations
  (summing to zero over sites) around the covariate trend.

- Milestone M4 (infrastructure): unit harmonisation
  ([`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)),
  percolation from climate
  ([`pg_percolation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md),
  Turc), parent material estimated in `pg_fit(fit_initial = )`,
  predictions from a fit
  ([`pg_predict_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)),
  and leave-one-profile-out validation against the classical
  chronofunction
  ([`pg_cv_chronosequence()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)).

- New datasets `usgs1590_profiles` and `usgs1590_horizons`: nine western
  US soil chronosequences (USGS Bulletin 1590, Rogness et al. 2024,
  CC0).

- [`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)
  gains a coarse-fragment correction.

- Milestone M3: continuous, differentiable age (`pg_simulate(steps = )`,
  one age per profile); observation operator
  ([`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md),
  [`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md));
  MAP fitting with shared and per-profile parameters and latent ages
  ([`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md));
  local identifiability analysis
  ([`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md))
  and the exact time-scale symmetry of the model
  ([`pg_time_symmetry()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md)).

- Milestone M2: weathering of primary minerals into clay (Arrhenius
  temperature dependence, exact integration) and clay illuviation
  (mobilisation driven by percolation, filtering operator), climatic
  forcings
  ([`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)),
  parent material
  ([`pg_initial_state()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)),
  switchable processes, mineral mass budget,
  [`pg_textural_ratio()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md).

- Milestone M1 prototype: two-pool soil organic carbon model with exact
  integration, implicit bioturbation, horizon-support weights,
  conversion to
  [`aqp::SoilProfileCollection`](https://ncss-tech.github.io/aqp/reference/SoilProfileCollection-class.html),
  and gradient tests.
