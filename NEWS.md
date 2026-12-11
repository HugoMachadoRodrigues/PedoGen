# PedoGen 0.0.0.9000

* Milestone M6 (first part): taxonomic trajectories. `pg_horizonate()`
  describes simulated profiles as genetic horizons; `pg_as_pedons()`
  turns them into soilKey pedons with simulated and assumed attributes
  and their provenance; `pg_classify()` classifies them (WRB 2022, SiBCS,
  USDA); `pg_trajectory()` and `pg_onset()` follow the classes of a profile
  through time.
* Base-cation leaching (`pg_simulate(processes = "leaching")`, opt-in):
  exchangeable bases released by weathering and leached down the profile
  by percolation; `pg_cec()` and `pg_base_saturation()`. New parameters
  `yb`, `cb`, `a_clay`, `a_om`. Simulated CEC and base saturation are
  reported by `pg_as_horizons()` and passed to soilKey.

* Milestone M5: differentiable parameter learning across sites.
  `pg_fit_dpl()` predicts rates from site covariates (linear or a small
  network) and fits them jointly to all profiles through the simulator;
  `pg_predict_dpl()` predicts profiles at sites not used in the fit.
  `pg_fit_dpl(site_sd = )` adds a hierarchical prior: site deviations
  (summing to zero over sites) around the covariate trend.

* Milestone M4 (infrastructure): unit harmonisation (`pg_harmonize()`),
  percolation from climate (`pg_percolation()`, Turc), parent material
  estimated in `pg_fit(fit_initial = )`, predictions from a fit
  (`pg_predict_fit()`), and leave-one-profile-out validation against the
  classical chronofunction (`pg_cv_chronosequence()`).
* New datasets `usgs1590_profiles` and `usgs1590_horizons`: nine western US
  soil chronosequences (USGS Bulletin 1590, Rogness et al. 2024, CC0).
* `pg_harmonize()` gains a coarse-fragment correction.

* Milestone M3: continuous, differentiable age (`pg_simulate(steps = )`,
  one age per profile); observation operator (`pg_obs_design()`,
  `pg_observe()`); MAP fitting with shared and per-profile parameters and
  latent ages (`pg_fit()`); local identifiability analysis
  (`pg_sensitivity()`) and the exact time-scale symmetry of the model
  (`pg_time_symmetry()`).

* Milestone M2: weathering of primary minerals into clay (Arrhenius
  temperature dependence, exact integration) and clay illuviation
  (mobilisation driven by percolation, filtering operator), climatic
  forcings (`pg_forcing()`), parent material (`pg_initial_state()`),
  switchable processes, mineral mass budget, `pg_textural_ratio()`.

* Milestone M1 prototype: two-pool soil organic carbon model with exact
  integration, implicit bioturbation, horizon-support weights, conversion to
  `aqp::SoilProfileCollection`, and gradient tests.
