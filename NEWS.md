# PedoGen 0.0.0.9000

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
