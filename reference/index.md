# Package index

## Simulation

Set up a column, its parameters and climate, and run it.

- [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)
  : Vertical grid of a simulated soil column
- [`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
  [`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
  : Parameters of the soil formation model
- [`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)
  : Sources of the parameter defaults
- [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  : Climatic forcing of simulated profiles
- [`pg_percolation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)
  : Annual percolation from climate
- [`pg_initial_state()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)
  : Initial state of a soil column (fresh parent material)
- [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)
  : Simulate soil profile formation

## Outputs

Read simulated profiles as horizons, stocks and gradients.

- [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  : Convert a simulation to horizon data
- [`plot(`*`<pg_sim>`*`)`](https://hugomachadorodrigues.github.io/PedoGen/reference/plot.pg_sim.md)
  : Plot simulated depth profiles
- [`pg_stock()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)
  : Carbon stock of simulated profiles
- [`pg_mineral_mass()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)
  : Mineral mass of simulated profiles
- [`pg_textural_ratio()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)
  : Textural gradient of simulated profiles

## Carbon and bioturbation

- [`pg_carbon_input_profile()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)
  : Vertical distribution of carbon input
- [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
  : One time step of the two-pool carbon model
- [`pg_doc_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md)
  : Downward transport and sorption of dissolved organic carbon
- [`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)
  : Decay and bioturbation of the carbon pools, solved together
- [`pg_aggregate_release()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md)
  : Release of aggregate-occluded carbon by the plough
- [`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)
  : Radiocarbon of the soil carbon
- [`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)
  : Radiocarbon of the atmosphere
- [`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)
  : Implicit operator for vertical diffusion (bioturbation)
- [`pg_apply_transport()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)
  : Apply a transport operator to a batched state

## Weathering and clay

- [`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)
  : Weathering rate of primary minerals in each layer
- [`pg_weathering_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)
  : One time step of weathering
- [`pg_illuviation_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)
  : Clay illuviation operators
- [`pg_illuviation_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md)
  : One time step of clay illuviation

## Exchange complex and soil reaction

- [`pg_cec()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)
  : Cation exchange capacity of simulated layers
- [`pg_base_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)
  : Base saturation of simulated layers
- [`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)
  : pH of simulated layers
- [`pg_exchangeable_al()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)
  : Exchangeable aluminium of simulated layers
- [`pg_deposition()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)
  : Atmospheric deposition from the rainfall and the distance to the
  coast

## Carbonates, decalcification and salts

Calcite solubility from soil CO2 and temperature, the depth of the
front, and salts brought up from a shallow water table.

- [`pg_soil_co2()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md)
  : CO2 of the soil air
- [`pg_calcite_solubility()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md)
  : Solubility of calcite in the soil water
- [`pg_calcite_front()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md)
  : Depth of the decalcification front
- [`pg_capillary_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md)
  : Salts brought up from a shallow water table
- [`pg_drainage_water_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)
  : Water-table depth from the drainage class

## Iron, colour and redox

Munsell value and chroma, the water table and the redox operator.

- [`pg_munsell()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md)
  : Munsell value and chroma of simulated layers
- [`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)
  : Share of the year each layer is saturated
- [`pg_redox_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_redox_operator.md)
  : Redox operators: reduction and redistribution of iron oxides

## Hillslopes

Profiles chained down a hillslope, with lateral water, bases and soil
creep.

- [`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)
  : A hillslope of chained profiles (catena)
- [`pg_catena_water()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)
  : Water routed down a catena

## Parameters and identifiability

- [`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
  [`pg_constrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
  : Move parameters between the physical and the unconstrained scale
- [`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
  : Local identifiability of parameters
- [`pg_time_symmetry()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md)
  : Time-scale symmetry direction

## Observations and inversion

Compare simulations with measured horizons and fit rates.

- [`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)
  : Harmonise horizon data to model units
- [`pg_horizon_weights()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md)
  : Weights that average grid layers over observed horizons
- [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
  : Observation design for horizon data
- [`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)
  : Simulated values at observed horizons
- [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
  : Fit model parameters to observed profiles
- [`pg_predict_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)
  : Simulate observed horizons with fitted parameters
- [`pg_cv_chronosequence()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)
  : Leave-one-profile-out validation on a chronosequence

## Learning rates from soil-forming factors

- [`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
  : Learn rates from soil-forming factors across sites (dPL)
- [`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
  : Predict profiles at new sites with a fitted dPL model
- [`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)
  : Clay of the parent material of new profiles
- [`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)
  : Carbon input of new profiles from their measured carbon

## Classification and taxonomic trajectories

- [`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)
  : Describe simulated profiles as genetic horizons
- [`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)
  : Simulated profiles as soilKey pedons
- [`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
  : Classify simulated profiles
- [`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)
  : Taxonomic trajectory of a profile
- [`pg_onset()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md)
  : Age range of each class along a trajectory

## Land use

- [`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)
  : Land use of a counterfactual
- [`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
  : Published ranges of the land-use settings
- [`pg_land_use_draws()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)
  : Land uses drawn within the published ranges
- [`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
  : Land-use counterfactuals
- [`summary(`*`<pg_counterfactual>`*`)`](https://hugomachadorodrigues.github.io/PedoGen/reference/summary.pg_counterfactual.md)
  : Summarise land-use counterfactuals
- [`pg_tillage_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)
  : Operator for tillage (mixing of the ploughed layer)
- [`pg_erosion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)
  [`pg_erosion_apply()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)
  : Surface erosion operator

## Data

- [`usgs1590_profiles`](https://hugomachadorodrigues.github.io/PedoGen/reference/usgs1590_profiles.md)
  [`usgs1590_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/usgs1590_profiles.md)
  [`usgs1590_clay_minerals`](https://hugomachadorodrigues.github.io/PedoGen/reference/usgs1590_profiles.md)
  : Soil chronosequences of the western United States (USGS Bulletin
  1590)
