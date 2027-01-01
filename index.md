# PedoGen

**Differentiable models of soil formation in R.** Simulate how a soil
forms over thousands to millions of years, and learn the rates from
measured profiles by gradient descent.

[Get
started](https://hugomachadorodrigues.github.io/PedoGen/articles/PedoGen.html)
· [Your own
profiles](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.html)
· [All
functions](https://hugomachadorodrigues.github.io/PedoGen/reference/index.html)
· [Design and
evidence](https://github.com/HugoMachadoRodrigues/PedoGen/blob/main/design/design.md)

![Simulated soil from 500 years to one million: its colour, clay, base
saturation and pH by depth and age.](reference/figures/README-time.png)

Simulated soil from 500 years to one million: its colour, clay, base
saturation and pH by depth and age.

## The model

Each property \\(x\\) of the soil (carbon, clay, bases, iron and more)
follows a balance in depth \\(z\\) and time \\(t\\):

\\\[ \frac{\partial x}{\partial t} =
\underbrace{\frac{\partial}{\partial z}\left(D(z) \frac{\partial
x}{\partial z}\right)}\_{\text{mixing}} - \underbrace{\frac{\partial
F_x}{\partial z}}\_{\text{transport}} + \underbrace{S_x(x, \theta, T,
q)}\_{\text{gains and losses}} \\\]

with rates \\(\theta\\), temperature \\(T\\) and percolation \\(q\\). It
is written in [torch](https://torch.mlverse.org/), so the derivative of
any simulated property with respect to any rate, the climate or the age
comes from backpropagation.

## Learning from measured soils

The rates that best explain the measured horizons \\(y\\) minimise

\\\[ \mathcal{L}(u) = \sum\_{h} \frac{\left(\ln y\_{h} - \ln \hat
y\_{h}(u)\right)^2}{2\sigma^2} + \sum_k \frac{(u_k - u\_{k,0})^2}{2
\sigma\_{\mathrm{prior}}^2}, \qquad u = \ln \theta . \\\]

![Clay of a Ventura terrace before and after the fit, and the loss at
each step.](reference/figures/README-fit.png)

Clay of a Ventura terrace before and after the fit, and the loss at each
step.

Across many sites, the rates become a function of the soil-forming
factors, \\(u = g(\text{climate, relief}; w)\\), learned through the
simulator (differentiable parameter learning, [Tsai et
al. 2021](https://doi.org/10.1038/s41467-021-26107-z)).

## Tested on soils left out

![Predicted against measured clay and carbon, and the errors beside
those of a random forest.](reference/figures/README-test.png)

Predicted against measured clay and carbon, and the errors beside those
of a random forest.

Trained on 1678 pedons of California, Oregon and Washington and on dated
chronosequences. The forest interpolates a little better between pedons;
the process model carries clay to ages it has not seen.

| It can | It cannot yet |
|----|----|
| Fit rates, ages and parent material to profiles | Tell which soils of a region are sodic |
| Predict clay at ages outside the training | Tell rate from time without a dated soil |
| Improve subsoil carbon with a topsoil sample | Place calcite well in dry climates |
| Classify profiles in WRB, SiBCS and Soil Taxonomy | Match the clay of the oldest soils |

## Installation

Binary packages for Windows, macOS and Linux, with soilKey, from
[r-universe](https://hugomachadorodrigues.r-universe.dev):

\
[`install.packages`](https://rdrr.io/r/utils/install.packages.html)`(``"PedoGen"``, repos ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"https://hugomachadorodrigues.r-universe.dev"``,`\
`                                      ``"https://cloud.r-project.org"``)``)`\
`torch``::`[`install_torch`](https://torch.mlverse.org/docs/reference/install_torch.html)`(``)`` ``# once, downloads the torch libraries`

Or from GitHub, built from the source:

\
`# install.packages("remotes")`\
`remotes``::`[`install_github`](https://remotes.r-lib.org/reference/install_github.html)`(``"HugoMachadoRodrigues/PedoGen"``, build_vignettes ``=`` ``TRUE``)`

Classification needs soilKey (`install.packages("soilKey")`); horizon
tables become `SoilProfileCollection`s when
[aqp](https://ncss-tech.github.io/aqp/) is installed.

## A first simulation

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``2``, dz ``=`` ``0.05``)``            ``# 40 layers of 5 cm`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``1e4``, ``1e5``, ``3e5``)``                  ``# four profiles, one batch`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``, ``"bioturbation"``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``4``, kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``200``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``4``)``, processes ``=`` ``proc``)`\
\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc_pct"``, ``"clay_pct"``, ``"bs_pct"``, ``"ph_h2o"``)``)`\
[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``)``                            ``# horizon table or SoilProfileCollection`\
[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``sim``)``                         ``# one value per profile`

Gradients flow through the whole simulation:

\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`raw``$``kd``$``requires_grad_``(``TRUE``)`\
`tr`` ``<-`` `[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``100``)``)`\
`tr``$``backward``(``)`\
`raw``$``kd``$``grad``   ``# d textural ratio / d log kd`

## Processes and their equations

Carbon, weathering, illuviation and bioturbation run by default. The
others are switched on by name, `pg_simulate(processes = )`.

| Process | Equation | Solved |
|----|----|----|
| `carbon` | \\(\dot C_f = I(z) - k_f C_f,\quad \dot C_s = h k_f C_f - k_s C_s\\) | with its mixing |
| `radiocarbon` | \\(\dot R = F\_\mathrm{atm}(t) I - (k + \lambda\_{14}) R\\) | exactly |
| `bioturbation` | \\(\dot x = \partial_z\left(D_0 e^{-z/z_b} \partial_z x\right)\\) | implicitly |
| `weathering` | \\(\dot P = -k_w e^{-\frac{E_a}{R}\left(\frac1T-\frac1{T_0}\right)} e^{-z/z_w} P\\) | exactly |
| `illuviation` | \\(F_i = e^{-\phi \Delta z} (F\_{i-1} + M_i)\\) | exactly |
| `leaching` | \\(\dot B_i = y_b w_i + (F\_{i-1} - F_i)/\Delta z,\quad F_i = q c_b B_i/\mathrm{CEC}\_i\\) | implicitly |
| `biocycling` | \\(\dot B_i = -k_i B_i + \omega_i \sum_j k_j B_j \Delta z\\) | with leaching |
| pH, from the bases | \\(pH = pH\_{50} + s \log\_{10} \left( BS / (1 - BS) \right)\\) | closed form |
| `carbonates`, `decalcification` | \\(c(z) = c\_\mathrm{cal} e^{-0.015 (T-10)} (p\_{\mathrm{CO_2}}/0.01)^{1/3}\\) | closed form |
| `iron_oxides`, `colour` | \\(f\_\mathrm{hm} = \left(1 + e^{-(T - T\_\mathrm{hm})/3}\right)^{-1}\left(1 - e^{-t/\tau\_\mathrm{hm}}\right)\\) | closed form |
| `redox` | \\(F(t + \Delta t) = e^{\mathbf Q \Delta t}F(t)\\) | matrix exponential |

Also `kaolinisation`, `gibbsite`, `sodium`, `capillary`, `fine_clay`,
`slow_minerals`, `tillage`, `erosion` and hillslopes: see the [design
document](https://github.com/HugoMachadoRodrigues/PedoGen/blob/main/design/design.md).

## Every function has its article

The equation, the symbols with their units, a figure, a table, numerical
checks and the references.

| Group | Articles |
|----|----|
| Simulation | [`grid`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_grid.html), [`params`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_params.html), [`param_table`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_param_table.html), [`param_sources`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_param_sources.html), [`forcing`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_forcing.html), [`percolation`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_percolation.html), [`initial_state`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_initial_state.html), [`simulate`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_simulate.html) |
| Outputs | [`as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_as_horizons.html), [`plot.pg_sim`](https://hugomachadorodrigues.github.io/PedoGen/articles/plot.pg_sim.html), [`stock`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_stock.html), [`mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_mineral_mass.html), [`textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_textural_ratio.html) |
| Carbon and bioturbation | [`carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_carbon_input_profile.html), [`carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_carbon_step.html), [`doc_operator`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_doc_operator.html), [`carbon_operator`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_carbon_operator.html), [`aggregate_release`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_aggregate_release.html), [`radiocarbon`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_radiocarbon.html), [`atm14c`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_atm14c.html), [`diffusion_operator`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_diffusion_operator.html), [`apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_apply_transport.html) |
| Weathering and clay | [`weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_weathering_rate.html), [`weathering_step`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_weathering_step.html), [`illuviation_operator`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_illuviation_operator.html), [`illuviation_step`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_illuviation_step.html) |
| Exchange complex and soil reaction | [`cec`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_cec.html), [`base_saturation`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_base_saturation.html), [`ph`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_ph.html), [`exchangeable_al`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_exchangeable_al.html), [`deposition`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_deposition.html) |
| Carbonates, decalcification and salts | [`soil_co2`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_soil_co2.html), [`calcite_solubility`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_calcite_solubility.html), [`calcite_front`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_calcite_front.html), [`capillary_input`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_capillary_input.html), [`drainage_water_table`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_drainage_water_table.html) |
| Iron, colour and redox | [`munsell`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_munsell.html), [`saturation`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_saturation.html), [`redox_operator`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_redox_operator.html) |
| Hillslopes | [`catena`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_catena.html), [`catena_water`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_catena_water.html) |
| Parameters and identifiability | [`constrain`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_constrain.html), [`unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_unconstrain.html), [`sensitivity`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_sensitivity.html), [`time_symmetry`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_time_symmetry.html) |
| Observations and inversion | [`harmonize`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_harmonize.html), [`horizon_weights`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_horizon_weights.html), [`obs_design`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_obs_design.html), [`observe`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_observe.html), [`fit`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit.html), [`predict_fit`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_predict_fit.html), [`cv_chronosequence`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_cv_chronosequence.html) |
| Learning rates from soil-forming factors | [`fit_dpl`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit_dpl.html), [`predict_dpl`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_predict_dpl.html), [`parent_clay`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_parent_clay.html), [`topsoil_input`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_topsoil_input.html) |
| Classification and taxonomic trajectories | [`horizonate`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_horizonate.html), [`as_pedons`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_as_pedons.html), [`classify`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_classify.html), [`trajectory`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_trajectory.html), [`onset`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_onset.html) |
| Land use | [`land_use`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use.html), [`land_use_ranges`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use_ranges.html), [`land_use_draws`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use_draws.html), [`counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_counterfactual.html), [`summary.pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/articles/summary.pg_counterfactual.html), [`tillage_operator`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_tillage_operator.html), [`erosion_operator`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_erosion_operator.html), [`erosion_apply`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_erosion_apply.html) |

## Guides

| Guide | You learn to |
|----|----|
| [Getting started](https://hugomachadorodrigues.github.io/PedoGen/articles/PedoGen.html) | Build a column, run it, read its horizons and gradients |
| [Your own profiles](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.html) | Go from CSV files to a fitted model, an age and a land-use change |
| [Carbon and bioturbation](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.html) | Follow carbon and its radiocarbon with depth |
| [Weathering and clay](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.html) | Form a textural B horizon, kaolinite and gibbsite |
| [Bases and pH](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.html) | Leach bases, acidify, move calcite and sodium |
| [Iron and colour](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.html) | Redden a soil, or gley it |
| [Hillslope](https://hugomachadorodrigues.github.io/PedoGen/articles/hillslope.html) | Simulate a catena |
| [Parameters and identifiability](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.html) | Know which rates the data can tell |
| [Inversion](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.html) | Fit rates to the USGS chronosequences |
| [Learning rates](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.html) | Learn rates from climate across sites |
| [Classification](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.html) | Name the soil in WRB, SiBCS and Soil Taxonomy, along time |
| [Land use](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.html) | Compare a soil with itself under another use |

## Data

The package ships the soil data of USGS Bulletin 1590 ([Rogness et al.
2024](https://doi.org/10.5066/P1LNNTHH), public domain): 119 profiles
and 765 horizons of western US chronosequences, from modern to 3 Myr,
with particle size, organic carbon, bulk density, exchangeable cations,
pH, iron and colour.

## Citation

`citation("PedoGen")` gives the reference to cite. Each release is
archived on Zenodo:
[10.5281/zenodo.25297646](https://doi.org/10.5281/zenodo.25297646) cites
all versions, and each version has its own DOI, listed there.

## Status

Version 0.3.0. The interface may still change;
[NEWS](https://hugomachadorodrigues.github.io/PedoGen/news/) lists what
is new. The results of 0.2.0 do not change; those of 0.1.0 do.
