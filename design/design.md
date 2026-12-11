# PedoGen — design document

Status: draft v0.1 (2026-12-10). This document is the contract for the code:
every process, unit and numerical choice in `R/` should be traceable to a
section here. Decisions that change it are logged in the last section.

## 1. Goal

Build process-based models of soil profile formation that are differentiable
end to end, so that:

1. process rates can be **estimated from observed profiles by gradient
   descent** (inverse modelling), instead of the manual, sensitivity-guided
   calibration used today for SoilGen-type models;
2. rates can be **predicted from soil-forming factors** by a neural network
   trained through the process model on thousands of profiles
   (differentiable parameter learning, dPL — Tsai et al. 2021; Feng et al.
   2022, transferred from hydrology to pedology);
3. simulated profiles are ordinary `aqp::SoilProfileCollection` objects, so a
   simulated profile can be classified (e.g. with soilKey) at any time step —
   giving **taxonomic trajectories**: when did this profile become an Argissolo?

Non-goals for v1: lateral (hillslope) transport, full geochemistry, landscape
evolution. These are v2+.

## 2. The scientific problem we must solve: soil age

For most profiles the age is unknown, and rate × time is not identifiable from
a single profile: a young profile with fast processes looks like an old one
with slow processes. Strategy:

- **Anchor** on chronosequences with known ages (e.g. USGS Bulletin 1590,
  western US, modern to ~300 ka; global syntheses of chronosequences).
- Elsewhere treat **age as a latent variable** with a prior from geology /
  geomorphic surface age, estimated jointly with rates.
- Rates are shared across profiles through the parameter network (dPL), which
  is what breaks the rate–age degeneracy at scale.

Identifiability is tested on synthetic profiles (twin experiments) before any
real data are used (milestone M3).

## 3. Spatial and temporal discretisation

- 1D vertical column, `N` layers of fixed thickness `dz` (default 0.02 m to
  2 m, `N = 100`). Layer `i` spans `[(i-1) dz, i dz]`; depth `z_i` is the
  layer midpoint.
- Batched: every state tensor has shape `[B, N]` (B profiles simulated in
  parallel, each with its own parameters). This is what makes dPL possible.
- Time step `dt` in years (default 10 yr). Operator splitting per step:
  1. sources (input),
  2. reactions, integrated **exactly** (exponential decay), so stability does
     not depend on `dt`;
  3. vertical transport (bioturbation; later percolation), integrated
     **implicitly** (backward Euler), unconditionally stable.
- Splitting is first-order in `dt`; the error is checked against reference
  runs with small `dt` in the tests.

Rationale: explicit diffusion needs `dt <= dz^2 / (2 D)`; with `dz = 2 cm` and
`D = 10 cm^2/yr` that is 0.2 yr, i.e. 50 000 steps per 10 kyr, too many to
back-propagate through. Implicit + exact reactions allow `dt = 10 yr`.

## 4. Processes

### 4.1 Soil organic carbon (v0 — implemented first)

State: fast pool `Cf` and slow pool `Cs` [kg C m^-3].

- Input: `I(z) = I_tot * exp(-z / lambda) / lambda`, normalised over the
  column so that the integral equals `I_tot` [kg C m^-2 yr^-1].
- Decay: `dCf/dt = I - kf Cf`, `dCs/dt = h kf Cf - ks Cs`.
  `h` is the humification fraction; `(1 - h) kf Cf` is respired.
- Environmental modifiers (temperature, moisture) multiply `kf`, `ks`; in v0
  they are constant per profile and folded into the rates.

### 4.2 Bioturbation (v0)

Diffusive mixing of every state variable:
`dC/dt = d/dz ( D(z) dC/dz )`, `D(z) = D0 exp(-z / zb)`.
Zero-flux at the surface and at the base: mixing only moves mass.

### 4.3 Weathering and neoformation of clay (M2)

State: weatherable primary minerals `P` and clay `Cl` [kg m^-3].

    dP/dt  = -kw(z, T) P
    dCl/dt =  y kw(z, T) P            (+ illuviation, + mixing)
    kw(z, T) = kw * exp(-Ea / R * (1 / T - 1 / Tref)) * exp(-z / zw)

- `y` is the clay yield: the mass fraction of weathered primary minerals
  that becomes clay; `(1 - y)` leaves the column in solution.
- The Arrhenius factor uses the mean annual temperature `T` (a forcing),
  `Tref = 283.15 K` (10 °C); `Ea` is a parameter (default 60 kJ mol^-1).
- `exp(-z / zw)` represents the decrease of weathering intensity with depth
  (less water and acidity, more protection).
- Integrated exactly per step: `P1 = P0 exp(-kw dt)`, `Cl += y (P0 - P1)`.

### 4.4 Clay illuviation (M2)

Within each time step (an annual-scale percolation pulse):

1. **Mobilisation** (dispersion): each layer releases
   `M_i = Cl_i (1 - exp(-kd_i dt))`, with
   `kd_i = kd * (q / q_ref) * exp(-z_i / zd)`. `q` is the annual
   percolation (a forcing, m yr^-1), `q_ref = 0.3 m yr^-1`. Mobilisation is
   strongest at the surface: this creates the eluvial (E/A) zone.
2. **Transport and filtering**: suspended clay moves down layer by layer;
   each layer retains a fraction `r = 1 - exp(-phi dz)` of what passes
   through it (`phi`, filter coefficient, m^-1, as in SoilGen). With
   `F_0 = 0` and `s = 1 - r`:

       F_i = s (F_{i-1} + M_i)          (flux leaving layer i)
       D_i = F_{i-1} + M_i - F_i        (clay deposited in layer i)

   Clay leaving the base, `F_N`, is lost from the column.
3. Because `phi` is constant in time, the recursion is a fixed lower
   triangular linear map, `F = T M` with
   `T_ij = s^(i - j + 1)` for `j <= i`. `T` is built once per simulation
   (like the diffusion operator), so the step is a batched matrix product:
   no loop over layers, exact, and mass conserving
   (`sum D + F_N = sum M`).

Clay-dependent filtering (a positive feedback that sharpens Bt horizons,
`phi = phi(Cl)`) would make `T` change every step; it is left for v2.

### 4.4.1 Order of processes within a step

carbon (input + decay) → weathering → illuviation → leaching (opt-in) →
bioturbation.
Bioturbation mixes every state variable, so it competes with illuviation:
strong mixing erases textural contrast, as observed in the field.

### 4.4.2 Simplifications (M2)

- Layer volumes are fixed: weathering losses and clay gains do not change
  layer thickness or bulk density (no collapse or dilation). Clay content
  in percent is reported with a constant fine-earth density `rho`
  (default 1400 kg m^-3). Tracking the fine-earth mass explicitly is a v2
  item.
- Temperature and percolation are constant per profile (no climate
  history yet). A time-varying forcing is a straightforward extension
  because every process is applied step by step.

### 4.5 Base-cation leaching (M6)

State: exchangeable base cations `Bx` [molc m^-3]. Opt-in process
(`processes = "leaching"`), run after illuviation and before bioturbation
(which mixes `Bx` with the other states).

    CEC = 0.01 (a_clay Cl + a_om C)              [molc m^-3]
    BS  = Bx / CEC
    F_i = q cb BS_i                              [molc m^-2 yr^-1]
    dBx_i/dt = yb w_i + (F_{i-1} - F_i) / dz,   F_0 = 0

- `a_clay`, `a_om` [cmolc kg^-1]: exchange capacity of clay and organic
  carbon (defaults 40 and 300); CEC follows the simulated clay and carbon.
- `w_i`: primary-mineral mass weathered in the step (exact, from 4.3);
  `yb` [molc kg^-1]: base cations it releases (default 2, feldspar-rich
  rock).
- `F_i`: the percolating water (`q`, the same forcing as illuviation)
  leaves each layer with a base concentration proportional to the layer's
  base saturation, `cb` [molc m^-3] at full saturation. What leaves a layer
  enters the one below and is re-adsorbed, so a depletion front moves down
  with time: the mechanism of the Alfisol-to-Ultisol transition.
- Integration: backward Euler with the CEC at the start of the step. The
  system is lower bidiagonal (a layer depends only on itself and the layer
  above), solved exactly for the batch with a triangular solve;
  unconditionally stable and conservative. Bases above the CEC (`BS > 1`)
  leave the column (`bases_leached`, with the flux through the base).
- Initial state: fully saturated parent material (`Bx = CEC`) unless given.

Simplifications: bases are not carried with illuviated clay (CEC moves, `Bx`
stays, so illuviation lowers the base saturation of the eluvial zone and
raises it in the Bt); no biocycling (plants pump bases to the surface);
no pH, exchangeable Al or cation selectivity (the classification keys that
need them get them from assumptions, section 6.4); `a_clay` is constant
(no kaolinisation lowering the activity of old clay).

### 4.6 v2 candidates

pH and exchangeable Al; biocycling of bases; clay-mineral transformation
(activity of clay); decalcification; lateral transport on hillslopes
(catena).

## 5. Parameters

All parameters are stored unconstrained and mapped to their physical range:
positive rates via `exp()` (log-parameters), fractions via `sigmoid()`.
This keeps gradient descent free of constraints and makes the dPL network's
output layer trivial. Each process documents its parameters, units, prior
range and literature source in its roxygen block.

## 6. Comparing simulations with observations

Observations are horizons with arbitrary `[top, bottom]`. The model state is
on a fixed grid. The comparison operator averages the simulated layers over
each observed horizon, weighting by overlap length (`pg_horizon_weights()`).
This respects the measurement support — the same idea as the equal-area
spline — and is linear, hence differentiable and cheap.

Loss (v1): weighted squared error per variable, on transformed scales
(log for SOC), plus priors on parameters and age.

## 6.1 Identifiability (M3)

### Time-scale symmetry

Every time-dimensional parameter enters the model only as a product with
time: carbon input `I_tot`, decay rates `kf`, `ks`, bioturbation `D0`,
weathering `kw`, mobilisation `kd` (percolation enters through `kd`).
Scaling all of them by `c` and the age by `1 / c` leaves every profile
unchanged — exactly, also in the discrete scheme, because each step depends
on `k * dt` only. In log space this is a null direction of the Fisher
information:

    d(log I_tot, log kf, log ks, log D0, log kw, log kd) = +1
    d(log age) = -1

Consequence: **from profiles alone, the absolute time scale is not
identifiable.** Rates are identifiable only relative to each other unless
one anchor fixes the scale:

- known age (chronosequences, dated surfaces),
- one known rate (e.g. carbon input from NPP, decay from incubations),
- a clock observed in the profile (future: radiocarbon, cosmogenic nuclides).

This is a theorem of the model, not a numerical accident, and it frames the
whole calibration strategy (M4, M5).

### Continuous, differentiable age

To estimate age by gradient, the number of steps is fixed and the step
length is per profile: `dt_b = age_b / n_steps` (time rescaling). All
operators are built from `dt_b`, so the simulation is a smooth function of
age. `pg_simulate(steps = n)` switches to this mode; `years` may then be a
tensor with gradient.

### Tools

- `pg_observe()`: horizon means of simulated variables at observed
  horizons (the support operator of section 6).
- `pg_fit()`: maximum a posteriori fit by Adam of selected parameters,
  shared across profiles or local to each profile (age is local), with
  Gaussian errors on log observations and Gaussian priors on the
  unconstrained scale.
- `pg_sensitivity()`: Jacobian of the log observations with respect to the
  unconstrained parameters (log age included), Fisher information,
  eigen-decomposition, collinearity index (Brun et al. 2001) and the
  implied posterior correlations.

### Experiments (twin, synthetic)

- **E1** local identifiability at the default parameters: which
  parameters and combinations are informed by SOC, by clay, by both; with
  age known and unknown.
- **E2** single profile: recovery from random starts with known age vs
  latent age.
- **E3** chronosequence: profiles of different, known ages sharing rates;
  how many ages are needed to recover the time scale.

## 6.2 Inversion on chronosequences (M4)

A chronosequence is the natural anchor of section 6.1: profiles on the same
parent material and climate, with independently dated surfaces. Rates are
shared by all profiles of a chronosequence; ages are known (or tightly
constrained); parent material is estimated.

### Data

First target: the USGS Bulletin 1590 data release (Rogness et al. 2024,
doi:10.5066/P1LNNTHH, CC0): seven western US chronosequences (Colorado,
Cowlitz, Kane Fans, Merced, Rock Creek, Ventura and one more), modern to
~300 ka, with horizon depths, particle size, bulk density and organic
carbon. Raw files go to `data-raw/usgs-bulletin-1590/` (not shipped);
`data-raw/usgs_bulletin_1590.R` will build a tidy table.

### Harmonisation

- `soc` and `clay` in kg m^-3 from mass percentages and bulk density:
  `x [kg m-3] = x [%] / 100 * BD [g cm-3] * 1000`. Missing bulk density is
  filled with the profile median, then the chronosequence median; filled
  values are flagged.
- Percolation from mean annual precipitation and temperature with Turc's
  actual evapotranspiration, `AET = P / sqrt(0.9 + P^2 / L^2)`,
  `L = 300 + 25 T + 0.05 T^3` (mm), `perc = P - AET`.
- Parent material: initial clay and weatherable primary minerals are
  shared unknowns of the chronosequence (`pg_fit(fit_initial = )`), with
  priors centred on the youngest profile / deepest horizons.

### Validation

Leave-one-profile-out: fit on all profiles but one, predict the held-out
profile at its age. Baseline: the classical chronofunction, a per-depth
linear regression of log property on log age across the training profiles.
The mechanistic model must beat the chronofunction to be worth its
complexity, especially when predicting the oldest or youngest profile
(extrapolation in age).

### Cross-site comparison

Rates fitted per chronosequence, set against climate (MAT, percolation),
are the first empirical look at the parameter-learning problem of M5.

## 6.3 Differentiable parameter learning across sites (M5)

M4 fits one rate set per chronosequence, so it cannot predict a site it has
not seen. M5 replaces per-site rates by functions of soil-forming factors,
fitted jointly to all sites through the simulator (dPL, Tsai et al. 2021):

    theta_k(site) = theta_k0 + g_k(x_site; w),   x = (MAT, log MAP), standardised

- `g` is linear (`hidden = 0`, interpretable slopes) or a one-hidden-layer
  tanh network (`hidden > 0`). Only the rates that differ between sites in
  M4 are learned (`learn`, default `ks`, `kw`, `kd`, `D0`); depth
  parameters (`lambda`, `zb`, `phi`) are shared globally.
- Climate also enters through the physics: site temperature in the
  Arrhenius factor of weathering, Turc percolation in illuviation. With
  percolation physical, `kd` is no longer an effective rate.
- Parent material is site-specific but observable: initial clay of a site
  is centred on its youngest, deepest horizon times a global learned
  factor; initial primary minerals are global. A new site therefore needs
  no fitted quantity, only its climate, ages and one young profile.
- Priors: Gaussian on intercepts (sd `prior_sd`) and weights (sd
  `weight_sd`, shrinkage towards no climate effect).

### Validation: leave one chronosequence out

Fit on all sites but one; predict every profile of the held-out site from
its climate and ages. Baselines:

1. **Global physics**: the same model with no learned climate effect
   (`hidden = 0`, weights fixed at 0): climate acts only through Arrhenius
   and percolation.
2. **Pooled chronofunction**: per-depth regression of log property on
   log age, MAT and log MAP across the training sites.

Data: the five non-calcareous USGS chronosequences (Cowlitz River,
Colorado alpine gneiss, Honcut, Merced, Ventura), spanning -3.8 to 16.7
degC and 300 to 1375 mm. Five sites are few for learning a function; this
is a proof of concept, and the design scales to KSSL-sized data.

## 6.4 Taxonomic trajectories (M6)

A simulated profile is a stack of thin layers; a classification key reads
genetic horizons (the WRB argic clay increase is tested across at most
15 cm of transition, so a smooth gradient cut into 5 cm layers never
passes). Classification therefore goes through a description step:

1. **Horizonation** (`pg_horizonate()`): each profile is segmented into
   `k` contiguous horizons of at least `min_thickness` by optimal 1-D
   segmentation (dynamic programming, least squares on standardised log
   clay and log organic carbon); each horizon takes the mean of its layers
   (mass-conserving). `k = 5` by convention; results are reported for
   several `k`.
2. **Pedons** (`pg_as_pedons()`): horizons become `soilKey::PedonRecord`s.
   Clay and organic carbon are simulated (provenance `inferred_prior`);
   every other attribute a key reads is given in `static` (a value, one
   per horizon, or a function of the horizons) and recorded as
   `user_assumed`, so that the evidence grade shows it. Site attributes
   (moisture and temperature regimes) go in `site`.
3. **Classification** (`pg_classify()`): WRB 2022, SiBCS and USDA keys of
   soilKey, plus named diagnostics (e.g. `argic`, `B_textural`).
4. **Trajectory** (`pg_trajectory()`, `pg_onset()`): one profile
   simulated at a vector of ages in one batch (time rescaling, `steps` per
   age) and classified at each; `pg_onset()` gives the age range of each
   class.

Validation (`dev/m6_trajectories.R`): the four M4 chronosequences, with
their M4 rates, against the published USDA taxa and the Bt designations of
the observed profiles, and against soilKey applied to the observed clay and
carbon with the same assumptions. soilKey is in Suggests.

## 7. Software architecture

- `R/params.R` — parameter sets, transforms, defaults.
- `R/grid.R` — column grid, horizon weights.
- `R/transport.R` — implicit diffusion operator.
- `R/carbon.R` — SOC input and exact decay.
- `R/simulate.R` — the time loop, history recording, mass diagnostics.
- `R/spc.R` — conversion to/from `aqp::SoilProfileCollection` (Suggests).
- `R/clay.R` (weathering, illuviation), `R/fit.R` (MAP fitting), `R/dpl.R`
  (parameter learning), `R/trajectory.R` (horizonation, soilKey
  classification, taxonomic trajectories), `R/tensor.R` (tensors from R data).

Each process is a pure function of `(state, params, dt)` returning the new
state; composition happens in `simulate`. Pure functions over `nn_module`s
keep the numerics testable in isolation; `nn_module` wrappers come with dPL.

## 8. Testing strategy

1. **Mass conservation**: change in stock = input − respiration, to
   floating-point precision, every step.
2. **Analytic solutions**: first-order decay; two-pool steady state
   (`sum Cf = I_tot / kf`, `sum Cs = h I_tot / ks`, independent of mixing);
   diffusion preserves mass and converges to uniform.
3. **Gradient check**: autograd vs central finite differences, in float64.
4. **Convergence in `dt`**: splitting error shrinks as `dt` shrinks.

## 9. Milestones

- **M1** Prototype SOC + bioturbation; measure cost of a gradient through
  10 000 steps. Decides whether the core stays in torch for R. Done.
- **M2** Full forward model (weathering, illuviation), tests, comparison with
  SoilGen behaviour. Done.
- **M3** Identifiability (synthetic twin experiments, latent age). Done.
- **M4** Inversion on chronosequences with known ages. Done.
- **M5** dPL across chronosequences (rates from climate), leave one site
  out. Done. Next: regional dPL on KSSL (via labtaxa), latent age.
- **M6** Applications: taxonomic trajectories with soilKey (first part,
  ← current), land-use counterfactuals; package release; papers.

## 10. Decision log

- 2026-12-10 — Core in torch for R, pending the M1 benchmark.
- 2026-12-10 — Splitting: exact reactions + implicit transport, `dt = 10 yr`
  default.
- 2026-12-10 — States batched `[B, N]` from day one.
- 2026-12-11 — M2: weathering integrated exactly; illuviation as a
  precomputed lower-triangular filtering operator (constant `phi`);
  temperature and percolation are forcings, not parameters; processes can be
  switched on/off in `pg_simulate(processes = ...)`.
- 2026-12-11 — M1 benchmark (`dev/benchmark_m1.R`, Apple M1 Max, 100
  layers, carbon + bioturbation). CPU float64, 10 kyr:
  | B | steps | forward (s) | backward (s) |
  |---|---|---|---|
  | 1 | 1 000 | 4.5 | 0.5 |
  | 64 | 1 000 | 6.6 | 5.5 |
  | 256 | 1 000 | 14.2 | 14.7 |
  | 1 | 10 000 | 25.6 | 3.0 |
  | 256 | 10 000 | 153 | 212 |
  The forward pass is dominated by per-step R/torch dispatch overhead
  (~4.5 ms per step), so batching profiles is almost free and `dt` should be
  as large as accuracy allows (the exact/implicit schemes allow 10-50 yr).
  MPS (Apple GPU) was slower and produced non-finite gradients for B >= 64.
  **Decision: keep the core in torch for R, CPU float64 by default.** Next
  optimisation if needed: `jit_trace` of the step function to cut dispatch
  overhead.
- 2026-12-11 — M2 defaults chosen so that 10 kyr at 15 degC and
  0.3 m yr-1 of percolation produce a textural B horizon (clay 5.6 % at the
  surface, 10.6 % at ~80 cm, textural ratio 1.9), typical of Holocene
  Luvisols/Argissolos on loamy parent material. Bioturbation lowered to
  1 cm2 yr-1 (D0 = 1e-4, zb = 0.15 m); stronger mixing erases the gradient.
- 2026-12-11 — M6: simulated profiles are classified after a horizonation
  step (optimal 1-D segmentation into `k` horizons), not layer by layer;
  attributes the model does not simulate are explicit `static`
  assumptions recorded as `user_assumed` in soilKey. soilKey is a
  suggested, not imported, dependency.
- 2026-12-11 — M6: base-cation leaching (section 4.5) is opt-in, so that the
  M2-M5 results and costs are unchanged; it is integrated by backward Euler
  (lower bidiagonal, triangular solve), not exactly, because the CEC
  changes with clay and carbon at every step.
- 2026-12-11 — M4 fits run to 2000 iterations (cross-validation folds to
  1000): at 600 the Cowlitz, Honcut and Merced losses were still falling,
  and Cowlitz sat in a region of strong mixing and slow illuviation (argic
  onset 560 kyr instead of 75 kyr). Four starts, with and without `zd`
  free, reach the same optimum, so the difference is convergence, not
  identifiability.
