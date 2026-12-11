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

### 4.3 Weathering and neoformation of clay (v1)

Primary minerals → clay, rate `kw * exp(-Ea/R (1/T - 1/Tref)) * f(W)`.

### 4.4 Clay illuviation (v1)

Dispersion of clay at the top, transport with percolating water, deposition
by a depth-dependent filter coefficient (SoilGen-like). Produces the textural
B horizon that links the model to soil classification.

### 4.5 v2 candidates

Base cation leaching and pH; decalcification; lateral transport on
hillslopes (catena).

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

## 7. Software architecture

- `R/params.R` — parameter sets, transforms, defaults.
- `R/grid.R` — column grid, horizon weights.
- `R/transport.R` — implicit diffusion operator.
- `R/carbon.R` — SOC input and exact decay.
- `R/simulate.R` — the time loop, history recording, mass diagnostics.
- `R/spc.R` — conversion to/from `aqp::SoilProfileCollection` (Suggests).
- Later: `R/clay.R`, `R/dpl.R` (parameter network), `R/fit.R`.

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
  10 000 steps. Decides whether the core stays in torch for R. ← current
- **M2** Full forward model (weathering, illuviation), tests, comparison with
  SoilGen behaviour.
- **M3** Identifiability (synthetic twin experiments, latent age).
- **M4** Inversion on chronosequences with known ages.
- **M5** Regional dPL on KSSL (via labtaxa), latent age.
- **M6** Applications: taxonomic trajectories with soilKey, land-use
  counterfactuals; package release; papers.

## 10. Decision log

- 2026-12-10 — Core in torch for R, pending the M1 benchmark.
- 2026-12-10 — Splitting: exact reactions + implicit transport, `dt = 10 yr`
  default.
- 2026-12-10 — States batched `[B, N]` from day one.
