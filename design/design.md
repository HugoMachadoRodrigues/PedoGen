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
evolution. v2 adds a hillslope catena, redox and decalcification (section
4.10); full geochemistry and landscape evolution stay out of scope.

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
  The carbon pools and the exchangeable bases turn over faster than a long
  step, so their reactions and their mixing are solved together (since
  2026-12-21, section 4.4.1).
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
- Aggregate-occluded carbon `Cp` [kg C m^-3] (since 2026-12-16): a part
  of the slow pool, the particulate carbon occluded in aggregates. It
  receives the share `f_ag` of the humified transfer and decays at `ks`
  like the rest of `Cs`, `dCp/dt = f_ag S - ks Cp`, so without tillage the
  pools and every result are unchanged (`Cp = f_ag Cs` once `Cs` has
  formed; a state without `Cp` starts there). Ploughing breaks the
  aggregates of the ploughed layer: in the share `s_i` of a layer above
  `z_till`, `Cp` moves to the fast pool at `k_ag`, exactly over the step
  (`pg_aggregate_release()`, after the carbon step, only with
  `"tillage"`). `f_ag` = 0.35: the particulate share of the carbon of
  forest and grassland topsoils by physical fractionation (about 40 %
  under grassland, more under ectomycorrhizal forests; Cotrufo et al.
  2019, Nature Geoscience 12: 989-994; forest and grassland soils hold
  40-60 % more free particulate carbon than croplands, Willard et al.
  2024). `k_ag` = 0.12 yr-1 empties nine tenths of it in 20 years, the
  time to the new equilibrium of paired sites converted to cropland
  (17-23 years; Poeplau et al. 2011): chosen on that pace, so the pace is
  not an independent test, the size is (section 6.5).
- Deep carbon from dissolved organic carbon, state `Cd` [kg C m^-3]
  (since 2026-12-17; off by default, `f_doc` = 0). With one input
  profile and decay rates that change smoothly with depth, every pool at
  steady state is the input profile times a constant, and the log of the
  carbon falls on one straight line. Measured profiles bend: steep in the
  topsoil, flatter below (the KSSL pedons, section 6.3 item 9). A share
  `f_doc` of the decay of the fast pool leaves as dissolved organic carbon
  instead of CO2 (10-40 g C m-2 yr-1 below the forest floor, a few to 15 %
  of the litter; Michalzik et al. 2001; Kalbitz et al. 2000), moves down
  with the water and is sorbed by the mineral subsoil (Kaiser and Kalbitz
  2012): of what a layer produces at its midpoint, the share left after a
  distance `x` is `exp(-x / lambda_doc)` (`pg_doc_operator()`, exact over
  each layer, nothing moves up, what passes the base of the column is
  `doc_leached`). Sorbed carbon decays at `k_doc`, exactly over the step
  (`dCd/dt = D - k_doc Cd`); subsoil carbon is old, with radiocarbon ages
  of thousands of years (Trumbore 2000; Rumpel and Koegel-Knabner 2011).
  `lambda_doc` = 0.3 m, `k_doc` = 1e-3 yr-1 (mean residence 1000 yr).
  The steady carbon is then the sum of a shallow profile, the input, and
  a deep one, its convolution with the sorption: a bending log profile.
  At the default rates (2 m column, 10 kyr), `f_doc` = 0.01 raises the
  log carbon at 1 m from -2.5 to -0.3 and changes the topsoil by 0.02.
  Fitted on the KSSL pedons in section 6.3 item 10.
- Radiocarbon, states `Rf`, `Rs`, `Rd` [kg C m^-3] (process
  `"radiocarbon"`, since 2026-12-19; `pg_radiocarbon()`). Each pool
  carries its carbon times its fraction modern (the 14C ratio to the
  standard). The radiocarbon pools take the same inputs, rates and
  transfers as the carbon and also decay radioactively (mean life 8267
  yr), exactly over the step: a pool of rate `k` loses `(k + 1/8267) R`,
  of which it passes on the biological share `k / (k + 1/8267)` (to the
  slow pool, to the dissolved carbon). The input takes the fraction modern
  of the atmosphere. Before 1850 that is 1, the standard. The bomb carbon
  of the last decades cannot follow steps of centuries, but the model is
  linear in its radiocarbon. So the run takes a constant atmosphere, and
  the response to the atmosphere above the standard since 1850
  (`pg_atm14c()`: Graven et al. 2017 to 2015, the projection of Sierra
  2018 to 2025) is added year by year up to the year of sampling
  (`pg_forcing(year = )`), with the rates, inputs and carbon of the final
  state, mixed by bioturbation in each of these years when that process
  is on. Delta-14C of a layer is
  `1000 (R / C - 1)`, and of a horizon the carbon-weighted mean (`d14c`
  in `pg_obs_design()`). Its errors are on the log of the fraction modern,
  which is minus the radiocarbon age over 8267 yr. A pool fed by a modern
  atmosphere at steady state holds the fraction `k / (k + 1/8267)`: -100
  per mil means a mean age of about 900 yr, -500 per mil 8000 yr. This
  separates what stocks cannot: the input to the deep pool (`f_doc`) and
  its decay (`k_doc`) set its stock through their ratio, but its age
  through `k_doc` alone. Fitted on the ISRaD profiles of the region in
  section 6.3 item 11.
- Carbon inherited from the parent material, state `Ci` [kg C m^-3]
  (since 2026-12-20; off by default, `c_inh` = 0). Sediments carry the
  carbon of the soils they were eroded from, and alluvial and buried
  subsoils hold carbon thousands of years old (Chaopricha and
  Marin-Spiotta 2014). `c_inh` is in every layer at the start and in the
  parent material that enters the column (erosion, creep). It receives
  nothing and decays at `k_inh`, exactly (1e-4 yr-1, between the slow
  pool and the inert organic matter of RothC, which does not decay;
  Falloon et al. 1998). Its radiocarbon starts at `f14_inh` times its
  carbon (0.5, -500 per mil) and decays radioactively too, so after `t`
  years its fraction modern is `f14_inh exp(-t / 8267)`: the parent
  carbon of an old soil is radiocarbon-dead. Unlike the deep pool it does
  not need time to fill: it is there from the start and only falls. In a
  1 m column after 10 kyr, `c_inh` = 3 kg C m-3 takes Delta-14C from -26
  to -47 per mil at the surface and from -28 to -756 at the base, where
  the young carbon is scarce. Fitted on the KSSL pedons and the ISRaD
  profiles in section 6.3 item 12: it accounts for the old subsoil carbon
  of soils younger than 100 kyr, not for that of older soils, where it has
  decayed. Fitted alone it takes the place of the deep pool; held next to
  the deep pool it improves the carbon of the chronosequences.
- Carbon held by the clay, state `Cm` [kg C m^-3] (since 2026-12-20; off
  by default, `f_min` = 0). Old soils hold their oldest carbon on their
  minerals (Torn et al. 1997; Masiello et al. 2004), and that carbon forms
  mostly from the microbial products of decomposition (Cotrufo et al.
  2013). A share `f_min` of what the slow and deep pools decompose is
  sorbed on the clay instead of leaving as CO2. The clay holds at most
  `Q = q_min Cl` (0.05 kg C per kg clay, the order of the capacity of the
  fine fraction, Hassink 1997), and what it takes displaces what it holds
  in proportion to how full it is (Langmuir exchange). With `M` the
  supply, `dCm/dt = M - (k_min + M / Q) Cm`, exact over the step with `M`
  and `Q` of the step; the displaced carbon is respired. Its radiocarbon
  takes that of the carbon decomposed (`Rm`, the biological share of what
  `Rs` and `Rd` lose) and turns over at the same rate plus the radioactive
  decay. `k_min` = 1e-5 yr-1 (mean residence 100 kyr). Where the supply is
  large (the topsoil) the exchange renews the held carbon fast; where it
  is small (the subsoil) the held carbon turns over at about `k_min` and
  fills over tens of thousands of years: the pool tells an old soil from
  a young one. In a 2 m column (`f_doc` = 0.02), `f_min` = 0.1 takes
  Delta-14C at 1 m from -88 to -256 per mil after 10 kyr and to -698 after
  100 kyr, where it is four fifths of the carbon; the surface changes by
  less than 12 per mil. Fitted on the KSSL pedons and the ISRaD profiles in
  section 6.3 item 13: with ages fixed at their prior, `f_min` 0.03-0.27
  and `k_min` 2e-5-7e-5 yr-1, the bias of Delta-14C below 60 cm on soils
  older than 100 kyr goes from +342 to +226 per mil.
- Sorption hysteresis of the held carbon, `x_min` (since 2026-12-21; off
  by default, 0: full exchange). Organic matter sorbed on minerals is
  desorbed far less than it was sorbed (Kaiser and Guggenberger 2000;
  Mikutta et al. 2007). Of the supply `M`, the share `Cm / Q` meets
  occupied sites; with `x_min` above 0 that share of it is turned away
  (and respired) instead of displacing what the clay holds. The carbon
  does not depend on `x_min`: what the clay gains, `M (1 - Cm / Q) -
  k_min Cm`, is the same whether the carbon meeting occupied sites
  displaces the held carbon or is turned away. Only the age of the held
  carbon does. It is displaced at `(1 - x_min) M / Q`, so `Rm` turns over
  at `k_min + (1 - x_min) M / Q` plus the radioactive decay and takes the
  radiocarbon of `M (1 - x_min Cm / Q)`, the supply not turned away. Over
  a step `Cm` follows its exact exponential, and the radiocarbon takes the
  occupied share weighted as its own decay weighs the times of the step
  (`mineral_occupied()`): the step is exact without mixing, to 1e-10
  against the closed form for steps of 1 to 20 000 yr. In the bomb
  decades the share is that of the final state. With `x_min` = 1 a full
  clay keeps its carbon until it decays, at `k_min`. In a 2 m column of
  100 kyr (`f_min` 0.1, `k_min` 4e-5 yr-1, `f_doc` 0.03) the held carbon
  at 5 cm goes from -149 to -763 per mil, and Delta-14C of the soil from
  -18 to -80 per mil at 5 cm, -138 to -287 at 45 cm and -451 to -520 at
  95 cm. Why: fitted with full exchange (section 6.3 item 13), the clay of
  the subsoil of the dated profiles older than 100 kyr is nearly full
  (`Cm / Q` 0.73-0.99 at 40-100 cm, fold 1 of `known_cm14`), and the
  exchange renews its carbon within centuries to a few thousand years
  (Delta-14C of `Cm` -35 to -424 per mil), not at `k_min` (4.2e-5 yr-1,
  24 kyr). The stocks cannot tell hysteresis from exchange; the
  radiocarbon can: with fixed ages the regional fits take `x_min` to
  0.74-0.99 and halve the bias below 60 cm on soils older than 100 kyr
  (+213 to +102 per mil; section 6.3 item 15).
- Capacity of the clay that follows the input, `n_min` and `I_ref` (since
  2026-12-29; off by default, 0). `Q = q_min Cl (I_tot / I_ref)^n_min`.
  With `n_min` = 1 the supply `M` and the capacity grow together, so that
  `M / Q`, the turnover and the radiocarbon of the held carbon do not change
  and `Cm` is in proportion to the input at every step, exactly, as in a
  linear partition between the clay and the dissolved carbon. Without it a
  full clay holds the same under any input. Why: between the held-out KSSL
  pedons the subsoil follows the topsoil more than a full clay allows, and
  the radiocarbon agrees (section 6.3 item 41). `pg_predict_dpl()` takes
  `I_ref` from the input of the fit, where the capacity is that fitted.
  `pg_counterfactual()` multiplies `I_ref` with the input: a land use does
  not change the capacity the soil formed with. The evidence is between
  soils; a capacity that fell with the input would take 70 % of the held
  carbon of the top 20 cm within 50 years at 0.3 of the input, for which
  there is none.
- Scale of the switches (since 2026-12-20). Parameters whose default of
  0 switches a process off (`f_lit`, `kz`, `b_clay`, `f_doc`, `c_inh`,
  `f_min`, `x_min`, `n_min`) are estimated on the log or logit scale, as the other positive
  parameters. Before, they were kept at 0 or above by a clamp, with no
  gradient below 0: a fit that crossed 0 stayed there (`f_doc` in 9 of the
  10 `_ci14` fits, section 6.3 item 12). On the log scale the gradient
  shrinks as the value nears 0 but the optimiser, which scales its steps,
  can bring it back. An estimated parameter needs a start above 0
  (`pg_fit()` and `pg_fit_dpl()` stop otherwise).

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

carbon (input, decay and bioturbation of its pools) → weathering (→ iron
oxides, opt-in) → kaolinisation (opt-in) → gibbsite (opt-in) → illuviation
→ redox (opt-in) → bioturbation of the minerals and salts → lateral bases
(catena, opt-in) → biocycling, leaching and bioturbation of the
exchangeable bases (opt-in; with calcite and its CO2-dependent solubility)
→ tillage (opt-in) → soil creep (catena, opt-in). Value and chroma
(`"colour"`) are computed from the state, not stepped.
Bioturbation mixes every state variable, so it competes with illuviation:
strong mixing erases textural contrast, as observed in the field.

The order is a splitting: each process takes the whole step in turn. That
is accurate for the minerals, which change little in a step. It is not for
the carbon pools and the exchangeable bases, which turn over in years to
centuries: until 2026-12-21 each step brought them to their balance and
bioturbation then mixed that balance over the whole step, though the fast
pool is barely mixed before it decays. With the defaults (`D0` = 1e-4 m2
yr-1), SOC (kg m-3) in two layers, by age and number of steps:

| age, layer | 40 steps, split | 200, split | 4000, split | 40, 200 or 2000 steps, together |
|---|---|---|---|---|
| 10 kyr, 0-5 cm | 42.5 | 45.4 | 46.5 | 46.5 |
| 10 kyr, 35-40 cm | 9.5 | 8.6 | 8.3 | 8.3 |
| 100 kyr, 0-5 cm | 30.3 | 39.8 | 45.9 | 46.5 |
| 100 kyr, 35-40 cm | 15.7 | 10.8 | 8.4 | 8.3 |
| 1 Myr, 0-5 cm | 19.4 | 26.5 | 42.5 | 46.5 |
| 1 Myr, 35-40 cm | 16.6 | 16.9 | 9.5 | 8.3 |

The regional fits (`steps` = 40, steps of 250 yr at 10 kyr and of 75 kyr
at 3 Myr) carried this error, which their parameters partly absorbed. The
bomb radiocarbon, added in yearly steps without mixing at the time, then
met a topsoil with too little carbon and gave a few profiles older than
200 kyr a Delta-14C the atmosphere never had.

**Carbon.** Decay and mixing are now one step (`pg_carbon_operator()`,
`pool_step()` in `R/carbon.R`). For a pool `x` with the decay rate `k_i` of
each layer, the source `s_i` (constant in the step) and the exchange matrix
`M` of bioturbation (symmetric, rows and columns summing to zero), the
mixing flux between layers is taken at the end of the step, as in backward
Euler, and each layer then decays exactly with `s - M x1` as its source:

    x1_i = x0_i exp(-k_i dt) + (s - M x1)_i (1 - exp(-k_i dt)) / k_i

which is the symmetric positive definite system

    (e + k + M) x1 = e x0 + s,   e_i = k_i / (exp(k_i dt) - 1).

What layer `i` loses by decay is `x0 + (s - M x1) dt - x1`, or
`k dt x1 - (1 - e dt)(x1 - x0)`: never negative, and the exchanges cancel
over the column, so the budget closes to rounding. Without mixing the step
is the exact one of section 4.1; at steady state `x1` solves
`(k + M) x = s`, exact for any `dt`. The loss of each pool feeds the next
(fast to slow and deep, slow and deep to the clay), and the 14C pools take
the same step with the rate `k + 1 / 8267`. Pools with a constant rate need
one inverse per run; the slow pool with `b_clay` and the carbon held by the
clay, whose rates follow the state, one solve per step. The bomb
radiocarbon is mixed in its yearly steps the same way, and run only for
the profiles sampled after 1850. A gradient of the regional set-up (670
profiles, 40 steps, every pool and its 14C) costs 14 % more than before.

Alternatives tried on a prototype (fast, slow and inherited pool, 40 steps,
0.2 to 100 kyr): plain backward Euler of decay and mixing is exact at
steady state too, but errs by up to 1.7 % in the transient of the slow
pools and 2.6 per mil in Delta-14C, against 1.7 % and 1.6 per mil here
(0.4 % and 0.7 per mil at 10 kyr, where backward Euler gives 1.5 % and
2.6); splitting the loss of the column by the inverse of `k + M` gives
negative losses where `kz` slows the decay with depth. Sub-steps or a
Strang splitting would need steps near the turnover of the fast pool.
With 40 steps, every pool and its radiocarbon are within 1 % of steps of
7 and 20 yr at 10 and 30 kyr, and Delta-14C within 3 per mil
(`tests/testthat/test-carbon-mixing.R`).

**Exchangeable bases.** The CEC of the organic matter now stays where the
carbon is, so mixing the bases over the whole step, after the leaching,
would carry them away from it (base saturation up to 4 in the subsoil of a
1 Myr soil with 40 steps). Their mixing joins the step that leaches and
cycles them (`leach_together()` in `R/bases.R`, section 4.6): `dt M` is
added to its matrix, which stays an M-matrix, for the sodium too, with the
saturation inside the step. The minerals are mixed before that step, so
that nothing changes the CEC after it. The topsoil of a 100 kyr soil
(`cb` = 0.3, `kb` = 0.01) has a base saturation of 1.00 with 40, 200 or
4000 steps, and of 0.93, 0.96 and 1.00 before; at 15-20 cm 0.89 with 40
steps against 0.88 with 4000.

The M4 chronosequence fits (`dev/m4_run_chrono.R`, 50 steps) were run
again with the coupled step: the RMSLE of SOC and clay of each fit moves
by 0.005 at most (Merced SOC 0.837 to 0.834), and the leave-one-profile-out
SOC from 0.496 to 0.468 at Cowlitz River, 0.590 to 0.584 at Honcut, 0.820
to 0.806 at Merced and not at Ventura (clay at most 0.025 lower). The bioturbation depth `zb` halves at Cowlitz River and Merced
and falls by a quarter at Honcut, where `D0` doubles; both are weakly
constrained there.
`design/m4-results.md` keeps the fits of the split.

The M6 results (200 steps, sections 4.5-4.9 and 6.4) were made with the
split and hold with the coupled step at the same rates: 24 of the 25
published Alfisols and Ultisols still agree at `cb` = 0.0562, still the
best value of the scan, and no simulated class changes there
(`dev/m6_bases.R`, `kb` = 1e-4, `kk` = 1e-6). In the validation
(`dev/m6_validate.R`) the pH RMSE goes from 0.75 to 0.76 and that of the
base saturation from 12.8 to 13.3 % (Merced 12.0 to 13.1); sodium, iron and
hue do not move. The reports of `design/m6-*.md` are made with the coupled
step since 2027-01-01.

### 4.4.2 Simplifications (M2)

- Layer volumes are fixed: weathering losses and clay gains do not change
  layer thickness or bulk density (no collapse or dilation). Clay content
  in percent is reported with a constant fine-earth density `rho`
  (default 1400 kg m^-3). Tracking the fine-earth mass explicitly is a v2
  item.
- Temperature and percolation are constant per profile (no climate
  history yet). A time-varying forcing is a straightforward extension
  because every process is applied step by step.

### 4.4.3 Kaolinisation of clay (M6)

Opt-in process (`processes = "kaolinisation"`). The clay pool is split into
2:1 clay and kaolinite `Kc` (a state, part of `Cl`, kg m^-3); 2:1 clay
turns into kaolinite (desilication):

    d(Cl - Kc)/dt|kaol = -r (Cl - Kc)
    r = kk exp(-Ea/R (1/T - 1/Tref)) (q / q_ref) exp(-z / zw)

- `kk` [yr^-1]: rate at the surface, 10 degC and reference percolation
  (default 1e-6: half of the 2:1 clay kaolinised in about 0.7 Myr there,
  faster in warm, wet climates). It shares the temperature (`Ea`) and depth
  (`zw`) dependence of weathering, and is proportional to percolation, the
  silica-removing flux.
- Exact over a step (exponential decay of the 2:1 clay); clay mass is
  unchanged. Clay formed by weathering is 2:1; illuviation and
  bioturbation move kaolinite with the clay (same operators).
- CEC: kaolinite counts at `a_kaol` (default 8 cmolc kg^-1) instead of
  `a_clay` (60), so clay activity falls with age; with it the WRB distinction
  between high- and low-activity clays (24 cmolc kg^-1 clay: Alisols /
  Luvisols vs Acrisols / Lixisols) and the SiBCS Ta / Tb become
  predictions. Bases above the new CEC cascade down (section 4.6).

Simplifications: no inheritance of kaolinite from the parent material
unless `Kc` is given.

Tested on the X-ray classes (0-3, semi-quantitative, in the silt+clay) of
the USGS profiles (2026-12-16, `dev/sci_clay.R`, `dev/output/sci_clay.rds`;
93 horizons with minerals). The classes of kaolinite are high already in
the youngest profiles (Cowlitz River 2 at 250 yr, Merced 2.5 at 3 kyr,
Ventura 1 at every age), as if inherited. A share of inherited kaolinite
does not help: the rank correlation of the simulated kaolinite fraction
with the classes is 0.46 without (within the chronosequences 0.45), -0.02
and -0.15 with 20 and 40 % of the clay inherited at the default `kk`, at
most 0.38 with `kk` a hundred times faster, which in turn lowers the CEC
(the simulated CEC is 6.6 cmol kg-1 below the measured sum of cations on
average, RMSE 10.8; 9.3 below with the faster rate). The age trend inside
each chronosequence carries the correlation, and a uniform inherited share
flattens it. Defaults kept; the smectite and vermiculite (rank correlation
with the simulated 2:1 share 0.21) are not separated by the model.
Whether they could be (2026-12-16): in the USGS classes they follow the
parent material more than age. Ventura's smectite is 3 at 0.7, 2, 40 and
80 kyr (marine sandstone); Merced's vermiculite (from biotite) is 2 at 3
kyr and 0.7-1.5 after, its smectite 1-1.7 in the first 10 kyr, none from
40 to 330 kyr and 2 at 3 Myr; Cowlitz River's smectite falls from 3 to
below 0.5 by 24 kyr. One process of 2:1 transformation would have to start
from the minerals of each parent material, which are not measured, and
would be fitted on 93 semi-quantitative horizons; it is not added.

### 4.4.4 Gibbsite (M6)

Opt-in process (`processes = "gibbsite"`): kaolinite loses its silica and
turns into gibbsite `Gb` (a state, part of `Cl`):

    Al2Si2O5(OH)4 -> 2 Al(OH)3 (+ 2 SiO2 in solution)
    dKc/dt|gib = -r_g Kc,   dGb/dt = 0.604 r_g Kc,   dCl/dt = -0.396 r_g Kc

- `r_g` has the form of the kaolinisation rate with its own `kgb`
  (default 2e-7 yr^-1, five times slower than kaolinisation): gibbsite
  forms where kaolinite has already formed, in the warmest and most
  leached profiles. Exact over a step; the silica and water lost (39.6 %
  of the kaolinite converted) leave in solution (`dissolved`).
- CEC of gibbsite `a_gib` (default 1 cmolc kg^-1). 2:1 clay is now
  `Cl - Kc - Gb`.
- Ki (molar SiO2 / Al2O3 of the clay) follows from the three minerals
  (2:1 clay 4, kaolinite 2, gibbsite 0): the SiBCS and WRB use it for
  latosolic and ferralic materials (Ki < 2.2 and below 1.7 in some keys).
  It is reported, with `kaolinite_pct` (% of the clay) and
  `gibbsite_pct` (% of the fine earth), to soilKey.

### 4.4.5 Iron oxides (M6)

Opt-in process (`processes = "iron_oxides"`): a mass fraction `yfe` of the
weathered primary minerals (default 0.03, iron of a granite; up to about
0.08 for a basalt) stays as iron oxides `Fo` (kg Fe m^-3) instead of
leaving in solution. Iron of resistant minerals (magnetite, ilmenite),
`Fp` (kg Fe m^-3, 0 unless given), turns into oxides at `rfe` times the
weathering rate of the bulk primary minerals, exactly over a step:
`Fp(t + dt) = Fp(t) exp(-rfe w dt)`. Without it dithionite Fe cannot pass
the labile iron (`yfe` times the primary minerals), which old soils exceed.
Iron of fast-weathering minerals (volcanic glass, olivine, pyroxene), `Fg`
(kg Fe m^-3, 0 unless given), follows the same law at `rfg` times the
weathering rate (default 10). Iron oxides coat clay, so illuviation moves
them with it (same routing), but they also coat silt and sand and cement
aggregates, so only a share `fmo` of them (default 0.35) goes with the
mobilised clay: `M_Fo = fmo x mobile x Fo`. Bioturbation mixes them, `Fp`
and `Fg`.

- Dithionite Fe: `fe_dcb_pct = 100 Fo / rho`.
- Hematite vs goethite: hematite is favoured by warmth and dryness
  (Schwertmann), so its share of the oxides is
  `f_hm = 1 / (1 + exp(-((T - t_hm) / 3 - hm_perc log(q / q_ref))))`,
  with `t_hm` the temperature at which they are equally likely at
  reference percolation. Hematite forms slowly, from ferrihydrite and at
  the expense of goethite, so the share ripens with soil age t:
  `f_hm (1 - exp(-t / tau_hm))`. At Honcut, horizons with the same
  dithionite Fe (21-25 g kg-1) are 10YR at 600 yr, 7.5YR at 10 kyr, 5YR at
  130 kyr and 2.5YR at 250 kyr. Calibrated on the observed hue and
  dithionite Fe of the USGS data (`design/m6-calibration-results.md`), with
  the goethite weight below: `t_hm` = 14 degC, `tau_hm` = 300 kyr,
  `hm_perc` = 0. The dryness effect is kept as a parameter but these
  western US chronosequences do not support it (their warm sites are also
  their dry ones).
- Colour: Munsell hue (moist) from the redness, hematite plus `w_gt` times
  goethite (% Fe2O3 of the fine earth): < 0.3 % 10YR, < 0.7 % 7.5YR,
  < 1.5 % 5YR, < 5 % 2.5YR, 10R above (a few per mille of hematite redden
  a soil, Torrent et al. 1983). Goethite reddens far less, but at Cowlitz
  River, where the cool climate leaves about 2 % of the oxides as
  hematite, the hue reddens with the amount of oxides (10YR horizons have
  13 g kg-1 dithionite Fe on average, 7.5YR and 5YR ones 25). With
  hematite alone every Cowlitz River horizon was 10YR (hue error 2.7
  steps). `w_gt` = 0.08, fitted with `t_hm` and `tau_hm` on all
  chronosequences. Over 362 horizons the hue error on measured Fe falls
  from 1.69 steps (hematite alone, no ripening) to 1.51 (goethite weight)
  and 0.85 (with ripening); Honcut 2.00 to 0.64 (0.79 held out), Merced
  1.63 to 0.99 (1.27 held out), Cowlitz River 2.73 to 1.69 (as held out),
  Ventura 0.38 to 0.49, the Colorado alpine site unchanged at 0.73 (its
  7.5YR horizons, mostly organic A horizons at 11 kyr, do not follow the
  oxides at -3.8 degC). Value and chroma: section 4.10.1.

- Parent-material iron (applications, `dev/m6_iron.R`): the terraces of a
  chronosequence are not all cut in one alluvium. At Merced the Modesto,
  Riverbank and Turlock Lake deposits carry about 2 % total Fe and the
  post-Modesto and China Hat ones 3-5 %, so a single parent material made
  the middle terraces twice as iron-rich as measured (r = 0.20). Iron is
  nearly immobile, so the measured total Fe of each profile (`fe_total`,
  over 0-100 cm, where the inherited oxide ratio is measured) stands for
  its parent material. It is split in four parts that add up
  to it: inherited oxides `Fo(0)` = (dithionite / total Fe of the youngest
  profiles) x total Fe; labile iron (biotite, hornblende), released with
  the bulk primary minerals, `yfe` = `fe_yield` x total Fe / 100; fast
  iron `Fg(0)`, a share `fast` of the iron not inherited as oxides; and
  resistant iron (magnetite, ilmenite), the rest, as `Fp(0)`. Labile iron
  alone capped dithionite Fe at its share of the total Fe and left the
  oldest profiles too poor (China Hat 11 against 21 g kg-1).
  The settings depend on the parent material, fitted on simulated against
  measured dithionite Fe (`design/m6-calibration-results.md`). Granitic and
  sedimentary (Merced, Ventura; 165 horizons): no labile or fast iron,
  `rfe` = 0.05 and `fmo` = 0.35, RMSE 2.3 g kg-1 (2.9 with every oxide
  moving with the clay, 3.4 with one setting for all three
  chronosequences); held out, Merced 2.5 and Ventura 2.2 g kg-1. With
  every oxide moving, the oldest surfaces lost their iron (China Hat 8-12
  against 14-17 g kg-1 in its upper horizons) and the subsoil had too much.
  Honcut gained most from `fmo` (RMSE 7.2 to 6.0) while it was outside
  every iron fit.
  Mafic (Cowlitz River, andesitic drift; Honcut): their iron oxides grow
  far faster than the granitic setting allows (Cowlitz River doubles them
  in the first 25 ka; Honcut reaches 42 g kg-1 at 1.6 Ma against 27 with
  the granitic setting), so part of their iron is in fast-weathering
  glass, olivine and pyroxene. Each had a setting fitted on it alone
  (Cowlitz River `fast` = 0.3, `rfg` = 5, `rfe` = 0.07, RMSE 4.5 g kg-1;
  Honcut 0.1, 5 and 0.2, RMSE 3.8). Tested on each other's site
  (`dev/m6_iron_loo.R`, 2026-12-15): the Honcut setting predicts Cowlitz
  River with 5.4 g kg-1 and the Cowlitz River setting predicts Honcut with
  4.6, against 10.9 and 7.3 for the granitic setting: the fast iron is
  needed at both, and one setting serves both. Fitted on the two together
  (mean of their RMSE): `fast` = 0.3, `rfg` = 3, `rfe` = 0.07, RMSE 4.56
  at Cowlitz River and 4.15 at Honcut. The setting follows a measured
  driver, the total Fe of the parent material: mafic from 4 % up (felsic
  rocks such as granite hold about 2-3 % Fe, andesite and basalt 5-9 %),
  so each age takes it from its own total Fe (Merced 2.0-3.8 % by age,
  Ventura 1.4-2.9, Cowlitz River 4.5-6.3, Honcut 4.3-6.3). Honcut has no
  bulk total Fe but the total Fe of its silt and clay (< 50 um): the bulk
  value is estimated as fine Fe x (silt + clay + 0.45 x sand) / 100, 0.45
  being the median ratio of sand to fine-fraction Fe over 63 Merced
  horizons. Its alluvium is recorded as sedimentary, but its silt and clay
  carry 7.4 % Fe against 4.0-4.4 % at Merced and Ventura (5.5 % at Cowlitz
  River). Its 40 ka terrace, sandier and poorer in iron (4.3 against
  5.5-6.2 % total Fe), is no longer simulated as rich as its neighbours.
  The Cowlitz River 60 ka profile stays 4 g kg-1 too rich in the upper
  metre: its dithionite / total Fe ratio is that of the 24 ka profiles, so
  it has weathered less than its age implies. Two of its horizons are
  recorded with 0 dithionite Fe, read as missing (decision log,
  2026-12-13).

Simplifications: no Fe reduction and redistribution under waterlogging; no
ferrihydrite or organic-bound Fe (oxalate and pyrophosphate extractions);
no Fe in the parent material unless `Fo`, `Fp` or `Fg` is given.

### 4.4.6 Fine and coarse clay

Opt-in process (`processes = "fine_clay"`, since 2026-12-26): the fine clay
`Fi` (below 0.2 um; a state, part of `Cl`) moves faster than the coarse clay
`Cl - Fi`. The total clay alone does not tell clay that moved in from clay
that formed in place (section 6.3 items 29 to 32); movement changes the fine
to total ratio, and formation does not when the clay formed has the ratio of
the clay already there.

    M_fine = Fi (1 - exp(-kd_i dt)),   M_coarse = (Cl - Fi) (1 - exp(-r_kd kd_i dt))
    dFi/dt = fi_new y kw(z, T) P       (+ illuviation, + mixing)

- With the process on, `kd` is the mobility of the **fine** clay, and `r_kd`
  (0 to 1, default 0.25) that of the coarse clay relative to it. Both share
  the filter `phi` and the depth `zd`. With `r_kd` = 1 the total clay is
  exactly that of the model without the process.
- The clay of the parent material has the share `fi_par` of fine clay and the
  clay formed by weathering the share `fi_new` (both 0.35 by default, the
  median of the KSSL horizons of the region). In a fit `fi_par` is best given
  per profile, from its own deepest horizon (`fixed`).
- The model is linear in the clay, so the two clays are those of two runs of
  the one-clay model with their own mobility, formation and start (tested).
- What the clay carries (kaolinite, gibbsite, iron oxides, bases) moves with
  the mobilised share of the whole clay. Desilication to gibbsite takes the
  same share from both clays. Grinding and dissolution that would turn
  coarse clay into fine clay are left out.
- Observed as `fine_clay_pct`, the fine clay in % of the clay, with errors on
  the log odds. A clay below 1 um (the USGS chronosequences) is another cut
  and must not be given as `fine_clay_pct` beside one below 0.2 um.

### 4.4.7 A slow stock of primary minerals

Opt-in process (`processes = "slow_minerals"`, since 2026-12-28; needs
`weathering`): a second stock of primary minerals `Ps` beside `P`. One stock
with one rate forms at most `y P0` of clay, and at the fitted rates it is
spent in some 50 kyr, while the dated soils go on gaining clay for a million
years and keep half their sodium for 60 to 150 kyr (section 6.3 item 35).

    dP/dt  = -kw(z, T) P
    dPs/dt = -kws(z, T) Ps,        kws(z, T) = kw(z, T) kw_slow / kw
    dCl/dt = y (kw(z, T) P + kws(z, T) Ps)   (+ illuviation, + mixing)

- `p_slow` [kg m^-3] is the stock at the start, the same in every layer, and
  `kw_slow` [yr^-1] its rate at the surface and 10 degC. The clay yield `y`,
  the temperature (`Ea`) and depth (`zw`) dependence, and the bases (`yb`) and
  iron (`yfe`) released per kg are those of the bulk stock.
- The two stocks do not interact: the clay is the sum of that of the bulk
  minerals and that of a run with the slow ones alone (tested), and two stocks
  at one rate are one (tested).
- Defaults from the total elements of the dated soils: the clay that the Na,
  Ca and K of the young soils can form, less that of the bulk stock of the
  regional fits (`p_slow` 650), and the loss of Na over Zr with age
  (`kw_slow` 1e-6). Young soils tell neither, so in a fit on them both are
  better held.
- `primary` (horizons, observations) and the mineral mass count both stocks;
  `primary_slow` is the slow one.

### 4.4.8 The grains as a witness of the weathering

Counts of the sand or coarse silt give the weatherable over the resistant
grains, observed as `weatherable`. Resistant grains stay, so the log of the
ratio follows that of the primary minerals (both stocks), plus a constant of
the profile, its parent material, which is not known. The errors of a profile
are therefore taken less their mean: the sum of their squares is that with the
best constant, the likelihood under a flat prior on it. What is left is the
change with depth. It tells the weathering rate times the age; it tells
neither the stock nor the yield, and a profile with one value says nothing.
The sediment must be uniform with depth, which the silt-to-sand ratio shows.

### 4.5 Base-cation leaching (M6)

State: exchangeable base cations `Bx` [molc m^-3]. Opt-in process
(`processes = "leaching"`), run after illuviation and before bioturbation
(which mixes `Bx` with the other states).

    CEC = 0.01 (a_clay Cl + a_om C)              [molc m^-3]
    BS  = Bx / CEC
    F_i = q cb BS_i                              [molc m^-2 yr^-1]
    dBx_i/dt = yb w_i + (F_{i-1} - F_i) / dz,   F_0 = bdep

- `a_clay`, `a_om` [cmolc kg^-1]: exchange capacity of clay and organic
  carbon (defaults 60 and 525); CEC follows the simulated clay and carbon.
  They were 40 and 300 until 2027-01-01, chosen only as orders of
  magnitude: the capacity was short by 6.6 cmolc kg^-1 at the horizons
  of the chronosequences. Least squares without intercept on 138 231
  mineral, non-andic horizons of the National Soil Survey Center (clay 1
  to 100 %, organic carbon up to 8 %, both methods on the same horizons;
  `dev/sci_cec.R lab`):

  | Horizons | n | pH 8.2, sum of cations | pH 7, ammonium acetate |
  |---|---|---|---|
  | all | 138 231 | 54 / 532 | 46 / 361 |
  | lower 48 states | 107 940 | 57 / 520 | 48 / 353 |
  | west of 117 W | 10 230 | 77 / 493 | 65 / 333 |
  | southeast | 17 979 | 46 / 419 | 38 / 267 |
  | outside the lower 48 | 5 887 | 32 / 657 | 24 / 436 |

  The least absolute error of the logarithm of the capacity gives 59 / 532
  and 50 / 333 on all of them; the defaults are these values rounded. The
  pair at pH 8.2 is the default because the base saturation of the model, of the
  pH relation (section 4.7) and of the Alfisol-Ultisol boundary is by sum
  of cations. The limits of clay activity (16 and 24 cmolc kg^-1 clay) are
  for a CEC at pH 7, 50 / 350 here: with the default a clay crosses 24
  with 69 % of kaolinite instead of 62 %.

  `cb` and `kb` were chosen again with each pair, by the rule of
  `dev/m6_kb.R` (`dev/sci_cec.R`, 7 values of `cb` by 6 of `kb`; RMSE of
  the base saturation in %, of the CEC in cmolc kg^-1):

  | `a_clay` / `a_om` | `kb` | `cb` | Orders | BS RMSE | pH RMSE | CEC RMSE | CEC bias |
  |---|---|---|---|---|---|---|---|
  | 40 / 300 | 1e-4 | 0.0562 | 24/25 | 13.3 | 0.76 | 10.8 | -6.6 |
  | 50 / 350 | 3e-5 | 0.0562 | 24/25 | 12.7 | 0.78 | 9.8 | -4.4 |
  | 60 / 525 | 3e-5 | 0.0562 | 24/25 | 13.2 | 0.76 | 8.9 | -1.5 |

  Chosen without one site and scored on it, 60 / 525 gives 24 of 25
  orders and 40 / 300 gives 23. The pH bias grows from -0.05 to -0.11, at
  Honcut from -0.11 to -0.23. `dev/m6_kb.R` confirms the choice on its own
  grid (`design/m6-kb-results.md`).
  With the bases of each parent rock instead of `yb` = 2 the best `cb` is
  0.1 and nothing improves (24/25, 14.1 %, pH RMSE 0.83). The `_chem`
  regional fits (section 6.3) keep 40 and 300, which each fit stores.
- `w_i`: primary-mineral mass weathered in the step (exact, from 4.3);
  `yb` [molc kg^-1]: base cations it releases (default 2, feldspar-rich
  rock).
- `F_i`: the percolating water (`q`, the same forcing as illuviation)
  leaves each layer with a base concentration proportional to the layer's
  base saturation, `cb` [molc m^-3] at full saturation. What leaves a layer
  enters the one below and is re-adsorbed, so a depletion front moves down
  with time: the mechanism of the Alfisol-to-Ultisol transition.
- `bdep` [molc m^-2 yr^-1]: atmospheric deposition of bases (Ca, Mg, K)
  into the surface layer (default 0). Weathering is the only other
  source, and it fades as the primary minerals run out; deposition holds
  a floor: where weathering no longer supplies bases, BS tends to
  `bdep / (q cb)`. At Cowlitz River (801 mm percolation, 1375 mm of rain
  104 km from the Pacific) the simulated base saturation fell to 3 % at
  500 ka and 0.4 % at 1.2 Ma without it, against 30-40 % and 16 %
  measured.
  Since 2026-12-15 the deposition comes from the climate and the distance
  to the coast, `pg_deposition()`: the annual precipitation times the
  concentration of the rain,

      c(d) = c_inland + c_coast exp(-d / L)        (Na, Mg; sea salt)
      Na 1.74 + 36.7 exp(-d / 71), Mg 0.63 + 7.6 exp(-d / 71) ueq L-1
      Ca 1.81, K 0.51 ueq L-1                      (regional medians)

  fitted on the volume-weighted means of 17 NADP/NTN stations of Oregon,
  Washington and California, 36-520 km from the Pacific (three in a rain
  shadow or the desert left out; `dev/m6_deposition_fit.R`). Leaving one
  station out, the sodium is predicted within a factor 1.55 (SD of the log
  ratio); Cl / Na in the rain is that of sea water. Wet deposition only:
  `dry` and `dust` add dry deposition, and no station lies within 35 km of
  the coast, where sea spray rises far more steeply.
  Cowlitz River: 0.0065 molc m-2 yr-1 (4.7 ueq L-1). Before, the
  deposition was chosen with `kb` and `cb` on the published orders and its
  base saturation (0.015 at `cb` = 0.1, following `cb`: 0.0084 at the
  chosen 0.056), 30 % above the rain, which the dry deposition could
  explain. With the rain value the base saturation RMSE at Cowlitz River
  was 16.4 % against 15.0 with the fitted one, and 24 of 25 published
  orders against 23 (with the sodium of its rain, the fitted value turned
  one more Ultisol into an Alfisol). With the capacities of 2027-01-01 it
  is 16.7 % with the rain and 14.9 at the best deposition, 0.010
  (`design/m6-calibration-results.md`). The deposition no longer follows `cb`.
  Honcut and Merced receive the sodium of their rain (section 4.9) but
  not its base cations, 0.0020 and 0.0012 molc m-2 yr-1: with the little
  water that percolates there (3.8 mm a year at Merced) the floor
  `bdep / (q cb)` saturates their old profiles. Merced's 3 Myr terrace
  becomes saturated (base saturation RMSE 12.0 to 22.6 %) and Honcut's two
  1.6 Myr Ultisols become Alfisols (22 of 25 orders), while Honcut's pH
  bias would fall from -0.44 to -0.16 (section 4.7); repeated on
  2027-01-01, Merced 12.8 to 23.3 % and again 22 of 25. The model's leaching
  water carries at most `cb` at full saturation whatever the
  evapotranspiration; where it concentrates the rain 20-80 times, the soil
  water should carry more (section 4.10). Ventura receives calcium dust
  and sea salt (sections 4.8, 4.9).
- The depth pattern is not reproduced: the measured base saturation rises
  with depth and is lowest in the clay-rich Bt (within profiles, +0.048 %
  per cm and -0.48 per % clay at Cowlitz River, +0.026 and -0.31 at
  Merced), the simulated one nearly uniform at the old ages, where the
  floor sets every layer below the root zone. Tried on 2026-12-15 and
  rejected (`dev/m6_fixes.R`): water taken up by the roots also leaching
  the root zone (`fw`, default 0: leaching flux `q + fw (w(z) - q)`, with
  `w(z)` the water flux of section 4.8), which strips the topsoil (base
  saturation RMSE 12.8 to 15.8 % at `fw` = 0.25, 28.6 at 1); stronger
  biocycling (`kb` = 1e-3, within-profile r 0.44 to 0.27 at Cowlitz River
  and 0.40 to -0.17 at Merced); a pH-dependent charge of clay, which the
  data do not support (near-neutral horizons hold a median acidity of 0 %
  of the CEC at Merced and 3.2 % at Ventura).
- Mobile anions of the rain (tested 2026-12-16, rejected; `adep`, default
  0, molc m-2 yr-1). The water carries `cb` at full saturation, and the
  chloride, sulphate and nitrate deposited with the rain leave with it
  as counter-ions of the bases, whatever the evapotranspiration
  concentrates: `F_i = BS_i (q cb + adep)`, so the deposition floor
  becomes `bdep / (q cb + adep)`, at most 1 (test `"mobile anions of the
  rain lower the deposition floor"`). With the rain values (`adep` = the
  rain bases, `pg_deposition()`) the floors would be Cowlitz River 0.13,
  Honcut 0.35 (its 1.6 Myr pH, 5.8, at the Ultisol limit), Merced 0.85
  (measured 0.62 at 3 Myr). Simulated (`dev/sci_anions.R`, the
  scenarios of `dev/m6_fixes.R`, `dev/output/sci_anions.rds`):

  | Scenario | BS RMSE | Merced | Cowlitz River | pH bias | Honcut | Orders |
  |---|---|---|---|---|---|---|
  | reference | 12.8 | 12.0 | 16.4 | -0.16 | -0.45 | 24/25 |
  | rain bases at Honcut and Merced | 18.3 | 22.6 | 16.4 | 0.01 | -0.16 | 22/25 |
  | anions of the rain bases | 27.0 | 36.5 | 18.0 | -0.43 | -0.75 | 20/25 |
  | anions, rain bases at Honcut and Merced | 17.6 | 20.6 | 18.0 | -0.12 | -0.33 | 22/25 |
  | anions of all rain cations, rain bases | 21.2 | 25.4 | 21.3 | -0.42 | -0.68 | 24/25 |

  The anions strip the bases that weathering supplies at Merced (measured
  94 % at 330-600 kyr) and every variant loses orders or base saturation
  fit; Ventura's sodium worsens (RMSE 6.6 to 10.9). Not adopted. With the
  capacities and `kb` of 2027-01-01 the five rows give a base saturation
  RMSE of 13.2, 18.7, 28.2, 17.5 and 23.0 % and 24, 22, 20, 22 and 24
  orders: the same verdict. In the
  measured horizons the pH at a given base saturation rises with the
  activity of the clay (CEC per kg clay; leave one chronosequence out,
  RMSE 1.16 to 0.89 over 98 horizons with clay activity), which would
  lower the pH of the kaolinitic old Honcut profiles further, against
  their bias: the Honcut pH bias stays open.
- Where the misfit is, and deeper roots (2026-12-16, `dev/sci_roots.R`,
  `dev/output/sci_roots.rds`). The weathering of the primary minerals is
  not slower at depth in the data: the loss of Ca + Mg + Na + K against
  Zr (tau) at Cowlitz River is the same at 0-30 cm and below 150 cm
  (-0.57 and -0.58 at 150 kyr, -0.76 and -0.90 at 500 kyr), while the
  simulated weathering fades with depth (`zw`; -0.77 and -0.22 at 150
  kyr), so a weathering supply at depth does not explain the measured
  rise of the base saturation there. The Honcut pH bias is in the
  topsoil: in the two 1.6 Myr profiles the measured pH is 6.2-6.9 at
  0-60 cm, 4.9-5.4 in the Bt (90-200 cm) and 5.5-6.1 below, the simulated
  4.7 at the surface and 4.8-5.1 in the Bt, which fits. Surface rich, Bt
  poor, deep layers rich is what roots do when they take up bases at
  depth and return them with the litter; Cowlitz River shows the same
  pattern (A horizons 30-40 % at 300-500 kyr, simulated 16-17 %). With
  `zr` = 0.3 m the roots hardly reach below 1 m. Roots that take up bases
  deeper than water (`zb_zr`, section 4.6), scored on the four
  chronosequences:

  | Base uptake | BS RMSE | Cowlitz River | Merced | pH bias | pH bias Honcut | Orders |
  |---|---|---|---|---|---|---|
  | reference (`zr` = 0.3 m, `kb` = 1e-4) | 12.8 | 16.4 | 12.0 | -0.18 | -0.44 | 24/25 |
  | 0.6 m, `kb` = 3e-4 | 17.1 | 15.1 | 21.1 | -0.01 | -0.11 | 24/25 |
  | 1.0 m, `kb` = 1e-4 | 17.4 | 15.4 | 21.5 | -0.01 | -0.12 | 24/25 |
  | 2.0 m, `kb` = 1e-4 | 17.3 | 14.9 | 21.6 | 0.03 | -0.05 | 22/25 |
  | 1.0 m, `kb` = 1e-4, at Honcut only | 12.8 | 16.4 | 12.0 | -0.06 | -0.12 | 24/25 |

  Deeper base uptake fixes the Honcut pH and the overall pH bias and
  improves Cowlitz River a little, but it saturates the topsoil of the 3
  Myr Merced terrace (measured 64 % at the surface, 50 % in the Bt;
  simulated 95-100 %), where 3.8 mm a year percolates and nothing removes
  the bases the roots bring up. Water and bases taken up at the same
  greater depth (`zr` = 1 m) also moves the calcite of Ventura (0 of 12
  "ca" horizons calcareous). Two variants tried with a prototype and not
  kept: a bicarbonate share of the leaching anions falling tenfold per pH
  unit (with `cb` raised to keep Cowlitz River, the Honcut bias grew to
  -0.5 to -1.0; at the same `cb` Cowlitz River lost 3 to 7 Ultisols), and
  an uptake limited by the demand of the vegetation, `U / (1 + U / ub)`,
  which limits Honcut as much as Merced (Honcut bias -0.33 to -0.52,
  Merced RMSE 15-20). With the capacities of 2027-01-01 the uptake to 1 m
  everywhere takes the base saturation RMSE from 13.2 to 17.6 % (Merced
  12.8 to 21.5) at `kb` = 3e-5, and at 1e-4 or more two Honcut Ultisols
  are lost. One uptake depth for all four is not supported:
  the default stays (`zb_zr` = 1), and `zb_zr` is the setting for a site
  whose roots are known to reach deep.
- Vegetation of the sites (2026-12-16). The bulletins describe it: the
  oldest Honcut profiles (1.6 Myr, lower Laguna Formation) are under "a
  mixed oak-grassland", only grazed, and the high terraces carry blue oak
  (*Quercus douglasii*), interior live oak and grey pine, the soils having
  "probably formed under a grass-oak savanna" (Busacca, Singer and Verosub
  1989, USGS Bulletin 1590-G, p. G42, G44). Merced's sites were chosen in
  grassland, with scattered valley oaks (Harden 1987, Bulletin 1590-A, p.
  A1, A9, A10). Blue oak roots reach 24 m or more through fractured rock
  (Lewis and Burgy 1964, in the USDA Fire Effects Information System);
  temperate grassland roots reach 2.4 m at most on average, 83 % of them in
  the top 30 cm (Canadell et al. 1996; Jackson et al. 1996). The M6
  scenarios now take up bases to 1 m at Honcut (`zb_zr` = 1 / 0.3,
  `root_uptake()` in `dev/m6_deposition.R`; `PG_ZB_HONCUT` = 1 restores
  the former): the pH bias at Honcut falls from -0.44 to -0.11 (RMSE 0.68
  to 0.62; all sites -0.18 to -0.05), the correlation with the measured
  pH from 0.67 to 0.40 (the topsoil gains bases at every age, while the
  measured contrast between topsoil and Bt grows with age), and the
  published orders are unchanged (14 of 19 at Honcut, the two Ultisols
  kept). No rooting depth was measured on these terraces, and dust
  (Busacca et al. 1989 cannot exclude it) would also raise the topsoil pH.
  The depth was then scanned on the Honcut pH (2026-12-16,
  `dev/sci_zb_honcut.R`, `dev/output/sci_zb_honcut.rds`): 0.3, 0.5, 0.75,
  1, 1.5 and 2 m give a pH RMSE of 0.68, 0.68, 0.62, 0.62, 0.66 and 0.68,
  bias -0.44 to -0.05, and keep the 10 published Alfisols and Ultisols up
  to 1 m; at 1.5 and 2 m the two oldest profiles become Alfisols. (With the
  capacities and `kb` of 2027-01-01: RMSE 0.73, 0.67, 0.69, 0.65, 0.62 and
  0.64, bias -0.57 to -0.12, -0.23 at 1 m, and the orders hold to 1.5 m.
  The depth stays at 1 m: 1.5 m gains 0.03.) 1 m is
  the deepest uptake that keeps the orders and has the lowest error. It
  moves the bias from the whole profile to its parts: the topsoil becomes
  too alkaline (+0.41 at 0-30 cm) while the Bt stays too acid (-0.19 at
  30-100 cm), the contrast the measurements show (6.2-6.9 over 4.9-5.4) is
  not reproduced, and the correlation with the measured pH falls (0.67 to
  0.42). The topsoil excess is cultivation, not the uptake
  (`dev/sci_honcut_ap.R`, `dev/output/sci_honcut_ap.rds`): 13 of the 19
  Honcut profiles, all those of 10 to 250 kyr, have a ploughed horizon
  (Ap), and the simulation is of the native soil. Their measured 0-30 cm
  pH is 6.13 on average, the native simulation 6.70 (+0.57); the cropland
  forks of the land-use run drawn within the published ranges
  (`dev/m6_land_use.R`, 100 years after conversion, median 6.05-6.13 by
  age) give -0.03. The six unploughed profiles (0.6 and 1.6 Myr) have no
  mean bias (+0.003). The ploughed topsoils scatter more than the draws
  (5.50-7.13 against 5.8-6.7; 4 of 13 within their 10th-90th percentile):
  the 40 kyr ones are neutral (6.8-7.1), those of 130 kyr acid (5.6-5.7),
  as differences of crop, fertiliser and irrigation would make; their
  history is not recorded. The pH of saturated subsoils (6.8-7.3 measured,
  6.7 simulated) is the ceiling of the pH relation, which is the median of
  the saturated non-calcareous horizons of the four chronosequences (6.74,
  interquartile 6.4-7.2).
- Integration: backward Euler with the CEC at the start of the step. The
  system is lower bidiagonal (a layer depends only on itself and the layer
  above), solved exactly for the batch with a triangular solve;
  unconditionally stable and conservative. Bases above the CEC (`BS > 1`)
  move down to the first layers with room (section 4.6); what reaches the
  base leaves the column (`bases_leached`, with the flux through the base).
- Initial state: fully saturated parent material (`Bx = CEC`) unless given.

- Illuviation carries bases: the bases of a layer sit on clay and organic
  matter in proportion to their shares of the CEC, and the clay share
  moves with the mobilised clay, routed by the same operator (linear, so
  exact and conservative). Without carbon, illuviation alone leaves the
  base saturation unchanged.

Simplifications: biocycling is a separate process (section 4.6), pH and
exchangeable Al are derived from the exchange complex (section 4.7); no
cation selectivity (one pool for Ca, Mg, K and Na); `a_clay` is constant
(kaolinisation, section 4.4.3, lowers the CEC of old clay instead).

### 4.6 Biocycling of bases (M6)

Opt-in process (`processes = "biocycling"`), run after illuviation and
before leaching. Roots take up exchangeable bases and litter returns them
at the surface:

    k_i = kb exp(-z_i / zr)                       [yr^-1]
    dBx_i/dt = -k_i Bx_i + w_i sum_j k_j Bx_j dz

- `kb` [yr^-1]: uptake rate at the surface (default 0.01: with 100-150
  molc m^-3 of exchangeable bases in the root zone, about 0.1-0.5 molc m^-2
  yr^-1, the order of base uptake by forests); `zr` [m]: e-folding depth of
  uptake (default 0.3). On the four chronosequences `kb` is chosen with
  `cb` (`dev/m6_kb.R`, `design/m6-kb-results.md`; the deposition comes
  from the rain since 2026-12-15, before it was chosen with them at
  Cowlitz River): every `kb` from 1e-5 to 1e-4 yr-1 keeps 24 of 25
  published orders and 3e-4 and 1e-3 keep 22. The base saturation at the
  measured horizons (Cowlitz River, Merced, Ventura) is best at `kb` =
  3e-5 (RMSE 14.4 %; 14.8 at 1e-5, 19.2 at 1e-4, where the orders ask for
  `cb` = 0.1, 17.3 at 3e-4). Chosen without one site, `kb` and `cb` are the
  same three times, and score 24 of 25 on the sites left out. With `a_clay`
  = 40 and `a_om` = 300 the best was 1e-4, and 21 of 25 left out. The
  uptake is then a three-hundredth of the default: in the model the bases
  taken up return within
  the step (no standing biomass) and only to the surface, so a
  forest-like uptake saturates the root zone, which the measured profiles
  do not show. The default stays 0.01, a physical order of magnitude; the
  M6 scenarios use 3e-5. (Before the coupled step below, the splitting
  error of 200 long steps hid this: `kb` = 0.01 was used.)
- `w_i` [m^-1]: litterfall returns the bases to the surface layer
  (`w_1 = 1 / dz`, 0 below), so biocycling pumps bases upward. (Returning
  them with the carbon-input profile, which includes deep root inputs, was
  tried first: with the fitted `lambda` of 0.35-1 m, deeper than `zr`, it
  pumped bases downward and made the profiles poorer at the surface.)
  Uptake is proportional to `Bx` (plants take what is exchangeable), so a
  depleted subsoil feeds little.
- Integration: backward Euler. The matrix `I + dt (diag(k) - w (k dz)^T)`
  has unit column sums weighted by `dz`, so the step conserves bases
  exactly, and it is an M-matrix, so they stay non-negative; one dense
  solve per step (`[B, N, N]`). Steady state without leaching:
  `Bx_i ∝ w_i / k_i`, every base in the surface layer.
- Bases returned above the CEC of a layer move down to the first layers
  with room (Lindley recursion `c_i = max(0, c_{i-1} + x_i - cec_i)`,
  solved with a cumulative minimum); what reaches the base leaves the
  column. The same cascade replaces, in leaching, the earlier rule that
  removed any excess from the column.
- With leaching (the M6 scenarios), biocycling and leaching (and, since
  2026-12-21, the bioturbation of the bases, section 4.4.1) are one step
  (`leach_together()` in `R/bases.R`): backward Euler for them
  together, with saturation inside the step. A layer that would hold more
  than its CEC stays at it, is leached and taken up at it, and passes the
  excess `e_i >= 0` to the layer below within the step:
  `A x + e_i - e_{i-1} = r`, `x <= cec`, `e (cec - x) = 0`, with
  `A = I + dt (L + diag(k) - w (k dz)^T)` an M-matrix. This linear
  complementarity problem is solved by active set (2-4 solves). The excess
  is then handed back to the layers it left, so that the calcite and
  sodium limits route it as before (`pg_settle_excess()`). Sodium, which
  plants do not take up, is leached on its own first and leaves the room
  `cec - Na` to the other bases.
  Why: split apart (biocycling, cascade, then leaching) or with the
  cascade only after the step, a step as long as the residence of the
  bases in the root zone (thousands of years) emptied the lower root zone
  into the surface during the step, so those layers were hardly leached.
  The base saturation then depended on the number of steps: the 1.6 Myr
  Honcut topsoil 50 % with 200 steps, 79 % with 800, 94 % with 3 200, and
  Cowlitz River at 1.2 Myr 39, 32 and 29 % over the whole profile. Coupling
  without saturation in the step did not help, nor did an exponential
  integrator of the linear part: the error was in the saturation. With it
  (at `kb` = 0.01, the strongest uptake tried), 200 steps match 3 200 to
  0.4 points at every age of the four chronosequences (whole profile;
  Cowlitz River 1.2 Myr 27.9, 27.6, 27.5 %, Honcut 1.6 Myr 46.6, 46.5,
  46.5 %), and a synthetic profile matches a run of 51 200 steps.

- Uptake depth (since 2026-12-16): the e-folding depth of the uptake of
  bases is `zr zb_zr` (default `zb_zr` = 1), so that roots can take up
  bases deeper than they take up water (`zr` also sets the water flux of
  section 4.8). Tested on the chronosequences in section 4.5 and not used
  in the M6 scenarios.

Simplifications: no standing biomass pool (uptake returns in the same
step); one uptake rate for all cations; no cation selectivity.

### 4.7 Soil reaction and exchangeable Al (M6)

Diagnostic, not state: pH and exchangeable Al are functions of the
simulated exchange complex, computed when bases are simulated
(`pg_ph()`, `pg_exchangeable_al()`), differentiable in the parameters.

    pH = ph50 + ph_slope log10(BS / (1 - BS)),   BS up to 99.5 %, pH 3.5-7.5
    pH -> pH + (1 - exp(-Cc / 28)) (ph_cal - pH)  with calcite (section 4.8)
    pH -> pH + w (ph_na - pH), w = ESP^8 / (ESP^8 + e_na^8)  with sodium (4.9)
    Al = (CEC - Bx) / (1 + exp((pH - ph_al) / 0.25))

- The pH relation has the form of Henderson-Hasselbalch for a weak acid
  exchanger (the empirical pH-base saturation curves of non-calcareous
  soils). Defaults calibrated with the 3.5-7.5 limits on 198
  non-calcareous horizons of four USGS chronosequences with pH and base
  saturation by sum of cations (`design/m6-calibration-results.md`):
  `ph50` = 5.55, `ph_slope` = 0.50 (pH 5.05 at 9 % and 6.05 at 91 % base
  saturation; RMSE 0.70 against 0.88 for the first guess, 5.5 and 1).
  Cowlitz River (56 horizons) entered once its base saturation counted
  the missing exchangeable Na as 0 (its CEC by sum is Ca + Mg + K + H);
  with the three other chronosequences alone the fit was 5.25 and 0.65,
  and Cowlitz River was simulated 0.9 pH units too acid. The relation
  differs between chronosequences: leaving one out, the fitted values beat
  the first guess at two of the four (not at Ventura, nor at Cowlitz
  River, whose pH hardly changes with base saturation, 5.7 at 50 %), so
  `ph50` is better
  treated as site-specific when data allow. The upper limit stands for the absence of
  carbonates.
- Base saturation enters the relation up to 99.5 %, the limit the
  calibration applies to the measured values (base saturation by sum of
  cations does not resolve the last half per cent). A saturated,
  non-calcareous soil then has pH `ph50 + 2.3 ph_slope` = 6.70 with the
  defaults; the 55 measured horizons with base saturation above 99.5 %,
  neither calcareous nor sodic, have pH 6.74 on average. Without the limit
  the dry sites, simulated at 99.8-100 % base saturation, reached 7.3-7.5
  (Merced bias +0.7).
- Calcareous and sodic horizons: their pH is set by calcite (section 4.8)
  or by sodium, not by the base saturation. The validation reports them
  apart (designation "ca"; exchangeable Na at least 15 % of the CEC, or
  the "n" suffix).
- Sodium raises the pH once it holds a large share of the CEC (sodium
  carbonate in the soil solution): toward `ph_na` = 10, halfway at `e_na`
  = 35 % exchangeable sodium, with a steep exponent (8). Fitted on 162
  measured horizons not designated calcareous, from their measured base
  saturation and sodium (`dev/m6_sodium_ph.R`,
  `design/m6-sodium-ph-results.md`): RMSE 0.86 against 1.05 without it;
  below 25 % sodium the pH does not rise (Merced horizons at 15-25 % are
  at pH 5.3). The fit rests on Merced M31 (four horizons at 80-120 %, pH
  9.6-10) and two Ventura horizons at 25-50 %: fitted without Merced it
  does not hold for Merced (RMSE 1.42). The simulated M31 stays 1 unit
  too low: its sodium is local, from groundwater or its landscape
  position (the other 10 kyr profile has 3.5 %), which a one-dimensional
  column does not make.
- Merced 3 Myr (China Hat, pH 3.9-4.9 at base saturation 40-76 %) was
  simulated 1.7 units too alkaline, at 85 % base saturation against 61 %:
  the percolation of the mean year (Turc), 1.5 mm, missed the wet years
  of a Mediterranean climate. With precipitation that varies between
  years (section 6, harmonisation) the percolation is 3.8 mm and China
  Hat is at 65 % base saturation and pH 5.8 at `cb` = 0.1 (measured 4.5);
  at the chosen `cb` = 0.056 the water carries fewer bases and it is at
  64 % and pH 5.7, still an Alfisol as published (77 % and pH 6.0 until
  2027-01-01). The rest is
  its own pH-base saturation relation, steeper than the common one (about
  `ph50` 4.1 and `ph_slope` 1.1, while Cowlitz River at the same base
  saturation follows the common one), with 12-20 % exchangeable Na in
  CH2 and CH3, whose salts lower the pH in water.
- Organic acids (tested 2026-12-15, `dev/m6_fixes.R`, rejected): organic
  matter carries weak acid groups, so a horizon whose CEC is mostly organic
  might be more acid at the same base saturation,
  `pH = ph50 + ph_om f_om + ph_slope log10(BS / (1 - BS))` with `f_om` =
  `a_om C / (a_clay Cl + a_om C)` (parameter `ph_om`, default 0). Fitted
  on the 198 calibration horizons (`f_om` from measured carbon and clay)
  the term has the other sign, `ph_om` = +0.4 (RMSE 0.693 against 0.702):
  the organic-rich horizons of these chronosequences are less acid at the
  same base saturation (residual of the relation -0.17 to -0.25 at `f_om`
  0.2-0.6, +0.19 below 0.05). Leaving one chronosequence out it is worse
  at Colorado (0.595 against 0.425) and Cowlitz River (0.797 against
  0.678) and no better elsewhere. `ph_om` stays 0.
- Honcut (the largest pH bias, -0.44; no exchange data; before its roots
  took up bases to 1 m, section 4.5) was too acid at both ends. Its young terraces are saturated and capped at 6.70 while
  measured at 7.0-7.3; its 1.6 Myr Ultisols are simulated at about 4 %
  base saturation, pH 4.8 against 5.8 measured (35 %, the Ultisol limit,
  would give only 5.4). The base cations of its rain (section 4.5) bring
  the bias to -0.16 but turn the two 1.6 Myr Ultisols into Alfisols and,
  at Merced, saturate the 3 Myr terrace: not adopted. The relation itself
  is not the cause (it is calibrated without Honcut, which has no base
  saturation); the floor of section 4.5 is.
- Exchangeable acidity (CEC - bases) is Al below `ph_al` (default 5) and H
  above, with a transition 0.25 pH units wide: Al3+ hydrolyses and leaves
  the exchange complex as the pH rises above about 5.5.
- Horizons: pH and Al of a horizon are computed from its own base
  saturation and acidity (the relations are not linear, so layer values
  are not averaged).
- To soilKey: `ph_h2o`, `al_cmol`, the exchangeable bases other than
  sodium as `ca_cmol` with Mg and K set to 0 (the keys compare their sum
  with Al), exchangeable sodium as `na_cmol` (0 without the `"sodium"`
  process) and `caco3_pct` with calcite.

### 4.8 Calcite (M6)

State `Cc` (molc m-3 of base equivalents; CaCO3 = 0.05 kg per molc),
process `"carbonates"` (needs `"leaching"` and precipitation in the
forcing). Bases above the CEC (released by weathering or deposited) move
down with the water, which carries at most the calcite solubility `c_cal`
(Ca at soil CO2, default 3 molc m-3) times its flux. The flux leaving a
layer falls with depth as roots take the water up,

    w(z) = q + E[(m P - q)+ exp(-z / (m zr))]

(P precipitation, q percolation below the root zone, zr the rooting depth
of section 4.6; m the precipitation of a year relative to the mean,
lognormal with the coefficient of variation `prec_cv` of the forcing, by
Gauss-Hermite quadrature: a wet year wets the soil deeper. Without
`prec_cv`, w(z) = q + (P - q) exp(-z / zr).) In each layer the exchange complex, its calcite and what
arrives from above fill the CEC; the rest r_i goes down, at most cap_i =
c_cal w_i dt / dz:

    c_i = min(cap_i, max(0, c_{i-1} + x_i + Cc_i - cec_i))
    Cc_i <- r_i - c_i

The surface layers, where much water passes, are washed of calcite and it
accumulates where the water stops, as a calcic horizon; calcite dissolves
again wherever the water can carry it or the exchange complex has room.
The recursion is a composition of clamps, which compose into clamps, so a
log-step scan computes it for all layers at once (differentiable almost
everywhere). Calcite sets the pH of a layer: it tends to `ph_cal` (8.05,
the mean of the 12 Ventura horizons designated "ca"), with weight
1 - exp(-Cc / 28), 28 molc m-3 being 0.1 % CaCO3.

The calcium comes from the atmosphere. Merced (granitic alluvium, 300 mm
of rain, 1.5 mm percolation) and Ventura (marine sandstone, 360 mm, 14 mm)
have the same total Ca (about 1.5 %), yet only Ventura has calcic
horizons: weathering alone leaves none at either. At Ventura, dust and sea
spray: `bdep` = the base cations of its rain (0.0035 molc m-2 yr-1,
`pg_deposition()`) plus 0.15 of calcium dust, scanned on the validation
(0.1-0.2), with the variable years of the forcing. The dust traps of
southern California collect 4-30 g m-2 yr-1 of silt and clay (Reheis and
Kihl 1995), with 5-20 % carbonate 0.004-0.063 molc m-2 yr-1 of calcium:
the fitted dust is 2.4 times their upper bound, and at that bound 9 of the
12 "ca" horizons are calcareous against 11 (2026-12-15,
`design/m6-science-fixes-results.md`). The dust was fitted, a setting
the literature does not support at its value, until 2026-12-16 (below). With the mean year alone
(`bdep` = 0.1) the calcite stopped at about 2 m and 5 of the 12 "ca" horizons
were calcareous (their pH 7.53 against 8.05, RMSE 0.87); wet years carry
it deeper, to 217-266 cm at 80 kyr, and 8 of the 12 are calcareous (pH
7.85, RMSE 0.57 at `cb` = 0.056). Of the 22 horizons designated "ca" or with measured pH
at least 7.8, 18 have calcite; of the 8 others with calcite, five are the
Bt of V4 (40 kyr, pH 6.3-7.2), whose twin V5 at the same age is
calcareous below 1 m. A setting fitted on one chronosequence; leaving
one age out, the pH error is unchanged (`design/m6-holdout-results.md`).

Since 2026-12-16 (`dev/sci_ventura.R`, `dev/output/sci_ventura.rds`):
part of Ventura's calcite is inherited. Its youngest profile (700 yr)
holds more calcium for its zirconium than the leached horizons (pH < 7.3)
of the profiles up to 40 kyr (Ca/Zr 69): 0.85 % CaCO3, depth-weighted,
237 molc m-3 (`parent_calcite()` in `dev/m6_deposition.R`); its C
horizons have pH 7.8 and more exchangeable Ca than CEC (calcite dissolved
by the extraction), and in the 2 kyr profile the calcium lost from the
upper 120 cm is found in the C1ca horizon below. With the inherited
calcite in every layer at the start and the dust at the upper bound of
the dust traps (0.063), 12 of the 12 "ca" horizons are calcareous. The
calcite simulated before was also too much: the fitted dust (0.15) put
10-26 % CaCO3 in the 40-80 kyr Bt horizons, whose total Ca (1.1-1.5 %)
allows at most about 3 %:

| Inherited calcite | Dust | "ca" calcareous | Other calcareous | pH bias | pH RMSE | CaCO3 RMSE (%) | Above total Ca |
|---|---|---|---|---|---|---|---|
| 0 | 0.063 | 9/12 | 8 | -0.27 | 0.78 | 4.1 | 6/23 |
| 0 | 0.15 (before) | 11/12 | 19 | 0.00 | 0.60 | 8.3 | 6/23 |
| 237 | 0 | 3/12 | 2 | -0.63 | 0.91 | 2.1 | 0/23 |
| 237 | 0.02 | 3/12 | 2 | -0.60 | 0.88 | 2.1 | 0/23 |
| 237 | 0.063 (now) | 12/12 | 14 | -0.16 | 0.71 | 5.2 | 7/23 |

(CaCO3 measured: the excess of Ca/Zr over 69; "above total Ca": horizons
where the simulated calcite exceeds all the measured calcium.) The dust
is now within the literature, and the calcite less overestimated; the pH
RMSE at Ventura rises from 0.60 to 0.71, and the calcite still sits in the
Bt where the measured horizons have little of it, deeper in the C. The
water of section 4.8 stops too high, or the dust carbonate dissolves less
than modelled. Fitted on the pH alone, leaving one age out
(`dev/m6_holdout.R`, `design/m6-holdout-results.md`), the dust would be
0.2-0.25 even with the inherited calcite: the pH asks for more calcite,
the total calcium for less, and the bound of the measured dust is kept.

Why the calcite sits too high (2026-12-16, `dev/sci_ventura_depth.R`,
`dev/output/sci_ventura_depth.rds`): weighted by the calcite, the
simulated calcite of the profiles older than 2 kyr is 53 cm above the
calcite estimated from Ca/Zr. Deeper water uptake by roots (`zr` 0.5-1.2 m,
the uptake of bases kept at 0.3 m with `zb_zr`) does not deepen it: the
roots dry the soil deeper and less calcite forms (3 to 0 of the 12 "ca"
horizons at 0.8-1.2 m). The year-to-year variability of the rain does:
wet years carry the water deeper. With the variability damped by 0.75
instead of 0.5 (section 4.5; coefficient 0.34 instead of 0.23 at
Ventura), the calcite is 20 cm too high instead of 53, 11 of 12 "ca"
horizons are calcareous and 8 others instead of 14, and the CaCO3 RMSE
halves (5.2 to 2.4 %), but the pH RMSE rises (0.71 to 0.76) and so does
the sodium RMSE (6.3 to 7.9). The damping was chosen on the published
orders (24 of 25 at 0.5; at 1 the 3 Myr Merced terrace becomes an Ultisol,
20 of 25); a damping per site is not supported by data on the rain of
each site, and it is kept at 0.5.

### 4.9 Exchangeable sodium (M6)

State `Na` (molc m-3, part of `Bx`), process `"sodium"` (needs
`"leaching"`). Weathering releases a share `f_na` of its bases as sodium:
Na / (Na + K + 2 Ca + 2 Mg) in molc of the total analyses of each
chronosequence (Merced 0.35, Ventura 0.29, Cowlitz River 0.23; default
0.2). Sodium is held far more weakly than Ca and Mg: the percolating water
carries it at `s_na` times the concentration of the other bases (two
pools, each solved implicitly). The bases above the CEC flow through a
layer as through a stirred tank over the step: with `m_in` the sodium
arriving from above, `N` the sodium of the layer (exchangeable and salt),
`c` the excess carried, `s' = s / (1 + (s - 1) ESP0)` and
`k = c s' / CEC`,

    dN/dt = m_in - c s' N / CEC
    m_out = (1 - (1 - e^-k) / k) m_in + (1 - e^-k) N

the exact solution over the step, at most `c_na` times the water flux (an
affine-min recursion, also a log-step scan). Its through-flow steady state,
`ESP / (1 - ESP) = y / (s (1 - y))` with `y` the sodium share of the
water, does not depend on the step. (Until 2026-12-15 the water took the
share `s c / (total + (s - 1) Na)` of the excess, clamped at 1: wherever a
long step's excess passed `CEC / s` every sodium ion left, and the old
Merced profiles were at 0 % from 130 kyr on whatever their supply. Now 200
and 800 steps give 5.2 and 5.1 % at depth at 250 kyr.) The water that
carries the excess is loaded with salts, and with Gapon exchange
(`ESR = K_G SAR`, `K_G` about 0.0147 (L/mmol)^1/2) the selectivity for the
bulk bases against sodium is `1 / (2 K_G C^1/2)`, about 140 at `cb` =
0.056, the order of `s_na`, and falls as the square root of the
concentration (valence dilution). `s_na` holds for water at the leaching
concentration `cb`, which carries `C_ref = w cb dt / dz` (molc m-3 per
step, `w` the water leaving the layer); carrying the excess `c` on top of
it, the water is at `cb (C_ref + c) / C_ref`, so

    s = max(1, s_na (C_ref / (C_ref + c))^g_na),   C_ref = w cb dt / dz

with `g_na` = 0.5 (Gapon; 0 keeps `s_na` at any concentration). Sodium
salts are soluble: they move apart from the calcite limit, with `c_na`
(1 molc m-3) their own. The
sodium that stays takes the exchange sites first, the rest is sodium salt
(`Ns`, part of `Cc`); the other bases fill the rest of the CEC and settle
with the calcite limit. Plants take up Ca, Mg and K, not sodium, and the litter bases
that refill the root zone leave the sodium in place; bases on mobilised
clay take their sodium with them. `ndep` adds the sodium of the rain and
of sea spray to the surface layer (default 0; `pg_deposition()`,
section 4.5).

The parent material keeps the exchangeable sodium of the youngest
profiles (Merced 8.5 %, Ventura 5.3 % of the CEC): at Merced the measured
exchangeable sodium stays at 2-7 % from the youngest to the oldest
terraces. `s_na` = 100 was scanned on the non-sodic horizons of Merced
(45-500) with the earlier routing. With that routing and no sodium in the
rain, the old Merced profiles lost all their sodium (0.8 % simulated on
the non-sodic horizons against 4.6 %, RMSE 5.6), and a sodium deposition
piled up where the water stops. With the through-flow routing, Gapon and
the sodium of its rain (`pg_deposition()`: 7.1 ueq L-1 in 300 mm, 0.0021
molc m-2 yr-1), Merced's non-sodic horizons are at 6.8 % (RMSE 5.0, r
0.29); without Gapon 5.3 %, without the rain 1.7 %
(`design/m6-science-fixes-results.md`). Slightly high now, and sensitive
to the sodium of the rain (a factor 1.4 for one station's residual about
the fitted relation). Cowlitz River and Honcut receive the sodium of their
rain too (0.0141 and 0.0024). Ventura, on the coast, is the opposite of
Merced: its calcic horizons are also sodic (15-22 % in V8, 80 kyr), and
without a supply the water and the deposited calcium take its sodium out
(0 %). Sea salt, `ndep` = 0.035 molc m-2 yr-1 there (8 kg Na ha-1 yr-1),
fitted at the chosen `cb` = 0.056, against 0.012 from its rain alone;
sites within 10 km of the coast receive 0.02-0.22 with the dry deposition
of sea spray, so the fitted value is within the literature range. Its
exchangeable sodium RMSE is 6.6 (7.5 before the new routing). The
response is steep and not proportional to `cb`, so the sea salt is
refitted at the chosen `cb` rather than scaled with it. When the sodium
salts shared the calcite-limited carrying capacity of the water, the sea
salt moved the calcite above the sodic zone (pH of the "ca" horizons 6.85
against 8.05); with a limit of their own (`c_na` = 1 molc m-3; above 3
the water takes all the sodium out) the calcite stays in the calcic
horizons.

Merced's non-sodic horizons, refitted (2026-12-16, `dev/sci_sodium.R`,
`dev/output/sci_sodium.rds`): with the current routing `s_na` = 150 fits
their mean (4.4 % against 4.5 measured, RMSE 3.3), 100 leaves them at 6.5
% (RMSE 4.3). But a higher `s_na` empties the sodic horizons where the
water stops: at Merced 3 instead of 6 simulated (10 measured), at Ventura
1 instead of 19 (19 measured), and the sodium RMSE over all horizons rises
(Merced 18.9 to 19.6, Ventura 6.3 to 7.1). The same `s_na` cannot hold
both. The sodium of Merced's rain is uncertain by a factor of about 1.4
(section 4.5): at 0.7 times it, `s_na` = 100 gives 4.9 % (RMSE 3.5) and
keeps 5 sodic horizons. The overestimate is within the uncertainty of the
rain; `s_na` stays 100. A sodium deposition for Merced alone (0.7 times the
regression on the distance to the coast) would fit, but nothing measured
at Merced supports it over the regression; the same holds for a damping
of the rain variability for Ventura alone (section 4.8). Settings per
site are kept for what is measured per site (the sea salt of Ventura, the
calcite of its sandstone, the vegetation of Honcut).

**Salts from a shallow water table** (process `"capillary"`, 2026-12-17;
`pg_capillary_input()`). Sodium otherwise enters with weathering and
deposition and only moves down. Where the water table is shallow,
groundwater rises by capillarity and leaves the soil by evaporation and
root uptake; its salts stay. The rise falls steeply with the depth of the
water table `wt` (Gardner 1958):

    q = q_cap exp(-wt / z_cap)            (m yr-1)

and it carries `c_gw` molc m-3 of cations, a share `f_gw` sodium. In each
step the salts `q c_gw dt` (molc m-2) are added above the water table in
proportion to the root water uptake, `exp(-z / zr)`, then settle with the
other bases (`pg_settle_excess()`): sodium takes exchange sites, the rest
fills the CEC or precipitates as calcite and soluble salts, and the
percolating water carries them down again. With rain enough to wash them
out they leave; under a dry climate they build up. Defaults `q_cap` = 1 m
yr-1, `z_cap` = 0.5 m (0.14 m yr-1 from a water table at 1 m, 0.02 at 2
m), `c_gw` = 20 molc m-3 (about 2 dS m-1), `f_gw` = 0.5. Only the
product `q_cap c_gw` sets the salt flux; the water itself does not enter
the water balance of the other processes. `pg_drainage_water_table()`
gives a mean water-table depth for each drainage class of the Soil Survey
Manual (6, 5, 4, 1.5, 1, 0.5 and 0.2 m from excessively to very poorly
drained) when it was not measured. A seasonal water table (since
2026-12-19; `pg_forcing(wt_months = )`, a depth for each period of the
year) gives the mean over the periods of the flux, each period with its
salts left above its own water table. The flux falls exponentially with
depth, so a few months near the surface bring up more salt than the mean
depth all year: at 0.3 m for four months and 3 m the rest of the year,
with the defaults, 0.18 m yr-1 against 0.015 at the mean depth of 2.1 m.
A water table at the surface leaves its salts in the top layer. Fitted
on the KSSL pedons in section 6.3 item 11. In a test column at 16 degC, 0.25 m of
rain and 0.01 m yr-1 of percolation, a water table at 1 m or less makes
the whole column sodic within 2000 yr; at 5 m it leaves it as without the
process. Fitted on the KSSL pedons in section 6.3 item 9.

### 4.10 v2 processes

Four opt-in processes, added in v2 (2026-12-15): Munsell value and chroma,
redox and iron redistribution, decalcification, and lateral transport on a
hillslope (catena). Without them every earlier result is unchanged.
Calibration and checks: `dev/v2_run.R`, `design/v2-results.md`. pH
buffering by organic acids was tested on the measured horizons and rejected
(2026-12-15, section 4.7). Still candidates: a leaching concentration that
follows the concentration of the soil water by evapotranspiration, so that
dry sites can receive their rain's bases without saturating (section 4.5);
the minimum of base saturation in the clay-rich Bt (section 4.5); a carbon
pool that tillage exposes, for the fast losses of cultivated soils
(section 6.5).

#### 4.10.1 Munsell value and chroma (`"colour"`)

Diagnostic, like the hue (section 4.4.5): no state, a differentiable
function of the simulated organic carbon `OC` (% of the fine earth) and
iron oxides `Fe` (% Fe2O3) (`pg_munsell()`, columns `value_moist`,
`chroma_moist` and, rounded to the chips of the charts,
`munsell_value_moist`, `munsell_chroma_moist`):

    value  = v_dark + (v_light - v_dark) exp(-OC / oc_v) exp(-Fe / fe_v)
    chroma = c_dark + (c_grey + c_fe (1 - exp(-Fe / fe_c)) (1 + a_red red) - c_dark) exp(-OC / oc_c)

Organic matter darkens a soil and masks the colour of its oxides; the
oxides darken it a little and give it its chroma, hematite more than
goethite. `red` (0 to 1) is the form of the oxides, from the redness `R`
of the hue relation (hematite plus `w_gt` times goethite, % Fe2O3):
`red = clamp(log(R / 0.3) / log(5 / 0.3), 0, 1)`, 0 at 10YR and 1 at 10R.
A matrix with neither oxides nor organic matter has chroma `c_grey` = 1
(gleyed). With redox, the colour is that of the matrix (`Fo - Fm`).

Calibrated on measured horizons only, as the hue: the 306
non-calcareous horizons of five USGS chronosequences with moist value and
chroma, organic carbon and dithionite iron; `red` from the observed hue
(the centre of the redness range each hue stands for). Least squares,
`c_grey` fixed at 1: `v_dark` 2.36, `v_light` 4.42, `oc_v` 1.78 %, `fe_v`
7.95 %, `c_dark` 2.21, `c_fe` 2.98, `fe_c` 0.332 %, `oc_c` 1.04 %, `a_red`
1.01. Value RMSE 0.60 (sd 0.75; organic carbon alone 0.64), chroma RMSE
0.92 (sd 1.41; without the form of the oxides 1.01). Leaving one
chronosequence out, both beat the mean of the training horizons at every
site (value 0.57-0.76 against 0.64-0.92, chroma 0.87-1.33 against
1.29-1.92).

Validation on the simulated chronosequences (M4 rates, parent iron of
`dev/m6_iron.R`, 354 horizons of Cowlitz River, Honcut, Merced and
Ventura): value RMSE 0.67 (mean 0.73), chroma RMSE 0.94 (mean 1.45). The
same relation on the measured carbon and iron gives 0.61 and 0.87, so most
of the error is the relation's, not the simulated carbon and iron's. The
topsoil darkening and the rise of chroma with depth are reproduced (0-20,
20-50, below 50 cm: value 3.35, 3.48, 3.69 against 3.12, 3.54, 3.84;
chroma 3.15, 3.56, 4.30 against 2.97, 3.53, 4.55). Cowlitz River is
simulated 0.5 value units too dark and Ventura 0.7 chroma units too
high.

Limits: calcite lightens a soil (calcareous horizons are 1.24 value units
lighter than the relation), and so do sand grains and bleaching; dry
colours, mottles in the matrix colour and manganese are not represented.

#### 4.10.2 Redox and iron redistribution (`"redox"`)

Needs `"iron_oxides"` and a water table in the forcing (`pg_forcing(wt,
wt_amp, wt_base)`, m). The water table oscillates over the year around
its mean depth `wt` with half-range `wt_amp` (a sinusoid), so a layer at
depth `z` is saturated for the share of the year

    s(z) = 1/2 + asin(clamp((z - wt) / wt_amp, -1, 1)) / pi

(`pg_saturation()`); a perched water table stands on a slowly permeable
layer at `wt_base`, below which `s = 0`. In the saturated part of the
year, microbes respiring the fresh organic matter reduce the iron oxides:

    r = k_red A(T) s I / (I + oc_red)

with `A(T)` the Arrhenius factor of weathering and `I` the carbon input of
the layer (kg C m-3 yr-1, the profile of section 4.1). Fe(II) is mobile:
it moves down with the percolating water (velocity `q / r_fe`), spreads by
dispersion (`d_fe`), is oxidised where the soil is aerated (rate
`k_ox (1 - s)`), where it precipitates as redox concentrations (mottles,
nodules), and leaves the column with flowing groundwater (`k_lat s`) or
through the base. Fe(II) lives days to months, so within a step its
transport is at steady state: a source `M` gives `K c = M`, with `K` the
tridiagonal transport-reaction operator, and redeposits
`diag(k_ox (1 - s)) K^-1 M`. The oxides then follow a linear system,

    dFo/dt = Q Fo,   Q = (diag(k_ox (1 - s)) K^-1 - I) diag(r)

integrated exactly over a step, `Fo(t + dt) = exp(Q dt) Fo(t)`
(`pg_redox_operator()`, built once per simulation with
`torch_matrix_exp`, differentiable). `Q` is a Metzler matrix (non-negative
off the diagonal, columns summing to at most 0), so the oxides stay
non-negative and the result does not depend on the step. The redeposited
oxides are a new state `Fm` (kg Fe m-3), a part of `Fo`: matrix oxides
(`Fo - Fm`) are reduced at the rate `r` alone (`exp(-r dt)`) and
everything redeposited goes to `Fm`. Illuviation moves only matrix oxides;
bioturbation mixes `Fm` with the rest. What leaves is the budget
`iron_lost` (kg Fe m-2). Horizons report `iron_conc` (Fe in
concentrations) and `redox_conc_pct` (its share of the oxides, a proxy of
the area of redox concentrations), and the hue, value and chroma are those
of the matrix.

Defaults chosen, not fitted (no chronosequence of the data is gleyed: one
horizon in all of USGS Bulletin 1590): `k_red` 1e-3 yr-1, `oc_red` 0.01 kg
C m-3 yr-1, `k_ox` 10 yr-1, `d_fe` 0.01 m2 yr-1, `r_fe` 30, `k_lat` 0.01
yr-1. Checks (a hydrosequence of five profiles, 10 kyr, mean water table
0.3 to 5 m, `wt_amp` 0.4 m): with the water table at 0.3 and 0.6 m the
matrix is depleted (chroma 2 or less, value 4 or more) at 35-105 cm and
the redox concentrations hold up to 97-99 % of the oxides; at 1 m the
concentrations form in the zone of fluctuation and the matrix keeps chroma
3; at 2 and 5 m nothing changes. Iron is conserved to 7e-15 kg m-2, and 50
and 400 steps differ by 1e-2 kg m-3 (0.1 %).

Limits: the electron donor is the fresh carbon input only, so a subsoil
saturated all year but without roots keeps its oxides (with the water
table at 0.3 m the matrix is grey only to 105 cm, where real Cg horizons
are grey to depth); bioturbation carries concentrations up into layers
that are never saturated; no manganese; the water table is a forcing, not
computed from the water balance.

#### 4.10.3 Decalcification (`"decalcification"`)

Needs `"carbonates"`. The water carries at most the calcite solubility
times its flux (section 4.8); with this process the solubility is no
longer the constant `c_cal` but follows the soil CO2 and the temperature
(open system calcite-CO2-water, where Ca rises with the cube root of the
CO2 pressure and falls with warming):

    c(z) = c_cal exp(-0.015 (T - 10)) (pCO2(z) / 0.004)^(1/3)

so `c_cal` becomes the solubility at 0.4 % CO2 and 10 degC. Until
2027-01-01 the reference was 1 %, where the equilibrium (constants of
Plummer and Busenberg 1982, activities after Davies) is 4.2 molc m-3 and
not the default 3; 3 is the equilibrium at 0.4 %. With the new reference
the function is within a few per cent of the equilibrium from free air to
5 % CO2. The process `"carbonates"` alone is not touched: it uses `c_cal`
as it is, a value that suits soil air near 0.4 %. The CO2 comes
from respiration: the carbon respired in the step (section 4.1) plus root
respiration `f_root` times the carbon input of each layer, diffusing to
the atmosphere (CO2 0.042 %) with coefficient `d_co2` (default 30 m2
yr-1, a moist loam) and no flux at the base. The steady
diffusion-production profile is solved layer by layer with cumulative sums
(`pg_soil_co2()`) and converted to a partial pressure with the ideal gas
law. Defaults: `f_root` 1 (root respiration equal to the input),
`d_co2` 30 m2 yr-1. The front is reported by `pg_calcite_front()`, the top
of the first layer with at least 0.5 % CaCO3.

Checks. Humid case (10 degC, 800 mm, 10 kyr): CO2 0.09 % at 2.5 cm and
0.33 % below 50 cm without root respiration, 0.13 and 0.63 % with it,
solubility 1.8-2.8 and 2.1-3.5 molc m-3; with constant solubility
the front follows the mass balance `c_cal q t / Cc0` (20 % CaCO3: 165 cm
against 167), and with the CO2 dependence it is 13-18 % deeper (195 cm). Arid case: the Kane fan chronosequence (Bighorn Basin, 165 mm, 5 to
585 kyr) has horizons designated `ca` from 3-17 cm down at every age. The
model, from a parent material with 5 to 20 % CaCO3, takes the top of the
calcareous material to 70-130 cm at 65 kyr and to 160 cm or more at 410
kyr, far below the observed 8 cm; with calcareous dust (0.03 molc m-2 yr-1)
the top stays at 75-115 cm and the calcite peaks at 95-130 cm. A negative result: in section 4.8 the water flux falls with depth by
root uptake only, so all of the 165 mm of rain passes the topsoil. In a
dry climate most rain evaporates from the top decimetres, which keeps the
carbonate near the surface (the depth of wetting). Soil evaporation in the
water flux of section 4.8 is the fix; it changes the leaching of the bases
too, and is left for later.

#### 4.10.4 Catena (`"catena"`, `pg_catena()`)

The profiles of the batch are chained down a hillslope: profile `b` has a
length `L_b` along the slope, a gradient `S_b` and a receiver (by default
the next profile; none at the foot), which define the receiver matrix
`R` (`R[b, d] = 1` when `d` drains to `b`). Three couplings, all
conservative and differentiable:

- **Lateral water.** A share `f_b = f_lat S_b / (S_b + 0.1)` of the water
  that reaches the base of a profile (its own percolation over its length
  plus what it receives) leaves as interflow to its receiver; the rest
  percolates. `Q = f (q L + R Q)` is one lower-triangular solve
  (`pg_catena_water()`); the percolation of each profile becomes
  `(q L + R Q)(1 - f) / L` and replaces `perc` in the forcing.
- **Lateral bases.** Interflow carries exchangeable bases at the
  concentration `cb` from layers weighted by `exp(-z / z_lat)`: a layer
  loses them at the rate `a = Q cb l(z) / (L cec)` and the same layer of
  its receiver gains them. Backward Euler per layer, solved over the chain
  as one batch of triangular systems; sodium moves `s_na` times faster.
  The foot exports (budget `bases_lateral`).
- **Soil creep.** Soil moves downslope with a volumetric flux per unit
  contour `k_creep S` (m2 yr-1), distributed over depth as
  `exp(-z / z_creep)`. Each layer loses `v dt / L` of its volume and the
  same layer of the receiver gains it, so layers thicken or thin; they are
  then remapped conservatively onto the fixed grid. A column that thins
  draws fresh parent material from below (`soil_produced`), one that
  thickens buries material below its base (`soil_buried`), and the foot
  exports (`soil_exported`), all in kg m-2 of primary minerals and clay.
  Every state variable moves. Sub-steps keep the share of a layer moved
  per step at most 0.5.

Checks (five profiles of 20 m, slopes 2 to 25 %, water table rising from 5
to 0.4 m downslope, 10 kyr): the mineral balance of the hillslope closes
to 4e-9 kg per m of contour; the summit, shoulder and backslope produce
16-107 kg m-2 of soil (1-8 cm), the footslope and toeslope bury 123 and 66
and the toe exports 15; percolation is 215-282 mm against 250 locally;
the carbon stock changes by at most 2 %; the toeslope is gleyed at 50 cm
(chroma 2, 97 % of the oxides in concentrations), the upper slope not.

Limits: a one-dimensional chain (no convergence or divergence of flow in
plan), wash erosion and deposition by overland flow not represented,
creep linear in slope, and the water table of each profile is a forcing,
not computed from the lateral water. No data check: KSSL records the
hillslope position for about a quarter of the pedons, which makes a
catena check on the regional data possible later.

## 5. Parameters

All parameters are stored unconstrained and mapped to their physical range:
positive rates via `exp()` (log-parameters), fractions via `sigmoid()`;
values of either sign, and switches used at 0, as they are.
This keeps gradient descent free of constraints and makes the dPL network's
output layer trivial. Each process documents its parameters, units, prior
range and literature source in its roxygen block.

`pg_param_sources()` (since 2026-12-16) says for every parameter what kind
of source its default has: a published value (13), a relation fitted on
measured horizons (20), a setting chosen by simulating the chronosequences
(2) or fitted at one of them (2), a generic order of magnitude (45), or an
option off by default (19); with the source and the soils it suits. Most
defaults are orders of magnitude: rates are meant to be fitted for a site
(sections 6.2, 6.3).

The 42 orders of magnitude were checked against the literature
(2026-12-16; the values and sources are in `source`):

- 19 lie within a published range of the same quantity; 10 of them now
  count as published values (`h`, `Ea`, `a_om`, `zr`, `a_kaol`, `a_gib`,
  `k_creep`, `D0`, `c_grey`, `f_root`), the others keep their basis with
  the range added.
- 2 lie outside. `ks` (0.004 yr-1) is a factor 1.5 below the old pools of
  ICBM (0.006) and Century (0.0068), which are rates at reference
  conditions; the M4 fits (0.0028-0.0061) bracket it. `yb` (2 molc kg-1)
  is below the bases of an average granite (3.1) and of basalt (7-11): it
  holds where part of them stays in slowly weathering K-feldspar and mica.
  Both are fitted for a site; the defaults stay. `yb` was also
  estimated from the parent material (2026-12-16, `dev/sci_yb.R`,
  `dev/output/sci_yb.rds`): the total Ca, Mg, Na and K of the youngest
  profile of each chronosequence, per kg of primary minerals and clay,
  give 4.7 (Cowlitz River), 5.6 (Merced) and 4.0 (Ventura) molc kg-1.
  With them the scenarios fit worse at every `cb` (1 to 3 times the
  chosen one): base saturation RMSE at best 13.7 against 12.8, published
  orders 23 of 25 against 24, and the sodium of Merced's non-sodic
  horizons doubles (ESP RMSE 10 to 15 against 5). The totals count the
  bases held in K-feldspar and micas, which barely weather in these
  times, and in the primary minerals that the fit leaves unweathered; the
  bases released per kg weathered are fewer. The default stays.
- 5 have published values of a related but different quantity (`phi`,
  `k_ox`, `d_co2`, `z_lat`, `rfe`).
- 16 have no published equivalent (the rates per unit of soil volume of
  weathering, illuviation, kaolinisation, biocycling and others; published
  weathering rates are per unit of mineral surface).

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
  filled with the profile median, then the median of the table; filled
  values are flagged.
- Percolation from mean annual precipitation and temperature with Turc's
  actual evapotranspiration, `AET = P / sqrt(0.9 + P^2 / L^2)`,
  `L = 300 + 25 T + 0.05 T^3` (mm), `perc = P - AET`. In M6 the annual
  precipitation varies between years (`pg_percolation(cv = )`: lognormal,
  Gauss-Hermite quadrature), with the coefficient of variation of the
  region (about 0.2 at Cowlitz River, 0.35 at Honcut and Merced, 0.45 at
  Ventura) damped by half, because the soil carries a water deficit from
  a dry year into the next (`dev/m6_deposition.R`). The mean percolation
  then rises where the mean year barely exceeds evapotranspiration:
  Merced 1.5 to 3.8 mm, Ventura 13.9 to 17.7, Honcut 62 to 67; Cowlitz
  River is unchanged. `kd` is rescaled with it, so the clay fits of M4
  are unchanged.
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

### Regional dPL on KSSL pedons, with latent ages

The chronosequences have known ages but are only five sites. KSSL has
thousands of pedons but no ages. The regional dPL learns the rates from
soil-forming factors on KSSL pedons. It treats the age of each pedon as
latent, with a prior from its landform, because rates and time trade off
(section 6.1) and only the prior sets the time scale. Results are in
`design/m5-regional-results.md`; the scripts are `dev/m5r_*.R`.

**Data.**
- California, Oregon and Washington: a wide range of climate, and four of
  the five USGS chronosequences, so the regional model can also be checked
  at known ages.
- 1678 pedons from the labtaxa KSSL snapshot, with 10 551 horizons to 2 m.
- Each pedon is mineral and non-andic, has coordinates, has four or more
  horizons from the surface to at least 1 m, and has measured organic
  carbon and clay.

**Factors x.**
- Climate: mean annual temperature, log precipitation and its seasonality
  (WorldClim 2.1).
- Relief: elevation, log slope and drainage class, from the pedon
  description.
- Parent material: six groups from `pmkind`.
- Vegetation is recorded for 6 % of the pedons, so it acts through
  climate only.
- As in M5, climate also drives the physics.

**Latent age.**

    log a_b ~ N(log m_g, s_g^2)

- g is the landform group of the pedon, or its parent-material group
  where the landform is not recorded.
- m_g runs from 2 kyr (flood plain) to 200 kyr (plateau), with s_g from
  0.8 to 1.8.
- In code: `pg_fit_dpl(fit_age = TRUE, age_sd = )`.

**Validation.**
- 1-degree spatial blocks in five folds.
- Each fit uses 600 training pedons drawn at random, because of cost:
  - one iteration (forward and backward through 40 steps) takes 2.4-6 s
    on one thread of a shared machine;
  - 300 iterations take 12-30 min.
- A held-out pedon has no age, so it is predicted at the prior median of
  its group.

Held-out RMSLE over the five folds:

| Model | Ages | SOC | Clay |
|---|---|---|---|
| default parameters | prior median | 3.15 | 0.88 |
| M5 chronosequence dPL, transferred | prior median | 0.99 | 0.82 |
| global physics | latent | 0.97 | 0.83 |
| dPL, linear | latent | 0.87 | 0.83 |
| dPL, network | latent | 0.92 | 0.80 |
| global physics | fixed at the prior median | 0.96 | 0.63 |
| dPL, linear | fixed at the prior median | **0.86** | **0.61** |
| dPL, network | fixed at the prior median | 0.91 | 0.61 |
| regression (lm), same factors | (predictor) | 0.76 | 0.57 |
| random forest, same factors | (predictor) | 0.74 | 0.56 |

What it shows:

1. **Learning rates from the factors helps.** The linear dPL with fixed
   ages beats:
   - global physics: SOC 0.96 to 0.86, clay 0.63 to 0.61;
   - the transferred chronosequence dPL: SOC 0.99 to 0.86, clay 0.82 to
     0.61.

   Its climate weights mostly agree in sign with M5. Illuviation (`kd`)
   rises with temperature and falls with precipitation. Bioturbation
   (`D0`) rises with temperature. Slow carbon decay (`ks`) falls with
   precipitation, consistently across folds (sd 0.01-0.04). The exception
   is `ks` against temperature: it rises here and falls in M5. With 600
   pedons the network gains nothing: its training loss is 13 % lower, but
   it predicts no better (SOC 0.91, clay 0.61).
2. **Latent ages improve the fit but not the spatial prediction.**
   - With latent ages the training loss falls by about 20 %. Held-out
     clay worsens from 0.61 to 0.83, with a +0.26 log bias.
   - The ages absorb each pedon's departures, so the rates are learned
     for ages that a new pedon does not have.
   - The fitted ages crowd around 10 kyr. The prior medians run from
     2 kyr (flood plains) to 200 kyr (plateaus). The fitted medians run
     from 6 to 14 kyr, except dunes, lake plains and volcanic parent
     material (0.7-3 kyr). The group order is kept only partly (Spearman
     0.69).
   - Predicting at the median fitted age of the group recovers part of
     the loss (clay 0.72).
   - The landform prior adds nothing over one flat prior (0.87 and 0.83
     either way): the data move the ages, and the prior does not hold
     them.
3. **At known ages the order reverses.** On the four USGS chronosequences
   of the region, predicted at their dated ages (mean of the five fold
   fits; M5 here has the chronosequence left out):

   | Model | Clay | SOC |
   |---|---|---|
   | latent-age models | 0.64-0.69 | 0.74-0.76 |
   | fixed-age models | 0.98-1.16 | 0.74-0.76 |
   | M5 | 0.99 | 0.79 |

   - Cowlitz River clay, the M5 failure, falls from 2.40 to about 1.0.
   - The fixed-age models learn rates that compensate the errors of the
     prior median, and the compensation fails at the true ages. The
     latent-age models keep rates that hold in time.
   - Spatial prediction without ages and prediction at known ages are two
     uses. Each wants its own fit.
4. **The process models do not beat the regressions on the same factors.**
   - SOC is 0.86 against 0.74, and clay 0.61 against 0.56.
   - The regressions are free in depth by factor. The process model has
     four learned rates, three shared depth parameters and two
     parent-material factors.
   - For SOC the gap is about the same at every depth (0.10-0.12).
     Carbon input and its depth profile are global in the model; no
     factor drives them.
   - For clay the gap is mostly in the topsoil: 0.66 against 0.59 at
     0-30 cm, 0.51 against 0.49 below 1 m.
5. **In time, the regressions lose clay** (2026-12-16,
   `dev/m5r_chrono_baselines.R`, `dev/output/m5r_chrono_baselines.rds`).
   Trained on the KSSL pedons of each fold, with the log age as a
   predictor, and asked for the four chronosequences at their dated ages
   (200 yr to 3 Myr; mean RMSLE of the five fold fits):

   | Model | Clay | SOC |
   |---|---|---|
   | process model, global rates, latent ages | 0.64 | 0.74 |
   | dPL linear or network, latent ages | 0.67-0.69 | 0.75-0.76 |
   | random forest | 1.14 | 0.71 |
   | regression (lm) | 1.37 | 0.84 |

   - Clay: the random forest is 76 % worse than the process model, worst
     at Cowlitz River (1.96 against 0.98) and Merced (1.20 against 0.70).
     The training pedons have ages from landform priors (2-200 kyr); the
     textural B grows with age beyond them, and a forest cannot
     extrapolate; the regression extrapolates its spline, wrongly.
   - SOC: the forest stays best, slightly (0.71 against 0.74). Carbon nears
     equilibrium within centuries, so age matters little to it.
   - Statistical models win in space, among soils like those they were
     trained on; the process model wins in time, the use it is made for:
     the soil at an age, past or future, that the training soils do not
     cover.
6. **Carbon input, its depth, pH and base saturation from the factors**
   (2026-12-16; `dev/m5r_run.R` with the suffixes `_itot`, `_lam` and
   `_chem`, `dev/m5r_chem_prepare.R`, `dev/m5r_compare.R`; outputs
   `dev/output/m5r_compare.rds` and the two of item 5). Mean of the five
   folds; RMSLE for SOC and clay, RMSE for base saturation (%) and pH:

   | Model | Space: SOC | Space: clay | Space: BS | Space: pH | Time: clay | Time: SOC | Time: BS | Time: pH |
   |---|---|---|---|---|---|---|---|---|
   | linear, ages fixed | 0.86 | 0.61 | | | 1.01 | 0.75 | | |
   | + `I_tot` learned | 0.86 | 0.61 | | | 1.01 | 0.78 | | |
   | + `lambda` learned | 0.86 | 0.61 | | | 1.01 | 0.73 | | |
   | + pH and BS, `cb` learned | 0.87 | 0.64 | 25.1 | 0.80 | 0.79 | 0.77 | 17.5 | 0.98 |
   | linear, latent ages | 0.88 | 0.83 | | | 0.67 | 0.76 | | |
   | + `I_tot` learned | 0.92 | 0.81 | | | 0.69 | 0.84 | | |
   | + pH and BS, `cb` learned | 0.88 | 0.69 | 28.9 | 0.84 | 0.67 | 0.76 | 17.3 | 1.07 |
   | random forest | 0.75 | 0.56 | 18.6 | 0.68 | 1.14 | 0.71 | 13.9 | 0.70 |
   | regression (lm) | 0.77 | 0.57 | 20.4 | 0.70 | 1.37 | 0.84 | 14.5 | 0.80 |

   - The carbon input from the factors changes nothing (0.861 against
     0.862), nor its depth (0.858). The stock is set by input over decay,
     and the decay `ks` was already learned from the factors; the gap to
     the forest (item 4) is not in the carbon input.
   - pH and base saturation help the latent age in space: clay 0.69
     against 0.83, the age now constrained by observations that keep
     changing for 10^5 yr. With ages fixed they cost a little on clay
     (0.64 against 0.61). In time they change little (0.67 and 0.79
     against 0.67 and 1.01).
   - pH and base saturation themselves are predicted worse than by the
     regressions, in space (pH 0.80 against 0.68) and in time (0.98
     against 0.70). The process model is too acid everywhere (bias -0.6
     in time) and loses at Cowlitz River (BS 25-30 against 17), where the
     site fits of M6 need the deposition and sea salt that the regional
     model does not have. The site-calibrated scenarios of M6 reach pH
     RMSE 0.75 and BS 12.8 on the same horizons.
   - The process model keeps its advantage in time for clay only; for
     carbon and for the chemistry the regressions trained on the region
     stay better.
7. **Deposition, the pH relation of the region and iron oxides**
   (2026-12-16; suffixes `_chemdep`, `_chemph` and `_chemfe`; section 10
   of `design/m5-regional-results.md`). `pg_fit_dpl()` and
   `pg_predict_dpl()` take known parameters per profile (`fixed`) and
   inherited iron oxides (`initial$iron`, `initial_iron`); `pg_observe()`
   takes the dithionite iron (`iron`).

   | Model, ages fixed | Space: BS | Space: pH | Space: iron | Time: BS | Time: pH | pH bias in time | Time: iron |
   |---|---|---|---|---|---|---|---|
   | pH and BS (item 6) | 25.1 | 0.80 | | 17.5 | 0.98 | -0.56 | |
   | + deposition of bases | 25.3 | 0.81 | | 17.3 | 0.83 | -0.18 | |
   | + pH relation fitted | 24.1 | 0.75 | | 18.9 | 0.79 | -0.04 | |
   | + iron oxides (with deposition) | 25.5 | 0.81 | 0.58 | 17.5 | 0.83 | -0.19 | 0.31 |
   | random forest | 18.6 | 0.68 | 0.77 (0.58 with the inherited iron) | 13.9 | 0.70 | | 0.78 (0.45) |
   | regression (lm) | 20.4 | 0.70 | 0.81 | 14.5 | 0.80 | | 0.98 |

   - The deposition from precipitation and distance to the sea halves the
     acid bias in time and brings Cowlitz River close (pH RMSE 0.90 to
     0.46); in space, far from the sea for most pedons, it changes
     nothing. Sea salt only feeds the sodium pool, which the regional
     model does not simulate.
   - The larger error was the pH relation. On the measured base
     saturation of the KSSL horizons, the relation calibrated on the
     chronosequences has RMSE 0.80 and bias -0.47 (horizons at 90-99 %
     have pH 7.5, not 6.2). Fitted on the region, `ph50` is 5.8-5.9 and
     `ph_slope` 0.43-0.68: no bias, pH as good as the regression in time
     and better than the forest at Cowlitz River (0.34 against 0.36). The
     package default stays the chronosequence calibration; the regional
     values are for KSSL-like soils.
   - Most of the iron comes with the parent material: in space a forest
     given the same inherited iron predicts it as well (0.58). In time
     the process model is better (0.31 against 0.45), above all at the
     old sites where iron accumulates over 10^5 yr.
   - Colour is not fitted: its hue is categorical and derived in the
     model from the iron oxides and the carbon, both now observed.

8. **Carbon profile, mineral protection, the age prior and sodium**
   (2026-12-16; suffixes `_cz`, `_cl`, `_chemna` and `_chemnal`;
   `dev/sci_age_prior.R`; section 11 of `design/m5-regional-results.md`).
   Three carbon parameters, off by default (0): `f_lit`, the share of the
   input entering the surface layer as litter; `kz`, the fall of the
   decay rates with depth, `exp(-kz z)` (Koven et al. 2013); `b_clay`,
   mineral protection, `ks` times `(clay / 200)^-b_clay` in each layer
   (Hassink 1997; the texture terms of Century and RothC).
   `pg_observe()` takes the exchangeable sodium percentage (`esp`).

   | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Space: ESP | Time: ESP |
   |---|---|---|---|---|---|---|
   | known ages | 0.862 | 0.610 | 0.747 | 1.009 | | |
   | + litter and depth (`_cz`) | 0.863 | 0.610 | 0.746 | 1.018 | | |
   | + mineral protection (`_cl`) | 0.846 | 0.610 | 0.821 | 1.034 | | |
   | + sodium, calcite (`_chemna`) | 0.864 | 0.637 | 0.753 | 0.831 | 1.42 | 1.37 |
   | + `f_na` from the factors (`_chemnal`) | 0.866 | 0.632 | 0.758 | 0.857 | 1.32 | 1.29 |
   | random forest | 0.748 | 0.564 | 0.713 | 1.135 | 0.96 | 1.08 |

   - **Carbon.** The regional fit puts no litter at the surface (`f_lit`
     at its bound 0) and keeps `kz` near 0.7 m-1 with no gain. The error
     left is shrinkage between sites (topsoils poor in carbon too high,
     rich ones too low) and grows with the clay of the horizon (residual
     -0.31 to +0.21 from the sandiest to the most clayey fifth; the
     factors explain none of it). Mineral protection (`b_clay` 0.22-0.28)
     takes part of it in space (0.862 to 0.846) but loses in time (0.747
     to 0.821): the chronosequence soils gain clay with age, and the
     protection then holds carbon the young profiles do not have. The
     option stays off by default.
   - **The age prior.** Averaging the prediction over the log-normal
     prior (Gauss-Hermite, 7 nodes) instead of taking its median lowers
     the clay error of the latent-age models in space (linear 0.83 to
     0.76, `_chemph` 0.67 to 0.64); carbon does not change.
   - **Sodium** in the region is not sea salt: horizons with ESP > 15
     are 2-4 % near the coast and 24-42 % below 400 mm of rain, and 37 %
     of the very poorly drained horizons against 9 % of the well drained.
     With sodium and calcite simulated, the calcareous and sodic horizons
     are fitted too (pH on 8863 horizons, ESP on 5036). The model gets
     the mean ESP but not its spread (bias -1.6 in log on the horizons
     above 15, +0.6 below 1); learning `f_na` from the factors helps a
     little (1.42 to 1.32). Its sodium only moves down with percolation:
     the salts brought up from a shallow water table, which make the
     sodic soils of the valleys, are not in the model.

9. **Capillary salts, the carbon start, all pedons, geologic ages and
   clay as a factor** (2026-12-17; suffixes `_chemcap`, `_czs`, `_full`,
   `_geo` and `_clf`; section 12 of `design/m5-regional-results.md`).
   Each attacks one limit of item 8; none closes it.

   | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Space: ESP | Time: ESP |
   |---|---|---|---|---|---|---|
   | known ages | 0.862 | 0.610 | 0.747 | 1.009 | | |
   | litter from a start of 0.3 (`_czs`) | 0.865 | 0.610 | 0.749 | 1.023 | | |
   | all pedons, 600 iterations (`_full`) | 0.853 | 0.606 | 0.731 | 1.031 | | |
   | geologic age priors (`_geo`) | 0.863 | 0.607 | 0.747 | 0.989 | | |
   | log parent clay a factor, `b_clay` learned (`_clf`) | 0.841 | 0.606 | 0.899 | 1.015 | | |
   | sodium, `f_na` learned (`_chemnal`) | 0.866 | 0.632 | 0.758 | 0.857 | 1.32 | 1.29 |
   | + capillary salts (`_chemcap`) | 0.866 | 0.616 | 0.759 | 0.938 | 1.38 | 1.28 |
   | latent ages, linear | 0.876 | 0.831 | 0.759 | 0.672 | | |
   | + geologic age priors (`_geo`) | 0.878 | 0.827 | 0.759 | 0.676 | | |
   | + `_clf` | 1.063 | 0.787 | 1.093 | 0.659 | | |
   | latent ages, `_chemcap` | 0.873 | 0.665 | 0.751 | 0.714 | 1.32 | 1.28 |
   | random forest | 0.748 | 0.564 | 0.713 | 1.135 | 0.96 | 1.08 |

   - **Capillary salts** (section 4.9; the water table from the drainage
     class, `c_gw` learned from the factors, `z_cap` and `f_gw` shared).
     The fit turns the process off where it should act: `c_gw` is 50
     molc m-3 on the well drained pedons, where a water table at 5-6 m
     cancels it anyway, and 0.01 on the very poorly drained; `z_cap` falls
     to 0.28 m, `f_gw` to 0.14. The ESP error of the poorly drained classes
     grows (class 6: 1.42 to 1.68). Only 37 % of the very poorly drained
     horizons are sodic: the drainage class says where the water table is
     shallow, not where its water is saline, and one depth per class
     cannot separate them. The process stays, off by default, for sites
     with a measured water table and groundwater.
   - **The carbon start.** Started from `f_lit` = 0.3 and `kz` = 1 m-1,
     the fit drives `f_lit` back below 0 (no litter) and `kz` to 1.2-1.3
     m-1: the data reject a surface input, it was not the start. The
     residual by depth does not move (-0.41 at 0-10 cm, +0.27 at 50-100
     cm).
   - **All pedons** (1230-1470 a fold, 600 iterations; 1.5 h a fit
     against 0.3 h): SOC 0.862 to 0.853 in space and 0.747 to 0.731 in
     time; clay barely moves. The 600-pedon sample was a small part of the
     gap to the forest.
   - **Geologic ages.** The latent-age prior of each pedon is truncated to
     the age range of its map unit (USGS OFR 2005-1305, the geologic maps
     of California, Oregon and Washington; Ludington et al. 2007) and moment
     matched (`dev/m5r_geol_ages.R`). 409 pedons lie on Quaternary units;
     the prior of 367 changes (Oregon Qs, 100 pedons, 20 to 59 kyr;
     Washington Qa and Oregon Qal, 10-20 to 3.4 kyr); the California unit
     Q (0-5.3 Ma, 383 pedons) says nothing. Refitted, the errors change by
     less than 0.005 over all pedons; on the changed ones the clay of the
     latent-age model worsens (0.915 to 0.949, bias +0.15 to +0.25). A
     map unit dates its deposit, not the surface the soil formed on.
   - **Clay as a factor of carbon.** With the log parent clay among the
     factors and mineral protection learned for each pedon, SOC in space
     improves at known ages (0.862 to 0.841, the best process model) but
     not in time (0.747 to 0.899), and with latent ages it fails (1.063:
     the held-out pedons, at the median of their prior, are 0.3-0.6 too
     high in log at every depth). The learned `b_clay` is below 0, and
     cut to 0, for most pedons. As with `_cl` (item 8), what helps between
     sites in space does not hold along a chronosequence.

10. **A deep carbon pool, measured groundwater and dated surfaces**
    (2026-12-18; suffixes `_cd`, `_chemgw` and `_dated`; section 13 of
    `design/m5-regional-results.md`). The three answers to the limits of
    item 9. Before them, the parent material of the pedons was corrected:
    the pattern for volcanic ash also took "outwash", and 31 pedons on
    glacial outwash were classed volcanic (74 to 43 volcanic pedons);
    every model below was refitted on the corrected data (most errors of
    item 9 change by 0.025 or less; the ESP of the latent-age `_chemnal`
    goes from 1.31 to 1.35).

    | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Space: ESP | Time: ESP |
    |---|---|---|---|---|---|---|
    | known ages | 0.860 | 0.614 | 0.750 | 1.016 | | |
    | + deep carbon (`_cd`) | 0.836 | 0.614 | 0.670 | 1.023 | | |
    | geologic age priors (`_geo`) | 0.861 | 0.614 | 0.750 | 1.006 | | |
    | + dated moraines (`_dated`) | 0.861 | 0.610 | 0.750 | 0.998 | | |
    | sodium, `f_na` learned (`_chemnal`) | 0.863 | 0.637 | 0.758 | 0.872 | 1.32 | 1.31 |
    | + measured groundwater (`_chemgw`) | 0.864 | 0.635 | 0.755 | 0.872 | 1.35 | 1.31 |
    | latent ages, linear | 0.874 | 0.821 | 0.760 | 0.677 | | |
    | + `_cd` | 0.876 | 0.963 | 0.675 | 0.749 | | |
    | + `_geo` | 0.875 | 0.814 | 0.760 | 0.682 | | |
    | + `_dated` | 0.875 | 0.802 | 0.760 | 0.681 | | |
    | latent ages, `_chemnal` | 0.864 | 0.675 | 0.755 | 0.705 | 1.35 | 1.32 |
    | latent ages, `_chemgw` | 0.869 | 0.681 | 0.754 | 0.699 | 1.31 | 1.34 |
    | random forest | 0.748 | 0.565 | 0.709 | 1.160 | 0.96 | 1.08 |

    - **Deep carbon** (section 4.1; `f_doc`, `lambda_doc` and `k_doc`
      fitted on the region, one value each, from `f_doc` = 0.02). It is
      the first change since item 8 that moves the depth residual: from
      -0.42, -0.04, +0.24, +0.26 and -0.10 at 0-10, 10-30, 30-60, 60-100
      and below 100 cm to -0.21, +0.08, +0.18, +0.09 and -0.07. SOC in
      space goes from 0.860 to 0.836, and in time from 0.750 to 0.670,
      better than the forest (0.709; Cowlitz River 0.54 against 0.74,
      Ventura 0.70 against 0.83); clay does not move. The five folds agree:
      `f_doc` 0.036-0.052, `lambda_doc` 2.1-2.8 m (the sorbed carbon
      spreads over the whole column) and `k_doc` 0.0022-0.0025 yr-1 (mean
      residence 400-460 yr). That turnover is faster than the radiocarbon
      ages of subsoil carbon: stocks alone fix the ratio of input to decay
      of the pool, not each. With latent ages the pool trades with the
      age: in two folds the training ages become much younger (median 0.19
      and 0.43 of the prior, against 0.48-0.50 without the pool), and the
      held-out pedons, predicted at the median of their prior, are too high
      in clay (bias +0.69 and +0.71 in log) and carbon (+0.28 and +0.32).
      With ages fixed the pool is safe; it stays off by default.
    - **Measured groundwater** (`dev/m5r_groundwater.R`). The water-table
      depth is the median of the shallow wells within 3 km (USGS Water
      Data, 743 pedons), else the equilibrium grid of Fan et al. (2017);
      the salinity `c_gw` (specific conductance / 100) and sodium share
      `f_gw` of the groundwater come from the wells within 10 km (Water
      Quality Portal, 1236 pedons; regional median elsewhere), fixed for
      each pedon; `q_cap` and `z_cap` shared. Saline groundwater goes with
      sodic soils: the conductance near a pedon has a Spearman correlation
      of 0.44 with its largest ESP, and 47 % of the pedons near wells above
      1000 uS cm-1 are sodic against 14 % near fresher wells. The depth of the
      wells does not (correlation 0.09, the grid 0.10, the drainage class
      0.15): even on the very poorly drained pedons the median well water
      is 3.9 m down, the aquifer and not the seasonal water table of the
      soil. The fit then turns the capillary rise off (`z_cap` 0.02-0.17
      m, `q_cap` 0.01-0.06 m yr-1): ESP 1.32 to 1.35 with fixed ages,
      1.35 to 1.31 with latent ages (1.73 to 1.64 near saline wells); the
      sodic horizons stay too low (bias -1.1 to -1.4).
    - **Dated surfaces** (`dev/m5r_dated_ages.R`). Radiocarbon and
      luminescence ages of the public compilations lie near only 10-30
      pedons, and KSSL has no age field. Cosmogenic exposure ages reach
      further through the map unit: of 123 dated moraines and surfaces of
      the region (expage-202610, 515 10Be samples, the median of each
      group), none lies within 2 km and 150 m of a glacial pedon, but 27
      pedons lie on the same glacial unit as one within 15 km (California
      and Washington Qg). Their prior moves from 18-65 kyr (median 37, the
      geologic prior) to 15.5-36.5 kyr (median 21), sd of log age 0.4. On
      their 166 horizons clay goes from 0.945 with the geologic prior
      (0.906 with the landform one) to 0.805 at fixed ages, and from 1.514
      (1.378) to 1.309 with latent ages, still too high (bias +0.22 and
      +0.71); SOC does not move. Over all pedons the changes are below
      0.015: measured ages help where they exist, and they exist on 2 % of
      the pedons.

11. **A seasonal water table and subsoil radiocarbon** (2026-12-19;
    suffixes `_chemwt`, `_cd14` and `_cdz14`; section 14 of
    `design/m5-regional-results.md`). The two answers to the Next of item
    10.

    | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Space: ESP | Time: ESP |
    |---|---|---|---|---|---|---|
    | known ages, deep carbon (`_cd`) | 0.836 | 0.614 | 0.670 | 1.023 | | |
    | + radiocarbon of 116 profiles (`_cd14`) | 0.839 | 0.611 | 0.668 | 1.035 | | |
    | + decay slowed with depth (`_cdz14`) | 0.840 | 0.611 | 0.668 | 1.035 | | |
    | measured groundwater (`_chemgw`) | 0.864 | 0.635 | 0.755 | 0.872 | 1.35 | 1.31 |
    | + seasonal water table (`_chemwt`) | 0.862 | 0.635 | 0.758 | 0.881 | 1.38 | 1.36 |
    | latent ages, `_cd` | 0.876 | 0.963 | 0.675 | 0.749 | | |
    | + `_cd14` | 0.878 | 0.810 | 0.647 | 0.720 | | |
    | + `_cdz14` | 0.878 | 0.809 | 0.649 | 0.720 | | |
    | latent ages, `_chemgw` | 0.869 | 0.681 | 0.754 | 0.699 | 1.31 | 1.34 |
    | + `_chemwt` | 0.870 | 0.682 | 0.752 | 0.690 | 1.37 | 1.38 |
    | random forest | 0.748 | 0.565 | 0.709 | 1.160 | 0.96 | 1.08 |

    - **Seasonal water table** (section 4.9; `dev/m5r_seasonal_wt.R`).
      Each pedon takes the soil survey component of its map unit (SSURGO,
      Soil Data Access) with the name of its series (964 pedons), else the
      largest; the depth of free water in each month is the top of its
      shallowest wet layer. 427 pedons are wet in some month; the survey
      records the months only where a water table comes within 2 m, and
      the other months take the aquifer depth of item 10, at least 2 m.
      The salts of the groundwater are those of `_chemgw`. Wet months and
      saline wells (above 1000 uS cm-1) together mark the sodic soils: 26
      of 37 such pedons are sodic, against 37 of 97 near saline wells
      without wet months, 34 of 205 wet near fresher wells and 58 of 422
      with neither. The fit keeps the rise small (`q_cap` 0.003-0.18 m
      yr-1, `z_cap` 0.06-0.34 m). The sodic horizons (pedons whose largest
      ESP is 15 or more) are half as much too low: bias -0.68 to -0.41
      with fixed ages, -0.53 to -0.16 with latent ages (the wet ones -0.98
      to -0.82 and -0.76 to -0.42). But the horizons near saline wells
      now get too much sodium on average (bias -0.11 to +0.58 where wet,
      +0.74 to +0.99 elsewhere, fixed ages), and the ESP error grows
      (1.35 to 1.38, 1.31 to 1.37). The water table now says where salts
      come up; nothing in the model says which of the wet, saline soils
      stay non-sodic (drainage, irrigation, gypsum).
    - **Subsoil radiocarbon** (section 4.1; `dev/m5r_radiocarbon.R`). Of
      the International Soil Radiocarbon Database (Lawrence et al. 2020),
      116 control profiles (forest, grassland, shrubland) within 100 km of
      a KSSL pedon, from 26 studies: 507 horizons with Delta-14C, 264 below
      30 cm, the soil age of 40 profiles (the parent-material prior of the
      region for the others). The median is +32, -83, -169, -252 and -470
      per mil at 0-10, 10-30, 30-60, 60-100 and 100-200 cm. The fits on
      the stocks alone (`_cd`) give -36 per mil at 1-2 m (bias +452, RMSE
      476). With the profiles in the training set (`_cd14`, sd 0.1 on the
      log of the fraction modern) the pool hardly moves (`k_doc`
      0.0017-0.0027 yr-1, `f_doc` 0.037-0.051; bias at 1-2 m +430 with
      fixed ages, +415 with latent ages). Along the ridge of equal stocks
      (`f_doc` and `k_doc` scaled together, fold 1) the radiocarbon misfit
      halves at a scale of 0.03 (`k_doc` 7.6e-5 yr-1, -257 per mil at 1-2
      m), but the misfit of the KSSL carbon grows more (negative
      log-likelihood 54.7e3 to 65.1e3): so slow a pool does not fill
      within the 10-20 kyr of the soils. Decay slowed with depth
      (`_cdz14`, `kz` shared; Koven et al. 2013) does not help: started
      from 1.2 m-1, the value of the stocks alone (`_czs`), the fit takes
      `kz` to -0.13-0.74 m-1 (0 below 0), and the errors are those of
      `_cd14` (started from 0.5 m-1 it went below 0 within the first
      iterations, where `kz` has no gradient). What the radiocarbon does:
      it holds the latent ages. With `_cd` two folds fitted much younger
      training ages (median 0.19 and 0.43 of the prior) and the held-out
      pedons came out too high in clay (bias +0.71 and +0.69); with
      `_cd14` the ages stay at 0.44-0.87 of the prior and these biases are
      +0.32 and +0.34: clay in space 0.963 to 0.810 (`linear` 0.821), and
      SOC in time 0.647, the best of the report (forest 0.709). The carbon
      of the radiocarbon profiles improves too (RMSLE 0.93 to 0.76 with
      fixed ages; at 1-2 m, 1.41 to 0.81). Where the old carbon is: below
      60 cm the median is -341 per mil on alluvium, -223 on loess and -123
      on residuum, and -296 on surfaces younger than 3 kyr (5 horizons),
      older than their soil. The subsoil carbon of alluvium came with the
      sediment; every simulated soil starts without carbon.

12. **Carbon inherited from the parent material** (2026-12-20; suffixes
    `_ci14`, `_ci14f` and `_ci14d`; section 15 of
    `design/m5-regional-results.md`). The answer to the first Next of
    item 11: `_cd14` with the pool `Ci` of section 4.1, `c_inh` learned
    from the factors (started from 1 kg C m-3), `k_inh` and `f14_inh`
    shared (`_ci14`); with `f14_inh` learned from the factors too
    (`_ci14f`); or with the deep pool held at the values of the `_cd14`
    fit of the same fold and age model (`_ci14d`). Delta-14C bias over
    the 507 horizons of the ISRaD profiles, per mil.

    | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Delta-14C bias |
    |---|---|---|---|---|---|
    | known ages, `_cd14` | 0.839 | 0.611 | 0.668 | 1.035 | +151 |
    | + inherited carbon (`_ci14`) | 0.817 | 0.612 | 0.792 | 1.039 | +69 |
    | + `f14_inh` from the factors (`_ci14f`) | 0.817 | 0.612 | 0.792 | 1.039 | +68 |
    | + the deep pool of `_cd14` held (`_ci14d`) | 0.833 | 0.612 | 0.632 | 1.036 | +120 |
    | latent ages, `_cd14` | 0.878 | 0.810 | 0.647 | 0.720 | +140 |
    | + `_ci14` | 0.887 | 0.660 | 1.032 | 0.935 | +72 |
    | + `_ci14f` | 0.887 | 0.660 | 1.031 | 0.935 | +68 |
    | + `_ci14d` | 0.881 | 0.772 | 0.597 | 0.835 | +107 |
    | random forest | 0.748 | 0.565 | 0.709 | 1.160 | |

    - **Fitted alone, the inherited carbon replaces the deep pool.** In 9
      of the 10 `_ci14` fits `f_doc` falls below 0, where it has no
      gradient, and the deep pool is off. `c_inh` is 1.3-3.8 kg C m-3 by
      parent material with fixed ages and 2.4-5.1 with latent ages (0 on
      glacial till in every fold), `k_inh` 1.4e-5-4.1e-5 and 5.3e-5-5.6e-5
      yr-1 (mean residence 18-73 kyr), `f14_inh` 0.60-0.98. The
      Delta-14C bias halves (RMSE 231 to 217 per mil with fixed ages, 221
      to 195 with latent ages) and SOC in space improves with fixed ages
      (0.839 to 0.817). With latent ages the training ages stay nearer
      their prior (median 0.72-0.90 of it, 0.62-0.94 with `_cd14`) and
      clay in space falls from 0.810 to 0.660, in all five folds. But the
      chronosequences lose their carbon (SOC in time 0.668 to 0.792 and
      0.647 to 1.032, too low at all four): the inherited carbon only
      falls, and on their older surfaces it has gone, where the deep pool
      kept filling. The training pedons, 10-20 kyr old, do not tell a
      pool that fills from one that drains. With latent ages clay in time
      worsens too (0.720 to 0.935, too low at all four, most on the
      Cowlitz and Merced terraces).
    - **By soil age** (`dev/sci_radiocarbon_age.R`; the ages of the ISRaD
      profiles, dated or from the prior). Below 60 cm the bias of
      `_cd14` is about +200 per mil on soils younger than 30 kyr and +300
      at 30-100 kyr; with `_ci14` and latent ages it is +11 (below 5 kyr),
      -11 (5-30 kyr) and +6 (30-100 kyr), with fixed ages +75, -147 and
      +161. On the 21 dated profiles older than 100 kyr (the Merced
      terraces, ISRaD entries Baisden_2007 and Harden_1987; the Cowlitz
      River terraces, Lawrence_2015; the marine terraces near Santa Cruz
      and Cape Mendocino, Masiello_2004 and Lawrence_2021) the bias stays
      at +350 to +390 in every variant: their old subsoil carbon is that
      of the soil, held by its minerals (Torn et al. 1997, Masiello et
      al. 2004). In the topsoil (0-10 cm) the bias goes from +20 to -24
      with `_ci14`: `c_inh` is the same at every depth.
    - **`f14_inh` from the factors (`_ci14f`)** changes little: alluvium
      takes 0.86-0.95 against 0.97-0.99 for loess with fixed ages, the
      RMSE of Delta-14C moves by 1 per cent, and SOC and clay do not move.
    - **With the deep pool of `_cd14` held (`_ci14d`)** the inherited
      carbon becomes a supplement: `c_inh` goes to the residual soils
      (3.5-8.6 kg C m-3 with fixed ages, 6.6-14.4 with latent ages) and is
      0 on loess in 8 of the 10 fits, `k_inh` 6.6e-5-4.3e-4 yr-1 (mean
      residence 2-15 kyr), `f14_inh` 0.29-0.91. The radiocarbon improves
      less (bias at 1-2 m +402 and +391, against +430 and +415) but SOC
      improves in space and in time at once: with fixed ages 0.839 to
      0.833 and 0.668 to 0.632, the best in time of the report, with clay
      unchanged. With latent ages SOC in time is 0.597, but clay trades
      space (0.810 to 0.772) for time (0.720 to 0.835). The carbon of the
      ISRaD profiles improves too (RMSLE 0.756 to 0.746 and 0.705 to
      0.679). A pool of a few thousand years on residuum is closer to the
      slow carbon of the soil than to carbon brought in with a sediment:
      held next to the deep pool, `Ci` fills what the two pools leave.
13. **The switches on a log scale and the carbon held by the clay**
    (2026-12-20; suffixes `_cj14`, `_cm14` and `_cm14k`; section 16 of
    `design/m5-regional-results.md`). The answer to the first and third
    Next of item 12: `_ci14` with `f_doc` and `c_inh` on the log scale of
    section 4.1, so that the deep pool and the inherited carbon are fitted
    together (`_cj14`); with the carbon held by the clay, `f_min`, `q_min`
    and `k_min` shared and started from 0.1, 0.05 kg C kg-1 and 1e-5 yr-1
    (`_cm14`); and `_cm14` with `k_inh` held at its default of 1e-4 yr-1
    (`_cm14k`). Delta-14C over the 507 horizons of the ISRaD profiles,
    RMSE and bias, per mil.

    | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Delta-14C |
    |---|---|---|---|---|---|
    | known ages, `_cj14` | 0.832 | 0.612 | 0.709 | 1.038 | 201, +62 |
    | + carbon held by the clay (`_cm14`) | 0.815 | 0.616 | 0.680 | 1.067 | 179, +62 |
    | + `k_inh` held (`_cm14k`) | 0.807 | 0.615 | 0.688 | 1.063 | 181, +48 |
    | latent ages, `_cj14` | 0.996 | 0.663 | 0.965 | 0.880 | 190, +50 |
    | + `_cm14` | 0.916 | 0.670 | 0.794 | 0.769 | 141, -50 |
    | + `_cm14k` | 0.932 | 0.675 | 0.730 | 0.946 | 151, -74 |
    | random forest | 0.748 | 0.565 | 0.709 | 1.160 | |

    - **On the log scale the deep pool stays.** `f_doc` is 0.004-0.015 in
      all 30 fits (below 0 in 9 of the 10 `_ci14` fits), a quarter of its
      value in `_cd14` (0.035-0.055): the inherited carbon takes the rest.
      Against `_ci14`, SOC in time improves (0.792 to 0.709 with fixed
      ages, 1.032 to 0.965 with latent ages) and so does the radiocarbon
      (RMSE 217 to 201 and 195 to 190 per mil), but `_ci14d`, with the
      deep pool of `_cd14` held, stays the best in time (0.632 and 0.597).
      With latent ages `c_inh` grows to 8.6-27 kg C m-3 (median over the
      pedons, up to 74 by parent material) and SOC in space worsens (0.887
      to 0.996, too low in four of the five folds).
    - **With fixed ages the clay holds the old carbon of old soils.**
      `f_min` is 0.03-0.27, `q_min` 0.007-0.016 kg C per kg clay and
      `k_min` 2.2e-5-6.7e-5 yr-1 (mean residence 15-45 kyr). Below 60 cm
      the bias on the 21 dated profiles older than 100 kyr goes from +342
      to +226 per mil (RMSE over all their horizons 288 to 257), on soils
      of 30-100 kyr it does not move (+136 to +133). SOC improves in space and in time at once (0.832
      to 0.815 and 0.709 to 0.680), the best process model in space with
      `_cm14k` (0.807). The clay holds little carbon in the topsoil, where
      the bomb is: putting the bomb carbon into it (`Rm`) changes the
      fitted values in the third digit. Five topsoil horizons of profiles
      200 kyr to 3 Myr old get +520 to +3040 per mil in one or two folds
      (the splitting of section 4.4.1); without them the bias at 0-10 cm
      is +26 (RMSE 86, against -11 and 80 with `_cj14`).
    - **With latent ages the radiocarbon takes the age as its knob.** In
      `_cm14` `c_inh` grows (median 14-23 kg C m-3, 78-246 on residuum)
      and decays fast (`k_inh` 9e-4-1.7e-3 yr-1, mean residence 600-1100
      yr), and the training ages fall to 0.43-0.59 of their prior (0.64-
      0.84 with `_cj14`): a start of carbon that young soils keep and old
      soils lose. The radiocarbon is the best of the report (RMSE 141,
      160 on the dated profiles; 182 on those older than 100 kyr, against
      283) but too old at every depth (bias -31 to -75 per mil). Holding
      `k_inh` (`_cm14k`) keeps `c_inh` at 1.3-5.7 kg C m-3, and the ages
      move the other way, to 1.24-1.63 of their prior, with the clay
      carbon almost off (`f_min` 0.002-0.008, `k_min` 5e-7-2.4e-6 yr-1):
      older soils make older carbon. The radiocarbon stays close (RMSE
      151, bias -74), SOC moves from space to time (0.916 to 0.932, 0.794
      to 0.730) and clay worsens in both (0.670 to 0.675, 0.769 to 0.946).
      With fixed ages holding `k_inh` changes little (SOC 0.815 to 0.807
      in space, 0.680 to 0.688 in time): `c_inh` is 0.1-9.3 kg C m-3 by
      parent material in `_cm14k`, and the same in `_cm14` apart from
      glacial till in fold 4 (18) and residuum in fold 5 (1915), the folds
      where `k_inh` is fastest (2.6e-4 and 4e-4 yr-1).
    - SOC bias in time (log; Cowlitz River, Honcut, Merced, Ventura):
      with fixed ages `_cj14` -0.23, -0.58, -0.17, -0.61, `_cm14` -0.35,
      -0.41, -0.20, -0.38; with latent ages `_cj14` -0.15, -0.70, +0.05,
      -0.57, `_cm14` -0.22, -0.14, +0.05, -0.02, `_cm14k` -0.12, -0.26,
      +0.24, -0.40.

14. **Decay and mixing of the carbon in one step** (2026-12-21; section
    17 of `design/m5-regional-results.md`). The step of section 4.4.1
    replaces the splitting of decay and mixing, and ten models (`known`,
    `linear`, `_cd`, `_cd14`, `_cj14`, `_cm14`) were fitted again on the
    same folds and settings. RMSLE, before and now; Delta-14C RMSE over the
    507 horizons of the ISRaD profiles, per mil. For `_cd14` "before" is
    the split step with `f_doc` on the log scale (a control fit), since its
    first fits predate that scale.

    | Model | Space: SOC | Time: SOC | Time: clay | Delta-14C |
    |---|---|---|---|---|
    | known ages | 0.860, 0.859 | 0.750, 0.741 | 1.016, 1.014 | |
    | known ages, `_cd14` | 0.841, 0.842 | 0.687, 0.661 | 1.035, 1.040 | 223, 217 |
    | known ages, `_cm14` | 0.815, 0.820 | 0.680, 0.677 | 1.067, 1.063 | 179, 167 |
    | latent ages | 0.874, 0.863 | 0.760, 0.740 | 0.677, 0.859 | |
    | latent ages, `_cd14` | 0.938, 0.913 | 0.795, 0.750 | 0.670, 0.709 | 156, 151 |
    | latent ages, `_cj14` | 0.996, 1.012 | 0.965, 0.827 | 0.880, 0.959 | 190, 164 |
    | latent ages, `_cm14` | 0.916, 0.924 | 0.794, 0.792 | 0.769, 0.765 | 141, 126 |

    - **The radiocarbon of old topsoils is no longer impossible.** The six
      predictions of `known_cm14` above +500 per mil (up to +3040) are
      gone; no model predicts above +210. The radiocarbon improves or
      holds in all eight models that carry it, by up to 12 per mil with
      fixed ages and 26 with latent ages. Below 60 cm on the dated soils older than
      100 kyr the bias of `known_cm14` goes from +226 to +213 per mil: the
      subsoil of old soils is still too young.
    - **With fixed ages the carbon does not move** (within 0.005 in space,
      0.01 in time); the fitted bioturbation is faster (`D0` 1.6-5 times
      higher), since the splitting had flattened the profile in its place.
    - **The latent ages had used the error.** Its size grows with the
      length of the step, so the age could fit the carbon through it: the
      fitted ages of `linear` lowered the carbon misfit of the training
      pedons by 6 900-10 300 under the split step, by 3 400-3 600 under the
      new step with the same fit (`dev/sci_split_ages.R`). Refitted, the
      ages of `linear` go from 0.41-0.70 of their prior to 0.83-1.09 and
      those of `_cj14` from 0.64-0.84 to 1.3-1.5; the weathering slows
      (`kw` of `linear` 6.4e-5-1.1e-4 to 8.3e-6-1.5e-5 yr-1) and the clay
      in time loses what the younger ages gave it (0.677 to 0.859). The
      clay in time of the latent-age fits before was partly the error of
      the carbon step.
    - **The log scale of `f_doc`, not the step, gave the radiocarbon of
      `linear_cd14` its gain** (221 to 156 per mil, then 151 with the new
      step) and cost its carbon; the new step gives part of the carbon
      back (in time 0.795 to 0.750). The control fits of the split step
      repeat the fits before exactly where nothing else changed (`linear`).
    - The M4 chronosequence fits and the M6 orders hold (section 4.4.1):
      RMSLE within 0.005 at each site, 24 of 25 published orders.

15. **Sorption hysteresis of the clay** (2026-12-21; suffix `_cm14x`;
    section 18 of `design/m5-regional-results.md`;
    `dev/sci_mineral_exchange.R`). Why the subsoil carbon of old soils
    stayed too young with the carbon held by the clay (item 13), and what
    changes it.
    - **The minerals.** Below 50 cm in the KSSL pedons, the oxalate Al +
      Fe / 2 of 1381 horizons (453 pedons) takes the R2 of the log of the
      organic carbon on the logs of clay and depth from 0.20 to 0.44
      (coefficient 0.61), while the dithionite iron adds 0.02 over 3131
      horizons and turns negative next to the oxalate. On the Merced
      terraces, though, these minerals fall with age below 50 cm (3.0 mg
      g-1 at 200 yr, 1.4 at 3-10 kyr, 0.5-0.9 beyond 40 kyr), where the
      carbon is the oldest of the region: a capacity from them would hold
      less carbon on the old terraces, not older carbon.
    - **Where the young carbon is.** Under fold 1 of `known_cm14`, at
      40-100 cm in the dated profiles older than 100 kyr, two thirds of
      the carbon is in the slow pool (median share 0.67), mixed down by
      bioturbation (Delta-14C -85 to +140 per mil), and the rest on a clay
      that is nearly full (`Cm / Q` 0.73-0.99), its carbon renewed by the
      exchange (-35 to -424 per mil).
    - **More capacity, less mixing** (fold 1, without a refit): a capacity
      three times larger with a third of the bioturbation takes Delta-14C
      at 60-100 cm on these soils from -83 to -229 per mil (observed -293)
      and the radiocarbon misfit from 2216 to 1377, but the carbon of the
      KSSL training pedons rises by 0.26 in log at 0-30 cm and 0.23-0.39
      below (misfit 47 158 to 58 067); a slow pool decaying twice as fast
      brings the topsoil back, not the subsoil. The fits had come down
      from a capacity of 0.05 kg C kg-1 to 0.007: the 10-20 kyr subsoils
      of the KSSL pedons take no more held carbon.
    - **Hysteresis** (fold 1, without a refit): `x_min` = 1 takes the bias
      on soils older than 100 kyr from +218 to -4 per mil at 60-100 cm and
      from +218 to +77 at 30-60 cm, with the stocks unchanged to the last
      digit, but makes the soils younger than 30 kyr too old at 60-100 cm
      (-111 to -216).
    - **Refitted** (`_cm14x`: `_cm14` with `x_min` shared, started from
      0.5). RMSLE; Delta-14C over the 507 horizons of the ISRaD profiles
      and its bias below 60 cm by soil age, per mil.

    | Model | Space: SOC | Time: SOC | Delta-14C RMSE | Bias | > 100 kyr, below 60 cm | < 30 kyr, below 60 cm |
    |---|---|---|---|---|---|---|
    | known ages, `_cm14` | 0.820 | 0.677 | 167 | +58 | +213 | -48 |
    | + hysteresis (`_cm14x`) | 0.821 | 0.680 | 139 | +4 | +102 | -89 |
    | latent ages, `_cm14` | 0.924 | 0.792 | 126 | -33 | -90 | -12 |
    | + hysteresis (`_cm14x`) | 0.923 | 0.792 | 126 | -31 | -89 | -6 |

    - With fixed ages the fits choose the hysteresis: `x_min` 0.97-0.99 in
      four folds and 0.74 in the fifth, `k_min` 3.6e-5-1.1e-4 yr-1 (mean
      residence 9-28 kyr). The bias of the old soils halves below 60 cm
      (RMSE 282 to 201) and falls from +176 to +99 at 30-60 cm, and the
      RMSE of the 40 dated profiles from 194 to 146. The loss falls by
      610-970 in four folds; in fold 3 it rises by 230, where `f_min`
      stays low (0.02; 0.013 with `_cm14`), another optimum. The carbon
      and the clay in space and in time move by 0.003 at most.
    - The young soils pay: below 60 cm on soils younger than 30 kyr the
      bias goes from -48 to -89 per mil, at 30-60 cm from -3 to -51 and at
      0-30 cm from 0 to -28. Their clay fills within thousands of years
      and, with hysteresis, holds carbon as old as the soil, next to an
      inherited carbon already old.
    - With latent ages the fits turn the hysteresis off (`x_min`
      0.015-0.019) and nothing moves (RMSE 126): they keep the old subsoil
      carbon with a clay pool of mean residence 50-280 kyr (`k_min`
      3.6e-6-2.1e-5 yr-1) and younger soils (median 0.44-0.62 of the
      prior). The ages remain the knob of the radiocarbon.

16. **The ages of the radiocarbon profiles held** (2026-12-21; suffixes
    `_cm14h`, `_cm14xh`; section 19 of `design/m5-regional-results.md`;
    `dev/sci_held_ages.R`). With latent ages the 76 undated ISRaD profiles
    (prior sd 1.5 in log) took ages of their own from their Delta-14C,
    0.27-0.64 of their prior, and even the 40 dated ones (sd 0.1) moved to
    0.80-1.0 of their date. `fit_age` now takes one value per profile
    (`pg_fit()`, `pg_fit_dpl()`): the radiocarbon profiles are
    held exactly, at their date or at the median of their prior, and the
    KSSL pedons stay latent. RMSLE; Delta-14C RMSE over the 507 horizons,
    on the dated and undated profiles, per mil; median fitted / prior age
    of the KSSL training pedons.

    | Model | Space: SOC | Time: SOC | Time: clay | Delta-14C | Dated | Undated | KSSL ages |
    |---|---|---|---|---|---|---|---|
    | latent ages, `_cm14` | 0.924 | 0.792 | 0.765 | 126 | 141 | 103 | 0.40-0.58 |
    | latent ages, `_cm14x` | 0.923 | 0.792 | 0.765 | 126 | 140 | 102 | 0.41-0.62 |
    | profiles held, `_cm14h` | 0.896 | 0.759 | 0.815 | 134 | 141 | 123 | 0.37-0.56 |
    | profiles held, `_cm14xh` | 0.898 | 0.758 | 0.813 | 134 | 141 | 123 | 0.38-0.57 |
    | fixed ages, `_cm14x` | 0.821 | 0.680 | 1.061 | 139 | 146 | 128 | 1 |

    - The radiocarbon was not what moved the ages of the KSSL pedons: held,
      they fall as far (0.37-0.57 of the prior; 0.28-0.48 for priors of
      20 kyr or more). The clay pool moves them (1.4-1.6 with `_cj14`,
      without it): with latent ages the fits choose a capacity two to five
      times larger than with fixed ages (`q_min` 0.020-0.032 kg C kg-1
      against 0.006-0.015) fed by less carbon (`f_min` 0.03-0.06), and
      make the older pedons younger so that their clay does not fill.
    - The hysteresis stays off (`x_min` 0.016-0.019): the exchange of a
      large clay fed slowly is slow already (`k_min` 1.0e-5-2.3e-5 yr-1).
    - The undated profiles lose the ages that fitted them (Delta-14C RMSE
      103 to 123, their carbon 0.695 to 0.777); the dated ones do not move
      (141). Below 60 cm the soils older than 100 kyr are a little less too
      old (-90 to -77 per mil with hysteresis) and those younger than 30
      kyr more (-12 to -52).
    - The carbon of the KSSL pedons improves in space (0.924 to 0.896) and
      in time (0.792 to 0.759; Merced 1.079 to 0.997), the clay in time
      gets worse (0.765 to 0.815; Cowlitz River 1.055 to 1.130).

17. **The chronosequences in the training set** (2026-12-22; suffixes
    `_cm14xs`, `_cm14xt`; section 20 of `design/m5-regional-results.md`;
    `dev/m5r_chrono_training.R`, `dev/sci_chrono_training.R`). Can the
    USGS chronosequences, held at their dates, set the time scale of the
    carbon and the capacity of the clay that the latent ages leave free
    (item 16)?
    - **The test in time was not clean.** Preparing the fits showed that
      the ISRaD profiles hold soils of two of the four chronosequences
      that test the models in time: the 11 profiles of Lawrence et al.
      (2015) are the Cowlitz River pits themselves, and 17 profiles
      (Baisden et al. 2002, 2007; Harden 1987) lie on the Merced terraces,
      two of them in the same pits. Every variant with radiocarbon (items
      11 to 16, `_cd14` and later) had their carbon and Delta-14C in
      training, so its scores in time at Cowlitz River and Merced are not
      out of sample. Honcut and Ventura, and the variants without
      radiocarbon, are not touched. Four of the Baisden et al. (2002)
      profiles also repeat samples of 2007 without their date (prior 10
      kyr, on surfaces up to 3 Myr old).
    - **The fits.** `_cm14xs` is `_cm14x` without the radiocarbon profiles
      on the chronosequences of the held-out fold, without the four
      repeated profiles, and with the two others of 2002 dated (600 kyr
      and 3 Myr). `_cm14xt` adds the chronosequences of the other folds,
      each pit once. Dated profiles are held at their date; with latent
      ages the undated radiocarbon profiles and the KSSL pedons are free.
      The nearest KSSL pedons place Cowlitz River and Honcut in fold 1,
      Merced in fold 3 and Ventura in fold 4, and each chronosequence is
      scored only by the fold that leaves it out, so the means in time
      here are of one fit per site and do not compare with those of the
      items before, which average five.

    | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Delta-14C RMSE |
    |---|---|---|---|---|---|
    | known ages, `_cm14x` | 0.821 | 0.616 | 0.663 | 1.053 | 140 |
    | strict control (`_cm14xs`) | 0.819 | 0.617 | 0.665 | 1.055 | 140 |
    | + chronosequences (`_cm14xt`) | 0.814 | 0.624 | 0.657 | 0.948 | 135 |
    | latent ages, `_cm14xh` | 0.898 | 0.676 | 0.771 | 0.845 | 135 |
    | strict control (`_cm14xs`) | 0.918 | 0.700 | 0.800 | 0.899 | 133 |
    | + chronosequences (`_cm14xt`) | 0.899 | 0.707 | 0.799 | 0.903 | 126 |
    | random forest (KSSL only) | 0.748 | 0.565 | 0.634 | 1.153 | |

    - **What the shared soils were worth: little with fixed ages.**
      `known_cm14xs` stays within 0.016 of `known_cm14x` at every
      chronosequence. With latent ages the two leaked sites move by 0.06
      at most against `linear_cm14xh`; Honcut, which had no soil in
      training, moves most (clay 0.564 to 0.976), so the difference is
      not the leak alone (the control also dates two profiles and frees
      the undated ones). The variants of items 11 to 14 were not tested.
    - **With fixed ages the chronosequences improve the clay in time** at
      all four sites, 1.055 to 0.948 (difference -0.108, 95 % interval
      over the profiles -0.127 to -0.082; 48 of 61 profiles), by taking
      part of its low bias (-0.82 to -0.71 in log). The carbon in time does
      not change beyond the spread of the profiles (-0.008, -0.029 to
      0.016), and in space the carbon gains 0.005 and the clay loses
      0.007.
    - **With latent ages they change nothing in time** (clay +0.004,
      carbon 0.000, both intervals across 0) and **do not anchor the time
      scale**: the ages of the KSSL pedons stay at 0.38-0.46 of their
      prior (0.30-0.50 in the control), the capacity of the clay at
      0.022-0.035 kg C kg-1 (0.021-0.036) and the hysteresis off (`x_min`
      0.022-0.032). The 30-54 dated profiles say how old soils look, not
      how old the 600 KSSL pedons are, and each of these keeps an age of
      its own. The expectation of item 16 was wrong.
    - **The radiocarbon outside its training soils.** On the Cowlitz River
      and Merced soils left out, below 30 cm, the fixed-age control has a
      Delta-14C RMSE of 145 and 292 per mil against 257 and 395 without
      radiocarbon in training (`known_cd`), and 149 and 260 with the
      chronosequences: what the clay pool learned carries over. With
      latent ages it does not at Merced: 448 (389 with the
      chronosequences) against 261 for `linear_cd`, with subsoils too old
      by 319 per mil.
    - In fold 3 the fixed-age fits stopped at another optimum with little
      hysteresis (`x_min` 0.74, 0.34 in the control); with the
      chronosequences it joins the others (0.96-0.99 in all five).

18. **Latent ages tied by landform** (2026-12-22; suffixes `_cm14xsg`,
    `_cm14xtg`; section 21 of `design/m5-regional-results.md`;
    `dev/sci_tied_ages.R`). The dated chronosequences did not set the time
    scale while each KSSL pedon had an age of its own (item 17).
    `age_group` of `pg_fit_dpl()` gives the latent profiles of a group one
    shift s_g of the log age, log t_b = log t_b0 + s_g, with s_g ~ N(0,
    `age_sd`^2) counted once per group; the ages within a group keep the
    ratios of their priors. The factors exp(s_g) are returned
    (`age_factor`), because the rates were learned at the shifted ages and
    a new pedon has to be predicted there.
    - **Twin** (40 undated soils around 20 kyr with a prior of 60 kyr, six
      dated soils, errors the model does not explain; four seeds). With one
      age per profile `kw` comes out at 1.22-1.95 times the truth and the
      ages scatter by 0.82-1.15 in log; with one shift `kw` is at
      0.74-1.05, the age of the group at 18.6-24.9 kyr (truth 19.4-23.7)
      and the scatter at 0.42-0.56, that of the true ages.
    - **The fits.** `_cm14xs` and `_cm14xt` (item 17) with the KSSL pedons
      and the undated radiocarbon profiles tied by the group that gives
      them their prior (landform, else parent material).

    | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Delta-14C RMSE |
    |---|---|---|---|---|---|
    | known ages, `_cm14xs` | 0.819 | 0.616 | 0.665 | 1.055 | 140 |
    | + chronosequences (`_cm14xt`) | 0.814 | 0.623 | 0.657 | 0.948 | 135 |
    | one age per pedon, `_cm14xs` | 0.918 | 0.699 | 0.800 | 0.899 | 133 |
    | + chronosequences (`_cm14xt`) | 0.899 | 0.705 | 0.799 | 0.903 | 126 |
    | one shift per group, `_cm14xsg` | 0.808 | 0.601 | 0.688 | 0.992 | 134 |
    | + chronosequences (`_cm14xtg`) | 0.810 | 0.601 | 0.650 | 0.770 | 126 |
    | random forest (KSSL only) | 0.748 | 0.565 | 0.634 | 1.153 | |

    - **Tied, the dated soils anchor the rates.** The chronosequences now
      improve the clay in time at all four sites, 0.992 to 0.770
      (difference -0.222, 95 % interval over the profiles -0.268 to
      -0.167; 48 of 61 profiles), twice the gain with fixed ages, and the
      carbon by 0.038 (0.016 to 0.060). The weathering rate `kw` spans
      5.8e-5 to 9.7e-5 over the folds (1.2e-4 to 4.5e-4 without them).
      Without dated soils the tie does not help the clay in time: 0.992
      against 0.899 with one age per pedon.
    - **One model for space and time.** `linear_cm14xtg` is the best or
      level with the best of these process models in both, where the fits
      before did well in one of them (decision log, 2026-12-15). In space
      its clay error is below that of the fixed ages in all five folds; the
      forest stays ahead (0.748 and 0.565). In time it is level with the
      forest for carbon (0.650 against 0.634) and ahead of it for clay.
    - **Part of the old loss in space was in the prediction.** The fits
      with one age per pedon learn their rates at about 0.4 of the prior
      ages, and the held-out pedons were predicted at the prior itself. At
      the mean shift of their group, without a refit, the clay goes from
      0.699 to 0.642 and 0.705 to 0.645; the carbon gets worse (0.918 to
      0.953, 0.899 to 0.910). The scores in space of all latent-age fits
      before this item carry that inconsistency.
    - **The clay pool behaves as with fixed ages**: hysteresis on (`x_min`
      0.94-0.99, 0.02-0.03 with one age per pedon) and a capacity of
      0.006-0.014 kg C kg-1 (0.021-0.036). Subsoils of Merced left out are
      less too old (-142 to -189 per mil against -244 to -319).
    - **The group ages are not dates.** With the chronosequences the median
      factors put every group with more than one pedon at 4 to 12 kyr,
      whether its prior is 2 or 200 kyr: the terraces at 12 kyr, the marine
      terraces at 5 kyr. They are the ages at which the model, with
      rates that also fit the dated soils, gives the clay of those pedons.
      The main cause is the clay they start from (item 19).
    - **Small groups run away.** The prior counts once, the data once per
      horizon: the one lake-plain pedon goes to 2-14 yr, and the flood
      plains reach 12.8 times their prior in one fold without the
      chronosequences (1.8-2.7 with them).

19. **Why the old landforms look young** (2026-12-22;
    `dev/sci_group_ages.R`; section 22 of `design/m5-regional-results.md`).
    No new fits: the `linear_cm14xtg` fits of item 18 at their fitted
    rates.
    - **The start of the clay is the main cause.** A KSSL pedon starts from
      the clay of its own deepest horizon, a chronosequence from that of
      its youngest soil. In the dated soils the clay of the deepest horizon
      rises with age at all four sites (slope of the logs 0.14-0.63), so in
      an old soil it is no parent material: at Merced, beyond 200 kyr, the
      median gain of clay is 352 kg m-3 from the youngest soil and -36 from
      the own deepest horizon.
    - **Twin.** Synthetic KSSL pedons made by the fitted model at the prior
      ages. With the start known the ages of the groups come back from 2 to
      200 kyr, also when ages and rates scatter between the pedons of a
      group. With the own deepest horizon as the start, terraces of 50 kyr
      come out at 13 kyr, marine terraces of 120 kyr at 4 kyr and hillslopes
      of 20 kyr at 10 kyr; the KSSL pedons give 9, 3 and 11 kyr.
    - **The priors are not refuted.** Over the landforms the contrast of the
      clay (richest over surface horizon) of the KSSL pedons rises with the
      prior age as in the dated soils (slope 0.12, 95 % interval 0.08 to
      0.16; dated soils 0.10-0.16). The amount of clay does not (-0.01,
      -0.06 to 0.03; dated soils 0.12-0.39), nor does the dithionite iron.
    - **Not repaired without a refit.** With the start solved for each age,
      so that the simulated deepest horizon has the observed clay, the
      groups stay at 4-15 kyr and the order of the dated soils improves
      only at Merced. The shape of the profile alone gives 1-9 kyr. The
      rates were learned with the start of the pedons, and the fitted
      primary minerals give at most 150-190 kg m-3 of clay, where the
      oldest dated soils gained 190-610.
    - **Not explained:** the flood plains (2 kyr) come out at 10 kyr, at 2
      kyr in the twin; and why the amount of clay does not rise with the
      landform. The sediments of the landforms differ in texture, and
      erosion was not tested.

20. **The clay of the parent material estimated** (2026-12-22; suffixes
    `_cm14xtc`, `_cm14xtgc`; section 23 of
    `design/m5-regional-results.md`; `dev/sci_group_ages.R`). `fit_clay` of
    `pg_fit_dpl()` makes the initial clay of a profile an unknown: log c0 =
    log(`initial$clay`) + a + x W + e, with a factor of the region a, the
    soil-forming factors x and a deviation of the profile e ~ N(0,
    `clay_sd`^2). Profiles whose parent material is known keep it. A new
    profile starts from the most probable value given its covariates and
    the horizons it is given (`pg_parent_clay()`).
    - **Synthetic region** (60 undated soils on landforms of 5, 30 and 120
      kyr, eight dated ones, four seeds). With each soil started from its
      deepest horizon the fitted ages are 1.15-1.49, 4.4-5.2 and 2.3-2.6
      times the truth; with the start estimated 0.86-1.07, 0.88-1.04 and
      0.80-2.03. The error of the old rule was towards older ages here and
      towards younger ones in the twin of item 19: its sign depends on the
      rates.
    - **The fits.** `_cm14xt` and `_cm14xtg` (items 17 and 18), with the
      start of the KSSL and radiocarbon profiles estimated and the
      chronosequences at the clay of their youngest soil. The held-out
      pedons start from what their deepest horizon implies.

    | Model | Space: SOC | Space: clay | Time: SOC | Time: clay | Delta-14C RMSE |
    |---|---|---|---|---|---|
    | known ages, `_cm14xt` | 0.814 | 0.623 | 0.657 | 0.948 | 135 |
    | + start estimated (`_cm14xtc`) | 0.852 | 0.696 | 0.687 | 0.971 | 117 |
    | one shift per group, `_cm14xtg` | 0.810 | 0.601 | 0.650 | 0.770 | 126 |
    | + start estimated (`_cm14xtgc`) | 0.859 | 0.664 | 0.720 | 0.788 | 114 |
    | random forest (KSSL only) | 0.748 | 0.565 | 0.634 | 1.153 | |

    - **The ages move the right way, not all the way.** Hillslopes go from
      7 to 20 kyr (prior 20), terraces from 12 to 17 (50), fan remnants
      from 6 to 25 (100), plateaus from 9 to 32 (200). Over the nine
      landforms with nine pedons or more the rank correlation with the
      prior is higher in all five folds (0.07-0.68 to 0.45-0.93). Marine
      terraces stay at 6 kyr (120), and groups of 11 to 21 pedons spread
      by a factor of 9 to 23 over the folds.
    - **Weathering slows down by a factor of 4 to 12** (`kw` 5.8e-5 to
      9.7e-5 down to 5.7e-6 to 1.5e-5 yr-1 with latent ages), with more
      primary minerals (304-375 to 376-868 kg m-3). With fixed ages the
      fall is larger (6.9e-5 to 3.1e-4 down to 1.6e-6 to 5.8e-6).
    - **The prediction gets worse in space** (clay +0.063, SOC +0.049, clay
      in all five folds) **and not better in time** (clay +0.018, 95 %
      interval over the profiles -0.075 to 0.125; SOC +0.070, -0.002 to
      0.141). The clay improves at Honcut and Ventura and is level at
      Merced; it gets worse at Cowlitz River (1.24 to 1.52), whose soils
      older than 50 kyr gained 370-610 kg m-3 of clay from almost none.
    - **Part of the loss is in the start of the new pedons.** The fit
      informs the start of its pedons with all their horizons, a new one
      has its deepest horizon alone, and followed it too closely (`sigma`
      0.15). Of five values, 0.5 predicts the clay of the training pedons
      best from their deepest horizon: with it the held-out clay is at 0.636 and the
      SOC at 0.841, still behind the old rule.
    - **Reading.** The deviation of a pedon has a sd of about 1 in log and
      the factors explain about a fifth of its variance. With one horizon
      to tell it, the estimated start probably costs the prediction more
      than the bias of the old rule, which is learned and used in the same
      way. For predictions `_cm14xtg` stays the
      reference; the start is estimated where the ages and the weathering
      are the question.

21. **The silt-to-sand ratio as a witness of the parent material**
    (2026-12-23; section 24 of `design/m5-regional-results.md`;
    `dev/sci_parent_texture.R`; no new fits). Clay forms and moves with
    age, silt and sand change slowly, so their ratio in the deepest
    horizon could tell the start of the clay better than its clay does.
    - **It carries the start.** Alone it explains 46 % of the variance of
      the log clay of the deepest horizon in spatial folds left out
      (the factors 16 %). On the dated soils, whose start is known, the
      relation learned on the young KSSL landforms is closer to it than
      their own deepest horizon at the four sites (error in log 0.37
      against 0.75 at Honcut, 1.57 against 2.29 at Merced), though still
      far off at Merced and Cowlitz River. The ratio does not change with
      age at Honcut and Merced; it rises at Ventura, and above 1 m at
      Cowlitz River.
    - **It does not help a pedon whose deepest clay is measured.** At the
      rates of `_cm14xtgc` and with the deepest horizon followed at
      `sigma` 0.5, the held-out clay goes from 0.630 to 0.636 and the SOC
      from 0.840 to 0.837. With no clay measured the ratio does help
      (clay 0.904 to 0.785), but a sample with silt and sand has its clay
      too.
    - **It does not show the clay gained by the old landforms.** At equal
      factors and ratio the clay of 0-100 cm still does not rise with the
      prior age (slope 0.00, -0.04 to 0.06; 0.12-0.45 on the dated soils).
    - **The error is in the layered profiles.** Without the deepest
      horizon, the clay of the third of the pedons whose ratio changes
      least between it and the soil above is predicted at 0.529, that of
      the third where it changes most at 0.730 (`_cm14xtg`; 0.565 and
      0.851 with the start estimated, 0.504 and 0.673 for the forest).
      One parent material for the whole column does not hold there, and
      the estimated start loses the most on these pedons.
    - **Decision.** The regional fits are not redone with the ratio.

22. **Rates learned on uniform profiles** (2026-12-23; section 25 of
    `design/m5-regional-results.md`; `_cm14xtgu` and `_cm14xtgl` in
    `dev/m5r_run.R`). `_cm14xtg` trained on the 600 pedons whose
    silt-to-sand ratio changes least with depth, and, as a control, on the
    600 where it changes most, at the same share of each landform.
    - **The rates are not spoiled by layered sediment.** Trained on the
      uniform profiles the clay is worse in space (0.601 to 0.634, in the
      five folds, on the uniform held-out pedons too) and in time (0.770 to
      0.851). Trained on the layered ones it is 0.617 and 0.728: the order
      in time is the opposite of the expected one. The carbon does not
      change beyond its uncertainty.
    - **Uniform profiles teach less weathering** (`kw` 1.7 to 5 times
      slower, clay 7 % too low). Their clay varies less with depth, so the
      choice may leave out soils that carry the signal; not tested.
    - **The ages of the old landforms do not return.** Marine terraces stay
      at 3 kyr and plateaus at 9.
    - **Decision.** `_cm14xtg`, with pedons drawn at random, stays the
      reference. The gain of the layered set in time is not taken: it
      loses in space, and each set was fitted once.

23. **The C horizon as a witness of the parent material** (2026-12-23;
    section 26 of `design/m5-regional-results.md`;
    `dev/sci_parent_texture.R`; no new fits). About half of the KSSL
    pedons end in a C horizon, the others in a B or BC, which may have
    gained clay.
    - **It does not tell the start.** In the dated soils older than 50 kyr
      the deepest C at any depth misses the known start by 1.9 in log,
      their deepest horizon by 2.4. The KSSL pedons that end in a C show
      no gain of clay with the age of their landform either (slope -0.01,
      -0.08 to 0.05; 0.23 in the dated soils).
    - **The end of the profile follows the age.** Of the dated soils
      younger than 5 kyr 14 of 17 end in a C, of those older than 200 kyr
      1 of 20. Within a landform the pedons that end in a B have more clay
      at equal factors and silt-to-sand ratio, and come out older at the
      fitted rates. One age per group and end of the profile predicts the
      held-out pedons no better (clay 0.631 to 0.632, SOC 0.806 to 0.807).
    - **The error is not where the start is a B.** Clay 0.55 in the pedons
      that end in a B or BC, 0.64 in a C, 0.83 in a C of another material
      than the surface.
    - **Decision.** No regional fit on the pedons that end in a C, nor
      with ages by the end of the profile.

24. **Drainage, gypsum and the sodic soils** (2026-12-23; section 27 of
    `design/m5-regional-results.md`; `dev/sci_esp_drainage.R`; no new
    fits). What tells the wet, saline soils that stay non-sodic, which get
    sodium from the seasonal water table (item 11)?
    - **They are few:** 11 pedons, with 4 % of the squared error of the
      ESP. Neither the gypsum, nor the drainage class, nor the wet months
      tell them from the 26 sodic ones.
    - **The simulated ESP is spread too wide.** Its sd is that of the
      measured one, but the two correlate at 0.41-0.48 in log. Its RMSLE
      (1.35-1.45) is above that of the mean of the other folds (1.27); on
      a line learned on the other folds it is 1.12-1.17. The seasonal
      water table scored worse because it widens the spread, not because
      it ranks the horizons worse.
    - **Decision.** No variant with drainage or gypsum. Irrigation was not
      tested.

25. **The sodium averaged over the uncertainty of its inputs**
    (2026-12-23; section 28 of `design/m5-regional-results.md`;
    `dev/sci_esp_uncertainty.R`; no new fits). The held-out pedons are run
    at draws of their water table, salts, rain and age, with errors
    measured on the wells and the maps, and the log predictions averaged.
    - **The error falls** from 1.35 to 1.27 (`linear_chemgw`) and from 1.41
      to 1.32 (`linear_chemwt`), by the rain and the age; the errors of the
      groundwater are the largest but hardly matter.
    - **With `f_na` scattered between pedons** as well (sd chosen on the
      training pedons) it is 1.23 and 1.27: level with the mean of the
      other folds (1.27), not better.
    - **The ranking is the limit.** Within a rain class the simulated and
      measured ESP correlate at 0.3 at most, and not at all below 250 mm.
      Neither smaller weights of the factors nor rain that varies between
      years changes it.
    - **Decision.** The ESP of a new pedon is read as this average, not at
      single values. No new variant.

26. **A parent material that changes with depth** (2026-12-23; section 29
    of `design/m5-regional-results.md`; `dev/sci_layered_parent.R`,
    `_cm14xtgr`). Each layer starts from the clay of the deepest horizon
    times exp(b (r - r_deep)), r the log silt-to-sand ratio of the horizon
    at its depth. `initial$clay` of `pg_fit_dpl()` and `initial_clay` of
    `pg_predict_dpl()` take a matrix, one column per layer.
    - **The slope is one of the sediment:** 0.41 within the profiles, the
      same on young landforms (0.40) and on uniform and layered profiles.
    - **New pedons are predicted better at the same rates:** clay 0.601 to
      0.562, and 0.730 to 0.634 in the most layered third, with b at the
      slope of the data. That is level with the forest that does not know
      the ratio (0.565); given the ratio, the forest has 0.470.
    - **The rates learned with this start add nothing in space** (-0.003,
      -0.018 to 0.016) and lose in time (clay 0.770 to 0.828, mostly at
      Honcut). The old landforms do not get older.
    - **Decision.** The rates of `_cm14xtg` stay. A new pedon with silt and
      sand measured starts by layer, with b = 0.4.
27. **What the carbon model does not know** (2026-12-23; section 30 of
    `design/m5-regional-results.md`; `dev/sci_carbon_error.R`; no new
    fits). Why the SOC in space stays behind the forest (0.810 against
    0.748).
    - **The error is that of the pedon, and the forest shares it**: 62 %
      of the squared error is between pedons, and the mean error of a
      pedon has a correlation of 0.89 in the two models.
    - **Not the minerals.** The oxalate Al + Fe / 2 takes 0.005 off the
      error (-0.028 to 0.016); its value in the deepest horizon, the
      dithionite extracts and the P retention take off nothing.
    - **Not the shape of the response.** A forest on the factors of the
      model, trained on its error in the other folds, does not correct it
      (0.799 to 0.795).
    - **About 30 % is local**: pedons less than 1 km apart already differ
      by a semivariance of 0.11-0.13, against 0.39-0.42 beyond 100 km.
    - **Walkley-Black finds less carbon in the subsoil** than dry
      combustion (same horizons: 10 % less at 60-100 cm and 17 % below,
      medians), a bias of two thirds of the data that does not limit the
      score: on one basis R2 does not rise.
28. **Why the forest is ahead in folds 3 and 5** (2026-12-23; section 31 of
    `design/m5-regional-results.md`; `dev/sci_carbon_error.R`; no new
    fits).
    - **It is the desert.** The 39 pedons with less than 150 mm of rain (2 %
      of the horizons), 17 of them in two blocks of the Mojave, hold 31 %
      of the advantage of the forest. The model has three times the measured
      carbon there.
    - **The carbon input is one value for all pedons.** The climate acts
      mostly on the slow decay, so the fast pool and the carbon held by the clay
      keep a floor (3.2 kg C m-3 in the topsoil, 1.6 measured).
    - **An input that follows the rain** (Miami model, at the fitted rates)
      takes the error of the desert from 1.41 to 1.08 but raises it between
      150 and 600 mm: 0.799 to 0.804 over all horizons.
    - **0.016 of the 0.055 is the number of pedons**: learned on the 600 of
      the model the forest has 0.760.
    - **Decision.** No new fits: the desert is worth 0.017 at most. The SOC
      of soils with less than 150 mm of rain is not to be predicted with
      these fits.
29. **Why the refitted rates lose at Honcut** (2026-12-24; section 32 of
    `design/m5-regional-results.md`; `dev/sci_clay_rates.R`; no new fits).
    - **It is the mobility of the clay in one fold.** The fit that leaves
      Honcut out moves the clay four times faster there and empties the
      soils of 1.6 Myr. With `kd` and `phi` of the reference it has 0.443 at
      Honcut (reference 0.528, refit 0.729). The KSSL pedons do not tell the
      two apart (0.556 and 0.555).
    - **The old soils run out of primary minerals** after some 50 kyr, while
      the measured clay goes on rising. The pedons only tell the minerals
      times the rate.
    - **Two to three times the minerals at the same initial clay formation**,
      the factor chosen on the dated soils in training, take the clay in time
      from 0.770 to 0.659 and in space from 0.559 to 0.571 (from 0.556 to
      0.559 with the refitted rates).
    - Primary minerals that follow the silt-to-sand ratio with depth do not
      help.
    - **Decision.** The reference stays until new fits, with the start by
      layer and the primary minerals held at about twice their value,
      confirm it.
30. **The primary minerals held at 650 kg m-3** (2026-12-24; section 33;
    `linear_cm14xtgrp`, five fits).
    - **Not confirmed.** The clay of the dated soils left out goes to 0.835
      (reference 0.770), with the held-out pedons level (0.560; 0.558 with
      the minerals estimated).
    - **The other rates moved**: less clay formed per year, and a filter
      `phi` that holds less clay on its way down, so the old soils drain
      again. With the `phi` of the reference the same fits have 0.701 in
      time and 0.554 in space over all horizons (reference 0.559), a swap
      made after seeing the sites.
    - The mobility `kd` learned from the factors is not the cause.
    - **Decision.** The reference stays. A larger stock needs `phi` held
      too.
31. **The filter of the moving clay held too** (2026-12-24; section 34;
    `linear_cm14xtgrpf`, `phi` at its default of 3 m-1, five fits; the test
    set before they ended).
    - **Not passed.** Clay in time 0.760 against 0.770 (-0.085 to 0.074),
      SOC in time 0.671 against 0.650, the held-out pedons level.
    - `phi` was the cause of the loss of item 30 (0.835 to 0.760), but the
      mobility `kd`, as little told by the pedons, takes its place.
    - **Decision.** The reference stays and this line ends: four dated sites
      cannot choose between rates that the pedons do not tell.
32. **The fine clay as a witness of the clay that moved** (2026-12-25;
    section 35; `dev/sci_fine_clay.R`; no new fits). Fine clay (below 0.2 um)
    is measured in 541 of the KSSL pedons, and the clay below 1 um in the
    dated soils.
    - The ratio of fine to total clay rises by 0.102 into the B horizon of
      the pedons with an argillic horizon, by 0.026 in the others.
    - **The KSSL pedons still do not tell the rates apart**: the four sets of
      items 29 to 31 are level on the ratio (test set beforehand).
    - **The dated soils ask for more movement than the reference has.** With
      fine and coarse clay simulated as two clays the refitted rates have a
      smaller error (-0.019, -0.031 to -0.007, the coarse clay at a quarter
      of the mobility; the interval holds zero at a sixteenth or none).
      Most of it is Honcut at 130 and 250 kyr.
    - So the faster clay of item 29 may not be what is wrong at Honcut: the
      old soils would lack clay formed to replace the clay that left. Fine
      clay formed in place at depth would leave the same mark.
    - **Decision.** The reference stays: no other set is told to be better on
      the total clay in time. A new fit should see the fine clay together with the total.
33. **Fine and coarse clay in the fits** (`_cm14xtg2`; 2026-12-26; section 36;
    `dev/sci_two_clays.R`): the reference with the process `"fine_clay"`
    (section 4.4.6) and the fine to total ratio of the KSSL horizons fitted
    too. The test was set before the fits.
    - **Not passed**: clay in time 0.774 against 0.770 (-0.038 to 0.037), SOC
      in time worse (0.708 against 0.650, 0.008 to 0.108), space level.
    - **The fine clay of the held-out pedons is predicted**, with the right
      size in those with an argillic horizon (slope 1.02, 0.75 to 1.32). The
      coarse clay moves at 0.27 to 0.47 of the mobility of the fine clay.
    - The fits do not ask for more clay formed. They hold the moving clay
      less (`phi` 1.4-2.7 m-1, 2.9-3.8 in the reference), which drains the
      soil of 1.6 Myr at Honcut, as in item 30. With the `phi` of the
      reference the clay in time would be 0.685: a swap made after seeing
      the sites, not a test.
    - **Decision.** The reference stays; the process stays in the package,
      off by default.
34. **Dated soils no fit has seen** (2026-12-27; section 37;
    `dev/sci_siuslaw.R`): the Siuslaw River terraces, Oregon Coast Range,
    0.041 to 990 kyr, SOC in eight profiles and clay in six (30 and 100 cm).
    The test was set before any prediction.
    - The reference beats the starting clay left unchanged (RMSLE 0.931
      against 2.343), but gives 157 to 202 kg m-3 of clay from 30 kyr on
      where 217 to 702 were measured.
    - **The clay formed has a ceiling**: the yield (0.5) times the stock of
      primary minerals (340 kg m-3), over a start that is a sand here. A
      finer parent material on the older terraces would explain it too.
    - Two clays do worse (+0.159, 0.030 to 0.253), and with the `phi` of the
      reference no better than it (+0.069, -0.003 to 0.105): item 33 holds.
35. **A second, slower stock of primary minerals** (2026-12-27; section 38;
    `dev/sci_clay_ceiling.R`). The clay the model can form (152 to 187
    kg m-3) is 2.5 to 4 times less than the oldest soils of the four sites
    gained. Total Na, Ca and K of the young soils could form 497 kg m-3, and
    the sodium leaves 50 to 120 times more slowly than the minerals of the
    fits weather. A second stock with these values, nothing chosen on the
    clay, takes the dated soils left out from 0.770 to 0.673 (-0.098, -0.149
    to -0.053) and the held-out pedons from 0.559 to 0.561 (0.001 to 0.003
    worse, so the test as written is not passed in space). Fitted again in
    item 36.
36. **The slow stock fitted again: not in the reference** (2026-12-28;
    section 39; `dev/sci_slow_minerals.R`; process of section 4.4.7). 650
    kg m-3 at the rate of the sodium, held, with the marine terraces of Santa
    Cruz and Mattole left out of folds 3 and 4; the test was set before the
    fits.
    - The clay of the terraces is not clearly better (0.698 to 0.635; -0.144
      to +0.012), and that of the four dated sites (0.743 to 0.837), their
      SOC, the SOC of the terraces and the clay of the held-out pedons
      (0.600 to 0.608) are worse.
    - The fit gives back what the stock adds: the bulk stock falls by 18 to
      60 % and weathers 1.3 to 8 times faster.
    - Added to the reference with nothing fitted again, the stock mends the
      four sites (0.691) and harms the terraces (0.777), whose clay is level
      from 90 to 226 kyr at Santa Cruz. One slow stock for every soil is not
      supported.
37. **The minerals of the parent material, counted** (2026-12-29; section 40;
    `dev/sci_parent_minerals.R`). The grains of 437 KSSL pedons were counted
    and the total elements of 120 measured. No new fit.
    - A stock that follows the weatherable silt and sand of the pedon does
      not predict its clay: the power is -0.24 to 0.00 where 1 is in
      proportion, and the error goes from 0.593 to 0.598. The rock of the
      geologic map gives 1.1 %, not firm off the glacial soils and not in
      the order of the minerals.
    - On uniform sediment the weatherable grains fell by 0.05 in log (-0.07
      to 0.16) from the deepest to the shallowest horizon; the reference has
      0.33. If the loss falls with depth as in the model, its `kw` is at
      least twice too high for the pedons, and may stand in for a start of
      the clay that is not known (item 20).
    - The loss of the grains is a witness of the weathering that does not
      depend on the clay (item 38).
38. **The grains in the fits: not the reference** (`_cm14xtgw`; 2026-12-29;
    section 41; `dev/sci_grains_fit.R`; observation of section 4.4.8; the
    test was set before the fits).
    - The loss of the grains on the pedons left out goes from 0.33 to 0.24 in
      log; measured 0.05 (-0.07 to 0.16). They do not hold the weathering
      against the clay. Nothing else is lost, and the clay in time goes from
      0.770 to 0.746.
    - With nothing fitted again, half the rate and one and a half times the
      stock agree with the grains, the pedons (0.555 against 0.559) and the
      dated soils (0.702 against 0.746). The clay tells the product of the
      two, the grains the rate. Read on the soils left out: a lead.
39. **The weathering held by the grains: not the reference, by little**
    (`_cm14xtgwh`, the grains at ten times the weight; 2026-12-29; section
    42; the test was set before the fits).
    - The loss of the grains goes to 0.18 where the measured one is at most
      0.155. The clay and the SOC are level in space and in time (clay in
      time 0.770 to 0.741, -0.079 to 0.030).
    - `kw` falls by 46 to 75 %, the stock rises by 19 to 103 %, the ages get
      older. The clay of new pedons does not need the faster weathering.
    - The grains tell the size of the weathering and not which pedons
      weathered more (rank correlation 0.06). No more weights are tried.
40. **The carbon input between pedons** (2026-12-29; section 43;
    `dev/sci_carbon_input.R`; no new fit).
    - Most of the SOC error of a pedon is one factor of its profile: the
      error above 30 cm carries over to that below with a slope of 0.79
      (0.65 to 0.93), in the forest too.
    - The plough, the litter, the national forests and the MLRA do not tell
      it; the climate did not either (items 27 and 28).
    - A measured topsoil does: the input set from it takes the error below
      30 cm from 0.824 to 0.744 (forest 0.769 without the sample, 0.684 with
      it). The decay set from it does less (0.775).
    - `pg_topsoil_input()` does it for a new profile: the log input has a
      prior N(log of that of the fit, `input_sd`^2) and each horizon an error
      `sigma`, one Gauss-Newton estimate by profile as in
      `pg_parent_clay()`. With `sigma` / `input_sd` chosen on the other
      folds 0.752; the first horizon alone 0.784.
    - The model spreads a larger input less deep than the soils do.
41. **Why a larger input stays shallow** (2026-12-29; section 44;
    `dev/sci_deep_input.R`; no full fit).
    - The carbon held by the clay is full and the inherited carbon does not
      know the input. At 60-100 cm the response to the input falls short of
      one by 0.61, of which 0.37 is the clay and 0.24 the inherited carbon.
    - With the clay-held carbon in proportion to the input, the carbon below
      30 cm of the pedons told their topsoil goes from 0.744 to 0.728 (-0.025
      to -0.005), and the radiocarbon agrees: a full clay would make a
      richer subsoil 233 per mil younger by unit of log carbon, measured -21
      (-62 to 81).
    - The carbon parameters fitted again with an input for each pedon do not
      find it: worse without the sample (0.800 to 0.833) and in Delta-14C.
    - In the package as `n_min` (section 4.1), off by default:
      `pg_topsoil_input()` and `pg_predict_dpl()` with `n_min` = 1 give the
      0.728 of the test.
42. **What the forest does with the same topsoil** (2026-12-29; section 45;
    `dev/sci_told_forest.R`; no new fit).
    - None of the factors corrects the error of the model told its topsoil.
      How the carbon falls above 30 cm does (0.728 to 0.706).
    - A depth of the input found for each pedon beside the input gives
      0.0070, under the 1 % set beforehand.
    - The horizons near the subsoil tell more of it: `pg_topsoil_input()`
      told the lowest horizon above 30 cm alone has 0.710 instead of 0.728
      (-0.026 to -0.012). The forest has 0.690, or 0.671 told how the carbon
      falls.
    - The default of the package (`horizons = "lowest"`). With `n_min` = 0 it
      gives 0.744 to 0.737 (-0.012 to -0.0004), with samples to 60 cm 0.737
      to 0.718 below them. The sample itself is simulated worse, 0.349 to
      0.442: `horizons = "all"` is there for it.
43. **What is left to the forest below 60 cm** (2026-12-30; section 46;
    `dev/sci_deep_rest.R`; no new fit). Told the same topsoil it has 0.715
    there, the reference 0.763.
    - The lead is spread over the pedons, and no one thing corrects the
      model: not the mean profile, the inherited carbon, the dryness, nor
      the clay, even as measured in the horizon (0.004, not firm).
    - A forest told the topsoil and the depth alone is no better than the
      model (0.781): it is not the shape of the profile.
    - Without the pedons closer than 200 km the lead falls from 0.047 to
      0.022 and is not firm any more: about half of it is knowledge of the
      place, and 0.014 the larger number of pedons it learns on (the two
      overlap).
44. **What tells a sodic soil from its neighbour** (2026-12-30; section 47;
    `dev/sci_sodic_pairs.R`; no new fit). 414 pairs of a sodic and another
    pedon within 25 km under the same rain.
    - The model gives the sodic one the larger ESP in 50 to 54 % of them:
      no better than a coin.
    - Once the rain is known the simulated ESP adds nothing to the
      prediction of new pedons (RMSLE 1.06 with and without it).
    - The texture at 50-100 cm tells them apart (chance 0.69; the silt over
      silt and sand 0.68), and the model does not use it: percolation and
      capillary rise do not depend on it. As a correction it gains nothing
      firm (-0.002 to -0.017).
    - The relief, the landform, the water table, the salts of the wells and
      the age do not. Half or more of what the rain leaves differs within
      five kilometres.
45. **Water that depends on the texture** (2026-12-30; section 48;
    `dev/sci_texture_water.R`; no new fit). The percolation of a bucket the
    size of the available water of each soil, and a capillary rise by
    texture, at the rates of the sodium fits.
    - The percolation is smaller in the sodic soil of a pair (chance 0.375
      for the larger one), but the simulated ESP does not follow: 0.50 and
      0.56, no better than a coin.
    - Beside the rain the simulated ESP still adds nothing (-0.006 and
      -0.007, intervals across zero).
    - The share of sodium that the factors give a soil (`f_na`) hides part
      of it, but one share for all does not help either.
46. **Inherited carbon by depth and material** (2026-12-30; section 49;
    `dev/sci_inherited_depth.R`; no new fit).
    - The horizons described as buried hold more carbon than predicted
      (0.45 in log, 0.14 to 0.81; buried A horizons 1.26), but they are 174
      of 5105 below 60 cm: known, they would lower the RMSLE by 0.004.
    - An inherited carbon that changes with the depth, the starting clay or
      the parent material does not predict new pedons better (-0.001 to
      +0.007 below 60 cm) and leaves the radiocarbon as it is.
    - For a profile with a described buried horizon `pg_simulate()` takes
      the inherited carbon by layer (`Ci` added to `pg_initial_state()`).
47. **A clay that fills more slowly** (2026-12-31; section 50;
    `dev/sci_clay_filling.R`; no new fit).
    - Below 60 cm the soils of 5-30 kyr are predicted 70 per mil too old
      (9 to 136), but they hold 1.4 times the carbon predicted: they lack
      young carbon, not a slower clay.
    - A capacity that opens with time lowers the RMSE of their Delta-14C by
      7 per mil, less than the 10 set beforehand, and predicts the carbon
      of the held-out pedons worse.
    - Half the age for the undated profiles does as much (-15, -35 to +2).
    - Found by looking: the error of the Delta-14C follows the rain (it
      does not hold, item 48).
48. **The subsoil carbon and the rain** (2026-12-31; section 51;
    `dev/sci_subsoil_rain.R`; no new fit).
    - By site (32) the error of the Delta-14C does not follow the rain
      firmly (-54 per mil by unit of log rain, -181 to 105), and a line on
      the rain predicts new sites worse than none.
    - Of eight rates that could follow the rain, the best is the capacity of
      the clay: better for the carbon of the radiocarbon profiles, worse
      for the held-out KSSL pedons (+0.031, 0.005 to 0.052).
    - The error of the subsoil radiocarbon is a matter of single sites.
49. **Irrigation and the sodic soils** (2026-12-31; section 52;
    `dev/sci_sodic_irrigation.R`; maps MIrAD-US of the USGS; no new fit).
    - It does not tell a sodic soil from its neighbour under the same rain
      (chance 0.49 to 0.54), whatever the year of sampling.
    - Beside the rain it adds nothing to the prediction (-0.001 to +0.002).

**Limits.**
- The KSSL pedons start from the clay of their own deepest horizon, which in
  an old soil has already gained clay (item 19). Estimating the start
  (item 20) makes the old landforms older and the weathering several times
  slower, but predicts new pedons worse: no fit does well in both. The
  rates and ages of every fit without it carry the bias of the start.
- One parent material for the whole column where silt and sand are not
  measured: the clay of layered profiles is then predicted worst by every
  model (item 21), whatever the profiles the rates are learned on
  (item 22). Where they are, the start by layer takes away most of the
  difference (item 26), but the primary minerals still start from one
  value.
- The scores in time of the variants with radiocarbon (items 11 to 16)
  at Cowlitz River and Merced had soils of these sites in training (item
  17). Only the fixed-age `_cm14x` was shown to lose nothing without them.
- Carbon in space stays behind the forest (0.81-0.83 against 0.75).
  In time the deep pool with the inherited carbon was ahead (0.60-0.63
  against 0.71, not out of sample at two of the four sites); scored
  strictly, the fixed-age fits with the clay pool are level with it at
  best (0.66 against 0.63; 0.65 with latent ages tied by landform, item
  18). What is left in space is the error between sites, which follows
  clay and parent material.
- The subsoil carbon of old soils is still too young, by half as much:
  with fixed ages and sorption hysteresis the bias below 60 cm on the
  dated terraces older than 100 kyr (21 profiles) is +102 per mil (+342
  with the deep pool alone, +213 with the clay exchanging its carbon),
  and the soils younger than 30 kyr are now too old there (-89). The
  capacity follows the clay alone: the short-range-order minerals explain
  the amount of the subsoil carbon of the KSSL pedons, not its age. The
  inherited carbon is the same at every depth (item 46; the topsoil gets too old,
  -25 per mil at 0-10 cm with `_ci14`), and fitted alone it took the
  place of the deep pool.
- With one latent age per pedon the time scale of the carbon is not
  anchored: the ages of the KSSL pedons follow the carbon model (1.4-1.6
  of their prior without the clay pool, 0.4-0.6 with it) whether or not
  the radiocarbon profiles move (item 16), and with them the capacity of
  the clay (two to five times that of the fixed-age fits) and the
  hysteresis (off). The dated chronosequences in training do not change
  it (item 17). Neither the ages nor the slow pools of those fits can be
  read on their own, and their subsoil radiocarbon does not hold on
  soils left out. Tied by landform and with the dated soils in training
  (item 18) the rates are anchored, but the ages of the groups fall at
  4-12 kyr whatever the landform and are not dates, and groups of a few
  pedons are not held. Four chronosequences are few: the intervals cover
  their profiles, not the choice of the sites, and each fit is of one
  seed.
- The other processes of a step are still split (section 4.4.1): the
  clay of 100 kyr soils changes with the number of steps through the
  illuviation, and with it the carbon the clay holds (16 % at 100 kyr
  between 40 steps and steps of a few decades).
- The SOC of two thirds of the KSSL horizons is by Walkley-Black, 10 to
  17 % low below 60 cm against dry combustion, and about 30 % of the
  variance of its error is between pedons less than 1 km apart (item 27).
- The regional models give every pedon the same carbon input. Below 150 mm
  of rain they predict about three times the measured SOC (item 28). The
  elevation of 16 pedons is in feet in the KSSL morphology snapshot and
  was used as metres in every regional fit; it changes the SOC error by 0.0006.
- The primary minerals of the regional fits (300-590 kg m-3) can be spent
  after some 50 kyr, so the clay of older soils stops rising and is
  predicted too low (item 29).
- Ages are measured on few pedons: the cosmogenic ages reach 27, all on
  glacial units, and map units date the deposit, not the surface.
- Sodic soils: the seasonal water table of the soil survey and the
  salinity of the wells now place the capillary salts (the sodic horizons
  half as much too low), but the wet, saline soils that stay non-sodic get
  sodium too. The simulated ESP ranks the horizons (correlation 0.41-0.48
  in log) but is spread too wide (item 24). Averaged over the uncertainty
  of its inputs its error is that of the mean, not less: within a rain
  class the model hardly tells the sodic soils from the others (item 25).
  Of neighbours under the same rain it does not tell the sodic one, and
  it adds nothing to the rain alone (item 44).

**Next.**
- What tells where the moving clay stops (`phi`): neither the clay nor the
  fine clay of pedons 2 m deep does (items 30 to 33). Two clays with `phi`
  held are the fit to try, judged on dated soils not seen yet.
- A shift of the age of each landform drawn from one shift of the region,
  so that groups of a few pedons are held by the others.
- More radiocarbon profiles of the subsoil, above all on dated surfaces: with
  32 sites no law of the subsoil carbon can be told from none (items 47, 48).
- What makes one soil sodic and its neighbour not: neither percolation and
  capillary rise by texture (item 45) nor irrigation (item 49) tells. The
  history of gypsum, drains and water quality is in no map found.
- Radiocarbon and luminescence ages of alluvial and eolian surfaces,
  which no machine-readable compilation of the region holds yet.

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

## 6.5 Land-use counterfactuals (M6)

Question: what would this soil be after `horizon` years under another land
use, given the soil its native vegetation made? The model answers by
forking: `pg_counterfactual()` simulates the soil under native vegetation
to the age of conversion, then continues that state under each land use in
one batch (`B` profiles times `L` uses). The forks share everything before
conversion, so their differences are the effect of the land use alone.
`summary()` gives the topsoil (0-0.3 m) carbon stock, base saturation and
pH of each fork, their change since conversion and their difference from
the `native` fork; `pg_classify()` on the result classifies every fork.

A land use (`pg_land_use()`) changes the processes relative to the native
vegetation:

| Setting | Acts on | native | cropland (range) | pasture (range) |
|---|---|---|---|---|
| `input` | carbon input `I_tot` (x) | 1 | 0.8 (0.6-1) | 0.8 (0.6-1) |
| `input_depth` | depth of the input `lambda` (x) | 1 | 1 | 1 |
| `decay` | `kf` and `ks` (x) | 1 | 1.21 (1-1.29) | 1 |
| `fauna` | bioturbation `D0` (x) | 1 | 0.4 (0.34-0.85) | 1 |
| `perc` | percolation (x) | 1 | 1.3 (1-2) | 1.3 (1-2) |
| `till` | ploughed depth `z_till` (m) | 0 | 0.25 (0.2-0.3) | 0 |
| `export` | harvest removal `h_exp` (molc m-2 yr-1) | 0 | 0.19 (0.07-0.26) | 0 |
| `lime` | added to `bdep` (molc m-2 yr-1) | 0 | 0 | 0 |
| `fertiliser` | added to `bdep` (molc m-2 yr-1) | 0 | 0.12 (0-0.19) | 0 |
| `nitrate` | added to `adep` (molc m-2 yr-1) | 0 | 0.41 (0.21-0.41) | 0 |
| `erosion` | surface lowering `e_rate` (mm yr-1) | 0 | 0 (0-1.54) | 0 (0-0.082) |

Since 2026-12-15 the presets take published central values, and
`pg_land_use_ranges()` gives each with its range and source (before, they
were illustrative orders of magnitude: input 0.5, decay 1.5, fauna 0.3,
till 0.2, export half of the plant uptake). Carbon input: the soil input of
arable land equals that of grassland in a European comparison (Jacobs et
al. 2020) and falls to about 0.6 with the grain removed (harvest index
0.4-0.5, roots about 20 % of the production of annual crops; Bolinder et
al. 2007). Decay: soil CO2 emission +21 % under tillage, +29 % in sandy
soils poor in carbon, about 0 in clayey carbon-rich ones (meta-analysis,
Abdalla et al. 2016). Fauna: earthworm biomass under the plough 0.34 and
abundance 0.42 of no-till (Briones and Schmidt 2017), arable land 0.85 of
undisturbed land (Betancur-Corredor et al. 2024). Percolation: drainage
under crops and grass equals that under grassland for the same plant-
available water, up to 1.8-2.0 times that under forest (Zhang et al.
2001; Farley et al. 2005). Tillage: mouldboard ploughing 20-30 cm. Export:
Ca + Mg + K of harvested grain (Feedipedia compositions): maize at 10 t
ha-1 0.19 (0.15-0.26) molc m-2 yr-1, wheat at 6 t ha-1 0.13, 0.07 with the
potassium returned as fertiliser. Pasture: heavy grazing lowers total plant
biomass by 24 % (Cao et al. 2024); the animals return most of the bases
they eat. Since 2026-12-16, fertiliser, nitrate and erosion: the potassium
fertiliser that replaces the K of the grain, 0.12 molc m-2 yr-1 (the 0.19
of maize less its 0.07 of Ca + Mg); the nitrate leached from fertilised
fields, 57.4 kg N ha-1 yr-1 under maize (0.41 molc m-2 yr-1) and 29.0
under wheat (0.21), means of 20 and 12 studies (Zhou and Butterbach-Bahl
2014), which leaves with the percolating water as a mobile anion and
takes bases or acidity with it (`adep`, section 4.5); erosion, a median
1.54 mm yr-1 on conventionally tilled fields (448 measurements), 0.082
under conservation agriculture and perennial cover, 0.013 under native
vegetation (Montgomery 2007). The erosion of a field depends on its
slope, which the land use does not set: the presets take 0, the level
fields of the chronosequence terraces, and the draws range up to the
median of tilled fields (pasture: of perennial cover). Settings without a published multiplier (`input_depth`, pasture
fauna and decay) keep the native value. `pg_land_use_draws()` draws `n`
land uses within the ranges (Latin hypercube) to carry the uncertainty
through `pg_counterfactual()`.

Two processes were added for this:

- **Tillage** (`processes = "tillage"`, parameter `z_till`, default 0):
  the layer above `z_till` is homogenised once a step, after
  bioturbation. Layer `i` has a share `s_i` (0-1) of its thickness above
  `z_till`; it takes that share from the mean of the ploughed layer:
  `x_i' = (1 - s_i) x_i + s_i sum_j s_j x_j / sum_j s_j`. The operator's
  columns sum to one (mass is conserved) and it is piecewise linear in
  `z_till`. With yearly steps after conversion, a step is a ploughing.
- **Harvest export** (parameter `h_exp`, molc m-2 yr-1, default 0, with
  leaching): the harvest removes `h_exp` of Ca, Mg and K a year from the
  root zone, distributed as the uptake (`exp(-z / zr)`), at most the
  exchangeable bases other than sodium (budget `bases_exported`). Until
  2026-12-15 the export was a share `f_exp` of the bases the plants took
  up (the litter returning `1 - f_exp`); with the uptake of the M6
  calibration (`kb` = 1e-4, a hundredth of a forest's) half of it removed
  0.1-0.3 molc m-2 a century, against about 0.19 a year in maize grain.
  `f_exp` remains for biocycling.

- **Erosion** (`processes = "erosion"`, parameter `e_rate`, m yr-1,
  default 0; since 2026-12-16): the surface is lowered by `e_rate dt` in
  a step. On the fixed grid, measured from the surface, the column moves
  up: each layer takes the share `f = e_rate dt / dz` of the layer below,
  `x_i' = (1 - f) x_i + f x_{i+1}` (upwind, conservative), the parent
  material (the base of the column at the start of the run) entering
  below the last layer and the share `f` of the surface layer leaving
  (budgets `soil_eroded`, kg m-2 of weatherable minerals and clay, and `carbon_eroded`, kg C
  m-2); sub-steps keep `f` at most 1/2. Every state variable moves.
  Applied after tillage. Test `"erosion lowers the surface, conserving
  what it moves"`.
- **Nitrate and fertiliser** (no new process): the `nitrate` setting adds
  to `adep`, the mobile anions of section 4.5, and `fertiliser` to the
  base deposition `bdep`, like lime. Since 2026-12-16 the nitrate leached
  is at most the percolation of the fork times the nitrate concentration
  of the drainage of fertilised maize, 15.2 mg N L-1 (1.09 molc m-3; the
  3-year flow-weighted mean in the tile drainage of fertilised continuous
  maize, Tan et al. 2002): `adep += min(nitrate, 1.09 q)`. Leaching
  follows the drainage; the 57.4 kg N ha-1 yr-1 of Zhou and Butterbach-Bahl
  (2014) needs 380 mm of it. Before, the full flux left at any
  percolation, 0.41 molc m-2 yr-1 at Merced and Honcut where 5 mm a year
  drain under cropland. Test `"the nitrate leached is limited by the
  drainage"`.

`pg_simulate(start = )` adds the age at the start of a run to the recorded
times, so the forks report soil ages (the ripening of the iron oxides
depends on it).

Spin-up: the run to conversion uses long steps (`steps`, 200 by default:
8 000 yr each at 1.6 Myr), the forks yearly ones. The last `spinup` years
before conversion (500 by default, at most half the age) run with the step
of the forks. It was added when biocycling and leaching were split steps:
those did not converge (the oldest Honcut topsoil at 50 % base saturation
with 200 steps, 94 % with 3 200), and forked from the long-step state the
native fork drifted by up to 45 points in 100 years. With the coupled step
(section 4.6) the long steps are converged: without spin-up the native
fork now drifts by at most 0.9 points of base saturation, and the effects
of the land uses change by less than 1 point and 1 % of carbon. The spin-up is kept because it costs little.

Plausibility check, not a fit: meta-analyses of paired sites give losses of
topsoil carbon of about 40 % from forest to cropland and 60 % from pasture
to cropland, and little change (from -10 to +10 %) from forest to pasture
(Guo & Gifford 2002, Global Change Biology 8: 345-360; Don et al. 2011,
Global Change Biology 17: 1658-1670, for the tropics); -25 % (95 % CI -34
to -16) from forest and -16 to -19 % from grassland to cropland
(Beillouin et al. 2023), -35 % within 10 years and -45 to -53 % later from
forest (Wei et al. 2014), new equilibria at -32 to -36 % after 17-23 years
(Poeplau et al. 2011). Results on the four chronosequences:
`dev/m6_land_use.R`, `design/m6-land-use-results.md`. With the published
central values and the occluded carbon released by the plough (section
4.1, since 2026-12-16) cropland removes 17-18 % of the topsoil carbon in
10 years, 25-26 % in 20 and 34-38 % in 100 (33-46 %, 10th-90th percentiles of 20 draws
within the ranges of the land-use settings): the size and pace of the Poeplau
equilibria, within the Beillouin interval for forest and above it for
grassland, below Wei et al. Half of the 100-year loss comes in 10-20
years. Without the occluded carbon the same settings removed 2-5 % in 10
years and 11-19 % in 100, because the multipliers act on the pools of the
M4 fits, whose slow pool turns over in centuries. Pasture, not ploughed,
is unchanged (-6 to -10 % in 100 years). The release rate `k_ag` was
chosen on the time to the new equilibrium, the particulate share `f_ag`
comes from fractionation: the size of the loss is a test, its pace is
not. The draws do not vary `f_ag` and `k_ag` (model parameters, not
land-use settings). With the harvest, the potassium fertiliser and the nitrate
(since 2026-12-16, the nitrate limited by the drainage), the topsoil base
saturation is lower than native after 100 years by 6 points at Cowlitz
River (pH -0.11) and hardly changes at the three dry sites (-0.2 to +2.3
points, pH 0 to -0.02), where little water drains and takes little nitrate;
over the draws within the published ranges, it falls by up to 10 points at
Honcut and 19 at Merced (10th percentile), where the harvest outweighs the fertiliser. Before the
limit the nitrate left at any percolation and the dry sites lost 46-84
points, an upper bound. 4 WRB groups and 3 USDA orders of 29 profiles
change under cropland.

Simplifications: one change at one time (no rotation, fallow or
abandonment sequence, which would need several forks in a row); erosion
by surface lowering only (no deposition of the eroded soil downslope,
which `"catena"` does for creep, and no selective removal of the fine
fraction); fertiliser as bases and nitrate only (no phosphorus, no
ammonium nitrified in the soil); the percolation of the
fork also drives illuviation and weathering; colour reads the current
percolation when `hm_perc` is not 0.

## 7. Software architecture

- `R/params.R` — parameter sets, transforms, defaults.
- `R/grid.R` — column grid, horizon weights.
- `R/transport.R` — implicit diffusion operator, tillage operator.
- `R/carbon.R` — SOC input and exact decay.
- `R/simulate.R` — the time loop, history recording, mass diagnostics.
- `R/spc.R` — conversion to/from `aqp::SoilProfileCollection` (Suggests).
- `R/clay.R` (weathering, illuviation), `R/fit.R` (MAP fitting), `R/dpl.R`
  (parameter learning), `R/trajectory.R` (horizonation, soilKey
  classification, taxonomic trajectories), `R/landuse.R` (land uses and
  counterfactuals), `R/tensor.R` (tensors from R data).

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
  out. Done. Regional dPL on 1678 KSSL pedons of the Pacific states (via
  labtaxa), rates from climate, relief and parent material, latent ages
  under a landform prior, spatial blocks (section 6.3). Done, with iron,
  pH, base saturation, sodium, capillary salts, a deep carbon pool,
  measured groundwater, dated surfaces, the seasonal water table of the
  soil survey, subsoil radiocarbon, the carbon inherited from the
  sediments, the carbon held by the clay and the carbon decayed and mixed
  in one step, the sorption hysteresis of the clay, the ages of the
  radiocarbon profiles held, the chronosequences in the training set and
  the latent ages tied by landform (items 7-18); why the old landforms
  look young (item 19) and the clay of the parent material estimated
  (item 20); the silt-to-sand ratio as its witness (item 21) and the
  rates learned on uniform profiles (item 22); the C horizon (item 23);
  drainage and gypsum of the sodic soils (item 24); the sodium averaged
  over the uncertainty of its inputs (item 25); a parent material that
  changes with depth (item 26). Next: what tells the sodic soils from
  their neighbours under the same rain.
- **M6** Applications: taxonomic trajectories with soilKey (done),
  land-use counterfactuals (← current); package release; papers.
- **v2 processes** Munsell value and chroma, redox and iron
  redistribution, decalcification, hillslope catena (section 4.10). Done.
  Next: soil evaporation in the water flux (arid carbonate), pH buffering
  by organic acids.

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
- 2026-12-11 — M6: biocycling of bases (section 4.6), returned by litterfall
  to the surface layer. Excess bases above
  the CEC now cascade down the profile (Lindley recursion) instead of
  leaving the column, in leaching and biocycling alike: with biocycling,
  saturated surface layers receive bases they cannot hold.
- 2026-12-11 — M6: illuviated clay carries its exchangeable bases
  (section 4.5). Before, clay moved CEC without bases, so base saturation
  was artificially lowest in the Bt.
- 2026-12-11 — M6: pH and exchangeable Al derived from the exchange complex
  (section 4.7) rather than simulated as states: with bases and CEC
  simulated, they follow from base saturation; a proton budget would need
  carbonic and organic acids the model does not track.
- 2026-12-11 — M6: kaolinisation (section 4.4.3) as a clay state `Kc`
  rather than a time-varying `a_clay`, so that kaolinite moves with clay
  and its amount depends on climate and depth.
- 2026-12-11 — M6: gibbsite (section 4.4.4) and iron oxides (section 4.4.5)
  as states. The hue is derived from hematite with fixed thresholds; it is
  the only colour attribute simulated.
- 2026-12-11 — M6: pH (`ph50`, `ph_slope`) and hematite (`t_hm`, new
  `hm_perc`) calibrated on measurements only (measured pH against measured
  base saturation; observed hue against measured Fe), never on simulated
  soils, so the horizon-by-horizon validation (`dev/m6_validate.R`) stays
  a test. New "identity" parameter transform for `hm_perc`, which may take
  either sign.
- 2026-12-12 — M6: iron of the parent material set per age from measured
  total Fe (section 4.4.5) rather than one parent material per
  chronosequence; a chronosequence assumes one parent material, and at
  Merced it does not hold for iron. `yfe` stays a parameter of the model;
  the application scripts derive it from total Fe with one fitted yield.
- 2026-12-12 — M6: resistant iron (`Fp`, new parameter `rfe`, section
  4.4.5). With iron released only with the bulk primary minerals,
  dithionite Fe could not exceed the labile share of the total Fe, while
  the oldest profiles reach half of it. `Fp` is a separate state, 0 by
  default, so models without it are unchanged.
- 2026-12-12 — M6: fast iron (`Fg`, new parameter `rfg`, section 4.4.5)
  and iron settings per parent material. Cowlitz River (volcanic) gains
  iron oxides fast and keeps gaining them; Merced and Ventura (granitic,
  sedimentary) gain them slowly. One shared setting fitted neither: it
  left the young Cowlitz terraces and its oldest profile 7 g kg-1 too poor
  and Ventura too rich. The settings are tied to the recorded parent
  material, not to the site, so they carry to other volcanic soils; the
  volcanic one rests on one chronosequence.
- 2026-12-12 — M6: only a share of the iron oxides moves with the
  mobilised clay (new parameter `fmo`, default 0.35, section 4.4.5).
  Moving all of them stripped the surface of the oldest profiles (China
  Hat 15.5 against 21 g kg-1 over 0-100 cm) and overloaded the subsoil;
  iron oxides also coat silt and sand and cement aggregates. Fitted on
  Merced and Ventura; Honcut, outside the fit, improves the most.
- 2026-12-12 — M6: Honcut gets a total Fe and its own iron setting
  (section 4.4.5). Its one parent material made the sandy, iron-poor 40 ka
  terrace as rich as the others (24 against 13 g kg-1) and its labile iron
  left the 250 ka profiles too rich and the 1.6 Ma ones too poor. The total
  Fe of its silt and clay gives the bulk total Fe; a resistant rate of 0.2,
  fitted on Honcut, gives its mafic iron. The setting is keyed to the
  chronosequence, not to a recorded parent material (recorded as
  sedimentary), so it does not carry to other sites; and no chronosequence
  is left outside every iron fit.
- 2026-12-13 — Package data: dithionite Fe recorded as 0 is missing. The
  release has it on two Cowlitz River horizons only (CW7_1978 70-101 cm,
  not analysed; CW12_1978 66-137 cm, between horizons of 24.5 and 30
  g kg-1); the lowest other value is 2.4. As zeros they made the 60 and
  300 ka profiles look iron-poor (14 and 16 against 20 and 24 g kg-1) and
  pulled the volcanic fit to 20 % fast iron (RMSE 6.2); without them
  `fast` = 0.25 and the RMSE is 4.7.
- 2026-12-13 — M6: the total Fe of the parent material is taken over 0-100
  cm, the depth of the inherited oxide ratio, not 0-300 cm. Deeper, the
  profiles often reach other deposits: the Cowlitz River 60 ka profile
  ends in a sand with 7 % total Fe (145-250 cm) that made its parent
  material richer than its soil. Refitted: `rfe` = 0.05 on granite and
  sediments, `fast` = 0.3 at Cowlitz River, `fast` = 0.1 at `rfg` = 5 at
  Honcut. Dithionite Fe RMSE 3.7 to 3.4 g kg-1 over 375 horizons (r 0.94 to
  0.95); better at Cowlitz River, Honcut and Ventura, slightly worse at
  Merced (2.3 to 2.4). The 60 ka profile stays overestimated: the higher
  fast share takes back what its lower total Fe gave.
- 2026-12-14 — Package data: base saturation counts missing exchangeable
  Na as 0. Cowlitz River has no Na in the release, and its CEC by sum is
  Ca + Mg + K + H (median ratio 0.98), so its 58 horizons had no base
  saturation and stayed out of the pH calibration. With them `ph50` =
  5.55 and `ph_slope` = 0.50 (198 horizons, RMSE 0.70; 5.25 and 0.65 on
  the other three).
- 2026-12-14 — M6: atmospheric deposition of bases (`bdep`, section 4.5).
  Weathering was the only source of bases, and it fades: Cowlitz River
  fell to 3 % base saturation at 500 ka and 0.4 % at 1.2 Ma against 38 %
  and 16 % measured, and its pH was 0.9-1.1 units too acid. With `bdep` =
  0.01 molc m-2 yr-1 there (sea salt in 1375 mm of rain), fitted on its
  base saturation, the bias is +0.5 points and the pH bias -0.2 (RMSE 1.02
  to 0.38). Fitted on one site; the other chronosequences keep none. With
  leaching alone, `cb` chosen on the published orders moves from 0.056 to
  0.1, and Cowlitz River held out gets 3 of its 6 orders right (5 before).
- 2026-12-14 — M6: the hue follows hematite plus `w_gt` times goethite
  (new parameter, default 0.1; `t_hm` refitted to 23 degC). With hematite
  alone, Cowlitz River (about 2 % of its oxides as hematite) was 10YR
  throughout, while its hue reddens with the amount of oxides (13 g kg-1
  dithionite Fe in 10YR horizons, 25 in 7.5YR and 5YR ones). Hue error on
  measured Fe: 1.69 to 1.51 steps; Cowlitz River 2.73 to 1.28 (1.69 with
  `w_gt` fitted without it). In the simulations, 45 % to 52 % of hues
  exact, 84 % to 88 % within one page; Cowlitz River bias +2.8 to +0.9.
  Fewer simulated hues are redder than 7.5YR (11 % against 30 % observed,
  38 % before): the 1.6 Ma Honcut profiles are 5YR against mostly 10R and
  2.5YR. Leaving one chronosequence out, the hue error is worse than with
  hematite alone at Honcut and Merced (2.24 and 2.04 against 2.00 and
  1.63): the gain is at Cowlitz River only.
- 2026-12-14 — M6: the hematite share ripens with soil age,
  `f_hm (1 - exp(-t / tau_hm))` (new `tau_hm` = 300 kyr; `t_hm` 14 degC,
  `w_gt` 0.08). At Honcut the hue reddens with age at the same dithionite
  Fe; with a share set by climate alone its 1.6 Ma profiles were 5YR
  against mostly 10R and 2.5YR. Hue error on measured Fe 1.51 to 0.85
  steps; held out, Honcut 2.24 to 0.79 and Merced 2.04 to 1.27, Ventura
  0.38 to 0.49. This also removes the out-of-sample cost of the goethite
  weight noted in the entry above.
- 2026-12-14 — M6: base saturation enters the pH relation up to 99.5 %,
  as in its calibration; a saturated, non-calcareous soil is at pH 6.70
  (6.74 measured on 55 such horizons) instead of 7.5. Merced pH bias +0.7
  to +0.3.
- 2026-12-14 — Package data: Honcut pH. The release records it in a
  column whose method it leaves open (water or KCl, "the publication does
  not specify"). It is taken as pH in water and flagged
  (`ph_h2o_assumed`): pH in water is 1.2-1.3 units above pH in KCl where
  both were measured, so as KCl the Honcut values would mean pH 8 in water
  without carbonate, while as water they match Merced on the same ages and
  climate. 153 horizons; Honcut enters the pH validation.
- 2026-12-14 — M6: calcite (section 4.8, process `"carbonates"`, state
  `Cc`, parameters `c_cal` and `ph_cal`; precipitation in the forcing)
  and exchangeable sodium (section 4.9, process `"sodium"`, states `Na`
  and `Ns`, parameters `f_na`, `s_na` and `ndep`). Calcite reproduces the
  calcic horizons of Ventura with calcium dust (`bdep` = 0.1 there) and
  forms nowhere else; sodium reproduces the level of the exchangeable
  sodium of Merced, and at Ventura, with sea salt (`ndep` = 0.08), its
  level and its sodic calcic horizons. Sodium salts move with their own
  limit (`c_na` = 1.5 molc m-3), apart from the calcite one: sharing it,
  the sea salt moved the calcite above the sodic zone. The validation now
  reports the pH of calcareous and sodic horizons apart from the others.
- 2026-12-14 — M6: precipitation that varies between years. The annual
  percolation of the mean year missed the wet years of the dry sites:
  China Hat (Merced, 3 Myr) at 85 % base saturation against 61 %, and the
  calcite of Ventura stopped at about 2 m. `pg_percolation(cv = )` and
  the forcing `prec_cv` (deeper wetting in wet years, `pg_water_flux()`)
  take the regional coefficient of variation, damped by half: undamped,
  China Hat fell to 46 % and became an Ultisol (20 of 25 published orders
  instead of 24). Refitted with it: `s_na` 300 to 100, `c_na` 1.5 to 1,
  Ventura `bdep` 0.1 to 0.15 and `ndep` 0.08 to 0.05. pH RMSE 0.81 to
  0.76 (Merced 1.08 to 0.99), "ca" horizons 5 to 8 of 12 calcareous (pH
  RMSE 0.87 to 0.59), China Hat 65 % base saturation and pH 5.8. The
  leaching-only scenario now chooses `cb` = 0.056.
- 2026-12-14 — M6: sodium raises the pH (`ph_na` = 10, `e_na` = 35 % of
  the CEC, exponent 8; `dev/m6_sodium_ph.R`), fitted on measured horizons
  and resting mostly on Merced M31. The simulated M31 keeps its low
  sodium, so its pH stays 1 unit low.
- 2026-12-14 — M6: the deposition of Cowlitz River follows `cb`
  (`bdep / cb` fixed at its fitted 0.01 / 0.1), and the sea salt of
  Ventura is refitted at the chosen `cb` (`ndep` 0.035). With a fixed
  deposition, leaving one chronosequence out sent `cb` to 0.032 or 0.1
  and kept 15 of 25 published orders with leaching alone and 21-22 with
  biocycling; now all three scenarios choose `cb` = 0.056 and keep 23 and
  24. Honcut pH RMSE 0.70 to 0.58 (its 250 kyr terraces were 0.44 too
  acid). Costs: Cowlitz River base saturation RMSE 23 to 31 (its young
  profiles too saturated), China Hat 77 % against 61 % (65 % before),
  Merced's non-sodic sodium RMSE 5.8 to 7.8. Rejected: a base deposition
  at Honcut fitted on its pH (it delays its Ultisols), and breaking ties in
  the choice of `cb` on the base saturation error (it sends the `cb`
  chosen without Merced to 0.178, where Merced keeps 5 of 9).
- 2026-12-14 — M6: the settings fitted on one chronosequence (base
  deposition at Cowlitz River, dust and sea salt at Ventura, the iron of
  the volcanic drift and of Honcut) refitted leaving one age out
  (`dev/m6_holdout.R`, `design/m6-holdout-results.md`): the held-out error
  is at most 11 % above the fitted one (at `cb` = 0.056), and the folds choose the fitted setting
  or its neighbour. They are stable within their site; no other site can
  test them.
- 2026-12-15 — M6: land-use counterfactuals (`pg_counterfactual()`,
  `pg_land_use()`, section 6.5): forks of the native soil at conversion,
  in one batch; new process `tillage` (`z_till`) and harvest export
  (`f_exp`); presets not fitted, checked against meta-analyses of paired
  sites. On the four chronosequences (`dev/m6_land_use.R`): cropland
  removes 24-44 % of the topsoil carbon in 100 years, pasture -1 to +2 %;
  only Cowlitz River loses base saturation (15-20 points); one class
  changes (Merced 40 kyr to Solonetz under cropland). Found on the way:
  with 200 steps the topsoil base saturation of the old profiles is not
  converged (Honcut 1.6 Myr: 50 % against 94 % with 3 200 steps), so the
  forks start after a spin-up with short steps; the M6 calibration, run
  with 200 steps, carries this error.
- 2026-12-15 — M6: biocycling and leaching are one step with the
  saturation inside it (`leach_together()`, a linear complementarity
  problem solved by active set; section 4.6). The split steps did not
  converge: the 1.6 Myr Honcut topsoil was at 50, 79 and 94 % base
  saturation with 200, 800 and 3 200 steps. Tried and rejected: backward
  Euler of biocycling and leaching together without the saturation in the
  step, a limit on the leaching rate, an exponential integrator; the error
  was in the saturation applied after the step. Now 200 steps match 3 200
  to 0.4 points at every age of the four chronosequences. Converged, the
  default uptake (`kb` = 0.01) keeps the root zone saturated (Cowlitz
  River topsoil near 100 %, measured 30-40 %), so `kb` was chosen with
  `cb` and the Cowlitz River deposition, on the published orders, ties on
  the measured base saturation (`dev/m6_kb.R`): `kb` = 1e-4, `cb` =
  0.056, `bdep` = 0.015 (0.01 before). The deposition fitted on base
  saturation alone, 0.0225, turned the 150 and 225 kyr Cowlitz River
  Ultisols (measured 35.7 and 34.8 %, at the 35 % limit) into Alfisols and
  the scenario into 21 of 25 orders; chosen with the orders it keeps 24 of
  25 (22 with one site left out, 23-24 before). Validation of the full
  scenario: base saturation RMSE 22.0 to 12.8 % (r 0.74 to 0.92), pH RMSE
  0.74 unchanged with a bias of -0.17 (Honcut -0.46), calcareous horizons
  pH RMSE 0.57 to 0.30, Merced's sodium lower (0.8 against 4.6 %
  measured; its earlier 5.1 % was part of the step error). The land-use
  results change: the harvest exports 0.1-0.3 molc m-2 of bases per
  century instead of 10-27, and cropland raises the topsoil base
  saturation by 0-17 points (its CEC falls with the carbon) where
  Cowlitz River lost 15-20; the Merced Solonetz under cropland is gone,
  and the 150 kyr Cowlitz River profile, at the Ultisol limit, becomes an
  Alfisol under every use. The spin-up before conversion is no longer
  needed for the bases and is kept because it costs little.
- 2026-12-15 — M6 science fixes (`design/m6-science-fixes-results.md`;
  `dev/m6_fixes.R`, `dev/m6_iron_loo.R`, `dev/m6_deposition_fit.R`). Five
  weaknesses of the validation, each with a mechanism, a test and the
  numbers (before -> after on the full scenario):
  (1) pH (bias -0.17, Honcut -0.46): an organic-acid term
  (`ph_om`) was fitted on the measured horizons and has the wrong sign
  (+0.4; leaving one chronosequence out, Cowlitz River 0.80 against 0.68):
  rejected, `ph_om` stays 0. Honcut's bias comes from the floor of the
  base saturation: the base cations of its rain fix it (-0.44 to -0.16)
  but cost two published orders and saturate Merced's 3 Myr terrace, so
  they are not given. Not fixed: bias -0.17 -> -0.16, Honcut -0.46 ->
  -0.44.
  (2) Merced's exchangeable sodium (0.8 % against 4.6 %): the excess
  routing cleared every sodium ion wherever a long step's excess passed
  `CEC / s` (a step error); now an exact stirred-tank solution over the
  step, with Gapon dilution (`g_na` = 0.5) and the sodium of the rain
  (`pg_deposition()`). Merced 0.81 -> 6.83 % (RMSE 5.61 -> 5.01, r 0.21
  -> 0.29); Ventura sodium RMSE 7.53 -> 6.58. Now slightly high.
  (3) Base saturation with depth (Cowlitz River r 0.48): root-zone
  leaching (`fw`), stronger and shallower biocycling and a pH-dependent
  clay charge were tried; none reproduces the minimum in the Bt, all
  worsen the base saturation. Not fixed (r 0.48 -> 0.49).
  (4) Single-site settings: the base deposition of Cowlitz River now comes
  from its rain (`pg_deposition()`, 17 NADP stations, rain and distance to
  the coast; 0.0065 against 0.0084 fitted at the chosen `cb`, no longer
  following `cb`): base saturation RMSE there 15.1 -> 16.4, orders 24/25
  kept; leaving one chronosequence out 23 -> 21 of 25 (without Cowlitz
  River `cb` drops to 0.032, where its rain's floor turns its 150-300 kyr
  Ultisols into Alfisols, 2 of 6 against 4 when the deposition followed
  `cb`). The
  base saturation alone would choose 0.01 at every age left out. Sodium
  of the rain at Cowlitz River, Honcut and Merced. Ventura's sea salt
  (0.035) lies within the near-coast literature range; its dust (0.15)
  is 2.4 times the dust-trap upper bound and stays fitted (at the bound,
  9 of 12 calcic horizons against 11). The two iron settings fitted each
  on one site (Cowlitz River, Honcut) predict each other's site with 5.4
  and 4.6 g kg-1 against 10.9 and 7.3 for the granitic setting; replaced
  by one `mafic` setting fitted on both (`fast` 0.3, `rfg` 3, `rfe` 0.07),
  chosen by the total Fe of the parent material (from 4 %): RMSE 4.50 ->
  4.56 and 3.81 -> 4.15. This choice was made after seeing the leave-one-
  site-out numbers.
  (5) Land use: presets from published values with ranges
  (`pg_land_use_ranges()`), propagated by Latin hypercube draws
  (`pg_land_use_draws()`); harvest export becomes an absolute removal
  (`h_exp`, 0.19 molc m-2 yr-1 for cropland, maize grain), since a share
  of the M6 uptake removed a hundredth of it. Against paired-site
  meta-analyses (`design/m6-land-use-results.md`) the published settings
  remove 11-19 % of the topsoil carbon in 100 years (4-24 % over the
  draws) against 16-53 % published, and 2-5 % in 10 years against 35 %:
  too small and too slow (the illustrative presets, 25-42 %, had no
  source). Not tuned; reported.
  Published orders 24/25 kept; `kb` = 1e-4 and `cb` = 0.056 unchanged.
- 2026-12-15 — v2: Munsell value and chroma (section 4.10.1) are
  diagnostic, like the hue, and calibrated on measured horizons only
  (measured carbon, dithionite iron and hue against measured value and
  chroma), so their check on the simulated chronosequences stays a test.
  The form of the oxides enters the chroma (RMSE 1.01 to 0.92); calcareous
  horizons are left out of the fit and documented as a limit.
- 2026-12-15 — v2: redox (section 4.10.2) integrated exactly, as one
  matrix exponential per simulation of a Metzler matrix, with Fe(II)
  transport at steady state within the step: independent of the step,
  non-negative, differentiable. An explicit or split scheme would need
  steps of days (Fe(II) lives days to months). Redox concentrations are a
  part `Fm` of the oxides rather than a separate pool, so the iron budget,
  the dithionite Fe and every model without redox are unchanged; the
  colour and hue use the matrix. Defaults are chosen, not fitted: the USGS
  chronosequences have one gleyed horizon.
- 2026-12-15 — v2: decalcification (section 4.10.3) is a separate process
  that makes the calcite solubility of section 4.8 depend on soil CO2 and
  temperature; `"carbonates"` alone is unchanged. On the arid Kane fan the
  calcite goes 1-2 m too deep, with or without dust: the water flux of
  section 4.8 has root uptake but no soil evaporation. Adding evaporation
  changes the leaching of the bases (`R/bases.R`), which is being revised
  for M6, so it is left for later rather than mixed into this change.
- 2026-12-15 — v2: the catena (section 4.10.4) chains the profiles of the
  batch through a receiver matrix, with lateral water, bases and soil
  creep as triangular solves over the chain, instead of a 2-D grid: states
  stay `[B, N]`, batching and every process are unchanged, and a hillslope
  of B profiles costs one batch. Creep changes layer thickness and is
  remapped conservatively onto the fixed grid, with soil production from
  the parent material and burial below the column. Lateral water changes
  percolation at setup; the water table stays a forcing.
- 2026-12-15 — v2: `pg_initial_state(calcite = )` takes one value per
  profile.
- 2026-12-15 — M5 regional: the region is the Pacific states (California,
  Oregon, Washington). KSSL samples them densely over a wide climate range,
  and they hold four of the five USGS chronosequences, so one model is
  tested in space (held-out blocks) and in time (known ages). Andisols,
  Histosols, Gelisols and andic subgroups are left out: the model has no
  short-range-order minerals or peat, and allophane lowers the measured
  clay. Vegetation is recorded for 6 % of the pedons and is left to act
  through climate.
- 2026-12-15 — M5 regional: no KSSL pedon is dated, so its age is latent,
  with a log-normal prior from its landform (`landform_string`), else from
  its parent material. The medians run from 2 kyr (flood plain) to 200 kyr
  (plateau), with a wide sd (0.8-1.8). They are expert values, because the
  time scale can only come from a prior (section 6.1). `pg_fit_dpl()` gains
  `fit_age` and `age_sd`; the default `fit_age = FALSE` keeps M5 unchanged.
- 2026-12-15 — M5 regional: validation is by 1-degree spatial blocks in
  five folds, so pedons of one survey and landscape are never on both
  sides. Each fit uses 600 training pedons drawn at random. One iteration
  costs 2.4-6 s on one thread here, so 300 iterations take 12-30 min, and
  the study needed 35 fits. A held-out pedon is predicted at the median of
  its age prior. A second variant predicts it at the median of the fitted
  ages of its group (`dev/m5r_predict.R`).
- 2026-12-15 — M5 regional, result: the same rates cannot serve both uses.
  - For spatial prediction without an age, fix the ages at the prior
    median: held-out clay is 0.61, against 0.83 with latent ages.
  - For prediction at a known age, fit latent ages: on the dated
    chronosequences clay is 0.64-0.69, against 0.98-1.16 with fixed ages.
  - Fixed ages make the rates compensate the errors of the prior.
  - The landform prior does not hold the ages: they crowd around 10 kyr,
    and a flat prior predicts as well.
  - The process models stay behind regressions on the same factors (SOC
    0.86 against 0.74, clay 0.61 against 0.56).
  - Reported as such. No package default changes.
- 2026-12-16 — Aggregate-occluded carbon (section 4.1): a part `Cp` of
  the slow pool, released to the fast pool by the plough. Invisible
  without tillage (the M4, M5 and M6 results are unchanged; test), so the
  calibrations stand. `f_ag` = 0.35 from fractionation, `k_ag` = 0.12
  yr-1 from the time to the new equilibrium of paired sites. Cropland
  now loses 17-18 % of the topsoil carbon in 10 years and 34-38 % in 100
  (before 2-5 and 11-19 %), against 32-36 % at equilibrium after 17-23
  years (Poeplau et al. 2011) and -25 % (-34 to -16) from forest
  (Beillouin et al. 2023).
- 2026-12-16 — Mobile anions of the rain carrying bases out (`adep`,
  section 4.5): tested on the four chronosequences, rejected (base
  saturation RMSE 12.8 to 17.6-27.0 %, orders 24 to 20-24); default 0.
  The Honcut pH bias (-0.45) stays open.

- 2026-12-16 — Base saturation with depth and the Honcut pH, located and
  not fixed (section 4.5, `dev/sci_roots.R`): the weathering of the
  primary minerals is not slower at depth in the data (tau of the bases
  against Zr), and the Honcut bias is in the topsoil of the 1.6 Myr
  profiles, the pattern of roots that bring bases up. Deeper base uptake
  (`zb_zr`, new, default 1) fixes Honcut but saturates the 3 Myr Merced
  topsoil; a pH-dependent bicarbonate leaching and a demand-limited
  uptake, tried with prototypes, did not separate the two. Defaults kept.
- 2026-12-16 — Ventura's calcite (section 4.8, `dev/sci_ventura.R`):
  calcite inherited from the parent (0.85 % CaCO3 from Ca/Zr, 237 molc
  m-3) and the dust at the dust-trap bound (0.063) replace the dust fitted
  at 0.15, which put more calcite in the Bt horizons than their total
  calcium allows. 12 of 12 calcic horizons; pH RMSE at Ventura 0.60 to
  0.71. The sodium of Ventura is unchanged in pattern (RMSE 6.6 to 6.3).
- 2026-12-16 — Land use: fertiliser and nitrate (to `bdep` and `adep`)
  and erosion (new process, `e_rate`) with published values (section 6.5).
  Erosion presets 0 (level fields; the slope is not a land-use setting),
  the draws range up to the median of tilled fields.
- 2026-12-16 — `pg_param_sources()`: the source of every default
  (section 5).
- 2026-12-16 — Regional dPL with deposition, the pH relation of the region
  and iron oxides (section 6.3 item 7): no pH bias left in time, and iron
  predicted in time better than by a forest. The Honcut topsoil pH is
  explained by cultivation (`dev/sci_honcut_ap.R`).
- 2026-12-20 — Parameters whose default of 0 turns a process off are
  estimated on the log or logit scale, and a fit records the transform of
  each parameter, so that fits saved before predict as they did (section
  4.1). The carbon held by the clay improves the carbon in space and in
  time with fixed ages and makes the subsoil of old soils older (section
  6.3 item 13). The splitting of carbon and mixing (section 4.4.1) is left
  for a change of its own, since it moves every regional fit.
- 2026-12-21 — The carbon pools decay and are mixed in one step, by an
  exponentially fitted implicit scheme (section 4.4.1), and the
  exchangeable bases are mixed in their leaching step. Chosen over
  sub-steps and Strang splitting, which need steps near the turnover of
  the fast pool and multiply the gradient cost; this one keeps the cost
  within 15 %, is exact without mixing and at steady state, and does not
  depend on the length of the step. The regional fits that carry the
  carbon were run again: the radiocarbon improves or holds in every model, the
  carbon with fixed ages does not move, and the latent ages, which had
  fitted the error of the split, move to their prior (section 6.3 item
  14).
- 2026-12-21 — Sorption hysteresis of the carbon held by the clay
  (`x_min`, section 4.1), chosen over a capacity from the short-range-order
  minerals. The oxalate extracts of the KSSL subsoils explain the amount
  of carbon far better than clay, but on the Merced terraces these
  minerals fall with age while the subsoil carbon grows older, and a
  larger capacity of any kind filled the subsoils of the 10-20 kyr
  pedons with carbon. The radiocarbon of the subsoils of old soils said
  instead that the held carbon was renewed too fast, which hysteresis
  changes without changing the stocks (section 6.3 item 15). Off by
  default; with fixed ages the fits choose it.
- 2026-12-21 — `fit_age` takes one value per profile, and the regional
  fits can hold the ages of the radiocarbon profiles (section 6.3 item
  16). A tight age prior held an age only to the size of an Adam step
  (the dated profiles, sd 0.1, moved by up to 20 %). Held, the
  radiocarbon profiles show that it was the clay pool, not the
  radiocarbon, that moved the ages of the KSSL pedons, so the next anchor
  of the time scale is the dated chronosequences in the training set.
- 2026-12-22 — The chronosequences enter the training set of the regional
  fits, held at their dates, and each is scored only by the fold that
  leaves it out (section 6.3 item 17). The ISRaD profiles turned out to
  hold soils of Cowlitz River and Merced, so the scores in time of the
  variants with radiocarbon were not out of sample at these two sites;
  from now on the radiocarbon profiles on a chronosequence leave the
  training set with it (`_cm14xs`, the control). With fixed ages the
  chronosequences improve the clay in time (1.055 to 0.948); with latent
  ages they do not set the time scale.
- 2026-12-22 — The latent ages of a regional fit are tied by landform:
  `age_group` of `pg_fit_dpl()`, one shift of the log age per group, and
  new pedons are predicted at the shifted age (section 6.3 item 18). With
  one age per pedon the ages took what the model does not explain, and the
  chronosequences in training could not set the rates. Tied, they do (clay
  in time 0.992 to 0.770) and the same fit is the best process model for
  clay in space (0.601). The group ages are ages of the model, not dates.
  `age_group` is `NULL` by default: one age per profile, as before.
- 2026-12-22 — The old landforms look young mainly because each KSSL pedon
  starts from the clay of its own deepest horizon (section 6.3 item 19):
  in the dated soils that horizon gains clay with age, and in a twin the
  rule alone turns 50-120 kyr into 4-13 kyr. The landform priors stay: the
  contrast of the clay follows them as it follows the known ages. The start
  is not changed yet, because no correction at the fitted rates repaired
  the ages: it has to be estimated with the rates.
- 2026-12-22 — The clay of the parent material can be estimated with the
  rates (`fit_clay` of `pg_fit_dpl()`, `pg_parent_clay()`), off by default
  (section 6.3 item 20). On the region it makes the old landforms older and
  weathering 4 to 12 times slower, but predicts new pedons worse in space
  (clay 0.601 to 0.664) and no better in time. `linear_cm14xtg` stays the
  reference for predictions.
- 2026-12-23 — The regional fits are not redone with the silt-to-sand ratio
  as a witness of the parent material (section 6.3 item 21). It tells the
  start of the clay by itself, but adds nothing once the clay of the
  deepest horizon is known (0.630 to 0.636 on held-out pedons), and does
  not show the clay gained by the old landforms. The error is largest in
  the layered profiles.
- 2026-12-23 — The regional rates keep being learned on pedons drawn at
  random, not on those of uniform silt-to-sand ratio (section 6.3 item 22).
  The uniform ones predict the clay worse in space (0.601 to 0.634) and in
  time (0.770 to 0.851); the most layered, fitted as a control, give 0.617
  and 0.728. The error on layered profiles is not one of the rates.
- 2026-12-23 — The start of the clay stays the deepest horizon, whatever its
  type (section 6.3 item 23). The C horizons of the old dated soils are far
  from the known start too, and ages split by the end of the profile (C, or
  B and BC) predict new pedons no better (clay 0.631 to 0.632).
- 2026-12-23 — No sodium variant with drainage or gypsum (section 6.3 item
  24): neither tells the wet, saline soils that stay non-sodic, 11 pedons
  with 4 % of the squared error, from the sodic ones. The simulated ESP is
  spread too wide for how well it ranks the horizons, and its error is
  larger than that of the mean.
- 2026-12-23 — The ESP of a new pedon is read as the average over the
  uncertainty of its inputs and of its share of sodium kept, not at single
  values (section 6.3 item 25): 1.35 to 1.23 and 1.41 to 1.27, level with
  the mean of the other folds. The rates do not change. The groundwater,
  the least known input, hardly matters; the rain and the age do.
- 2026-12-23 — The clay of the parent material can change with depth
  (`initial$clay` and `initial_clay` by layer), and a pedon with silt and
  sand measured starts by layer from its silt-to-sand ratio (section 6.3
  item 26): held-out clay 0.601 to 0.562 at the rates already fitted. The
  rates learned with this start are not taken: they add nothing in space
  and lose in time (0.770 to 0.828).
- 2026-12-23 — No capacity of the clay from the short-range-order minerals
  (section 6.3 item 27): they follow the amount of the subsoil carbon but
  not the error of the model (-0.005, -0.028 to 0.016). The carbon data
  keep both methods as measured; on one basis the models rank no better.
- 2026-12-23 — The carbon input of the regional models stays one value
  (section 6.3 item 28): following the rain it mends the desert (RMSLE 1.41
  to 1.08 below 150 mm) but not the score (0.799 to 0.804 at the fitted
  rates). The elevations in feet are to be corrected when the regional data
  are next prepared.
- 2026-12-24 — The rates of `linear_cm14xtg` stay the reference (section 6.3
  item 29). The refit with the start by layer loses in time by a clay
  mobility that the pedons do not tell. The next fits should hold the
  primary minerals at about twice their value: the pedons only tell their
  product with the weathering rate, and the dated soils ask for the larger
  stock.
- 2026-12-24 — The primary minerals held at 650 kg m-3 are not taken
  (section 6.3 item 30): the clay in time goes from 0.770 to 0.835, as the
  fits lower the filter `phi`, which no pedon tells. The reference stays.
- 2026-12-24 — Holding `phi` at its default with the larger stock is not
  taken either (section 6.3 item 31): 0.760 against 0.770 in time, within
  the uncertainty, and the SOC in time gets worse. No more fits on this
  question until there are data that tell the moved clay.
- 2026-12-25 — The fine clay does not change the rates (section 6.3 item 32):
  level on the KSSL pedons, and on the dated soils in favour of the faster
  clay of the refit, which still loses on the total clay. It qualifies item
  29: what lacks at Honcut may be the clay formed, not a slower clay.
- 2026-12-26 — Fine and coarse clay as an opt-in process (section 4.4.6), a
  state `Fi` that is part of `Cl` so that every other process reads the clay
  as before. In the regional fits it predicts the fine clay of new pedons
  but not the clay of the dated soils (section 6.3 item 33): not taken.
- 2026-12-29 — No stock of primary minerals by parent material (section 6.3
  item 37): the grains counted do not predict the clay. They show at most
  half of the weathering of the reference, whose rates stay for predictions
  and are not to be read as rates of weathering of the pedons.
- 2026-12-29 — The grains counted are an observation of the fits
  (`weatherable`, section 4.4.8), with the mean of each profile taken out.
  The fits given them are not taken (section 6.3 item 38): the clay
  outweighs them. The next fits hold the weathering rate with the grains and
  leave the stock to the clay.
- 2026-12-29 — The reference stays after the fits with the grains at ten
  times the weight (section 6.3 item 39). They are the ones to read for the
  rate of weathering; the `kw` of the reference is about twice too high.
- 2026-12-29 — The regional fits keep one carbon input for all pedons
  (section 6.3 item 40): no factor at hand tells how it differs. A measured
  topsoil sets it for a profile (`pg_topsoil_input()`, `sigma` 0.5 and
  `input_sd` 0.7).
- 2026-12-29 — No full fits with an input for each pedon (section 6.3 item
  41). Where the input of a pedon differs from that of the fit, the carbon
  held by the clay can follow it in proportion (`n_min` = 1). Off by
  default: the test was made on one set of fits and one region.
- 2026-12-29 — No second value for each pedon (the depth of the input)
  beside its input (section 6.3 item 42). `pg_topsoil_input()` takes the
  input from the lowest horizon of the sample by default, for the subsoil;
  `horizons = "all"` suits the sample as a whole.
- 2026-12-30 — The carbon below 60 cm stays as it is: no process was found
  behind what is left to the forest (section 6.3 item 43).
- 2026-12-30 — The simulated ESP is not to be used to tell sodic soils from
  others under the same rain (section 6.3 item 44). No change of the model.
- 2026-12-30 — No percolation or capillary rise by texture in the package
  (section 6.3 item 45): neither rule set beforehand is met.
- 2026-12-30 — `c_inh` stays one value for the column (section 6.3 item 46):
  no law by depth, clay or parent material passes the rules set beforehand.
- 2026-12-31 — The capacity of the clay stays open from the start (section
  6.3 item 47): a slower filling misses the rules set beforehand.
- 2026-12-31 — No rate of the subsoil carbon follows the rain (section 6.3
  item 48): the lead does not hold by site.
- 2026-12-31 — No irrigation in the model of the sodium (section 6.3 item 49):
  neither rule set beforehand is met.
- 2027-01-01 — `a_clay` and `a_om` go from 40 and 300 to 60 and 525, fitted
  on the national laboratory data by sum of cations at pH 8.2 (section
  4.5); `kb` of the M6 scenarios goes from 1e-4 to 3e-5 and `cb` stays
  0.0562. The M6 reports are made again, except
  `design/m6-science-fixes-results.md`, a record of the changes of
  2026-12-15. Section 6.3 and the studies dated before keep the numbers
  they were made with.
- 2027-01-01 — `c_cal` is the solubility at 0.4 % CO2, not 1 % (section
  4.10.3): 3 molc m-3 is the calcite equilibrium there. Only
  `"decalcification"` changes.
