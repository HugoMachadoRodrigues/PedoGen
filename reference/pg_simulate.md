# Simulate soil profile formation

Runs the column model forward in time for a batch of profiles. Each step
applies, in order: carbon input and decay with the bioturbation of the
carbon pools (solved together,
[`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)),
weathering (exact), clay iron oxides from weathering, kaolinisation of
2:1 clay and desilication of kaolinite to gibbsite (exact, when
requested), clay illuviation (exact filtering operator, carrying
kaolinite, gibbsite, iron oxides and the exchangeable bases held on the
clay), base biocycling and base-cation leaching (implicit, when
requested) and bioturbation (implicit mixing of every other state
variable). Every operation is a torch operation, so gradients of any
function of the output with respect to the parameters are available with
`$backward()`.

## Usage

``` r
pg_simulate(
  params,
  grid,
  years,
  dt = 10,
  steps = NULL,
  forcing = NULL,
  state = NULL,
  processes = c("carbon", "weathering", "illuviation", "bioturbation"),
  record_every = NULL,
  start = 0,
  catena = NULL
)
```

## Arguments

- params:

  A `pg_params` list (physical scale), one value per profile.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- years:

  Simulated duration (yr). With `steps = NULL`, a single number rounded
  to a whole number of steps of length `dt`. With `steps`, one age per
  profile (length 1 or `B`), possibly a tensor that requires gradient:
  the age is then a differentiable input.

- dt:

  Time step (yr), used when `steps` is `NULL`.

- steps:

  Number of steps. When given, each profile is integrated in exactly
  `steps` steps of length `years / steps` (time rescaling, see
  `design/design.md`, section 6.1).

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list. Defaults to 15 degC and 0.3 m yr-1 of percolation for every
  profile.

- state:

  Optional initial state, a list of `[B, N]` tensors (`Cf`, `Cs`, `Cp`
  for the aggregate-occluded part of `Cs` (default `f_ag Cs`), `Cd` for
  the deep pool (default none), `Ci` for the carbon inherited from the
  parent material (default `c_inh` in every layer when it is above 0),
  `Cm` for the carbon held by the clay (default none), `Rf`, `Rs`, `Rd`,
  `Ri`, `Rm` for their radiocarbon (default: modern, and `f14_inh Ci`
  for the inherited carbon), `P`, `Cl`, `Ps` for the slow primary
  minerals (default: `p_slow` in every layer), `Bx` for leaching and
  biocycling, `Kc` for kaolinisation, `Gb` for gibbsite, `Fo` for iron
  oxides, `Fp` for the iron of resistant primary minerals such as
  magnetite and `Fg` for the iron of fast-weathering ones such as
  volcanic glass, `Cc` for calcite (with any sodium salts, molc m-3),
  `Fi` for the fine clay (part of `Cl`; default: the share `fi_par` of
  the initial clay), `Na` for exchangeable sodium (part of `Bx`) and
  `Ns` for sodium salts (part of `Cc`)). Missing variables are taken
  from
  [`pg_initial_state()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)
  (fresh parent material without carbon); a missing `Bx` is the CEC of
  the initial state (full base saturation).

- processes:

  Processes to run: any of `"carbon"`, `"weathering"`, `"iron_oxides"`,
  `"kaolinisation"`, `"gibbsite"`, `"illuviation"`, `"biocycling"`,
  `"leaching"`, `"carbonates"`, `"sodium"`, `"bioturbation"`,
  `"tillage"` (mixing of the layer above `z_till` every step, after
  bioturbation; not run by default). Iron oxides, kaolinisation and
  gibbsite (`design/design.md`, sections 4.4.3-4.4.5), leaching of base
  cations and their biocycling by plants (sections 4.5 and 4.6), calcite
  (4.8, needs `leaching` and precipitation in the forcing) and sodium
  (4.9, needs `leaching`) are not run by default. Missing `Kc`, `Gb`,
  `Fo`, `Fp`, `Fg`, `Cc`, `Na` and `Ns` start at 0. The v2 processes
  (section 4.10) are also opt-in: `"colour"` (Munsell value and chroma
  reported by
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  and passed to soilKey;
  [`pg_munsell()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md)),
  `"redox"` (reduction of iron oxides under a water table and their
  redeposition as redox concentrations, state `Fm`; needs `iron_oxides`
  and a water table in the forcing), `"decalcification"` (calcite
  solubility from the soil CO2; needs `carbonates`) and `"catena"`
  (profiles chained down a hillslope exchange water, bases and soil;
  needs `catena`) and `"capillary"` (salts brought up from a shallow
  water table,
  [`pg_capillary_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_capillary_input.md);
  needs `leaching` and a water table in the forcing) and `"radiocarbon"`
  (the 14C of the carbon pools, states `Rf`, `Rs` and `Rd`, with the
  atmosphere up to the year of sampling of the forcing;
  [`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md);
  needs `carbon`) and `"fine_clay"` (the fine clay as a part of the clay
  that moves faster than the rest, state `Fi`, section 4.4.6: the fine
  clay is mobilised at `kd` and the coarse clay at `r_kd` times it, and
  the clay formed by weathering has the share `fi_new` of fine clay) and
  `"slow_minerals"` (a second stock of primary minerals, state `Ps`,
  section 4.4.7: `p_slow` at the start, weathering at `kw_slow` instead
  of `kw`, with the clay yield and the bases and iron released per kg of
  the others; needs `weathering`).

- record_every:

  Record the state every this many years (`NULL`: only the final state).
  With `steps`, measured on the oldest profile.

- start:

  Age of the soil at the start of the run (yr, length 1 or `B`), added
  to the recorded `times`: a run that continues an earlier one (as in
  [`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md))
  reports soil ages, which the ripening of the iron oxides depends on.

- catena:

  A
  [`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)
  chaining the profiles down hillslopes, for the `"catena"` process:
  lateral flow of water and exchangeable bases, and soil creep. All
  profiles then have the same age.

## Value

A list of class `pg_sim` with the final `state`, the recorded `history`
(list of states) and `times`, and cumulative mass budgets per profile:
`input` and `respired` carbon (kg C m-2), `dissolved` mineral mass lost
by weathering and clay `leached` below the column (kg m-2); with the
deep carbon pool (`f_doc` above 0; state `Cd`), the dissolved carbon
`doc_leached` below the column (kg C m-2); with leaching or biocycling,
`bases_released` by weathering and `bases_leached` below the column,
with leaching `bases_deposited` from the atmosphere (`bdep`), with
biocycling `bases_cycled` (taken up by roots), with biocycling or a
harvest `bases_exported` (taken away with the harvest, `f_exp` or
`h_exp`), with sodium `sodium_released`, `sodium_deposited` (`ndep`,
part of `bases_deposited`) and `sodium_leached` (molc m-2), with the
capillary rise `bases_capillary` and `sodium_capillary` (part of it),
with iron oxides and illuviation `iron_leached` below the column with
the clay, with redox `iron_lost` (kg Fe m-2), with a catena
`bases_lateral` (bases leaving the foot of the hillslope with the
lateral flow, molc m-2) and, for the mineral mass (primary minerals and
clay, kg m-2), `soil_produced` (from the parent material at the base),
`soil_buried` (below the column) and `soil_exported` (from the foot of
the hillslope); with erosion `soil_eroded` (mineral mass, kg m-2) and
`carbon_eroded` (kg C m-2) removed from the surface. `params`, `forcing`
and `processes` keep the parameters, forcing (with a catena, its routed
percolation) and processes.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_simulate.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
sim <- pg_simulate(pg_params(), g, years = 500, record_every = 100)
sim
#> <pg_sim> 1 profile(s), 500 yr in 50 steps of 10 yr, 5 recorded time(s)
#> SOC stock (kg C m-2): 10.32 
```
