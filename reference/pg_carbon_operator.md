# Decay and bioturbation of the carbon pools, solved together

The carbon pools turn over in years to thousands of years, a step of a
long run lasts hundreds to thousands. Decaying a pool over the step
first and mixing the result over the whole step afterwards spreads fresh
carbon much deeper than its short life allows. This operator solves both
at once in
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md):
the mixing flux between layers is taken at the end of the step (backward
Euler, as in
[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md))
and, given that flux, each layer decays exactly. The step is stable and
positive for any `dt`, conserves carbon in every layer, is the exact
decay without mixing (`D0 = 0`) and has the exact steady state of decay
and mixing for any `dt`. See `design/design.md`, section 4.4.1.

## Usage

``` r
pg_carbon_operator(p, grid, dt, depth = NULL, pools = c("Cf", "Cs"))
```

## Arguments

- p:

  A `pg_params` list (`D0`, `zb` and the decay rates).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- dt:

  Time step (yr), a number or a `[B, 1]` tensor.

- depth:

  Optional `[B, N]` multiplier of the decay rates by layer, as in
  [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md).

- pools:

  Pools to prepare, named as their states: `"Cf"`, `"Cs"`, `"Cd"`,
  `"Ci"` and their radiocarbon `"Rf"`, `"Rs"`, `"Rd"`, `"Ri"`. Others
  are solved in each step.

## Value

A list for the argument `operator` of
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md),
used with the same `p` and `dt`.

## Details

The system of each pool is inverted once when its rate does not change
during the run; the pools whose rate follows the clay (the slow pool
with `b_clay`, the carbon held by the clay) are solved in each step.

## Examples

``` r
g <- pg_grid(1, 0.1)
p <- pg_params()
input <- pg_carbon_input_profile(p$lambda, g)
s <- pg_initial_state(g)
op <- pg_carbon_operator(p, g, dt = 250)
#> Error in pg_carbon_operator(p, g, dt = 250): could not find function "pg_carbon_operator"
step <- pg_carbon_step(s$Cf, s$Cs, p, input, dt = 250, operator = op)
#> Error in pg_carbon_step(s$Cf, s$Cs, p, input, dt = 250, operator = op): unused argument (operator = op)
as.numeric(step$Cs)
#> Error in step$Cs: object of type 'closure' is not subsettable
```
