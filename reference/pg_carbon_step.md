# One time step of the two-pool carbon model

Integrates, layer by layer, `dCf/dt = I(z) - kf Cf` exactly, and
`dCs/dt = S - ks Cs` exactly, where `S = h * (decay of Cf) / dt` is the
mean transfer rate from the fast pool during the step. The scheme is
stable for any `dt`, conserves mass by construction, and has the exact
steady state (`Cf = I / kf`, `Cs = h I / ks`).

## Usage

``` r
pg_carbon_step(
  Cf,
  Cs,
  p,
  input,
  dt,
  Cp = NULL,
  depth = NULL,
  clay = NULL,
  Cd = NULL,
  doc = NULL,
  Ci = NULL,
  Cm = NULL,
  R = NULL,
  f_atm = 1,
  operator = NULL
)
```

## Arguments

- Cf, Cs:

  States, `[B, N]` (kg C m-3).

- p:

  A `pg_params` list.

- input:

  `[B, N]` input profile from
  [`pg_carbon_input_profile()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md).

- dt:

  Time step (yr).

- Cp:

  Optional state: aggregate-occluded carbon, a part of `Cs`, `[B, N]`
  (kg C m-3).

- depth:

  Optional `[B, N]` multiplier of both decay rates by layer (decay
  slowing with depth, see the parameter `kz`).

- clay:

  Optional `[B, N]` clay (kg m-3): with the parameter `b_clay`, the slow
  decay rate is `ks (clay / 200)^-b_clay` in each layer (mineral
  protection).

- Cd:

  Optional state: the deep pool of sorbed dissolved carbon, `[B, N]` (kg
  C m-3).

- doc:

  With `Cd`: the `[B, N + 1, N]` operator of
  [`pg_doc_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md).

- Ci:

  Optional state: the carbon inherited from the parent material,
  `[B, N]` (kg C m-3).

- Cm:

  Optional state: the carbon held by the clay, `[B, N]` (kg C m-3);
  needs `clay`.

- R:

  Optional radiocarbon of the pools: a list of `Rf`, `Rs` (and `Rd` with
  `Cd`, `Ri` with `Ci`, `Rm` with `Cm`), each pool times its fraction
  modern, `[B, N]` (kg C m-3). They take the same inputs, rates and
  transfers as the carbon and decay radioactively too (mean life 8267
  yr); see
  [`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md).

- f_atm:

  With `R`: fraction modern of the carbon input (the atmosphere), a
  number or a `[B, 1]` tensor.

- operator:

  Optional
  [`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md):
  bioturbation of the pools during the step, solved together with their
  decay.

## Value

A list with the new `Cf`, `Cs` (and `Cp`, `Cd`, `Ci`, `Cm` when given)
and `respired`, the carbon lost as CO2 during the step, `[B, N]` (kg C
m-3); with `Cd`, `doc_out`, the dissolved carbon leached below the
column during the step, length `B` (kg C m-2); with `R`, the new `R`.

## Details

With `Cp`, the part of the slow pool occluded in aggregates is followed
too: it receives the share `f_ag` of the transfer and decays at `ks`
like the rest of the slow pool (`dCp/dt = f_ag S - ks Cp`), so the slow
pool as a whole is unchanged. See
[`pg_aggregate_release()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md)
for what the plough does to it.

With `Cd` and `doc` (the parameter `f_doc` above 0), a third pool: the
share `f_doc` of the decay of the fast pool leaves as dissolved organic
carbon (instead of CO2), moves down with the water and is sorbed below
(`doc`, from
[`pg_doc_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md));
sorbed, it decays at `k_doc` (`dCd/dt = D - k_doc Cd`, exactly),
thousands of years. Its steady profile is deeper than the input, so the
soil carbon becomes the sum of a shallow and a deep profile. What passes
the base of the column is returned as `doc_out`.

With `Ci` (the parameter `c_inh` above 0), the carbon inherited from the
parent material: present from the start, it receives nothing and decays
at `k_inh`, exactly (`dCi/dt = -k_inh Ci`).

With `Cm` (the parameter `f_min` above 0), the carbon held by the clay:
the share `f_min` of what the slow and deep pools decompose (microbial
products, instead of CO2) is sorbed on the clay, whose capacity is
`Q = q_min clay`, and displaces what the clay holds in proportion to how
full it is (Langmuir exchange); held, it decays at `k_min`
(`dCm/dt = M - (k_min + M / Q) Cm`, with `M` the supply, exactly). It
fills over tens of thousands of years and, where little is supplied (the
subsoil), turns over at about `k_min`: the old carbon of old soils. With
`x_min` above 0, that share of the supply meeting occupied sites is
turned away instead of displacing what is held (sorption hysteresis):
the carbon is the same, but what is held leaves faster than by its decay
only at `(1 - x_min) M / Q`, and its radiocarbon is older. With `n_min`
above 0 the capacity follows the carbon input,
`Q = q_min clay (I_tot / I_ref)^n_min`: with 1, a soil with twice the
input holds twice the carbon on the same clay, as in a linear partition
between the clay and the dissolved carbon, where a clay of one capacity,
once full, holds no more.

With `operator`, bioturbation mixes the pools while they decay: each
layer also exchanges carbon with its neighbours, and the two are solved
together
([`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_carbon_step.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
p <- pg_params()
input <- pg_carbon_input_profile(p$lambda, g)
s <- pg_initial_state(g)
step <- pg_carbon_step(s$Cf, s$Cs, p, input, dt = 10)
step$Cf[1, 1:3]
#> torch_tensor
#>  2.9035
#>  1.4907
#>  0.7654
#> [ CPUDoubleType{3} ]
```
