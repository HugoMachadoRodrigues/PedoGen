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
  doc = NULL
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

## Value

A list with the new `Cf`, `Cs` (and `Cp`, `Cd` when given) and
`respired`, the carbon lost as CO2 during the step, `[B, N]` (kg C m-3);
with `Cd`, `doc_out`, the dissolved carbon leached below the column
during the step, length `B` (kg C m-2).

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

## Examples

``` r
g <- pg_grid(1, 0.1)
p <- pg_params()
input <- p$I_tot$unsqueeze(2) * pg_carbon_input_profile(p$lambda, g)
s <- pg_initial_state(g)
step <- pg_carbon_step(s$Cf, s$Cs, p, input, dt = 10)
step$Cf[1, 1:3]
#> torch_tensor
#>  0.8711
#>  0.4472
#>  0.2296
#> [ CPUDoubleType{3} ]
```
