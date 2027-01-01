# Salts brought up from a shallow water table

Groundwater rises by capillarity from the water table and is taken up by
roots or evaporates; its salts stay where the water leaves. The upward
flux falls steeply with the depth of the water table `wt` (Gardner
1958): `q = q_cap exp(-wt / z_cap)` (m yr-1). A seasonal water table
([`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md),
`wt_months`) gives the mean of the flux over the periods of the year,
each with its depth: a water table near the surface for a few months
brings up more salt than one at its mean depth all year. The water
carries `c_gw` molc m-3 of cations, a share `f_gw` of them sodium; they
are left in the layers above the water table in proportion to the root
water uptake, `exp(-z / zr)`. Percolation then carries them down again
with the other bases
([`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md),
process `"capillary"`), so salts build up where the water table is
shallow and the rain too little to wash them out: the saline and sodic
soils of valley floors and basins. See `design/design.md`, section 4.9.

## Usage

``` r
pg_capillary_input(p, forcing, grid, dt)
```

## Arguments

- p:

  A `pg_params` list.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list with a water table (`wt`).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- dt:

  Time step (yr): a number or a `[B, 1]` tensor.

## Value

A list of `[B, N]` tensors, molc m-3 added in one step: `total` (all
cations, sodium included) and `sodium`.

## Details

The rise is the same for all textures. With water tables and salts read
from maps and wells the simulated sodium does not tell which soils of a
region are sodic: see
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_capillary_input.html>

## Examples

``` r
g <- pg_grid(2, 0.25)
# water table at 0.5, 1 and 3 m
f <- pg_forcing(wt = c(0.5, 1, 3), B = 3)
x <- pg_capillary_input(pg_params(B = 3), f, g, dt = 100)
round(as.numeric(x$total$sum(dim = 2)) * 0.25, 2) # molc m-2 per 100 yr
#> [1] 735.76 270.67   4.96
# at 0.3 m from January to April, at 3 m the rest of the year
s <- pg_forcing(wt_months = rep(c(0.3, 3), c(4, 8)))
round(as.numeric(pg_capillary_input(pg_params(), s, g, dt = 100)$total$sum()) * 0.25, 2)
#> [1] 369.18
```
