# Redox operators: reduction and redistribution of iron oxides

In the saturated part of the year, microbes that respire the fresh
organic matter reduce iron oxides: a layer loses its oxides at the rate
`k_red A(T) s g` (written `r` below), with `s` the saturated share of
the year
([`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)),
`A(T)` the Arrhenius factor of weathering and `g = I / (I + oc_red)` the
supply of fresh carbon (`I`, the carbon input of the layer, kg C m-3
yr-1). Ferrous iron is mobile: it moves down with the percolating water
(velocity `q / r_fe`), spreads by dispersion (`d_fe`), is oxidised where
the soil is aerated (rate `k_ox (1 - s)`), where it precipitates as
redox concentrations (mottles), and leaves the column with flowing
groundwater (rate `k_lat s`) or through the base. Within a step this
transport is at steady state (Fe(II) lives for days to months): a source
`M` gives `K c = M`, with `K` the transport and reaction operator, and
redeposits `diag(k_ox (1 - s)) K^-1 M`. The oxides then follow the
linear system `dFo/dt = Q Fo`,
`Q = (diag(k_ox (1 - s)) K^-1 - I) diag(r)`, integrated exactly over a
step (`exp(Q dt)`, built once per simulation): the result does not
depend on the step length, and `Q` is a Metzler matrix, so the oxides
stay non-negative. Oxides of the matrix are reduced at the rate `r`
alone (`exp(-r dt)`); what is redeposited goes to the redox
concentrations (`Fm`).

## Usage

``` r
pg_redox_operator(p, forcing, grid, dt)
```

## Arguments

- p:

  A `pg_params` list.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list with a water table.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- dt:

  Time step (yr): a number or a `[B, 1]` tensor.

## Value

A list with `E` (`[B, N, N]`, the oxides after a step per unit of oxides
at its start), `keep` (`[B, N]`, `exp(-r dt)`, the share of the matrix
oxides left unreduced), `rate` (`r`, yr-1) and `saturation`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_redox_operator.html>

## Examples

``` r
g <- pg_grid(1, 0.1)
op <- pg_redox_operator(pg_params(), pg_forcing(wt = 0.5, wt_amp = 0.3), g, dt = 50)
round(as.numeric(op$keep[1, ]), 3) # matrix oxides left unreduced after 50 yr
#>  [1] 1.000 1.000 0.986 0.976 0.969 0.965 0.963 0.964 0.968 0.980
```
