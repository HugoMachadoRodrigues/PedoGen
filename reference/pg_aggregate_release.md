# Release of aggregate-occluded carbon by the plough

Ploughing breaks the aggregates of the ploughed layer and exposes the
particulate carbon they occlude, which then decays like fresh residues.
In the layer share `s` above the plough depth `z_till`, the occluded
carbon `Cp` (a part of the slow pool `Cs`) is released to the fast pool
at the rate `k_ag`, exactly over the step:
`released = Cp (1 - exp(-k_ag s dt))`. Without tillage nothing changes.
See `design/design.md`, section 4.1.

## Usage

``` r
pg_aggregate_release(state, p, grid, dt)
```

## Arguments

- state:

  A state list with `Cf`, `Cs` and `Cp`, `[B, N]` tensors.

- p:

  A `pg_params` list (`z_till`, `k_ag`).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- dt:

  Time step (yr).

## Value

The state with `Cf`, `Cs` and `Cp` updated.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_aggregate_release.html>

## Examples

``` r
g <- pg_grid(0.6, 0.05)
p <- pg_params(z_till = 0.25)
s <- pg_initial_state(g)
s$Cs <- s$Cs + 10
s$Cp <- s$Cs * 0.4
out <- pg_aggregate_release(s, p, g, dt = 1)
as.numeric(out$Cp[1, ])
#>  [1] 3.547682 3.547682 3.547682 3.547682 3.547682 4.000000 4.000000 4.000000
#>  [9] 4.000000 4.000000 4.000000 4.000000
```
