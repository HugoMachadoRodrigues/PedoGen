# Cation exchange capacity of simulated layers

`CEC = 0.01 (a_clay Cl + a_om C)`, with clay `Cl` and organic carbon `C`
(fast plus slow pool) in kg m-3, and the exchange capacity per kg of
clay (`a_clay`) and of organic carbon (`a_om`) in cmolc kg-1. With
kaolinisation, the kaolinite part of the clay (`Kc`) counts at `a_kaol`,
and with gibbsite (`Gb`) at `a_gib`:
`CEC = 0.01 (a_clay (Cl - Kc - Gb) + a_kaol Kc + a_gib Gb + a_om C)`.
See `design/design.md`, sections 4.4.3, 4.4.4 and 4.5.

## Usage

``` r
pg_cec(state, params = NULL)
```

## Arguments

- state:

  A state list (`Cf`, `Cs`, `Cl`, `[B, N]` tensors) or a `pg_sim` object
  (its final state).

- params:

  A
  [`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
  list; taken from the simulation when `state` is a `pg_sim`.

## Value

A `[B, N]` tensor, molc m-3.

## Examples

``` r
g <- pg_grid(1, 0.1)
sim <- pg_simulate(pg_params(), g, years = 5000, dt = 50,
                   processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"))
pg_cec(sim)[1, 1:4]
#> torch_tensor
#>  167.2693
#>  137.3806
#>   99.6905
#>   72.2240
#> [ CPUDoubleType{4} ]
```
