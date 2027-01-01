# Clay illuviation operators

Builds the two pieces of the illuviation step that do not change in
time: the fraction of clay mobilised in each layer during one step, and
the lower-triangular filtering operator `T` that routes mobilised clay
down the column (`F = T M`, see `design/design.md`, section 4.4).

## Usage

``` r
pg_illuviation_operator(p, forcing, grid, dt)
```

## Arguments

- p:

  A `pg_params` list.

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list.

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

- dt:

  Time step (yr).

## Value

A list with `mobile` (`[B, N]`, fraction of clay mobilised per step) and
`route` (`[B, N, N]`, flux leaving each layer per unit of clay mobilised
in each layer above or at it).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_illuviation_operator.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
op <- pg_illuviation_operator(pg_params(), pg_forcing(), g, dt = 10)
dim(op$route)
#> [1]  1 20 20
```
