# Share of the year each layer is saturated

The water table oscillates over the year around its mean depth `wt` with
half-range `wt_amp` (a sinusoid), so a layer at depth `z` is below it
for a share `1/2 + asin((z - wt) / wt_amp) / pi` of the year (0 above
`wt - wt_amp`, 1 below `wt + wt_amp`). A perched water table stands on a
slowly permeable layer at depth `wt_base`: below it the soil is not
saturated (for groundwater, `wt_base` is infinite). See
`design/design.md`, section 4.10.2.

## Usage

``` r
pg_saturation(forcing, grid)
```

## Arguments

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list with `wt` (and optionally `wt_amp`, `wt_base`).

- grid:

  A
  [`pg_grid()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md).

## Value

A `[B, N]` tensor of shares between 0 and 1.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_saturation.html>

## Examples

``` r
f <- pg_forcing(wt = 0.8, wt_amp = 0.4)
round(as.numeric(pg_saturation(f, pg_grid(2, 0.2))), 2)
#>  [1] 0.00 0.00 0.23 0.42 0.58 0.77 1.00 1.00 1.00 1.00
```
