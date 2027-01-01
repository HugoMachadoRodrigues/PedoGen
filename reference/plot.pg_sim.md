# Plot simulated depth profiles

Draws one panel per variable with depth increasing downwards and one
line per simulated profile (layers drawn as steps), from the horizon
table of
[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md).
Colours follow the Okabe-Ito palette, which stays distinguishable for
colour-blind readers.

## Usage

``` r
# S3 method for class 'pg_sim'
plot(
  x,
  vars = c("soc_pct", "clay_pct"),
  time = nrow(x$times),
  profiles = NULL,
  labels = NULL,
  col = NULL,
  lty = 1,
  legend = TRUE,
  ...
)
```

## Arguments

- x:

  A `pg_sim` object.

- vars:

  Columns of
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
  to plot, e.g. `"soc_pct"`, `"clay_pct"`, `"bs_pct"`, `"ph_h2o"`,
  `"fe_dcb_pct"`.

- time:

  Recorded time to plot (row of `x$times`); defaults to the last one.

- profiles:

  Profiles to draw (indices); defaults to all.

- labels:

  Legend labels, one per drawn profile; defaults to the profile ages.

- col:

  Line colours, one per drawn profile.

- lty:

  Line types, one per drawn profile (recycled).

- legend:

  Draw a legend in the first panel?

- ...:

  Passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html) for
  every panel, e.g. `ylim = c(100, 0)` to show the upper metre (depth in
  cm, surface last).

## Value

`x`, invisibly.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/plot.pg_sim.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
sim <- pg_simulate(pg_params(B = 2), g, years = c(1e3, 1e4), steps = 50)
plot(sim, vars = c("soc_pct", "clay_pct"))
```
