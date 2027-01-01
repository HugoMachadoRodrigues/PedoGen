# Water routed down a catena

Of the water that enters a profile, the local percolation (`perc` of the
forcing, per m2) and what comes from upslope, a share `f_b` flows on
laterally to the profile below, the rest percolates down: per unit width
of contour, `W_b = q_b L_b + sum_d Q_d` (`d` draining to `b`),
`Q_b = f_b W_b` and the vertical percolation is `(1 - f_b) W_b / L_b`.
The lateral share grows with the gradient (Darcy flow along the slope),
`f_b = f_lat S_b / (S_b + 0.1)`: half of `f_lat` on a 10 % slope, little
on flat summits and toeslopes, where the water from upslope percolates.
Profiles at the foot of the slope then get more water than the rain
gives them.

## Usage

``` r
pg_catena_water(catena, p, forcing)
```

## Arguments

- catena:

  A
  [`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md).

- p:

  A `pg_params` list (`f_lat`).

- forcing:

  A
  [`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
  list: local percolation.

## Value

A list of two tensors of length `B`: `perc` (vertical percolation, m
yr-1) and `lateral` (lateral flow leaving each profile, m2 yr-1 per m of
contour).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_catena_water.html>

## Examples

``` r
ct <- pg_catena(length = 20, slope = c(0.02, 0.15, 0.25, 0.1, 0.02))
w <- pg_catena_water(ct, pg_params(B = 5), pg_forcing(perc = 0.25, B = 5))
round(as.numeric(w$perc), 3)    # vertical percolation, m yr-1
#> [1] 0.238 0.215 0.234 0.267 0.282
round(as.numeric(w$lateral), 3) # lateral flow leaving each profile
#> [1] 0.250 0.945 1.274 0.941 0.297
```
