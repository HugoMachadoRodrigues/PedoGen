# pg_saturation(): how long each layer is under water

**In one line.** The share of the year that each layer spends below a
water table that rises and falls with the seasons.

\
[`pg_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)`(`[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``wt ``=`` ``0.8``, wt_amp ``=`` ``0.4``)``, ``grid``)`\
`# a [profiles, layers] tensor, from 0 (never wet) to 1 (always wet)`

## The equation

The water table is a sinusoid of the time of the year \\(\tau\\),
\\(w(\tau) = \bar w + a \sin(2\pi\tau)\\). A layer at depth \\(z\\) is
wet while \\(w(\tau) \< z\\). The share of the year when that holds is
the distribution function of a sinusoid, the arcsine law:

\\\[ s(z) = \Pr\\{w(\tau) \< z\\} = \frac12 + \frac1\pi
\arcsin\\!\left\[\min\\!\left(1, \max\\!\left(-1, \frac{z - \bar
w}{a}\right)\right)\right\]. \\\]

Water perched on a slowly permeable layer at depth \\(z_b\\) does not
wet the soil below it. The function then multiplies \\(s\\) by the share
of each layer that lies above \\(z_b\\):

\\\[ s_i \leftarrow s_i\\,\min\\!\left(1, \max\\!\left(0, \frac{z_b -
z^{\mathrm{top}}\_i}{\Delta z}\right)\right). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\bar w\\) | mean depth of the water table, `wt` | m | to give |
| \\(a\\) | half of the yearly swing, `wt_amp` | m | 0 |
| \\(z_b\\) | depth of the layer that holds a perched water table, `wt_base` | m | none (groundwater) |
| \\(z\\) | middle of the layer | m | from `grid` |

Symbols. {.table .table .pedo}

The swing is at least 1 mm in the code, so a fixed water table gives a
step and not a division by zero.

## What it looks like

![The time under water is the share of the year that the curve spends
above a depth.](pg_saturation_files/figure-html/figure-1.png)

The time under water is the share of the year that the curve spends
above a depth.

## In numbers

| Depth (cm) | Mean at 30 cm | Mean at 60 cm | Mean at 100 cm | Mean at 150 cm |
|-----------:|--------------:|--------------:|---------------:|---------------:|
|         25 |           5.5 |           1.9 |            0.0 |            0.0 |
|         50 |           8.0 |           5.0 |            0.0 |            0.0 |
|         75 |          12.0 |           7.5 |            3.4 |            0.0 |
|        100 |          12.0 |          11.6 |            6.0 |            0.0 |
|        150 |          12.0 |          12.0 |           12.0 |            6.0 |

Months under water, swing of 40 cm. {.table .table .pedo}

## Try it

A month-by-month record sets the mean and the swing from its shallowest
and deepest values:

\
`f`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``wt_months ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.2``, ``0.2``, ``0.3``, ``0.6``, ``1.2``, ``2``, ``2``, ``2``, ``2``, ``1.5``, ``0.6``, ``0.3``)``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``mean ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``f``$``wt``)``, swing ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``f``$``wt_amp``)``)`\
`#>  mean swing `\
`#>   1.1   0.9`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)`(``f``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.25``)``)``)``, ``2``)`\
`#> [1] 0.00 0.20 0.32 0.42 0.51 0.60 0.70 0.83`

The function keeps only those two numbers of the record. The true share
of the months can differ from the one of the sinusoid.

## Checked

Summed over a column of depth \\(H\\) that holds the whole swing, the
wet thickness is the mean one, whatever the swing: \\(\int_0^H s\\,dz =
H - \bar w\\).

| Check | Result |
|:---|---:|
| Largest difference from a simulated year of 200 000 instants | 5.0e-06 |
| Wet thickness (cm), three swings | 70.00, 70.00, 70.00 |
| The same, from the equation (cm) | 70 |
| Wettest layer below a perched water table | 0 |
| Gradient for the mean depth, autograd against the formula | 1.1e-16 |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_redox_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_redox_operator.md)
uses this share to reduce and move iron.
[`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)
shows the grey and mottled soils that follow, and
[`pg_drainage_water_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_drainage_water_table.md)
gives a depth from a drainage class.

## References

How long a layer is wet decides which iron features it shows (Vepraskas
and Lindbo 2012).

- Vepraskas MJ, Lindbo DL (2012). Redoximorphic features as related to
  soil hydrology and hydric soils. In *Hydropedology*, 143–172.
  [doi](https://doi.org/10.1016%2FB978-0-12-386941-8.00005-8)
