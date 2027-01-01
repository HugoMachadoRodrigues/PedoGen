# pg_ph(): soil pH from the exchange complex

**In one line.** The pH in water of each layer, from its base
saturation, and from its calcite and sodium when they are simulated.

\
[`pg_ph`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)`(``sim``)``             ``# final state of a simulation run with "leaching"`\
[`pg_ph`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)`(``state``, ``params``)``   ``# any state with exchangeable bases, Bx`

## The equations

The base saturation \\(b\\) (at most 0.995) sets the pH with a relation
of the Henderson-Hasselbalch form, kept between 3.5 and 7.5:

\\\[ \mathrm{pH}\_1 = \mathrm{pH}\_{50} + s\\,\log\_{10}\frac{b}{1 - b}.
\\\]

Calcite and exchangeable sodium then pull it towards values of their
own, one after the other:

\\\[ \mathrm{pH}\_2 = \mathrm{pH}\_1 + \left(1 -
e^{-C_c/28}\right)\left(\mathrm{pH}\_\mathrm{cal} -
\mathrm{pH}\_1\right), \qquad \mathrm{pH} = \mathrm{pH}\_2 +
\frac{E^8}{E^8 + e\_\mathrm{na}^8}\left(\mathrm{pH}\_\mathrm{na} -
\mathrm{pH}\_2\right). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(b\\) | base saturation | none | from [`pg_base_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md) |
| \\(\mathrm{pH}\_{50}\\) | pH at 50 % base saturation | none | 5.55 |
| \\(s\\) | change per unit of the log ratio | none | 0.5 |
| \\(C_c\\) | calcite; 28 is 0.1 % CaCO₃ | mol_(c) m⁻³ | state `Cc` |
| \\(\mathrm{pH}\_\mathrm{cal}\\) | pH of a calcareous layer | none | 8.05 |
| \\(E\\) | sodium share of the CEC | none | state `Na` / CEC |
| \\(e\_\mathrm{na}\\) | \\(E\\) at which sodium takes half the way | none | 0.35 |
| \\(\mathrm{pH}\_\mathrm{na}\\) | pH of a sodic layer | none | 10 |

Symbols. {.table .table .pedo}

An optional term, \\(\mathrm{pH}\_\mathrm{om}\\) times the organic share
of the CEC, is added to \\(\mathrm{pH}\_{50}\\). Its default is 0,
because measured horizons did not support it.

## What it looks like

![Measured horizons (points) and the function
(lines).](pg_ph_files/figure-html/figure-1.png)

Measured horizons (points) and the function (lines).

Above 100 % the measured sodium includes soluble salts. Only 4 of these
horizons lie above \\(e\_\mathrm{na}\\), so the upper part of the sodium
curve rests on very few data.

## In numbers

| Base saturation (%) | No calcite | 0.1 % CaCO₃ | 0.5 % CaCO₃ | 35 % sodium |
|--------------------:|-----------:|------------:|------------:|------------:|
|                   5 |       4.91 |        6.90 |        8.03 |             |
|                  10 |       5.07 |        6.95 |        8.03 |             |
|                  25 |       5.31 |        7.04 |        8.03 |             |
|                  50 |       5.55 |        7.13 |        8.03 |        7.78 |
|                  75 |       5.79 |        7.22 |        8.03 |        7.89 |
|                  90 |       6.03 |        7.31 |        8.04 |        8.01 |
|                99.5 |       6.70 |        7.55 |        8.04 |        8.35 |

pH by base saturation. {.table .table .pedo}

| Site          |   n | RMSE |  Bias |    r |
|:--------------|----:|-----:|------:|-----:|
| Colorado      |  23 | 0.42 |  0.23 | 0.56 |
| Cowlitz River |  56 | 0.40 | -0.24 | 0.30 |
| Merced        |  93 | 0.85 |  0.31 | 0.76 |
| Ventura       |  26 | 0.83 | -0.67 | 0.16 |
| All           | 198 | 0.70 |  0.02 | 0.61 |

Curve against measured pH, left panel. {.table .table .pedo}

The last column has 35 % of the CEC as sodium, possible only where the
bases reach that share. The defaults were calibrated on these same 198
horizons, so the second table is a fit, not a test. The bias (model
minus measured) changes sign between sites: where pH data exist, treat
`ph50` as a site value.

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.6``)``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"leaching"``)``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``depth_cm ``=`` ``g``$``mid`` ``*`` ``100``, bs ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_base_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)`(``sim``)``)``, ``2``)``,`\
`           ph ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_ph`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)`(``sim``)``)``, ``2``)``)``[`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``4``, ``7``, ``10``)``, ``]`\
`#>    depth_cm   bs   ph`\
`#> 1         5 0.02 4.66`\
`#> 4        35 0.06 4.96`\
`#> 7        65 0.10 5.07`\
`#> 10       95 0.13 5.14`

## Checked

The slope of the curve against the base saturation is
\\(\partial\\,\mathrm{pH}/\partial b = s / \[\ln 10\\; b\\,(1 - b)\]\\),
smallest at 50 %, where the soil is best buffered.

| Check                                  |                Result |
|:---------------------------------------|----------------------:|
| Curve against the equation             |                 exact |
| Saturated soil without calcite         | 6.699, equation 6.699 |
| Half the way to the sodic pH at e_na   |                 exact |
| Much calcite gives pH_cal              |                 exact |
| Gradient, autograd against the formula |               4.4e-16 |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_exchangeable_al()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)
uses this pH to share the acidity between aluminium and hydrogen.
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
shows the pH of whole profiles through time.

## References

- Magdoff FR, Bartlett RJ (1985). Soil pH buffering revisited. *Soil
  Science Society of America Journal* 49, 145–148.
  [doi](https://doi.org/10.2136%2Fsssaj1985.03615995004900010029x)
- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
