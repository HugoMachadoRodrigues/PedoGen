# pg_exchangeable_al(): aluminium in acid soils

**In one line.** The exchangeable aluminium of each layer: the part of
the acidity that is aluminium and not hydrogen, from the pH.

\
[`pg_exchangeable_al`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)`(``sim``)``             ``# final state of a simulation, a tensor in molc/m3`\
[`pg_exchangeable_al`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)`(``state``, ``params``)``   ``# any state with exchangeable bases, Bx`

## The equation

The sites without bases hold the exchangeable acidity. A logistic
function of the pH gives aluminium its share:

\\\[ \mathrm{Al} = \underbrace{(\mathrm{CEC} -
B_x)^{+}}\_{\text{acidity}}\\;\underbrace{\frac{1}{1 +
\exp\\!\left\[(\mathrm{pH} -
\mathrm{pH}\_\mathrm{Al})/0.25\right\]}}\_{\text{share of aluminium}},
\qquad m = \frac{\mathrm{Al}}{\mathrm{Al} + B_x}. \\\]

The aluminium saturation \\(m\\) is not returned by the function. It is
computed here from its result.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| CEC | exchange capacity | mol_(c) m⁻³ | from [`pg_cec()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md) |
| \\(B_x\\) | exchangeable bases | mol_(c) m⁻³ | state `Bx` |
| pH | pH in water | none | from [`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md) |
| \\(\mathrm{pH}\_\mathrm{Al}\\) | pH at which half of the acidity is aluminium | none | 5 |
| \\(m\\) | aluminium saturation | none | computed here |

Symbols. {.table .table .pedo}

## What it looks like

![Aluminium takes over the exchange complex as the bases
leave.](pg_exchangeable_al_files/figure-html/figure-1.png)

Aluminium takes over the exchange complex as the bases leave.

## In numbers

| Base saturation (%) | pH | Al in the acidity (%) | Al (cmol_(c) kg⁻¹) | \\(m\\) (%) |
|---:|---:|---:|---:|---:|
| 2 | 4.70 | 76.5 | 7.5 | 97.4 |
| 5 | 4.91 | 58.8 | 5.6 | 91.8 |
| 10 | 5.07 | 42.8 | 3.8 | 79.4 |
| 20 | 5.25 | 27.0 | 2.2 | 51.9 |
| 35 | 5.42 | 15.9 | 1.0 | 22.8 |
| 50 | 5.55 | 10.0 | 0.5 | 9.1 |
| 75 | 5.79 | 4.1 | 0.1 | 1.3 |

A layer with a CEC of 10 cmol_(c) kg⁻¹. {.table .table .pedo}

With the defaults, aluminium and bases are equal (\\(m\\) = 50 %) at a
base saturation of 21 %. The width of 0.25 pH units is fixed in the
code. This is an empirical split: it does not compute the exchange
between calcium and aluminium itself, as Reuss (1983) does. The USGS
data shipped with the package hold no exchangeable aluminium, so this
split has not been compared with measurements here.

## Try it

A lower `ph_al` leaves less aluminium at the same base saturation:

\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(`[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.5``)``, clay ``=`` ``250``)``           ``# CEC of 100 molc/m3`\
`s``$``Bx`` ``<-`` `[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``s``, `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`` ``*`` ``0.15``                        ``# 15 % base saturation`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``4.5``, ``5``, ``5.5``)``, ``function``(``x``)`` ``{`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_exchangeable_al`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_exchangeable_al.md)`(``s``, `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ph_al ``=`` ``x``)``)``[``1``, ``1``]``)``   ``# molc/m3`\
`}``)`\
`#> [1]  5.386213 28.329603 66.890999`

## Checked

The equation has a gradient in closed form. With \\(\sigma\\) the share
of aluminium,

\\\[ \frac{\partial\\,\mathrm{Al}}{\partial\\,\mathrm{pH}\_\mathrm{Al}}
= \frac{(\mathrm{CEC} - B_x)\\,\sigma\\,(1 - \sigma)}{0.25}. \\\]

| Check                                            |   Result |
|:-------------------------------------------------|---------:|
| Values against the equation                      |    exact |
| Share of aluminium where the pH is pH_Al         | 0.500000 |
| Gradient for pH_Al, autograd against the formula |    exact |
| Aluminium of a saturated layer (mol_(c) m⁻³)     |        0 |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)
gives the pH behind this split.
[`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md)
uses aluminium and bases to name the soil.

## References

- Reuss JO (1983). Implications of the calcium-aluminum exchange system
  for the effect of acid precipitation on soils. *Journal of
  Environmental Quality* 12, 591–595.
  [doi](https://doi.org/10.2134%2Fjeq1983.00472425001200040032x)
