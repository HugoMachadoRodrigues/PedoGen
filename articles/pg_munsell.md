# pg_munsell(): soil colour from carbon and iron

**In one line.** The Munsell value and chroma of each moist layer, from
its organic carbon and its iron oxides.

\
[`pg_munsell`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md)`(``sim``)``                                ``# final state of a simulation`\
[`pg_munsell`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md)`(``state``, ``params``, hematite ``=`` ``0.2``)``      ``# any state, with the share of hematite`\
`# a list of two [profiles, layers] tensors, value and chroma`

## The equations

Organic matter darkens the soil and hides the colour of the oxides. The
oxides darken it a little and give it chroma. With \\(O\\) the organic
carbon and \\(F\\) the iron oxides of the matrix, both in % of the fine
earth,

\\\[ V = v_d + (v_l - v_d)\\,e^{-O/o_v}\\,e^{-F/f_v}, \\\]

\\\[ \mathrm{Ch} = c_d + \left\[c_g + c_f\left(1 - e^{-F/f_c}\right)(1 +
a\\,r) - c_d\right\]e^{-O/o_c}, \qquad r = \min\\!\left(1,\\
\max\\!\left(0,\\ \frac{\ln(R/0.3)}{\ln(5/0.3)}\right)\right), \\\]

where \\(R = F\\,\[h + (1 - h)\\,w_g\]\\) is the redness of the oxides
and \\(h\\) their share of hematite.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(v_d\\), \\(v_l\\) | value of a humic and of a bare matrix | none | 2.36, 4.42 |
| \\(o_v\\), \\(f_v\\) | carbon and Fe₂O₃ that darken by a factor e | % | 1.78, 7.95 |
| \\(c_g\\), \\(c_d\\) | chroma without iron, and of a humic matrix | none | 1, 2.21 |
| \\(c_f\\), \\(a\\) | chroma of the oxides, and extra for red ones | none | 2.98, 1.01 |
| \\(f_c\\), \\(o_c\\) | Fe₂O₃ that colours, carbon that hides | % | 0.332, 1.04 |
| \\(w_g\\) | reddening by goethite, relative to hematite | none | 0.08 |

Symbols. {.table .table .pedo}

## What it looks like

![Both panels are painted with the Munsell colours
themselves.](pg_munsell_files/figure-html/figure-1.png)

Both panels are painted with the Munsell colours themselves.

The line uses the median iron content, 2.3 % Fe₂O₃. The points are moved
up or down a little so that they do not hide each other, and 6 horizons
with more than 6 % carbon are out of the frame.

## In numbers

| Site          |   n | Value: RMSE |  Bias |    r | Chroma: RMSE |  Bias |     r |
|:--------------|----:|------------:|------:|-----:|-------------:|------:|------:|
| Colorado      |  24 |        0.47 |  0.13 | 0.82 |         1.17 | -0.15 | -0.02 |
| Cowlitz River |  21 |        0.62 | -0.32 | 0.66 |         1.27 | -0.36 |  0.55 |
| Honcut        | 145 |        0.53 | -0.04 | 0.58 |         0.71 | -0.01 |  0.82 |
| Merced        |  82 |        0.69 |  0.13 | 0.49 |         0.94 | -0.15 |  0.70 |
| Ventura       |  34 |        0.70 | -0.04 | 0.69 |         1.19 |  0.76 |  0.78 |
| All           | 306 |        0.60 |  0.00 | 0.60 |         0.92 |  0.00 |  0.76 |

Function against field colours. {.table .table .pedo}

The coefficients were fitted on these same horizons, so this is a fit
and not a test. The standard deviations of the field data are 0.75 for
value and 1.41 for chroma: the function explains the chroma better than
the value. Calcareous horizons are left out, because calcite lightens a
soil and the function does not know it.

## Try it

Hematite adds chroma to the same amount of iron. Torrent et al. (1983)
measured how strongly it colours soils.

\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(`[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.5``)``)`\
`s``$``Cs`` ``<-`` ``s``$``Cl`` ``*`` ``0.07``                  ``# 7 kg/m3 of carbon, 0.5 %`\
`s``$``Fo`` ``<-`` ``s``$``Cl`` ``*`` ``0.28``                  ``# 28 kg/m3 of iron, 2 % Fe`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``goethite ``=`` ``0``, half ``=`` ``0.5``, hematite ``=`` ``1``)``, ``function``(``share``)`` ``{`\
`  ``m`` ``<-`` `[`pg_munsell`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md)`(``s``, `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, hematite ``=`` ``share``)`\
`  `[`round`](https://rdrr.io/r/base/Round.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``value ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``m``$``value``[``1``, ``1``]``)``, chroma ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``m``$``chroma``[``1``, ``1``]``)``)``, ``2``)`\
`}``)`\
`#>        goethite half hematite`\
`#> value      3.45 3.45     3.45`\
`#> chroma     3.30 4.39     4.80`

## Checked

| Check | Result |
|:---|---:|
| Value against the equation | 2.2e-16 |
| Chroma against the equation | 2.2e-16 |
| No carbon, no iron: value and chroma | 4.42 and 1.00 |
| Carbon without limit: value and chroma | 2.36 and 2.21 |
| Gradient of the value for oc_v, autograd against the formula | 2.2e-16 |

Numerical checks. {.table .table .pedo}

## Where next

In a simulation the share of hematite comes from the climate and the age
of the soil.
[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
returns the colours by horizon.
[`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)
follows hue, value and chroma through time.

## References

- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
- Torrent J, Schwertmann U, Fechter H, Alférez F (1983). Quantitative
  relationships between soil color and hematite content. *Soil Science*
  136, 354–358.
  [doi](https://doi.org/10.1097%2F00010694-198312000-00004)
