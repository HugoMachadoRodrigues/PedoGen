# pg_stock(): the organic carbon of a whole soil

**In one line.** Adds up the organic carbon of all pools and all layers,
per square metre.

\
[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``sim``)``          ``# kg C per m2, one value per soil`\
[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``state``, ``grid``)``  ``# the same, from a state`

## The equation

\\\[ S_b = \Delta z \sum\_{i=1}^{N} \Big( C^{\mathrm f}\_{bi} +
C^{\mathrm s}\_{bi} + \underbrace{C^{\mathrm d}\_{bi} + C^{\mathrm
i}\_{bi} + C^{\mathrm m}\_{bi}}\_{\text{optional pools}} \Big). \\\]

With the two default pools, whose decay rates are the same at every
depth, the stock has a closed form. Mixing moves carbon between layers
but does not create or remove it, so the sum over the column obeys two
ordinary equations, whatever the mixing and the depth of the input:

\\\[ S(t) = \frac{I}{k_f}\left(1 - e^{-k_f t}\right) + h I
\left\[\frac{1 - e^{-k_s t}}{k_s} - \frac{e^{-k_s t} - e^{-k_f t}}{k_f -
k_s}\right\], \qquad S(\infty) = I\left(\frac{1}{k_f} +
\frac{h}{k_s}\right). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(C^\mathrm{f}\\), \\(C^\mathrm{s}\\) | fast and slow pools, `Cf` and `Cs` | kg m⁻³ | state |
| \\(C^\mathrm{d}\\), \\(C^\mathrm{i}\\), \\(C^\mathrm{m}\\) | deep, inherited and clay-held pools | kg m⁻³ | absent |
| \\(I\\) | carbon input, `I_tot` | kg m⁻² yr⁻¹ | 0.3 |
| \\(k_f\\), \\(k_s\\) | decay rates of the two pools | yr⁻¹ | 0.5 and 0.004 |
| \\(h\\) | share of the decayed fast carbon that becomes slow | none | 0.15 |
| \\(\Delta z\\) | thickness of a layer | m | from `grid` |

Symbols. {.table .table .pedo}

## What it looks like

![Left: the model (points) and the closed form (lines). Right: carbon by
depth.](pg_stock_files/figure-html/figure-1.png)

Left: the model (points) and the closed form (lines). Right: carbon by
depth.

## In numbers

| Input (kg m⁻² yr⁻¹) | Slow turnover, \\(1/k_s\\) (yr) | Stock (kg m⁻²) | Stock (Mg ha⁻¹) | In the top 30 cm (%) |
|---:|---:|---:|---:|---:|
| 0.1 | 250 | 3.95 | 40 | 84 |
| 0.3 | 250 | 11.85 | 118 | 84 |
| 0.6 | 250 | 23.70 | 237 | 84 |
| 0.1 | 500 | 7.70 | 77 | 81 |
| 0.3 | 500 | 23.10 | 231 | 81 |
| 0.6 | 500 | 46.20 | 462 | 81 |

Stock after 10 kyr, in two units. {.table .table .pedo}

[`pg_stock()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)
covers the whole column. A stock to 30 cm is a sum over the first
layers, as in the example below.

## Checked

| Check | Result |
|:---|---:|
| Stock through time against \\(S(t)\\), steps of 2 yr | 9.4e-06 |
| Stock at 10 kyr against \\(S(\infty)\\) | 2.2e-16 |
| Three mixing rates, one stock | 1.1e-16 |
| Carbon in = stock + carbon respired | 2.2e-16 |
| Elasticities to \\(I, k_f, k_s, h\\), backpropagation against the formula | 9.5e-15 |

Numerical checks. {.table .table .pedo}

## An example

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``I_tot ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.2``, ``0.4``)``, B ``=`` ``2``)``, ``g``, years ``=`` ``5000``, steps ``=`` ``50``)`\
[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``sim``)``)``                              ``# the whole metre`\
`#> [1]  7.9 15.8`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`top`` ``<-`` ``h``$``bottom`` ``<=`` ``30`\
[`tapply`](https://rdrr.io/r/base/tapply.html)`(``(``h``$``soc`` ``*`` ``(``h``$``bottom`` ``-`` ``h``$``top``)`` ``/`` ``100``)``[``top``]``, ``h``$``id``[``top``]``, ``sum``)``   ``# the top 30 cm`\
`#>      p001      p002 `\
`#>  6.613737 13.227475`

## Where next

[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
gives the carbon by layer;
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
is the step behind it;
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md)
follows the pools and
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
changes them.

## References

The two pools have the structure of the ICBM model.

- Andrén O, Kätterer T (1997). ICBM: the introductory carbon balance
  model for exploration of soil carbon balances. *Ecological
  Applications* 7, 1226–1236.
  [doi](https://doi.org/10.1890%2F1051-0761%281997%29007%5B1226%3AITICBM%5D2.0.CO%3B2)
