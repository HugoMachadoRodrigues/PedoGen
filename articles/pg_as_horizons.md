# pg_as_horizons(): the simulation as a horizon table

**In one line.** Turns the tensors of a simulation into a table with one
row per layer, in the units of a soil report.

\
[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``)``                ``# a SoilProfileCollection, when aqp is installed`\
[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)``   ``# a data frame`\
[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, time ``=`` ``1``)``      ``# the first recorded time, not the last`

## The equations

A state \\(x\\) of \\(B\\) soils and \\(N\\) layers becomes a column of
\\(BN\\) rows. Row \\(r\\) holds soil \\(b\\) and layer \\(i\\), and the
depths go from metres to centimetres:

\\\[ r = (b-1)\\,N + i, \qquad \text{top}\_r = 100\\,(i-1)\\,\Delta z,
\qquad \text{bottom}\_r = 100\\,i\\,\Delta z . \\\]

Masses per volume become contents per mass through one density
\\(\rho\\), the same for every layer:

\\\[ x\_{\\%} = \frac{100\\,x}{\rho}, \qquad x\_{\mathrm{cmol_c/kg}} =
\frac{100\\,x\_{\mathrm{mol_c/m^3}}}{\rho}, \qquad \mathrm{BS} =
100\\,\frac{B_x}{\mathrm{CEC}} . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(x\\) | a mass in the state: carbon, clay, iron | kg m⁻³ | state |
| \\(\rho\\) | density of the fine earth, `rho` | kg m⁻³ | 1400 |
| \\(\Delta z\\) | thickness of a layer | m | from the grid |
| \\(B_x\\), CEC | exchangeable bases, and exchange capacity | mol_(c) m⁻³ | state |
| BS | base saturation, `bs_pct` | % | computed |

Symbols. {.table .table .pedo}

Ratios such as the base saturation do not depend on \\(\rho\\).
Percentages do, in inverse proportion.

## What it looks like

![Five ages of one soil, drawn from the horizon
table.](pg_as_horizons_files/figure-html/figure-1.png)

Five ages of one soil, drawn from the horizon table.

## In numbers

The columns follow the processes that were run:

| Process | Columns | Among them |
|:---|---:|:---|
| the default four | 11 | `top`, `bottom`, `soc_pct`, `clay_pct`, `age` |
| `leaching` | 9 | `ph_h2o`, `bs_pct`, `cec_cmol`, `al_cmol` |
| `leaching`, `carbonates` | 11 | `caco3_pct` |
| `leaching`, `sodium` | 12 | `esp_pct` |
| `iron_oxides` | 9 | `fe_dcb_pct`, `redness_pct`, `munsell_hue_moist` |
| `kaolinisation` | 4 | `kaolinite_pct`, `ki` |
| `colour` | 4 | `munsell_value_moist`, `munsell_chroma_moist` |
| `radiocarbon` | 1 | `d14c` |
| `fine_clay` | 2 | `fine_clay_pct` |

What each process adds. {.table .table .pedo}

## Checked

| Check | Result |
|:---|---:|
| Carbon summed over the table against [`pg_stock()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md) | 3.3e-16 |
| Rows, \\(B \times N\\) | 150 = 5 x 30 |
| Row of soil 4, layer 7 against the tensor | exact |
| Clay (%) at \\(\rho\\) = 1200 over \\(\rho\\) = 1400 | 1.1667 = 1400/1200 |
| Base saturation at the two densities | exact |
| Table against the SoilProfileCollection, clay | exact |

Numerical checks. {.table .table .pedo}

A measured soil has its own bulk density in each horizon. To compare
percentages with field data, convert the field data to kg m⁻³ with
[`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)
instead of changing `rho`.

## An example

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e4``, dt ``=`` ``100``, record_every ``=`` ``5000``)`\
`sim``$``times``[``, ``1``]`\
`#> [1]  5000 10000`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(``h``[``1``:``4``, `[`c`](https://rdrr.io/r/base/c.html)`(``"top"``, ``"bottom"``, ``"soc_pct"``, ``"clay_pct"``, ``"clay"``, ``"age"``)``]``, ``2``)`\
`#>   top bottom soc_pct clay_pct   clay   age`\
`#> 1   0     10    3.21     5.99  83.80 10000`\
`#> 2  10     20    2.42     6.14  85.99 10000`\
`#> 3  20     30    1.46     6.53  91.38 10000`\
`#> 4  30     40    0.73     7.20 100.87 10000`

## Where next

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws this
table;
[`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)
groups the layers into genetic horizons;
[`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)
hands them to a classification; see
[`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md).

## References

`SoilProfileCollection` is the class of the package aqp.

- Beaudette DE, Roudier P, O’Geen AT (2013). Algorithms for quantitative
  pedology: a toolkit for soil scientists. *Computers & Geosciences* 52,
  258–268. [doi](https://doi.org/10.1016%2Fj.cageo.2012.10.020)
