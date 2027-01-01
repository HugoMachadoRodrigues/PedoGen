# plot(sim): depth profiles in one line

**In one line.** Draws the profiles of a simulation against depth: one
panel per variable, one line per soil.

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc_pct"``, ``"clay_pct"``)``)``   ``# base graphics; returns sim, invisibly`

## The mapping

A layer has one value over its whole thickness, so a profile is a step
function, not a curve through points:

\\\[ \hat x(z) = x_i \quad \text{for } z\_{i-\frac12} \le z \<
z\_{i+\frac12} . \\\]

The line visits two corners per layer, \\(2N\\) in all, with depth
increasing downwards:

\\\[ (x_1, z\_{\frac12}),\\ (x_1, z\_{\frac32}),\\ (x_2,
z\_{\frac32}),\\ (x_2, z\_{\frac52}),\\ \dots,\\ (x_N,
z\_{N-\frac12}),\\ (x_N, z\_{N+\frac12}) . \\\]

The area under the steps is therefore the exact stock of the layers,
\\(\int_0^L \hat x\\,dz = \Delta z \sum_i x_i\\). Each panel runs from
the smallest to the largest value of its variable over the soils drawn.

## What it looks like

The output itself, with three soils that differ only in age:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3``)``, ``g``, years ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``1e4``, ``1e5``)``, steps ``=`` ``200``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"iron_oxides"``, ``"illuviation"``,`\
`                                 ``"biocycling"``, ``"leaching"``, ``"bioturbation"``)``)`

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc_pct"``, ``"clay_pct"``)``, col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#D0A050"``, ``"#A05A22"``, ``"#4A2612"``)``)`

![Carbon settles in the first 1000 years, so its three lines are one;
clay does not.](plot.pg_sim_files/figure-html/figure-1.png)

Carbon settles in the first 1000 years, so its three lines are one; clay
does not.

With three variables or more, base graphics draws the text of every
panel smaller; a larger `cex.axis` and `cex.lab` can be passed on.

How the line is built, on a coarse grid of 20 cm:

![Left: the corners the line visits. Right: the steps get smaller, not
smoother.](plot.pg_sim_files/figure-html/steps-1.png)

Left: the corners the line visits. Right: the steps get smaller, not
smoother.

## In numbers

| `vars`          | Axis label                 | Process                    |
|:----------------|:---------------------------|:---------------------------|
| `soc_pct`       | Organic carbon (%)         | default                    |
| `clay_pct`      | Clay (%)                   | default                    |
| `ph_h2o`        | pH (H2O)                   | `leaching` or `biocycling` |
| `bs_pct`        | Base saturation (%)        | `leaching` or `biocycling` |
| `fe_dcb_pct`    | Dithionite Fe (%)          | `iron_oxides`              |
| `hematite_pct`  | Hematite (%)               | `iron_oxides`              |
| `kaolinite_pct` | Kaolinite (% of clay)      | `kaolinisation`            |
| `caco3_pct`     | CaCO3 (%)                  | `carbonates`               |
| `esp_pct`       | Exchangeable Na (% of CEC) | `sodium`                   |

Common variables, their label and process. {.table .table .pedo}

Any numeric column of
[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
can be drawn; one without a label of its own takes its column name.

## Checked

The coordinates below are those of the lines on the graphics device,
read back from its record.

| Check | Result |
|:---|---:|
| Lines drawn, 2 variables x 3 soils | 6 |
| Corners per line, \\(2N\\) | 60 = 2 x 30 |
| Area under the carbon steps against [`pg_stock()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md) | 4.4e-16 |
| Returns the simulation, and invisibly | yes |
| Puts the graphical settings back | yes |

Numerical checks. {.table .table .pedo}

## An example

Arguments for [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
pass through, here the upper 60 cm. `labels` renames the soils:

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ph_h2o"``, ``"bs_pct"``)``, profiles ``=`` ``2``:``3``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``60``, ``0``)``,`\
`     labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"young terrace"``, ``"old terrace"``)``, col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#A8481A"``, ``"#2A78A8"``)``, lty ``=`` ``1``:``2``)`

![The upper 60 cm of two of the
soils.](plot.pg_sim_files/figure-html/example-1.png)

The upper 60 cm of two of the soils.

A variable the simulation does not have stops with a message:

\
`m`` ``<-`` `[`tryCatch`](https://rdrr.io/r/base/conditions.html)`(`[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` ``"caco3_pct"``)``, error ``=`` ``conditionMessage``)`\
[`cat`](https://rdrr.io/r/base/cat.html)`(`[`strwrap`](https://rdrr.io/r/base/strwrap.html)`(``m``, ``75``)``, sep ``=`` ``"\n"``)`\
`#> Not in the simulation: caco3_pct. Run the processes that produce them (see`\
`#> ?pg_as_horizons).`

## Where next

[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
gives the table for a figure of your own;
[`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)
follows one soil through time;
[`vignette("PedoGen")`](https://hugomachadorodrigues.github.io/PedoGen/articles/PedoGen.md)
starts from here.
