# pg_observe(): what a simulation says at each horizon

**In one line.** The simulated value of every measured horizon, over
exactly the depths that were sampled.

\
`pred`` ``<-`` `[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sim``, ``design``)``   ``# a list, one tensor per variable: [horizons]`

## The equations

Stocks per volume are averaged with the weights of the horizon:

\\\[ \hat{y}\_h = \sum_i W\_{hi}\\,x\_{b(h),\\,i} . \\\]

A ratio is the ratio of two such means, never the mean of the layer
ratios, as in a mixed sample:

\\\[ \mathrm{BS}\_h = 100\\,\frac{\sum_i W\_{hi}\\,B_i}{\sum_i
W\_{hi}\\,\mathrm{CEC}\_i}, \qquad \Delta^{14}\mathrm{C}\_h =
1000\left(\frac{\sum_i W\_{hi}\\,R_i}{\sum_i W\_{hi}\\,C_i} - 1\right).
\\\]

Every operation is differentiable. For a mean, \\(\partial \hat{y}\_h /
\partial x_i = W\_{hi}\\).

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(W\_{hi}\\) | share of horizon \\(h\\) in layer \\(i\\) | 1 | [`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md) |
| \\(x\_{b,i}\\) | carbon, clay, primary minerals or iron | kg m⁻³ | state |
| \\(B_i\\), \\(\mathrm{CEC}\_i\\) | exchangeable bases and capacity | molc m⁻³ | state, [`pg_cec()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md) |
| \\(R_i\\), \\(C_i\\) | radiocarbon and carbon | kg m⁻³ | state |
| \\(\hat{y}\_h\\) | value to set against the measurement | as measured | returned |

Symbols. {.table .table .pedo}

The exchangeable sodium percentage and the share of fine clay are ratios
of means too. The pH is the plain mean of the layer pH.

## What it looks like

The Ventura terraces, simulated with rates near those fitted there (see
[`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md)):

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.1``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kw ``=`` ``3e-5``, kd ``=`` ``9e-5``, phi ``=`` ``19``, zb ``=`` ``0.02``, D0 ``=`` ``1.5e-5``, B ``=`` ``3``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``pr``$``age``, steps ``=`` ``60``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``206``, primary ``=`` ``826``, B ``=`` ``3``)``)`\
`design`` ``<-`` `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, ``g``)`\
`obs``$``simulated`` ``<-`` ``num``(`[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sim``, ``design``)``$``clay``)`

![Clay of three Ventura terraces, measured and
simulated.](pg_observe_files/figure-html/figure-1.png)

Clay of three Ventura terraces, measured and simulated.

## In numbers

| Horizon | Depth (cm) | Measured (kg m⁻³) | Simulated (kg m⁻³) | Log error |
|:--------|:-----------|------------------:|-------------------:|----------:|
| A1      | 0 to 13    |               283 |                402 |     +0.35 |
| 2A3     | 13 to 47   |               686 |                632 |     -0.08 |
| 2B21t   | 47 to 68   |               755 |                606 |     -0.22 |
| 3B22t   | 68 to 100  |               773 |                549 |     -0.34 |
| 4B31t   | 100 to 157 |               562 |                474 |     -0.17 |
| 5B32t   | 157 to 200 |               388 |                399 |     +0.03 |

The 80 kyr terrace. {.table .table .pedo}

A log error of 0.10 is about 10 %. These are the residuals that
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
squares.

## Checked

| Check                                              |  Result |
|:---------------------------------------------------|--------:|
| Clay against the weights times the layers          | 2.2e-16 |
| Gradient of one horizon against its row of W       |   exact |
| Base saturation against total bases over total CEC | 2.2e-16 |
| Base saturation, 0 to 100 cm (%)                   |    16.2 |
| Mean of the layer ratios instead (%)               |    19.4 |

Numerical checks. {.table .table .pedo}

The last two lines show why the order matters: the mean of the ratios
gives a layer with little exchange capacity the same say as a rich one.

## Try it

\
`s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)``, years ``=`` ``5000``, steps ``=`` ``30``)`\
`o`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``20``, ``50``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``20``, ``50``, ``100``)``,`\
`                soc ``=`` ``NA``, clay ``=`` ``NA``)`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``s``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``o``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)``)``)``, ``num``)`\
`#>             soc      clay`\
`#> [1,] 39.4410037  87.89957`\
`#> [2,] 11.7736440 102.74501`\
`#> [3,]  0.8594121 122.86506`

The measured columns may be `NA`: only their names are used to choose
what to return.

## Where next

[`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
builds the design,
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
minimises the errors;
[`vignette("own-profiles")`](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.md)
goes from a table to a fit.

## References

- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
