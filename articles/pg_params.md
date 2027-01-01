# pg_params(): one parameter set per soil

**In one line.** Builds the parameters of a batch of soils: every
parameter at its default, or at the value you give, one value per soil.

\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kf ``=`` ``0.4``, D0 ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e-5``, ``1e-4``, ``1e-3``)``, B ``=`` ``3``)`\
`p``$``D0``   ``# a tensor with 3 values, one per soil; p$kf holds 0.4 three times`

## The equations

The batch is a matrix with one row per soil \\(b\\) and one column per
parameter \\(j\\). A value given alone is repeated, and what is not
given takes the default \\(\theta^0_j\\):

\\\[ \Theta \in \mathbb{R}^{B \times P}, \qquad \Theta\_{bj} =
\begin{cases} v\_{jb} & B \text{ values given} \\\\ v_j & \text{one
value given} \\\\ \theta^0_j & \text{nothing given.} \end{cases} \\\]

The model \\(f\\) takes one row at a time, so the soils do not see each
other, and the Jacobian of any output \\(Y_b = f(\Theta\_{b\cdot})\\) is
diagonal:

\\\[ \frac{\partial Y_b}{\partial \Theta\_{b'j}} = 0 \quad (b \ne b').
\\\]

One backward pass of \\(\sum_b Y_b\\) then returns the gradient of every
soil at once. The exception is a hillslope
([`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)),
whose soils exchange water and sediment.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(B\\) | number of soils in the batch, `B` | count | 1 |
| \\(P\\) | number of parameters | count | 101 |
| \\(\theta^0_j\\) | default of parameter \\(j\\) | its own | [`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md) |
| \\(v\_{jb}\\) | value given for soil \\(b\\) | its own | none |

Symbols. {.table .table .pedo}

## What it looks like

Five soils that differ only in how fast animals and roots mix them, in
one call:

\
`D0`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e-5``, ``3e-5``, ``1e-4``, ``3e-4``, ``1e-3``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``D0 ``=`` ``D0``, B ``=`` ``5``)`\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`climate`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.5``, B ``=`` ``5``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``, forcing ``=`` ``climate``)`

![Left: the clay of five soils after 20 kyr. Right: their
gradients.](pg_params_files/figure-html/figure-1.png)

Left: the clay of five soils after 20 kyr. Right: their gradients.

## In numbers

| \\(D_0\\) (cm² yr⁻¹) | \\(k_d\\) (10⁻⁴ yr⁻¹) | Surface clay (%) | Largest clay (%) | Textural ratio | Carbon (kg m⁻²) |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 3 | 1.4 | 14.5 | 8.87 | 11.85 |
| 0.3 | 3 | 2.2 | 14.5 | 6.01 | 11.85 |
| 1.0 | 3 | 3.6 | 14.4 | 3.86 | 11.85 |
| 3.0 | 3 | 5.1 | 14.0 | 2.70 | 11.85 |
| 10.0 | 3 | 6.7 | 13.1 | 1.95 | 11.85 |

The batch and what came out. {.table .table .pedo}

\\(k_d\\) was not given, so all five have the default. The carbon stock
is the same in all five: mixing moves carbon, and with decay rates equal
at every depth it does not change the total.

## Checked

| Check                                        |    Result |
|:---------------------------------------------|----------:|
| Batch of five against five runs of one       |     exact |
| Largest gradient between two different soils | exactly 0 |
| Gradient against finite differences          |   5.5e-09 |
| Defaults against the parameter table         |     exact |
| Precision of the numbers                     |    double |

Numerical checks. {.table .table .pedo}

## An example

A name that does not exist, or the wrong number of values, stops with a
message:

\
[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kf ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.3``, ``0.6``)``, B ``=`` ``2``)``$``kf`\
`#> torch_tensor`\
`#>  0.3000`\
`#>  0.6000`\
`#> [ CPUDoubleType{2} ]`\
[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``Kf ``=`` ``0.4``)`\
`#> Error:`\
`#> ! Unknown parameter(s): Kf`\
[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kf ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.3``, ``0.6``)``, B ``=`` ``3``)`\
`#> Error:`\
`#> ! Each parameter must have length 1 or B.`

## Where next

[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
lists the names, units and defaults;
[`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)
says where they come from;
[`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
moves them to the scale on which they are fitted; see
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md).

## References

- Baydin AG, Pearlmutter BA, Radul AA, Siskind JM (2015). Automatic
  differentiation in machine learning: a survey. *arXiv*.
  [doi](https://doi.org/10.48550%2FarXiv.1502.05767)
- Shen C, Appling AP, Gentine P, et al. (2023). Differentiable modelling
  to unify machine learning and physical models for geosciences. *Nature
  Reviews Earth & Environment* 4, 552–567.
  [doi](https://doi.org/10.1038%2Fs43017-023-00450-9)
