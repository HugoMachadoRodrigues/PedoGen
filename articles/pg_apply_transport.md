# pg_apply_transport(): applies a mixing matrix to profiles

**In one line.** Multiplies each profile of a batch by its own transport
matrix, the one step that bioturbation and tillage share.

\
`# op: [profiles, layers, layers]; x and y: [profiles, layers]`\
`y`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``op``, ``x``)`

## The equation

For profile \\(b\\) and layer \\(i\\), with \\(B\\) profiles and \\(N\\)
layers:

\\\[ y\_{bi} \\;=\\; \sum\_{j=1}^{N} T\_{bij}\\,x\_{bj}, \qquad x, y \in
\mathbb{R}^{B\times N},\quad T \in \mathbb{R}^{B\times N\times N} . \\\]

\\(T\_{bij}\\) is the share of layer \\(j\\) that ends up in layer
\\(i\\). What the step does follows from the matrix:

| Property of \\(T\\)      | Consequence                                      |
|:-------------------------|:-------------------------------------------------|
| \\(\sum_i T\_{ij} = 1\\) | mass is conserved, \\(\sum_i y_i = \sum_i x_i\\) |
| \\(\sum_j T\_{ij} = 1\\) | a uniform profile stays uniform                  |
| \\(T\_{ij} \ge 0\\)      | no negative stock appears                        |
| \\(T\\) constant in time | \\(n\\) steps are the power \\(T^{\\,n}\\)       |

What the matrix says about the step. {.table .table .pedo}

The matrices of
[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)
and
[`pg_tillage_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)
have all four. The product is linear, so its gradient is the transposed
matrix, \\(\partial\\,(v^{\top}y)/\partial x = T^{\top}v\\).

## What it looks like

![One profile under two matrices, and four matrices in one
call.](pg_apply_transport_files/figure-html/figure-1.png)

One profile under two matrices, and four matrices in one call.

## In numbers

| Profile | Stock (kg C m⁻²) | Mean depth (cm) | Largest value (kg C m⁻³) | At 25 cm (kg C m⁻³) |
|:---|---:|---:|---:|---:|
| Start | 6.000 | 13.9 | 38.1 | 7.7 |
| Bioturbation, 200 yr | 6.000 | 16.1 | 24.6 | 10.3 |
| Plough, 25 cm | 6.000 | 16.6 | 19.8 | 13.8 |
| Bioturbation, then plough | 6.000 | 17.5 | 18.8 | 14.5 |

One profile before and after each matrix. {.table .table .pedo}

Mixing moves the carbon down and never changes the stock.

## Checked

| Check                                               |  Result |
|:----------------------------------------------------|--------:|
| Against the matrix product in R                     |   exact |
| Eight steps against \\(T^{\\,8}x\\)                 | 4.4e-16 |
| Gradient by backpropagation against \\(T^{\top}v\\) |   exact |
| A profile alone against the same one in the batch   |       0 |
| Mass of the four profiles                           | 8.9e-16 |

Numerical checks. {.table .table .pedo}

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``0.4``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``z_till ``=`` ``0.2``)`\
`x`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`` ``*`` ``6`\
`till`` ``<-`` `[`pg_tillage_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)`(``p``$``z_till``, ``g``)`\
[`rbind`](https://rdrr.io/r/base/cbind.html)`(``before ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``)``, ``1``)``,`\
`      ploughed ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``till``, ``x``)``)``, ``1``)``)`\
`#>          [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8]`\
`#> before   36.6 26.2 18.8 13.4  9.6  6.9  4.9  3.5`\
`#> ploughed 23.7 23.7 23.7 23.7  9.6  6.9  4.9  3.5`

## Where next

[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)
and
[`pg_tillage_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)
build the matrices. Carbon pools, which decay while they are mixed, go
through
[`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)
instead. See
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md)
and
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md).

## References

The mixing of organic carbon as a diffusion is that of Elzein and
Balesdent (1995).

- Elzein A, Balesdent J (1995). Mechanistic simulation of vertical
  distribution of carbon concentrations and residence times in soils.
  *Soil Science Society of America Journal* 59, 1328–1335.
  [doi](https://doi.org/10.2136%2Fsssaj1995.03615995005900050019x)
