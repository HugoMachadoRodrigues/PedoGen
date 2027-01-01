# pg_catena_water(): route water down a hillslope

**In one line.** How much water percolates through each profile of a
hillslope, and how much flows on sideways to the profile below.

\
`w`` ``<-`` `[`pg_catena_water`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)`(``catena``, ``p``, ``forcing``)`\
`w``$``perc``      ``# [profiles]: vertical percolation, m/yr`\
`w``$``lateral``   ``# [profiles]: lateral flow that leaves, m2/yr per m of contour`

## The equations

A profile gets its own percolation and what comes from upslope. A share
\\(f_b\\), larger on steeper ground, flows on:

\\\[ W_b = q_b L_b + \sum\_{d \to b} Q_d, \qquad Q_b = f_b\\,W_b, \qquad
f_b = f\_\mathrm{lat}\\,\frac{S_b}{S_b + 0.1}, \qquad q'\_b = \frac{(1 -
f_b)\\,W_b}{L_b}. \\\]

With the receiver matrix \\(\mathbf{R}\\) of
[`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)
this is one lower-triangular system, solved from the summit down:

\\\[ \left(\mathbf{I} - \mathrm{diag}(f)\\,\mathbf{R}\right) Q = f \circ
q \circ L . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(f\_\mathrm{lat}\\) | largest share that can flow sideways | 1 | 0.3 |
| \\(S_b\\), \\(L_b\\) | gradient and length of the segment | m m⁻¹, m | from `catena` |
| \\(q_b\\) | percolation of the profile on its own | m yr⁻¹ | from `forcing` |
| \\(W_b\\) | water that enters the segment | m² yr⁻¹ | computed |
| \\(Q_b\\) | lateral flow out (`lateral`) | m² yr⁻¹ | returned |
| \\(q'\_b\\) | vertical percolation (`perc`) | m yr⁻¹ | returned |

Symbols. {.table .table .pedo}

The flows \\(W\\) and \\(Q\\) are per metre of contour. At a gradient of
0.1 half of \\(f\_\mathrm{lat}\\) flows sideways.

## What it looks like

![Five segments of 20 m, each with 250 mm of percolation of its
own.](pg_catena_water_files/figure-html/figure-1.png)

Five segments of 20 m, each with 250 mm of percolation of its own.

## In numbers

| Position | Gradient (%) | Own water | From upslope | Flows on | Percolates | Percolation, change (%) |
|:---|---:|---:|---:|---:|---:|---:|
| summit | 2 | 5 | 0.00 | 0.25 | 4.75 | -5 |
| shoulder | 15 | 5 | 0.25 | 0.94 | 4.31 | -14 |
| backslope | 25 | 5 | 0.94 | 1.27 | 4.67 | -7 |
| footslope | 10 | 5 | 1.27 | 0.94 | 5.33 | +7 |
| toeslope | 2 | 5 | 0.94 | 0.30 | 5.64 | +13 |

Water budget of each segment (m² per year). {.table .table .pedo}

## Checked

No water is made or lost: what percolates plus what leaves the foot is
what fell, \\(\sum_b q'\_b L_b + Q\_\mathrm{foot} = \sum_b q_b L_b\\).

| Check                                             |  Result |
|:--------------------------------------------------|--------:|
| Water in against water out                        |   exact |
| Triangular solve against the recursion            |   exact |
| Percolation without lateral flow, against its own | 4.3e-13 |
| Percolation on flat ground, against its own       |   exact |

Numerical checks. {.table .table .pedo}

## Its gradient

How the percolation of each profile answers to the unconstrained
\\(f\_\mathrm{lat}\\) (its logit), by backpropagation and by finite
differences:

\
`water`` ``<-`` ``function``(``u``)`` ``{`\
`  ``raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`  ``raw``$``f_lat`` ``<-`` ``u``$``expand``(``5``)`\
`  `[`pg_catena_water`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)`(``ct``, `[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.25``, B ``=`` ``5``)``)``$``perc``$``log``(``)`\
`}`\
`u`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)``$``f_lat``$``requires_grad_``(``TRUE``)`\
`y`` ``<-`` ``water``(``u``)`\
`auto`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``1``:``5``, ``function``(``b``)`` ``{`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`autograd_grad`](https://torch.mlverse.org/docs/reference/autograd_grad.html)`(``y``[``b``]``, ``u``, retain_graph ``=`` ``TRUE``)``[[``1``]``]``)`\
`}``)`\
`e`` ``<-`` ``1e-5`\
[`rbind`](https://rdrr.io/r/base/cbind.html)`(``autograd ``=`` ``auto``, differences ``=`` ``num``(``water``(``u`` ``+`` ``e``)`` ``-`` ``water``(``u`` ``-`` ``e``)``)`` ``/`` ``(``2`` ``*`` ``e``)``)`\
`#>                    [,1]       [,2]        [,3]       [,4]      [,5]`\
`#> autograd    -0.03684211 -0.1203252 -0.07434055 0.04227579 0.1003045`\
`#> differences -0.03684211 -0.1203252 -0.07434055 0.04227579 0.1003045`

More lateral flow dries the slope and wets the foot. The lateral water
does not feed the water table: its depth stays a forcing of each
profile.

## Where next

[`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)
describes the chain;
[`vignette("hillslope")`](https://hugomachadorodrigues.github.io/PedoGen/articles/hillslope.md)
uses this water to move bases down a slope for 10 000 years.

## References

- Milne G (1935). Some suggested units of classification and mapping,
  particularly for East African soils. *Soil Research* 4, 183–198.
