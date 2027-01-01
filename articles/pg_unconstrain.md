# pg_unconstrain(): from physical values to free numbers

**In one line.** Turns each parameter into a number that may take any
value, which is the scale on which parameters are fitted.

\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``p``)``   ``# the same named list, each tensor on its free scale`

## The equations

Each parameter has one of three transforms, listed by
[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md):

\\\[ u = \begin{cases} \ln\theta &
\text{log: rates, depths, positive values} \\\\\[2pt\]
\ln\dfrac{\theta}{1-\theta} & \text{logit: shares between 0 and 1}
\\\\\[6pt\] \theta & \text{identity: either sign, or used as given.}
\end{cases} \\\]

A gradient changes scale by the chain rule. On the log scale it no
longer depends on the unit of the parameter:

\\\[ \frac{\partial \mathcal{L}}{\partial u} = \frac{\partial
\mathcal{L}}{\partial \theta}\\,\frac{\mathrm{d}\theta}{\mathrm{d}u},
\qquad \frac{\mathrm{d}\theta}{\mathrm{d}u} = \begin{cases} \theta &
\text{log} \\\\ \theta\\,(1-\theta) & \text{logit} \\\\ 1 &
\text{identity.}\end{cases} \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\theta\\) | parameter on its physical scale | its own | [`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md) |
| \\(u\\) | the same on the free scale | 1, or its own | computed |
| \\(\mathcal{L}\\) | any quantity to be minimised | 1 | from the fit |

Symbols. {.table .table .pedo}

Of the 101 parameters, 71 use the log, 17 the logit and 13 the identity.

## What it looks like

![Left: the rates of the package. Right: the two maps that bend the
scale.](pg_unconstrain_files/figure-html/figure-1.png)

Left: the rates of the package. Right: the two maps that bend the scale.

## In numbers

| Parameter | Transform | Unit | \\(\theta\\) | \\(u\\) | \\(\mathrm{d}\theta/\mathrm{d}u\\) |
|:---|:---|:---|---:|---:|---:|
| `kw` | log | yr⁻¹ | 2e-05 | -10.8 | 2e-05 |
| `ks` | log | yr⁻¹ | 0.004 | -5.52 | 0.004 |
| `lambda` | log | m | 0.15 | -1.9 | 0.15 |
| `h` | logit | 1 | 0.15 | -1.73 | 0.128 |
| `y` | logit | 1 | 0.5 | 0 | 0.25 |
| `ph_cal` | identity | 1 | 8.05 | 8.05 | 1 |

Six parameters on both scales. {.table .table .pedo}

## Checked

| Check                                           |   Result |
|:------------------------------------------------|---------:|
| There and back, all parameters                  |  8.9e-16 |
| Zeros that come back as zero                    | 18 of 18 |
| Slope of the log, autograd against 1/θ          |    exact |
| Slope of the logit, autograd against 1/(θ(1−θ)) |  1.1e-16 |

Numerical checks. {.table .table .pedo}

8 parameters have a default of 0 on a log or logit scale, which switches
their process off. Their free value is \\(-\infty\\), where a gradient
cannot move them.
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
asks for a start above 0 for these: `f_lit`, `kz`, `b_clay`, `f_doc`,
`c_inh`, `f_min`, `x_min`, `n_min`.

## Try it

\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kf ``=`` ``0.4``, h ``=`` ``0.2``)``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``kf ``=`` ``num``(``raw``$``kf``)``, h ``=`` ``num``(``raw``$``h``)``)``      ``# ln 0.4 and logit 0.2`\
`#>         kf          h `\
`#> -0.9162907 -1.3862944`

Mark a free value with `requires_grad_()`, simulate from it, and the
gradient of the logarithm of an output is an elasticity:

\
[`invisible`](https://rdrr.io/r/base/invisible.html)`(``raw``$``kf``$``requires_grad_``(``TRUE``)``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)``, years ``=`` ``1000``, steps ``=`` ``20``)`\
[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``sim``)``$``log``(``)``$``backward``(``)`\
[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``raw``$``kf``$``grad``)``                  ``# d ln(carbon stock) / d ln(kf)`\
`#> [1] -0.04827739`

## Where next

[`pg_constrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
is the way back;
[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
lists the transforms;
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)
uses the free scale to ask what a profile can tell.
