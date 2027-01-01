# pg_constrain(): from free numbers to physical values

**In one line.** Turns numbers that may take any value back into
physical parameters, so that no step of a fit can leave the valid range.

\
`p`` ``<-`` `[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``   ``# a pg_params list, ready for pg_simulate()`

## The equations

The inverse of
[`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md),
parameter by parameter:

\\\[ \theta = \begin{cases} e^{u} & \text{log} \\\\\[2pt\] \dfrac{1}{1 +
e^{-u}} & \text{logit} \\\\\[6pt\] u & \text{identity.} \end{cases} \\\]

[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
puts a normal prior on the free scale, \\(u \sim \mathcal{N}(u_0,
\tau^2)\\). Through the map it becomes a log-normal or a logit-normal
prior of the physical value:

\\\[ p(\theta) =
\frac{1}{\tau\sqrt{2\pi}}\\,\exp\\!\left\[-\frac{(u(\theta) -
u_0)^2}{2\tau^2}\right\]\left\|\frac{\mathrm{d}u}{\mathrm{d}\theta}\right\|,
\qquad \left\|\frac{\mathrm{d}u}{\mathrm{d}\theta}\right\| =
\begin{cases} 1/\theta & \text{log} \\\\ 1/\[\theta(1-\theta)\] &
\text{logit.}\end{cases} \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(u\\) | parameter on the free scale | 1 | given |
| \\(\theta\\) | parameter on its physical scale | its own | returned |
| \\(u_0\\) | centre of the prior: the start of the fit | 1 | from `start` |
| \\(\tau\\) | standard deviation of the prior (`prior_sd`) | 1 | 2 |

Symbols. {.table .table .pedo}

## What it looks like

![Left: the two maps. Right: a normal prior on u, seen on the scale of
the share.](pg_constrain_files/figure-html/figure-1.png)

Left: the two maps. Right: a normal prior on u, seen on the scale of the
share.

## In numbers

The central 95 % of the prior, \\(\theta(u_0 \pm 1.96\\,\tau)\\), for
three widths:

| Parameter        | Centre |        sd 0.5 |          sd 1 |          sd 2 |
|:-----------------|-------:|--------------:|--------------:|--------------:|
| `ks` (10⁻³ yr⁻¹) |      4 |     1.5 to 11 |    0.56 to 28 |  0.079 to 202 |
| `kw` (10⁻⁵ yr⁻¹) |      2 |   0.75 to 5.3 |    0.28 to 14 |   0.04 to 101 |
| `lambda` (m)     |   0.15 |  0.056 to 0.4 |  0.021 to 1.1 |  0.003 to 7.6 |
| `h` (share)      |   0.15 | 0.062 to 0.32 | 0.024 to 0.56 | 0.0035 to 0.9 |

What the prior allows (95 %). {.table .table .pedo}

A step of 0.05 on the free scale changes a rate by 5.1 %, whatever its
size. The step of Adam, the optimiser of
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md),
is bounded by about its learning rate, so one learning rate suits every
parameter.

## Checked

| Check                                          |  Result |
|:-----------------------------------------------|--------:|
| Slope of the exponential, autograd against θ   |   exact |
| Slope of the logistic, autograd against θ(1−θ) | 9.7e-13 |
| Shares stay inside 0 to 1 for u from −30 to 30 |     yes |
| Free scale and back, largest difference        | 1.1e-16 |
| Area under the three prior densities           | 2.2e-16 |

Numerical checks. {.table .table .pedo}

## Try it

\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ks ``=`` ``0.004``, h ``=`` ``0.15``)``)`\
`up`` ``<-`` `[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`lapply`](https://rdrr.io/r/base/lapply.html)`(``raw``[`[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"h"``)``]``, ``function``(``x``)`` ``x`` ``+`` ``1``)``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``ks ``=`` ``num``(``up``$``ks``)``, h ``=`` ``num``(``up``$``h``)``)``   ``# one unit up: ks times e, h along the logistic`\
`#>         ks          h `\
`#> 0.01087313 0.32418587`

## Where next

[`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
goes the other way;
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
searches on the free scale;
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
lets a network write the free numbers.

## References

- Kingma DP, Ba J (2014). Adam: a method for stochastic optimization.
  *arXiv*. [doi](https://doi.org/10.48550%2FarXiv.1412.6980)
- Tsai WP, Feng D, Pan M, et al. (2021). From calibration to parameter
  learning: harnessing the scaling effects of big data in geoscientific
  modeling. *Nature Communications* 12, 5988.
  [doi](https://doi.org/10.1038%2Fs41467-021-26107-z)
