# pg_fit(): estimate rates from measured horizons

**In one line.** Finds the most probable parameters of the model given
measured horizons, by gradient descent through the whole simulation.

\
`fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``obs``, ``grid``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"kw"``)``, age ``=`` ``ages``)`\
`fit``$``estimates``; ``fit``$``loss``; ``fit``$``params``   ``# estimates, loss by iteration, inputs`

## The equations

Errors are normal on the log scale and priors are normal on the free
scale of
[`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md).
The loss is the negative log posterior, up to a constant:

\\\[ \mathcal{L}(u) = \underbrace{\sum\_{h,v} \frac{\left(\ln
\hat{y}\_{hv}(u) - \ln
y\_{hv}\right)^2}{2\\,\sigma_v^2}}\_{-\ln\\,\text{likelihood}} +
\underbrace{\sum_k \frac{(u_k - u\_{0k})^2}{2\\,\tau^2} + \sum_b
\frac{(\ln t_b - \ln
t\_{0b})^2}{2\\,\sigma\_{t,b}^2}}\_{-\ln\\,\text{prior}} . \\\]

The age term is there only for ages that are estimated
(`fit_age = TRUE`). Adam follows the gradient \\(g_n = \nabla_u
\mathcal{L}\\), scaled by running means of \\(g\\) and \\(g^2\\):

\\\[ \begin{aligned} m_n &= \beta_1 m\_{n-1} + (1 - \beta_1)\\,g_n,
\qquad w_n = \beta_2 w\_{n-1} + (1 - \beta_2)\\,g_n^2, \\\\\[4pt\]
u\_{n+1} &= u_n - \alpha\\,\frac{m_n / (1 - \beta_1^n)}{\sqrt{w_n / (1 -
\beta_2^n)} + \epsilon} . \end{aligned} \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(y\\), \\(\hat{y}\\) | measured and simulated horizon \\(h\\), variable \\(v\\) | as measured | `obs`, [`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md) |
| \\(\sigma_v\\) | error of the log observations (`sigma`) | 1 | 0.1 |
| \\(\tau\\) | width of the prior (`prior_sd`) | 1 | 2 |
| \\(u\_{0k}\\) | centre of the prior, and the first guess (`start`) | 1 | package defaults |
| \\(\sigma\_{t,b}\\) | width of the prior of the log age (`age_sd`) | 1 | 1 |
| \\(\alpha\\) | learning rate (`lr`), over `iter` iterations | 1 | 0.05 and 300 |
| \\(\beta_1\\), \\(\beta_2\\) | memory of the two means | 1 | 0.9 and 0.999 |

Symbols. {.table .table .pedo}

## What it looks like

A twin experiment. Four soils are simulated with known rates, 5 % noise
is added, and the fit starts from the package defaults, up to a factor
of two away:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.1``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``5e3``, ``2e4``, ``1e5``)`\
`truth`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``ks ``=`` ``0.003``, kw ``=`` ``4e-5``, kd ``=`` ``2e-4``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`do.call`](https://rdrr.io/r/base/do.call.html)`(``pg_params``, `[`c`](https://rdrr.io/r/base/c.html)`(`[`as.list`](https://rdrr.io/r/base/list.html)`(``truth``)``, B ``=`` ``4``)``)``, ``g``, years ``=`` ``ages``,`\
`                   steps ``=`` ``20``)`\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``1``:``4``, each ``=`` ``5``)``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``10``, ``30``, ``60``, ``100``)``,`\
`                  bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``30``, ``60``, ``100``, ``150``)``, soc ``=`` ``NA``, clay ``=`` ``NA``)`\
`clean`` ``<-`` `[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sim``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, ``g``)``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`obs``$``soc`` ``<-`` ``num``(``clean``$``soc``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``20``, ``0``, ``0.05``)``)`\
`obs``$``clay`` ``<-`` ``num``(``clean``$``clay``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``20``, ``0``, ``0.05``)``)`\
`fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``obs``, ``g``, fit ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(``truth``)``, age ``=`` ``ages``, sigma ``=`` ``0.05``, steps ``=`` ``20``,`\
`              iter ``=`` ``80``, lr ``=`` ``0.1``)`

![Twin experiment: 40 observations, three unknown
rates.](pg_fit_files/figure-html/figure-1.png)

Twin experiment: 40 observations, three unknown rates.

The fit itself gives a point, not an interval. The intervals come from
[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
at the estimate, \\(\hat{u} \pm 1.96\\,\sqrt{\Sigma\_{kk}}\\).

## In numbers

| Rate |   True |  Start | Estimate | Error (%) | Posterior sd (%) | Error / sd |
|:-----|-------:|-------:|---------:|----------:|-----------------:|-----------:|
| `ks` |  0.003 |  0.004 |  0.00297 |      -1.2 |              1.2 |       -1.0 |
| `kw` |  4e-05 |  2e-05 | 4.03e-05 |      +0.8 |              6.2 |       +0.1 |
| `kd` | 0.0002 | 0.0003 |   0.0002 |      +0.0 |              3.4 |       +0.0 |

Rates (per year) and their errors. {.table .table .pedo}

## The residuals

If the model and \\(\sigma\\) are right, the scaled residuals are a
sample of a standard normal: no trend, and nearly all within 2.

![Scaled residuals of the twin
fit.](pg_fit_files/figure-html/residuals-1.png)

Scaled residuals of the twin fit.

## Checked

| Check                                      |   Result |
|:-------------------------------------------|---------:|
| Loss at the start against the equation     |  5.8e-12 |
| Loss at the end, by the equation           |    15.23 |
| Standard deviation of the scaled residuals |     0.88 |
| Scaled residuals within ±1.96              | 38 of 40 |
| True rates inside the 95 % interval        |   3 of 3 |

Numerical checks. {.table .table .pedo}

A twin is a kind test: the data come from the model itself. On the
measured chronosequences the errors are several times larger; the
numbers are in
[`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md).

## Where next

[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
says beforehand what can be estimated;
[`pg_predict_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)
and
[`pg_cv_chronosequence()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)
test a fit on new profiles;
[`vignette("own-profiles")`](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.md)
starts from a table of your own.

## References

- Brun R, Reichert P, Künsch HR (2001). Practical identifiability
  analysis of large environmental simulation models. *Water Resources
  Research* 37, 1015–1030. [doi](https://doi.org/10.1029%2F2000WR900350)
- Kingma DP, Ba J (2014). Adam: a method for stochastic optimization.
  *arXiv*. [doi](https://doi.org/10.48550%2FarXiv.1412.6980)
- Tierney L, Kadane JB (1986). Accurate approximations for posterior
  moments and marginal densities. *Journal of the American Statistical
  Association* 81, 82–86.
  [doi](https://doi.org/10.1080%2F01621459.1986.10478240)
