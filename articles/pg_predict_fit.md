# pg_predict_fit(): horizons of a soil not fitted

**In one line.** Runs the model with fitted rates for another profile,
of any age, and reads it at the horizons you ask for.

\
[`pg_predict_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)`(``fit``, ``obs``, ``grid``, ``age``)``   ``# obs with pred_soc and pred_clay (kg/m3)`

## The equations

The estimate \\(\hat{\theta}\\) and the parent material \\(\hat{x}\_0\\)
of the fit go into a new simulation \\(\mathcal{M}\\), with the age
\\(t^\*\\), the climate and the horizons \\(\mathbf{W}^\*\\) of the new
profile:

\\\[ \hat{y}^\* = \mathbf{W}^\*\\,\mathcal{M}\\!\left(\hat{\theta},\\
\hat{x}\_0,\\ T^\*,\\ q^\*,\\ t^\*\right). \\\]

The function returns this one value. Its uncertainty follows from the
posterior covariance \\(\Sigma\\) of the fit and the Jacobian
\\(\mathbf{J}^\*\\) at the new horizons, both from
[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md):

\\\[ \mathrm{Var}(\ln y^\*) \approx
\underbrace{\mathbf{J}^\*\\,\Sigma\\,\mathbf{J}^{\*\top}}\_{\text{rates}} +
\underbrace{\sigma^2}\_{\text{measurement}} . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\hat{\theta}\\), \\(\hat{x}\_0\\) | rates and parent material | their own | from `fit` |
| \\(t^\*\\) | age of the new profile (`age`) | yr | given |
| \\(T^\*\\) | temperature (`temp`) | °C | 15 |
| \\(q^\*\\) | percolation (`perc`) | m yr⁻¹ | 0.3 |
| \\(\hat{y}^\*\\) | prediction (`pred_soc`, `pred_clay`) | kg m⁻³ | returned |

Symbols. {.table .table .pedo}

## What it looks like

Five soils are simulated with known rates and 5 % noise. The one of 20
kyr is kept aside, and the fit sees the other four:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.1``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``5e3``, ``2e4``, ``6e4``, ``1.5e5``)`\
`true`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ks ``=`` ``0.003``, kw ``=`` ``4e-5``, kd ``=`` ``2e-4``, B ``=`` ``5``)`\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``1``:``5``, each ``=`` ``5``)``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``10``, ``30``, ``60``, ``100``)``,`\
`                  bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``30``, ``60``, ``100``, ``150``)``, soc ``=`` ``NA``, clay ``=`` ``NA``)`\
`clean`` ``<-`` `[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``true``, ``g``, years ``=`` ``ages``, steps ``=`` ``20``)``,`\
`                    `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, ``g``)``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2``)`\
`obs``$``soc`` ``<-`` ``num``(``clean``$``soc``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``25``, ``0``, ``0.05``)``)`\
`obs``$``clay`` ``<-`` ``num``(``clean``$``clay``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(``25``, ``0``, ``0.05``)``)`\
\
`train`` ``<-`` ``obs``[``obs``$``profile`` ``!=`` ``3``, ``]`\
`train``$``profile`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``train``$``profile``, `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``, ``4``, ``5``)``)`\
`fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``train``, ``g``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"kw"``, ``"kd"``)``, age ``=`` ``ages``[``-``3``]``, sigma ``=`` ``0.05``,`\
`              steps ``=`` ``20``, iter ``=`` ``70``, lr ``=`` ``0.1``)`\
`new`` ``<-`` `[`transform`](https://rdrr.io/r/base/transform.html)`(``obs``[``obs``$``profile`` ``==`` ``3``, ``]``, profile ``=`` ``1``)`\
`pred`` ``<-`` `[`pg_predict_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)`(``fit``, ``new``, ``g``, age ``=`` ``2e4``)`

![The soil of 20 kyr, which the fit never
saw.](pg_predict_fit_files/figure-html/figure-1.png)

The soil of 20 kyr, which the fit never saw.

## In numbers

| Property | Depth (cm) | Measured (kg m⁻³) | Predicted (kg m⁻³) | Error (%) | sd from rates (%) | Total sd (%) |
|:---|:---|---:|---:|---:|---:|---:|
| Clay | 0 to 10 | 121 | 125 | +3.4 | 2.8 | 5.8 |
| Clay | 10 to 30 | 119 | 130 | +9.4 | 2.8 | 5.7 |
| Clay | 30 to 60 | 151 | 159 | +5.1 | 2.6 | 5.7 |
| Clay | 60 to 100 | 195 | 201 | +3.5 | 2.5 | 5.6 |
| Clay | 100 to 150 | 164 | 167 | +1.8 | 2.2 | 5.5 |
| Carbon | 0 to 10 | 58 | 57 | -1.0 | 0.9 | 5.1 |
| Carbon | 10 to 30 | 38 | 37 | -3.5 | 1.2 | 5.1 |
| Carbon | 30 to 60 | 7.88 | 8.17 | +3.7 | 1.4 | 5.2 |
| Carbon | 60 to 100 | 0.653 | 0.697 | +6.8 | 1.2 | 5.1 |
| Carbon | 100 to 150 | 0.042 | 0.039 | -7.3 | 1.1 | 5.1 |

The held-out soil, horizon by horizon. {.table .table .pedo}

The rates are known well enough here that most of the error is the noise
of the measurement.

## Checked

| Check                                     |   Result |
|:------------------------------------------|---------:|
| Prediction against a simulation by hand   |  4.4e-16 |
| The same soil asked for twice             |    exact |
| Horizons inside the 95 % interval         | 10 of 10 |
| Log error of the prediction (noise: 0.05) |    0.051 |
| Log error with the package defaults       |    0.281 |

Numerical checks. {.table .table .pedo}

## Try it

The same fit, asked for one horizon at three ages. The measured columns
are not needed:

\
`later`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``:``3``, top ``=`` ``30``, bottom ``=`` ``60``)`\
[`pg_predict_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)`(``fit``, ``later``, ``g``, age ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e4``, ``5e4``, ``3e5``)``, vars ``=`` ``"clay"``)`\
`#>   profile top bottom pred_clay`\
`#> 1       1  30     60 143.42299`\
`#> 2       2  30     60 152.95333`\
`#> 3       3  30     60  62.07988`

The last age is twice that of the oldest soil fitted. The model
extrapolates by its processes, but nothing in the data vouches for it.
Only shared parameters carry over: a fit with `local` ones is used with
the values of its first profile, with a warning.

## Where next

[`pg_cv_chronosequence()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)
repeats this for every profile in turn;
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
makes the fit;
[`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md)
applies both to measured soils.

## References

The interval is the normal approximation of the posterior around its
mode.

- Tierney L, Kadane JB (1986). Accurate approximations for posterior
  moments and marginal densities. *Journal of the American Statistical
  Association* 81, 82–86.
  [doi](https://doi.org/10.1080%2F01621459.1986.10478240)
