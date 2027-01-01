# pg_predict_dpl(): predict soils at new sites

**In one line.** It gives a new site its rates from its climate, with
the function that
[`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
learned, and simulates its soil to the age you say.

\
[`pg_predict_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)`(``model``, ``obs``, ``grid``, ``age``, ``covariates``, ``initial_clay``, ``forcing``)`\
`` # `obs` (profile, top, bottom) with the columns pred_soc and pred_clay ``

## The equations

The covariates \\(x\\) of the new site are scaled with the mean \\(\bar
x\\) and the standard deviation \\(s_x\\) of the sites of the fit, not
with their own:

\\\[ \hat\theta(x) = \ell^{-1}\\!\left(u_0 + g\\!\left(\frac{x - \bar
x}{s_x}\right)\right), \qquad \hat y_h = \sum\_{i} w\_{hi}\\;
\mathcal{S}\_i\\!\left(\hat\theta(x),\\, t,\\, \text{forcing},\\,
C_0\right), \qquad C_0 = e^{\gamma}\\,C\_\mathrm{parent} . \\\]

\\(\mathcal{S}\_i\\) is the simulated content of layer \\(i\\), and
\\(w\_{hi}\\) the share of horizon \\(h\\) that lies in it. The
deviation \\(\delta\\) of a site is unknown for a new one, so it takes
its prior mean, zero.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(x\\) | covariates of the new site, as in the fit | as given | from `covariates` |
| \\(\ell^{-1}\\) | the inverse link: exponential for rates, logistic for fractions | – | of the fit |
| \\(g\\), \\(u_0\\) | the learned function and its intercept | – | from `model` |
| \\(t\\) | age of the soil | yr | from `age` |
| \\(C\_\mathrm{parent}\\) | clay of the parent material | kg m⁻³ | from `initial_clay` |
| \\(e^{\gamma}\\) | factor on that clay; 1 if it was not fitted | – | from `model` |

Symbols. {.table .table .pedo}

## What it looks like

Eight synthetic sites from 6 to 24 °C, where the decay of the slow
carbon is multiplied by 1.8 for every 10 °C more. The soil to predict is
at 12 °C and was not in the fit.

\
`new`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``10``, ``30``, ``60``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``30``, ``60``, ``100``)``)`\
`p`` ``<-`` `[`pg_predict_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)`(``model``, ``new``, ``g``, age ``=`` ``5000``, covariates ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``12``)``,`\
`                    initial_clay ``=`` ``100``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``12``)``,`\
`                    vars ``=`` ``"soc"``)`\
`p`\
`#>   profile top bottom   pred_soc`\
`#> 1       1   0     10 62.6293934`\
`#> 2       1  10     30 40.7924716`\
`#> 3       1  30     60  9.3222235`\
`#> 4       1  60    100  0.7784874`

![Without a learned effect of climate, every site gets the average
rate.](pg_predict_dpl_files/figure-html/figure-1.png)

Without a learned effect of climate, every site gets the average rate.

## In numbers

Leave one site out: fit the other seven, predict the eighth, and compare
with its measured carbon. The error is
\\(\sqrt{\operatorname{mean}(\ln\hat y - \ln y)^2}\\).

| Site (°C) | Its temperature is | Learned from climate | One rate for all |
|----------:|:-------------------|---------------------:|-----------------:|
|       6.0 | outside the others |                 0.14 |             0.69 |
|      13.7 | among the others   |                 0.12 |             0.13 |
|      24.0 | outside the others |                 0.13 |             0.67 |

Error of a site left out (log). {.table .table .pedo}

The measurements carry an error of 0.15, so no model can do better than
about that.

## Checked

| Check                                            |     Result |
|:-------------------------------------------------|-----------:|
| New site, against the equation and the simulator |    2.2e-16 |
| Fitted sites, against the rates of the fit       |    4.4e-16 |
| Rate at 12 °C, true and predicted (10⁻³ yr⁻¹)    | 2.66, 2.66 |

Numerical checks. {.table .table .pedo}

## Limits

The function is learned between the coldest and the warmest site.
Outside them the prediction rests on its shape alone. Here the truth has
that shape; a real soil need not. Do not use the predicted exchangeable
sodium to tell sodic soils from their neighbours: on 1003 soils left out
of the regional fits it did no better than chance.

## Where next

[`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
makes the model.
[`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)
and
[`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)
correct a prediction with a sample of the soil.
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
predicts real soils of the western United States.

## References

- Shen C, Appling AP, Gentine P, et al. (2023). Differentiable modelling
  to unify machine learning and physical models for geosciences. *Nature
  Reviews Earth & Environment* 4, 552–567.
  [doi](https://doi.org/10.1038%2Fs43017-023-00450-9)
- Tsai WP, Feng D, Pan M, et al. (2021). From calibration to parameter
  learning: harnessing the scaling effects of big data in geoscientific
  modeling. *Nature Communications* 12, 5988.
  [doi](https://doi.org/10.1038%2Fs41467-021-26107-z)
