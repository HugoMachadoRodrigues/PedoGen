# Learning rates from soil-forming factors

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``, ``"#56B4E9"``)`

Functions covered:
[`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
(with latent ages, `fit_age`, and latent parent material, `fit_clay`),
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md),
[`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md),
[`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md).

Fitting one parameter set per site
([`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md))
cannot predict a site that was not fitted. Differentiable parameter
learning (dPL; Tsai et al. 2021) replaces per-site rates by functions of
the soil-forming factors, fitted jointly to all sites through the
simulator. A new site then needs only its covariates, its ages and a
young profile for its parent material.

## The model

The unconstrained value \\(u_k\\) of each learned parameter is a
function of standardised site covariates \\(x\\) (for example mean
annual temperature and log precipitation):

\\\[ u_k(\mathrm{site}) = u\_{k,0} + g_k(x\_\mathrm{site};\\,w) +
\delta_k(\mathrm{site}), \\\]

where \\(g\\) is linear (`hidden = 0`, interpretable slopes) or a
one-hidden-layer tanh network (`hidden > 0`), and the optional site
deviations \\(\delta_k \sim N(0, \sigma\_\mathrm{site}^2)\\) (`site_sd`)
absorb what the covariates do not explain. Gaussian priors on the
intercepts (`prior_sd`) and weights (`weight_sd`) shrink the function
toward no climate effect. The loss is that of
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
summed over all profiles of all sites, and gradients flow from every
horizon back to the weights \\(w\\) through the simulator.

Climate also acts through the physics: temperature in the Arrhenius
factor of weathering, percolation in illuviation and leaching. The
network learns only what the physics leaves out.

## A twin experiment

Six sites from 2 to 26 °C. The slow-carbon decay rate depends on
temperature (Q10 of about 1.8 per 10 °C), which the model’s physics does
not know; each site has two profiles, 2 and 20 kyr old.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`temps`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``7``, ``12``, ``17``, ``22``, ``26``)`\
`S`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)`\
`true_ks`` ``<-`` ``function``(``t``)`` ``0.003`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``0.06`` ``*`` ``(``t`` ``-`` ``14``)``)`\
`site`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``S``)``, each ``=`` ``2``)`\
`ages`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``2e3``, ``2e4``)``, ``S``)`\
`B`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``site``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ks ``=`` ``true_ks``(``temps``[``site``]``)``, B ``=`` ``B``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``20``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``[``site``]``, B ``=`` ``B``)``)`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`match`](https://rdrr.io/r/base/match.html)`(``h``$``id``, `[`unique`](https://rdrr.io/r/base/unique.html)`(``h``$``id``)``)``, top ``=`` ``h``$``top``, bottom ``=`` ``h``$``bottom``,`\
`                  soc ``=`` ``h``$``soc``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2``)`\
`obs``$``soc`` ``<-`` ``obs``$``soc`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``obs``)``, ``0``, ``0.05``)``)`\
`cov`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``temps``)`\
`m`` ``<-`` `[`pg_fit_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)`(``obs``, ``g``, age ``=`` ``ages``, site ``=`` ``site``, covariates ``=`` ``cov``, learn ``=`` ``"ks"``,`\
`                shared ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, fit_initial ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``,`\
`                forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``[``site``]``, B ``=`` ``B``)``, steps ``=`` ``20``, sigma ``=`` ``0.05``,`\
`                iter ``=`` ``80``, lr ``=`` ``0.1``)`\
`m`\
`#> <pg_dpl> linear; learned: ks; shared: ; final loss 76.57`\
`#>   site temp          ks`\
`#> 1    1    2 0.001460882`\
`#> 2    2    7 0.001972294`\
`#> 3    3   12 0.002662738`\
`#> 4    4   17 0.003594885`\
`#> 5    5   22 0.004853351`\
`#> 6    6   26 0.006170595`

The global-physics baseline (`climate = FALSE`) fits one `ks` for all
sites:

\
`m0`` ``<-`` `[`pg_fit_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)`(``obs``, ``g``, age ``=`` ``ages``, site ``=`` ``site``, covariates ``=`` ``cov``, learn ``=`` ``"ks"``,`\
`                 shared ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, fit_initial ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, climate ``=`` ``FALSE``,`\
`                 forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``[``site``]``, B ``=`` ``B``)``, steps ``=`` ``20``, sigma ``=`` ``0.05``,`\
`                 iter ``=`` ``80``, lr ``=`` ``0.1``)`

[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
predicts a new site from its covariates. Predicting the carbon of a 10
kyr profile at a range of temperatures, none of them fitted, shows the
learned function:

\
`newt`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0``, ``30``, by ``=`` ``3``)`\
`new`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` ``0``, bottom ``=`` ``20``, soc ``=`` ``NA``)`\
`pred`` ``<-`` ``function``(``model``, ``t``)`` ``{`\
`  `[`pg_predict_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)`(``model``, ``new``, ``g``, age ``=`` ``1e4``, covariates ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``t``)``,`\
`                 initial_clay ``=`` ``100``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``t``)``, vars ``=`` ``"soc"``)``$``pred_soc`\
`}`\
`soc_true`` ``<-`` ``function``(``t``)`` ``{`\
`  ``s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ks ``=`` ``true_ks``(``t``)``)``, ``g``, years ``=`` ``1e4``, steps ``=`` ``20``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``t``)``)`\
`  ``num``(`[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``s``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``new``, ``g``)``)``$``soc``)`\
`}`\
`truth`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``newt``, ``soc_true``)`\
`p_dpl`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``newt``, ``function``(``t``)`` ``pred``(``m``, ``t``)``)`\
`p_glob`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``newt``, ``function``(``t``)`` ``pred``(``m0``, ``t``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``newt``, ``truth``, type ``=`` ``"l"``, lwd ``=`` ``7``, col ``=`` ``"grey80"``, ylim ``=`` `[`range`](https://rdrr.io/r/base/range.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``truth``, ``p_dpl``, ``p_glob``)``)``,`\
`     xlab ``=`` ``"Mean annual temperature (°C)"``, ylab ``=`` ``"Carbon, 0-20 cm (kg m-3)"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``newt``, ``p_dpl``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``]``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``newt``, ``p_glob``, lwd ``=`` ``2``, col ``=`` ``pal``[``2``]``, lty ``=`` ``2``)`\
[`points`](https://rdrr.io/r/graphics/points.html)`(``temps``, `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``temps``, ``soc_true``)``, pch ``=`` ``19``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"truth"``, ``"dPL, ks from temperature"``, ``"global physics"``)``,`\
`       col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"grey80"``, ``pal``[``1``]``, ``pal``[``2``]``)``, lwd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``7``, ``2``, ``2``)``, lty ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``2``)``, bty ``=`` ``"n"``)`

![Figure 1. Carbon of the top 20 cm of a 10 kyr profile predicted for
new sites: truth, dPL with temperature, and the global-physics baseline.
Points: the fitted sites.](dpl_files/figure-html/learned-1.png)

Figure 1. Carbon of the top 20 cm of a 10 kyr profile predicted for new
sites: truth, dPL with temperature, and the global-physics baseline.
Points: the fitted sites.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

The site rates implied by the learned function:

\
`est`` ``<-`` ``m``$``estimates`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``site ``=`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``S``)``, temperature ``=`` ``temps``,`\
`                        true_ks ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%.3g"``, ``true_ks``(``temps``)``)``,`\
`                        learned_ks ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%.3g"``, ``est``$``ks``[`[`match`](https://rdrr.io/r/base/match.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``S``)``, ``est``$``site``)``]``)``)``,`\
`             row.names ``=`` ``FALSE``)`

| site | temperature | true_ks | learned_ks |
|-----:|------------:|:--------|:-----------|
|    1 |           2 | 0.00146 | 0.00146    |
|    2 |           7 | 0.00197 | 0.00197    |
|    3 |          12 | 0.00266 | 0.00266    |
|    4 |          17 | 0.00359 | 0.00359    |
|    5 |          22 | 0.00485 | 0.00485    |
|    6 |          26 | 0.00616 | 0.00617    |

## A soil with a topsoil sample

The factors do not tell all of the carbon of a soil. Where its topsoil
has been sampled,
[`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)
finds the carbon input with which the model comes near that sample, and
the prediction below follows. Here the true soil, at 12 °C, gets twice
the input of the fitted sites, and only its top 20 cm is known:

\
`profile`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``20``, ``50``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``20``, ``50``, ``100``)``, soc ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``)``)`\
`f12`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``12``)`\
`s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ks ``=`` ``true_ks``(``12``)``, I_tot ``=`` ``0.6``)``, ``g``, years ``=`` ``1e4``, steps ``=`` ``20``, forcing ``=`` ``f12``)`\
`true_soc`` ``<-`` ``num``(`[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``s``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``profile``, ``g``)``)``$``soc``)`\
`profile``$``soc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``true_soc``[``1``]``, ``NA``, ``NA``)`\
`input`` ``<-`` `[`pg_topsoil_input`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)`(``m``, ``profile``, ``g``, age ``=`` ``1e4``, covariates ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``12``)``,`\
`                          initial_clay ``=`` ``100``, forcing ``=`` ``f12``)`\
`say`` ``<-`` ``function``(``fixed`` ``=`` ``NULL``)`` ``{`\
`  `[`pg_predict_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)`(``m``, ``profile``, ``g``, age ``=`` ``1e4``, covariates ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``12``)``, initial_clay ``=`` ``100``,`\
`                 forcing ``=`` ``f12``, vars ``=`` ``"soc"``, fixed ``=`` ``fixed``)``$``pred_soc`\
`}`\
[`round`](https://rdrr.io/r/base/Round.html)`(``input``, ``2``)`\
`#> [1] 0.47`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``depth ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"0-20"``, ``"20-50"``, ``"50-100"``)``, truth ``=`` ``true_soc``` , `factors alone`  ```=`` ``say``(``)``,`\
``                         `with the topsoil`  ```=`` ``say``(`[`list`](https://rdrr.io/r/base/list.html)`(``I_tot ``=`` ``input``)``)``, check.names ``=`` ``FALSE``)``, digits ``=`` ``2``)`

| depth  |  truth | factors alone | with the topsoil |
|:-------|-------:|--------------:|-----------------:|
| 0-20   | 112.19 |         56.06 |            88.75 |
| 20-50  |  37.57 |         18.77 |            29.71 |
| 50-100 |   2.63 |          1.32 |             2.08 |

The input goes only part of the way to 0.6, because a horizon is not
taken as exact: `sigma` is the error allowed for it and `input_sd` how
much the input may differ between soils. On the KSSL pedons of the
regional experiment below, left out of the fits, a sample of the
horizons above 30 cm took the error of the carbon below 30 cm from 0.82
to 0.74 (log). An input is the simplest reading of such an error, not a
measurement of it.

With more than one horizon in the sample, only the lowest of each
profile is used, because it tells more of the subsoil than those above
it. The horizons above it are then simulated with a larger error, so
keep their measured carbon. `horizons = "all"` gives all of them the
same weight.

Where the fit has carbon held by the clay (`f_min`, as the regional
one), add `n_min = 1` to `fixed` in both functions. The fit gave every
soil the same input, so it could not tell a clay that is full from one
with room, and a full clay takes up nothing of a larger input. With
`n_min = 1` the capacity of the clay follows the input. On the same
pedons this took the error below 30 cm from 0.74 to 0.71.

## Real data: five USGS chronosequences

The M5 milestone learned `ks`, `kw`, `kd` and `D0` from mean annual
temperature and log precipitation on the five non-calcareous USGS
chronosequences (-3.8 to 16.7 °C, 300 to 1375 mm), and validated by
leaving one chronosequence out: every profile of the held-out site is
predicted from its climate and ages alone. Root mean squared log error
of clay, from `design/m5-results.md`:

| Held-out site | Profiles | dPL | dPL, strong prior | dPL, site deviations | Global physics | Chronofunction |
|----|----|----|----|----|----|----|
| Colorado alpine | 8 | 2.260 | 2.241 | 1.000 | 0.718 | 0.911 |
| Cowlitz River | 11 | 2.625 | 2.369 | 1.094 | 0.960 | 3.608 |
| Honcut | 19 | 1.005 | 0.510 | 0.473 | 0.493 | 7.622 |
| Merced | 24 | 0.732 | 0.728 | 0.804 | 0.701 | 1.210 |
| Ventura | 9 | 0.346 | 0.331 | 0.359 | 0.353 | 1.078 |

Five sites are too few to learn a climate function: the global-physics
model, in which climate acts only through Arrhenius and percolation, is
as good or better at every held-out site, and both beat the pooled
chronofunction, which cannot extrapolate. The method is built to scale
to thousands of profiles (KSSL), where the function has data to learn
from.

## Latent ages

Rates and time trade off
([`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)):
a profile twice as old with half the rates looks much the same. Where
the ages are not dated, `pg_fit_dpl(fit_age = TRUE)` estimates the age
\\(t_b\\) of each profile with the rates, under a Gaussian prior on its
logarithm, centred on `age` with sd `age_sd`:

\\\[ \mathcal{L} = \mathcal{L}\_\mathrm{obs} +
\mathcal{L}\_\mathrm{prior}(w) + \sum_b \frac{\left(\ln t_b - \ln
t\_{b,0}\right)^2}{2\\,\sigma\_{t,b}^2} . \\\]

A profile known to a factor of two has `age_sd` = 0.7. The prior sets
the time scale; the fitted ages are returned in `$age`. `fit_age` takes
one value per profile too: dated profiles are held at their date
(`FALSE`) and the others estimated.

Only what still changes at the age of the profile can tell it. Carbon is
near equilibrium within a few thousand years, so the twin above says
nothing about an age of 20 kyr; clay keeps accumulating. Add the clay of
the horizons to the twin, hold the 2 kyr profiles at their date, give
the 20 kyr ones a prior three times too old, and learn the weathering
rate `kw` as well, with the ages fixed at the prior and with latent
ages:

\
`obs``$``clay`` ``<-`` ``h``$``clay`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``obs``)``, ``0``, ``0.05``)``)`\
`old`` ``<-`` ``ages`` ``>`` ``1e4`\
`prior`` ``<-`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``old``, ``3`` ``*`` ``ages``, ``ages``)`\
`fit_prior`` ``<-`` ``function``(``fit_age``)`` ``{`\
`  `[`pg_fit_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)`(``obs``, ``g``, age ``=`` ``prior``, site ``=`` ``site``, covariates ``=`` ``cov``, learn ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"kw"``)``,`\
`             shared ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, fit_initial ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, fit_age ``=`` ``fit_age``, age_sd ``=`` ``0.7``,`\
`             forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``[``site``]``, B ``=`` ``B``)``, steps ``=`` ``20``, sigma ``=`` ``0.05``,`\
`             iter ``=`` ``80``, lr ``=`` ``0.1``)`\
`}`\
`m_fixed`` ``<-`` ``fit_prior``(``FALSE``)`\
`m_latent`` ``<-`` ``fit_prior``(``old``)`\
`site_kw`` ``<-`` ``function``(``m``)`` `[`signif`](https://rdrr.io/r/base/Round.html)`(``m``$``estimates``$``kw``[`[`match`](https://rdrr.io/r/base/match.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``S``)``, ``m``$``estimates``$``site``)``]``, ``3``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temperature ``=`` ``temps``, true_age ``=`` ``ages``[``old``]``, prior ``=`` ``prior``[``old``]``,`\
`           fitted_age ``=`` `[`signif`](https://rdrr.io/r/base/Round.html)`(``m_latent``$``age``[``old``]``, ``3``)``, true_kw ``=`` ``num``(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``$``kw``)``,`\
`           kw_fixed_ages ``=`` ``site_kw``(``m_fixed``)``, kw_latent_ages ``=`` ``site_kw``(``m_latent``)``)`\
`#>   temperature true_age prior fitted_age true_kw kw_fixed_ages kw_latent_ages`\
`#> 1           2    20000 60000      20500   2e-05      2.49e-05       2.16e-05`\
`#> 2           7    20000 60000      21500   2e-05      2.20e-05       2.11e-05`\
`#> 3          12    20000 60000      18300   2e-05      1.94e-05       2.06e-05`\
`#> 4          17    20000 60000      18600   2e-05      1.71e-05       2.01e-05`\
`#> 5          22    20000 60000      20700   2e-05      1.51e-05       1.96e-05`\
`#> 6          26    20000 60000      20200   2e-05      1.36e-05       1.93e-05`

With latent ages the old profiles move back to about 20 kyr and `kw` is
close to the truth at every temperature. With the ages fixed at the
prior, `kw` takes a dependence on temperature that is not there: warmer
sites weather faster, so three times too much time asks for a larger
correction there. `ks`, which the carbon gives without the age, is the
same in both. The final loss falls from 708 to 144.

With one age per profile, each age also absorbs what the model does not
explain in that profile. Where the doubt is about the age of a kind of
surface rather than of each soil, `age_group` ties the ages: all latent
profiles of a group (a landform, say) share one factor on their `age`,
with the prior sd `age_sd` counted once per group. The factors are
returned in `$age_factor`. Predict a new profile of the group at its
prior age times that factor, because the rates were learned at those
ages. A group with few profiles is held only by its prior, and its
factor can run far away: look at the factors before using them.

The clay a soil starts from matters as much as its age: the model
explains only the clay gained since. The deepest horizon is a common
stand-in for the parent material, but in an old soil it has gained clay
of its own, and the soil then looks young. With `fit_clay = TRUE` the
clay of the parent material of each profile is estimated with the rates:
`initial$clay` times a factor of the region, what the covariates explain
and a deviation of the profile, with the prior sd `clay_sd` on the log
scale. `fit_clay` takes one value per profile, `FALSE` where the parent
material is known (the youngest soil of a chronosequence, for instance).
The fit returns the result in `$clay0`. A new profile starts from
[`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md),
the most probable value given its covariates, its age and the horizons
it is given.

## A regional fit on KSSL pedons

The M5 regional experiment learned `ks`, `kw`, `kd` and `D0` from
climate (mean annual temperature, log precipitation, precipitation
seasonality), relief (elevation, log slope, drainage class) and parent
material, on 1678 KSSL pedons of California, Oregon and Washington with
measured organic carbon and clay. None of them is dated: each pedon has
a log-normal age prior from its landform (2 kyr for flood plains to 200
kyr for plateaus), else its parent material. Validation is on spatial
blocks of 1 degree in five folds: every pedon of a held-out fold is
predicted from its factors and the median of its age prior. Root mean
squared log error, from `design/m5-regional-results.md` (scripts
`dev/m5r_*.R`, which need the labtaxa and WorldClim data):

| Model                              | Ages                      | SOC  | Clay |
|------------------------------------|---------------------------|------|------|
| package defaults                   | prior median              | 3.15 | 0.88 |
| M5 chronosequence dPL, transferred | prior median              | 0.99 | 0.82 |
| global physics                     | fixed at prior median     | 0.96 | 0.63 |
| dPL, linear                        | fixed at prior median     | 0.86 | 0.61 |
| dPL, linear                        | latent                    | 0.87 | 0.83 |
| dPL, network (8 hidden)            | fixed at prior median     | 0.91 | 0.61 |
| random forest, same factors        | prior median as predictor | 0.74 | 0.56 |

- Learning the rates from the factors beats both the global physics and
  the chronosequence dPL transferred to the region.
- Latent ages, one per pedon, fit the training pedons better but predict
  new pedons worse: the ages absorb what each pedon departs from the
  rates, and crowd around 10 kyr whatever the landform.
- At the dated ages of the four USGS chronosequences of the region the
  order reverses: the latent-age fits predict clay with an error of
  0.64-0.69, the fixed-age fits 0.98-1.16. Spatial prediction without
  ages and prediction at known ages each want their own fit.
- In space, a random forest on the same factors remains better. Carbon
  input is global in the model, and only SOC and clay are observed.
- In time, the order reverses. Trained on the same pedons with the log
  age as a predictor, the random forest predicts the clay of the four
  chronosequences at their dated ages (200 yr to 3 Myr) with an error of
  1.14 and the regression 1.37, against 0.64-0.69 for the process models
  with latent ages; for carbon, near equilibrium within centuries, the
  forest stays slightly ahead (0.71 against 0.74). A statistical model
  predicts soils like those it was trained on; the process model
  predicts the soil at an age none of them has
  (`dev/m5r_chrono_baselines.R`).

## References

Tsai, W.-P., Feng, D., Pan, M., Beck, H., Lawson, K., Yang, Y., Liu, J.,
Shen, C. (2021). From calibration to parameter learning: harnessing the
scaling effects of big data in geoscientific modeling. Nature
Communications 12, 5988.
