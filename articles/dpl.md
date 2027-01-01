# Learning rates from soil-forming factors

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`# a tensor as an R vector or matrix`\
`num`` ``<-`` ``function``(``x``)`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``$``cpu``(``)``)`

Functions covered:
[`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)
(with latent ages, `fit_age`, and latent parent material, `fit_clay`),
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md),
[`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md),
[`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md).

Fitting one parameter set per site
([`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md))
cannot predict a site that was not fitted. Differentiable parameter
learning (dPL; Tsai et al. 2021; review in Shen et al. 2023) replaces
per-site rates by functions of the soil-forming factors, fitted jointly
to all sites through the simulator. A new site then needs only its
covariates, its ages and a young profile for its parent material.

## The model

The unconstrained value \\(u_k\\) of each learned parameter is a
function of standardised site covariates \\(x\\) (for example mean
annual temperature and log precipitation):

\\\[ u_k(\mathrm{site}) = u\_{k,0} + g_k(x\_\mathrm{site};\\,w) +
\delta_k(\mathrm{site}), \\\]

\\\[ g(x) = \begin{cases} x^\top W & \text{linear, } \mathtt{hidden} =
0\\\\ \tanh\\!\left(x^\top W_1 + b_1\right) W_2 & \text{network, }
\mathtt{hidden} \> 0. \end{cases} \\\]

The linear form has interpretable slopes. The optional site deviations
\\(\delta_k \sim N(0, \sigma\_\mathrm{site}^2)\\), which sum to zero
over the sites, absorb what the covariates do not explain. Gaussian
priors on the intercepts and weights (and on the parent material, when
`fit_initial` fits it) shrink the function toward no climate effect:

\\\[ \mathcal{L} = \sum\_{h,v} \frac{\left(\ln \hat y\_{hv} - \ln
y\_{hv}\right)^2}{2\\,\sigma_v^2} + \sum_k \frac{(u\_{k,0} -
u_k^\mathrm{start})^2}{2\\,\sigma\_\mathrm{prior}^2} + \sum_j
\frac{w_j^2}{2\\,\sigma_w^2} + \sum\_{k,\\,\mathrm{site}}
\frac{\delta_k(\mathrm{site})^2}{2\\,\sigma\_{\mathrm{site},k}^2} . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(x\\) | covariates of the site, centred and divided by their sd | 1 | `covariates` |
| \\(y\_{hv}, \hat y\_{hv}\\) | variable \\(v\\) of horizon \\(h\\), measured and simulated | kg m⁻³ | from `obs` |
| \\(\sigma_v\\) | error of the observations, `sigma` | log units | 0.1 |
| \\(\sigma\_\mathrm{prior}\\) | prior of the intercepts, `prior_sd` | log or logit | 2 |
| \\(\sigma_w\\) | prior of the weights \\(w = (W)\\) or \\((W_1, W_2)\\), `weight_sd` | log or logit | 1 |
| \\(\sigma\_\mathrm{site}\\) | prior of the site deviations, `site_sd` | log or logit | no deviations |

Symbols. {.table .table .pedo}

The sum runs over all profiles of all sites, and gradients flow from
every horizon back to the weights \\(w\\) through the simulator. Climate
also acts through the physics: temperature in the Arrhenius factor of
weathering, percolation in illuviation and leaching. The network learns
only what the physics leaves out.

## A twin experiment

Six sites from 2 to 26 °C. The slow-carbon decay rate depends on
temperature,

\\\[ k_s(T) = 0.003\\; e^{\\,0.06\\,(T - 14)}\\ \mathrm{yr}^{-1}, \qquad
Q\_{10} = e^{0.6} \approx 1.8, \\\]

which the model’s physics does not know; each site has two profiles, 2
and 20 kyr old.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`temps`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``7``, ``12``, ``17``, ``22``, ``26``)`\
`S`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)`\
`true_ks`` ``<-`` ``function``(``t``)`` ``0.003`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``0.06`` ``*`` ``(``t`` ``-`` ``14``)``)`\
`site`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(``S``)``, each ``=`` ``2``)`\
`ages`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``2e3``, ``2e4``)``, ``S``)`\
`B`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``site``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ks ``=`` ``true_ks``(``temps``[``site``]``)``, B ``=`` ``B``)``, ``g``, years ``=`` ``ages``,`\
`                   steps ``=`` ``20``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``[``site``]``, B ``=`` ``B``)``)`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`match`](https://rdrr.io/r/base/match.html)`(``h``$``id``, `[`unique`](https://rdrr.io/r/base/unique.html)`(``h``$``id``)``)``, top ``=`` ``h``$``top``, bottom ``=`` ``h``$``bottom``,`\
`                  soc ``=`` ``h``$``soc``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``2``)`\
`obs``$``soc`` ``<-`` ``obs``$``soc`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``obs``)``, ``0``, ``0.05``)``)`\
`cov`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``temps``)`\
`m`` ``<-`` `[`pg_fit_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md)`(``obs``, ``g``, age ``=`` ``ages``, site ``=`` ``site``, covariates ``=`` ``cov``, learn ``=`` ``"ks"``,`\
`                shared ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, fit_initial ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``,`\
`                forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``[``site``]``, B ``=`` ``B``)``, steps ``=`` ``20``,`\
`                sigma ``=`` ``0.05``, iter ``=`` ``80``, lr ``=`` ``0.1``)`\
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
`                 forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``[``site``]``, B ``=`` ``B``)``, steps ``=`` ``20``,`\
`                 sigma ``=`` ``0.05``, iter ``=`` ``80``, lr ``=`` ``0.1``)`

[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
predicts a new site from its covariates: here the carbon of a 10 kyr
profile at a range of temperatures, none of them fitted.

\
`newt`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0``, ``30``, by ``=`` ``3``)`\
`new`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` ``0``, bottom ``=`` ``20``, soc ``=`` ``NA``)`\
`pred`` ``<-`` ``function``(``model``, ``t``)`` ``{`\
`  `[`pg_predict_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)`(``model``, ``new``, ``g``, age ``=`` ``1e4``, covariates ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``t``)``,`\
`                 initial_clay ``=`` ``100``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``t``)``,`\
`                 vars ``=`` ``"soc"``)``$``pred_soc`\
`}`\
`soc_true`` ``<-`` ``function``(``t``)`` ``{`\
`  ``s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ks ``=`` ``true_ks``(``t``)``)``, ``g``, years ``=`` ``1e4``, steps ``=`` ``20``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``t``)``)`\
`  ``num``(`[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``s``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``new``, ``g``)``)``$``soc``)`\
`}`\
`truth`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``newt``, ``soc_true``)`\
`p_dpl`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``newt``, ``function``(``t``)`` ``pred``(``m``, ``t``)``)`\
`p_glob`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``newt``, ``function``(``t``)`` ``pred``(``m0``, ``t``)``)`

![Figure 1. The learned rate and the carbon it predicts, against the
truth.](dpl_files/figure-html/learned-figure-1.png)

Figure 1. The learned rate and the carbon it predicts, against the
truth.

| Site | Temperature (°C) | True `ks` (10⁻³ yr⁻¹) | dPL (10⁻³ yr⁻¹) | One rate for all (10⁻³ yr⁻¹) |
|---:|---:|---:|---:|---:|
| 1 | 2 | 1.46 | 1.46 | 3.06 |
| 2 | 7 | 1.97 | 1.97 | 3.06 |
| 3 | 12 | 2.66 | 2.66 | 3.06 |
| 4 | 17 | 3.59 | 3.59 | 3.06 |
| 5 | 22 | 4.85 | 4.85 | 3.06 |
| 6 | 26 | 6.16 | 6.17 | 3.06 |

Decay rate at the six sites. {.table .table .pedo}

## A soil with a topsoil sample

The factors do not tell all of the carbon of a soil. Where its topsoil
has been sampled,
[`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)
finds the carbon input \\(I\\) with which the model comes near that
sample, and the prediction below follows:

\\\[ \hat I = \arg\min_I\\ \sum_h \frac{\left(\ln \hat y_h(I) - \ln
y_h\right)^2}{\sigma^2} + \frac{\left(\ln I - \ln
I_0\right)^2}{\sigma_I^2}, \\\]

with \\(I_0\\) the input of the fit, \\(\sigma\\) (`sigma`, 0.5) the
error allowed for a horizon and \\(\sigma_I\\) (`input_sd`, 0.7) how
much the input may differ between soils. Here the true soil, at 12 °C,
gets twice the input of the fitted sites (0.6 instead of 0.3 kg C m⁻²
yr⁻¹), and only its top 20 cm is known:

\
`profile`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``20``, ``50``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``20``, ``50``, ``100``)``,`\
`                      soc ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``)``)`\
`f12`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``12``)`\
`s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``ks ``=`` ``true_ks``(``12``)``, I_tot ``=`` ``0.6``)``, ``g``, years ``=`` ``1e4``, steps ``=`` ``20``,`\
`                 forcing ``=`` ``f12``)`\
`true_soc`` ``<-`` ``num``(`[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``s``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``profile``, ``g``)``)``$``soc``)`\
`profile``$``soc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``true_soc``[``1``]``, ``NA``, ``NA``)`\
`input`` ``<-`` `[`pg_topsoil_input`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)`(``m``, ``profile``, ``g``, age ``=`` ``1e4``, covariates ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``12``)``,`\
`                          initial_clay ``=`` ``100``, forcing ``=`` ``f12``)`\
`say`` ``<-`` ``function``(``fixed`` ``=`` ``NULL``)`` ``{`\
`  `[`pg_predict_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)`(``m``, ``profile``, ``g``, age ``=`` ``1e4``, covariates ``=`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``12``)``,`\
`                 initial_clay ``=`` ``100``, forcing ``=`` ``f12``, vars ``=`` ``"soc"``, fixed ``=`` ``fixed``)``$``pred_soc`\
`}`\
[`round`](https://rdrr.io/r/base/Round.html)`(``input``, ``2``)`\
`#> [1] 0.47`

| Depth (cm) | Truth (kg m⁻³) | Factors alone (kg m⁻³) | With the topsoil (kg m⁻³) | Error, factors alone (%) | Error, with the topsoil (%) |
|:---|---:|---:|---:|---:|---:|
| 0 to 20 (sampled) | 112.19 | 56.06 | 88.75 | -50 | -21 |
| 20 to 50 | 37.57 | 18.77 | 29.71 | -50 | -21 |
| 50 to 100 | 2.63 | 1.32 | 2.08 | -50 | -21 |

Carbon with and without the topsoil sample. {.table .table .pedo}

The input goes only part of the way to 0.6, because a horizon is not
taken as exact. On the KSSL pedons of the regional experiment below,
left out of the fits, a sample of the horizons above 30 cm took the
error of the carbon below 30 cm from 0.82 to 0.74 (log). An input is the
simplest reading of such an error, not a measurement of it.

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
(RMSLE) of clay, from `design/m5-results.md`:

| Held-out site | Profiles | dPL | dPL, strong prior | dPL, site deviations | Global physics | Chronofunction |
|:---|---:|---:|---:|---:|---:|---:|
| Colorado alpine | 8 | 2.260 | 2.241 | 1.000 | 0.718 | 0.911 |
| Cowlitz River | 11 | 2.625 | 2.369 | 1.094 | 0.960 | 3.608 |
| Honcut | 19 | 1.005 | 0.510 | 0.473 | 0.493 | 7.622 |
| Merced | 24 | 0.732 | 0.728 | 0.804 | 0.701 | 1.210 |
| Ventura | 9 | 0.346 | 0.331 | 0.359 | 0.353 | 1.078 |

Clay of held-out chronosequences (RMSLE). {.table .table .pedo}

![Figure 2. Clay error at five held-out sites, by
method.](dpl_files/figure-html/m5-figure-1.png)

Figure 2. Clay error at five held-out sites, by method.

The global-physics model, in which climate acts only through Arrhenius
and percolation, is better than dPL at three held-out sites and within
0.03 of the best dPL at Honcut and Ventura; it beats the pooled
chronofunction, which cannot extrapolate, at all five. The method is
built to scale to thousands of profiles (KSSL), where the function has
data to learn from.

## Latent ages

Rates and time trade off
([`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)):
a profile twice as old with half the rates looks much the same. Where
the ages are not dated, `pg_fit_dpl(fit_age = TRUE)` estimates the age
\\(t_b\\) of each profile with the rates, under a Gaussian prior on its
logarithm, centred on `age` (\\(t\_{b,0}\\)) with sd `age_sd`
(\\(\sigma\_{t,b}\\)):

\\\[ \mathcal{L}\_\mathrm{latent} = \mathcal{L} + \sum_b \frac{\left(\ln
t_b - \ln t\_{b,0}\right)^2}{2\\,\sigma\_{t,b}^2} . \\\]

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
`             shared ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, fit_initial ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, fit_age ``=`` ``fit_age``,`\
`             age_sd ``=`` ``0.7``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``temps``[``site``]``, B ``=`` ``B``)``, steps ``=`` ``20``,`\
`             sigma ``=`` ``0.05``, iter ``=`` ``80``, lr ``=`` ``0.1``)`\
`}`\
`m_fixed`` ``<-`` ``fit_prior``(``FALSE``)`\
`m_latent`` ``<-`` ``fit_prior``(``old``)`

| Temperature (°C) | True age (kyr) | Prior age (kyr) | Fitted age (kyr) | True `kw` (10⁻⁵ yr⁻¹) | `kw`, ages fixed (10⁻⁵ yr⁻¹) | `kw`, ages latent (10⁻⁵ yr⁻¹) |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 20 | 60 | 20.5 | 2 | 2.49 | 2.16 |
| 7 | 20 | 60 | 21.5 | 2 | 2.20 | 2.11 |
| 12 | 20 | 60 | 18.3 | 2 | 1.94 | 2.06 |
| 17 | 20 | 60 | 18.6 | 2 | 1.71 | 2.01 |
| 22 | 20 | 60 | 20.7 | 2 | 1.51 | 1.96 |
| 26 | 20 | 60 | 20.2 | 2 | 1.36 | 1.93 |

Ages and weathering rates of the twin. {.table .table .pedo}

![Figure 3. Latent ages undo a prior that is three times too
old.](dpl_files/figure-html/latent-figure-1.png)

Figure 3. Latent ages undo a prior that is three times too old.

With latent ages the old profiles move back to about 20 kyr and `kw` is
close to the truth at every temperature. With the ages fixed at the
prior, `kw` takes a dependence on temperature that is not there: warmer
sites weather faster, so three times too much time asks for a larger
correction there. `ks`, which the carbon gives without the age, is the
same in both. The final loss falls from 708 to 144.

With one age per profile, each age also absorbs what the model does not
explain in that profile. Where the doubt is about the age of a kind of
surface rather than of each soil, `age_group` ties the ages: all latent
profiles of a group \\(j\\) (a landform, say) share one factor on their
`age`, \\(t_b = t\_{b,0}\\,e^{s_j}\\), with the prior \\(s_j \sim N(0,
\sigma_t^2)\\) counted once per group. The factors are returned in
`$age_factor`. Predict a new profile of the group at its prior age times
that factor, because the rates were learned at those ages. A group with
few profiles is held only by its prior, and its factor can run far away:
look at the factors before using them.

The clay a soil starts from matters as much as its age: the model
explains only the clay gained since. The deepest horizon is a common
stand-in for the parent material, but in an old soil it has gained clay
of its own, and the soil then looks young. With `fit_clay = TRUE` the
clay of the parent material of each profile is estimated with the rates:
`initial$clay`, \\(c_b\\), times a factor of the region, what the
covariates explain and a deviation of the profile,

\\\[ \ln c\_{0,b} = \ln c_b + a + x_b^\top w_c + d_b, \qquad d_b \sim
N(0, \sigma_c^2), \\\]

with \\(\sigma_c\\) the argument `clay_sd` (1). `fit_clay` takes one
value per profile, `FALSE` where the parent material is known (the
youngest soil of a chronosequence, for instance). The fit returns the
result in `$clay0`. A new profile starts from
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
predicted from its factors and the median of its age prior. The errors
are from `design/m5-regional-results.md` (scripts `dev/m5r_*.R`, which
need the labtaxa and WorldClim data):

| Model | Ages | Organic carbon | Clay |
|:---|:---|---:|---:|
| Package defaults | prior median | 3.15 | 0.88 |
| Chronosequence dPL (M5), transferred | prior median | 0.99 | 0.82 |
| Global physics | fixed at prior median | 0.96 | 0.63 |
| dPL, linear | fixed at prior median | 0.86 | 0.61 |
| dPL, linear | latent | 0.87 | 0.83 |
| dPL, network (8 hidden) | fixed at prior median | 0.91 | 0.61 |
| Random forest, same factors | prior median as predictor | 0.74 | 0.56 |

Held-out pedons of the region (RMSLE). {.table .table .pedo}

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
  input is global in the model, and only organic carbon and clay are
  observed.
- In time, the order reverses. Trained on the same pedons with the log
  age as a predictor, the random forest predicts the clay of the four
  chronosequences at their dated ages (200 yr to 3 Myr) with an error of
  1.14 and the regression 1.37, against 0.64-0.69 for the process models
  with latent ages; for carbon, near equilibrium within centuries, the
  forest stays slightly ahead (0.71 against 0.74). A statistical model
  predicts soils like those it was trained on; the process model
  predicts the soil at an age none of them has
  (`dev/m5r_chrono_baselines.R`).

The arguments and checks of the fit are in the article of
[`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit_dpl.html).

## References

- Shen C, Appling AP, Gentine P, et al. (2023). Differentiable modelling
  to unify machine learning and physical models for geosciences. *Nature
  Reviews Earth & Environment* 4, 552–567.
  [doi](https://doi.org/10.1038%2Fs43017-023-00450-9)
- Tsai WP, Feng D, Pan M, et al. (2021). From calibration to parameter
  learning: harnessing the scaling effects of big data in geoscientific
  modeling. *Nature Communications* 12, 5988.
  [doi](https://doi.org/10.1038%2Fs41467-021-26107-z)
