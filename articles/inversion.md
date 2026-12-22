# Fitting rates to measured profiles

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``, ``"#56B4E9"``)`

Functions covered:
[`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md),
[`pg_horizon_weights()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md),
[`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md),
[`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md),
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md),
[`pg_predict_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md),
[`pg_cv_chronosequence()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md),
and the data sets `usgs1590_profiles`, `usgs1590_horizons` and
`usgs1590_clay_minerals`.

## The data: USGS chronosequences

A chronosequence is a set of soils on the same parent material and
climate whose surfaces have independently dated ages. It is the natural
anchor of the model, which cannot tell rate from time on its own
([`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)).
The package ships the USGS Bulletin 1590 data release (Rogness et
al. 2024, CC0): profiles, horizons and clay mineralogy of western US
chronosequences.

\
`pr`` ``<-`` ``usgs1590_profiles`\
`hz`` ``<-`` ``usgs1590_horizons`\
`cs`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`split`](https://rdrr.io/r/base/split.html)`(``pr``, ``pr``$``chronosequence``)``, ``function``(``d``)`` ``{`\
`  `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``chronosequence ``=`` ``d``$``chronosequence``[``1``]``, profiles ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``d``)``,`\
`             horizons ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``hz``$``profile_id`` `[`%in%`](https://rdrr.io/r/base/match.html)` ``d``$``profile_id``)``,`\
`             ages_kyr ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%g - %g"``, `[`min`](https://rdrr.io/r/base/Extremes.html)`(``d``$``age``)`` ``/`` ``1000``, `[`max`](https://rdrr.io/r/base/Extremes.html)`(``d``$``age``)`` ``/`` ``1000``)``,`\
`             MAT_C ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``stats``::`[`median`](https://rdrr.io/r/stats/median.html)`(``d``$``mat``)``, ``1``)``, MAP_mm ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``stats``::`[`median`](https://rdrr.io/r/stats/median.html)`(``d``$``map``)``)``,`\
`             parent ``=`` ``d``$``parent_material``[``1``]``)`\
`}``)``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``cs``, row.names ``=`` ``FALSE``,`\
`             col.names ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Chronosequence"``, ``"Profiles"``, ``"Horizons"``, ``"Ages (kyr)"``,`\
`                           ``"MAT (°C)"``, ``"MAP (mm)"``, ``"Parent material"``)``)`

| Chronosequence | Profiles | Horizons | Ages (kyr) | MAT (°C) | MAP (mm) | Parent material |
|:---|---:|---:|:---|---:|---:|:---|
| Basin | 11 | 78 | 7 - 2000 | 8.0 | 370 | igneous intrusive |
| Colorado alpine gneiss | 8 | 27 | 0.3 - 11 | -3.8 | 1020 | metamorphic |
| Cowlitz River | 11 | 66 | 0.25 - 1200 | 10.6 | 1375 | igneous extrusive |
| Honcut | 19 | 163 | 0.6 - 1600 | 16.7 | 570 | sedimentary-clastics |
| Kane fan | 13 | 78 | 5 - 585 | 7.2 | 165 | sedimentary-clastics |
| Merced | 24 | 151 | 0.2 - 3000 | 16.0 | 300 | igneous intrusive |
| Mountain-front | 10 | 61 | 7 - 2000 | 5.6 | 640 | igneous intrusive |
| Transition | 14 | 88 | 7 - 2000 | 8.3 | 400 | igneous intrusive |
| Ventura | 9 | 53 | 0.7 - 80 | 15.0 | 360 | sedimentary-clastics |

## From percentages to stocks

The model works in kg m⁻³ of fine earth.
[`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)
converts mass percentages with the bulk density and the coarse
fragments:

\\\[ x\\ \[\mathrm{kg\\,m^{-3}}\] = \frac{x\\ \[\\%\]}{100}\cdot
\mathrm{BD}\\ \[\mathrm{g\\,cm^{-3}}\]\cdot 1000 \cdot \left(1 -
\frac{\mathrm{coarse}\\ \[\\%\]}{100}\right). \\\]

Missing bulk densities are filled with the profile median, then the
chronosequence median, and flagged.

\
`ven`` ``<-`` ``pr``[``pr``$``chronosequence`` ``==`` ``"Ventura"``, ``]`\
`ven`` ``<-`` ``ven``[`[`order`](https://rdrr.io/r/base/order.html)`(``ven``$``age``)``, ``]`\
`h`` ``<-`` ``hz``[``hz``$``profile_id`` `[`%in%`](https://rdrr.io/r/base/match.html)` ``ven``$``profile_id``, ``]`\
`h`` ``<-`` `[`pg_harmonize`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)`(``h``, profile ``=`` ``"profile_id"``, oc ``=`` ``"oc_pct"``, clay ``=`` ``"clay_pct"``,`\
`                  bd ``=`` ``"bd"``, coarse ``=`` ``"coarse_pct"``)`\
`h`` ``<-`` ``h``[``h``$``top`` ``<`` ``300``, ``]`\
`h``$``bottom`` ``<-`` `[`pmin`](https://rdrr.io/r/base/Extremes.html)`(``h``$``bottom``, ``300``)`\
`h``$``profile`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``h``$``profile_id``, ``ven``$``profile_id``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`head`](https://rdrr.io/r/utils/head.html)`(``h``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"profile"``, ``"hzn"``, ``"top"``, ``"bottom"``, ``"oc_pct"``, ``"clay_pct"``, ``"bd"``,`\
`                        ``"soc"``, ``"clay"``)``]``)``, digits ``=`` ``2``)`

|     | profile | hzn  | top | bottom | oc_pct | clay_pct |   bd |   soc |   clay |
|:----|--------:|:-----|----:|-------:|-------:|---------:|-----:|------:|-------:|
| 713 |       3 | A11  |   0 |     17 |   2.32 |     20.4 | 1.40 | 32.48 | 285.60 |
| 714 |       3 | A12  |  17 |     53 |   1.17 |     20.6 | 1.40 | 16.38 | 288.40 |
| 715 |       3 | A13  |  53 |     82 |   0.61 |     18.7 | 1.38 |  8.42 | 258.06 |
| 716 |       3 | A+C  |  82 |    120 |   0.45 |     16.5 | 1.32 |  5.94 | 217.80 |
| 717 |       3 | C1ca | 120 |    160 |   0.24 |     18.0 | 1.52 |  3.65 | 273.60 |
| 718 |       1 | A    |   0 |      5 |   2.74 |     18.1 | 1.34 | 36.72 | 242.54 |

## Comparing a simulation with horizons

Observed horizons have arbitrary depths; the model has fixed layers. The
simulated value of a horizon is the mean of the layers it overlaps,
weighted by the overlap:

\\\[ \hat x_h = \sum_i W\_{hi}\\, x_i, \qquad W\_{hi} =
\frac{\left\|\[t_h, b_h\] \cap \[z\_{i-1}, z_i\]\right\|}{b_h - t_h} .
\\\]

This respects the measurement support, like the equal-area spline, and
is linear, so it is differentiable and cheap.
[`pg_horizon_weights()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md)
builds \\(W\\):

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`W`` ``<-`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(`[`pg_horizon_weights`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md)`(``g``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.17``, ``0.53``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``0.17``, ``0.53``, ``0.82``)``)``)`\
[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``W``)`\
`#> [1] 1 1 1`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`barplot`](https://rdrr.io/r/graphics/barplot.html)`(``W``, beside ``=`` ``TRUE``, col ``=`` ``pal``[``1``:``3``]``, border ``=`` ``NA``, names.arg ``=`` ``g``$``top`` ``*`` ``100``,`\
`        xlab ``=`` ``"Top of layer (cm)"``, ylab ``=`` ``"Weight"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"0-17 cm"``, ``"17-53 cm"``, ``"53-82 cm"``)``, fill ``=`` ``pal``[``1``:``3``]``, bty ``=`` ``"n"``, border ``=`` ``NA``)`

![Figure 1. Weights of the 5-cm layers in three observed horizons. Each
row sums to one; layers cut by a horizon boundary count with the share
they overlap.](inversion_files/figure-html/weights-1.png)

Figure 1. Weights of the 5-cm layers in three observed horizons. Each
row sums to one; layers cut by a horizon boundary count with the share
they overlap.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

[`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
builds the weights and the observed values once;
[`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)
applies them to a simulation:

\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``)``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``17``, ``53``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``17``, ``53``, ``82``)``,`\
`                  soc ``=`` ``NA``, clay ``=`` ``NA``)`\
`d`` ``<-`` `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, ``g``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``2e4``, steps ``=`` ``50``)`\
[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sim``, ``d``)``, ``num``)`\
`#> $soc`\
`#> [1] 40.890361 12.634235  1.084072`\
`#> `\
`#> $clay`\
`#> [1]  78.11520  99.34606 163.16779`

## Fitting: a twin experiment

[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
finds the maximum a posteriori parameters by gradient descent (Adam).
The loss is the squared error of the log observations, with an
observation error \\(\sigma\\), plus Gaussian priors on the
unconstrained parameters:

\\\[ \mathcal{L}(u) = \sum\_{h,v} \frac{\left(\ln y\_{hv} - \ln \hat
y\_{hv}(u)\right)^2}{2\sigma^2} + \sum_k \frac{(u_k -
u\_{k,0})^2}{2\\,\sigma\_\mathrm{prior}^2}. \\\]

Parameters in `fit` are shared by all profiles; those in `local` are one
per profile (with `fit_age = TRUE`, so is the age). `fit_initial` adds
the parent material (initial clay and primary minerals) as shared
unknowns.

Before real data, a twin experiment: simulate profiles with known rates,
add 5 % noise, and recover the rates from a wrong start.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``5e3``, ``2e4``, ``1e5``)`\
`truth`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``ks ``=`` ``0.003``, kw ``=`` ``4e-5``, kd ``=`` ``2e-4``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`do.call`](https://rdrr.io/r/base/do.call.html)`(``pg_params``, `[`c`](https://rdrr.io/r/base/c.html)`(``truth``, B ``=`` ``4``)``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``20``)`\
`obs`` ``<-`` `[`expand.grid`](https://rdrr.io/r/base/expand.grid.html)`(``top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``10``, ``30``, ``60``, ``100``)``, profile ``=`` ``1``:``4``)`\
`obs``$``bottom`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``10``, ``30``, ``60``, ``100``, ``150``)``[`[`match`](https://rdrr.io/r/base/match.html)`(``obs``$``top``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``10``, ``30``, ``60``, ``100``)``)``]`\
`pred`` ``<-`` `[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sim``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(`[`transform`](https://rdrr.io/r/base/transform.html)`(``obs``, soc ``=`` ``NA``, clay ``=`` ``NA``)``, ``g``)``)`\
[`set.seed`](https://rdrr.io/r/base/Random.html)`(``1``)`\
`obs``$``soc`` ``<-`` ``num``(``pred``$``soc``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``obs``)``, ``0``, ``0.05``)``)`\
`obs``$``clay`` ``<-`` ``num``(``pred``$``clay``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(`[`rnorm`](https://rdrr.io/r/stats/Normal.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``obs``)``, ``0``, ``0.05``)``)`\
`fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``obs``, ``g``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"kw"``, ``"kd"``)``, age ``=`` ``ages``, steps ``=`` ``20``, sigma ``=`` ``0.05``,`\
`              iter ``=`` ``60``, lr ``=`` ``0.1``)`\
`est`` ``<-`` ``fit``$``estimates``[``1``, `[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"kw"``, ``"kd"``)``]`\
`start`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``num``(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``$``ks``)``, ``num``(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``$``kw``)``, ``num``(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``$``kd``)``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``parameter ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(``truth``)``, truth ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%.3g"``, `[`unlist`](https://rdrr.io/r/base/unlist.html)`(``truth``)``)``,`\
`                        start ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%.3g"``, ``start``)``, estimate ``=`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%.3g"``, `[`unlist`](https://rdrr.io/r/base/unlist.html)`(``est``)``)``)``,`\
`             row.names ``=`` ``FALSE``)`

| parameter | truth  | start  | estimate |
|:----------|:-------|:-------|:---------|
| ks        | 0.003  | 0.004  | 0.00295  |
| kw        | 4e-05  | 2e-05  | 4e-05    |
| kd        | 0.0002 | 0.0003 | 0.000197 |

\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``fit``$``loss``, type ``=`` ``"l"``, log ``=`` ``"y"``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``]``, xlab ``=`` ``"Iteration"``, ylab ``=`` ``"Loss"``)`

![Figure 2. Loss against iteration of the twin
experiment.](inversion_files/figure-html/loss-1.png)

Figure 2. Loss against iteration of the twin experiment.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

Steps of the twin are coarse (20 per profile) to keep this vignette
fast; real fits use 50 or more.
[`pg_predict_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)
simulates new horizons with the fitted parameters, at any age:

\
`new`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``30``, ``60``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``30``, ``60``, ``100``)``, soc ``=`` ``NA``, clay ``=`` ``NA``)`\
[`pg_predict_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)`(``fit``, ``new``, ``g``, age ``=`` ``5e4``)`\
`#>   profile top bottom soc clay   pred_soc pred_clay`\
`#> 1       1   0     30  NA   NA 43.6526208  112.4854`\
`#> 2       1  30     60  NA   NA  8.2495314  149.4489`\
`#> 3       1  60    100  NA   NA  0.6991621  262.8714`

## Real data: the Ventura chronosequence

Marine terraces on the California coast, 0.7 to 80 kyr. The M4 milestone
fitted seven shared rates and the parent material of each USGS
chronosequence with this call (2000 iterations, about 20 minutes, so not
run here):

\
`fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``h``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``3``, ``0.05``)``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lambda"``, ``"zb"``, ``"D0"``, ``"ks"``, ``"kw"``, ``"kd"``, ``"phi"``)``,`\
`              age ``=`` ``ven``$``age``, initial ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay ``=`` ``192``, primary ``=`` ``300``)``,`\
`              fit_initial ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"clay"``, ``"primary"``)``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` ``0.3``, B ``=`` ``9``)``,`\
`              steps ``=`` ``50``, sigma ``=`` ``0.15``, lr ``=`` ``0.05``, iter ``=`` ``2000``)`

The fitted values, from `design/m4-results.md`:

| Chronosequence | lambda | zb | D0 | ks | kw | kd | phi | Initial clay | Initial primary |
|----|----|----|----|----|----|----|----|----|----|
| Cowlitz River | 0.349 | 1.30 | 2.33e-6 | 0.00279 | 1.33e-5 | 3.99e-4 | 18.3 | 24.9 | 1337 |
| Honcut | 1.031 | 0.84 | 2.55e-6 | 0.00348 | 4.87e-6 | 7.44e-5 | 4.9 | 240.0 | 945 |
| Merced | 0.839 | 2.54 | 3.73e-6 | 0.00609 | 1.18e-5 | 1.35e-4 | 3.2 | 51.8 | 769 |
| Ventura | 0.710 | 0.018 | 1.54e-5 | 0.00307 | 3.03e-5 | 8.71e-5 | 19.5 | 206.4 | 826 |

Simulating Ventura with its values and comparing with the measured
horizons:

\
`g3`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``3``, ``0.05``)`\
`B`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``ven``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``lambda ``=`` ``0.710``, zb ``=`` ``0.0179``, D0 ``=`` ``1.54e-5``, ks ``=`` ``0.00307``, kw ``=`` ``3.03e-5``,`\
`               kd ``=`` ``8.71e-5``, phi ``=`` ``19.49``, B ``=`` ``B``)`\
`sv`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g3``, years ``=`` ``ven``$``age``, steps ``=`` ``50``,`\
`                  forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` ``0.3``, B ``=`` ``B``)``,`\
`                  state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g3``, clay ``=`` ``206.4``, primary ``=`` ``826``, B ``=`` ``B``)``)`\
`sh`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sv``, spc ``=`` ``FALSE``)`\
`show`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(`[`unique`](https://rdrr.io/r/base/unique.html)`(``ven``$``age``)``, ``ven``$``age``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, `[`length`](https://rdrr.io/r/base/length.html)`(``show``)``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``0.6``, ``2``, ``0.6``)``, oma ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``3.6``, ``0``, ``0``)``, las ``=`` ``1``)`\
`for`` ``(``v`` ``in`` `[`c`](https://rdrr.io/r/base/c.html)`(``"clay"``, ``"soc"``)``)`` ``{`\
`  ``for`` ``(``k`` ``in`` ``show``)`` ``{`\
`    ``o`` ``<-`` ``h``[``h``$``profile`` ``==`` ``k`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``h``[[``v``]``]``)``, ``]`\
`    ``s`` ``<-`` ``sh``[``sh``$``id`` ``==`` `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"p%03d"``, ``k``)``, ``]`\
`    ``xmax`` ``<-`` `[`max`](https://rdrr.io/r/base/Extremes.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``h``[[``v``]``]``, ``sh``[[``v``]``]``)``, na.rm ``=`` ``TRUE``)`\
`    `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``xmax``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``250``, ``0``)``, yaxt ``=`` ``if`` ``(``k`` ``==`` ``show``[``1``]``)`` ``"s"`` ``else`` ``"n"``,`\
`         xlab ``=`` ``if`` ``(``v`` ``==`` ``"clay"``)`` ``"Clay (kg m-3)"`` ``else`` ``"Carbon (kg m-3)"``, ylab ``=`` ``""``,`\
`         main ``=`` ``if`` ``(``v`` ``==`` ``"clay"``)`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``ven``$``age``[``k``]`` ``/`` ``1000``, ``"kyr"``)`` ``else`` ``""``, font.main ``=`` ``1``, cex.main ``=`` ``0.95``)`\
`    `[`rect`](https://rdrr.io/r/graphics/rect.html)`(``0``, ``o``$``bottom``, ``o``[[``v``]``]``, ``o``$``top``, col ``=`` ``"grey85"``, border ``=`` ``"grey60"``)`\
`    `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``s``[[``v``]``]``, ``(``s``$``top`` ``+`` ``s``$``bottom``)`` ``/`` ``2``, lwd ``=`` ``2``, col ``=`` ``if`` ``(``v`` ``==`` ``"clay"``)`` ``pal``[``2``]`` ``else`` ``pal``[``3``]``)`\
`  ``}`\
`}`\
[`mtext`](https://rdrr.io/r/graphics/mtext.html)`(``"Depth (cm)"``, side ``=`` ``2``, outer ``=`` ``TRUE``, line ``=`` ``2.4``, las ``=`` ``0``)`

![Figure 3. Measured horizons (grey steps) and the M4 fit (lines) for
one profile of each Ventura age: clay (top) and organic carbon
(bottom).](inversion_files/figure-html/ventura-1.png)

Figure 3. Measured horizons (grey steps) and the M4 fit (lines) for one
profile of each Ventura age: clay (top) and organic carbon (bottom).

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

## Out of sample

[`pg_cv_chronosequence()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)
leaves each profile out in turn, fits the others, predicts the held-out
profile at its age, and compares with the classical chronofunction: a
per-depth linear regression of log property on log age across the
training profiles. On the twin data:

\
`cv`` ``<-`` `[`pg_cv_chronosequence`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)`(``obs``, ``ages``, ``g``, vars ``=`` ``"clay"``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"kw"``, ``"kd"``)``,`\
`                           steps ``=`` ``20``, iter ``=`` ``30``, lr ``=`` ``0.1``, sigma ``=`` ``0.05``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``cv``, digits ``=`` ``3``)`

| profile |   age | var  |   n | rmsle_model | rmsle_chronofunction |
|--------:|------:|:-----|----:|------------:|---------------------:|
|       1 | 1e+03 | clay |   5 |       0.056 |                0.331 |
|       2 | 5e+03 | clay |   5 |       0.036 |                0.096 |
|       3 | 2e+04 | clay |   5 |       0.071 |                0.289 |
|       4 | 1e+05 | clay |   5 |       0.164 |                0.491 |

On the measured chronosequences, with 1000 iterations per fold, the
mechanistic model beats the chronofunction for clay at Cowlitz River and
Ventura, ties at Merced and loses at Honcut (root mean squared log
error, lower is better):

| Chronosequence | Model, clay | Chronofunction, clay | Profiles where the model wins | Model, carbon | Chronofunction, carbon |
|----|----|----|----|----|----|
| Cowlitz River | 0.824 | 1.126 | 8 of 11 | 0.496 | 0.591 |
| Honcut | 0.404 | 0.337 | 3 of 18 | 0.590 | 0.476 |
| Merced | 0.507 | 0.506 | 11 of 23 | 0.820 | 0.753 |
| Ventura | 0.399 | 0.516 | 5 of 9 | 0.539 | 0.608 |

The chronofunction cannot extrapolate beyond the ages it was fitted on;
the model can, because its rates are physical. That is the case where it
gains most: predicting the youngest or the oldest profile.

## References

Rogness, N. P., Creamer, C. A., Harden, J. W., Lawrence, C. R., Manies,
K. L., Todd-Brown, K., White, E. L., Burke, R., Busacca, A., Dethier,
D., Reheis, M., Sarna-Wojcicki, A. M., Singer, M. (2024). Soil data
release of U.S. Geological Survey Bulletin 1590, collected across the
Western United States between 1975 and 1983. U.S. Geological Survey data
release, [doi:10.5066/P1LNNTHH](https://doi.org/10.5066/P1LNNTHH).
