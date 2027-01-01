# Fitting rates to measured profiles

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`# a tensor as an R vector or matrix`\
`num`` ``<-`` ``function``(``x``)`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``$``cpu``(``)``)`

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
climate whose surfaces have independently dated ages (Huggett 1998). It
is the natural anchor of the model, which cannot tell rate from time on
its own
([`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)).
The package ships the USGS Bulletin 1590 data release (Rogness et
al. 2024, CC0): profiles, horizons and clay mineralogy of western US
chronosequences.

| Chronosequence | Profiles | Horizons | Ages (kyr) | Mean temp. (°C) | Rain (mm yr⁻¹) | Parent material |
|:---|---:|---:|---:|---:|---:|:---|
| Basin | 11 | 78 | 7 to 2000 | 8.0 | 370 | igneous intrusive |
| Colorado alpine gneiss | 8 | 27 | 0.3 to 11 | -3.8 | 1020 | metamorphic |
| Cowlitz River | 11 | 66 | 0.25 to 1200 | 10.6 | 1375 | igneous extrusive |
| Honcut | 19 | 163 | 0.6 to 1600 | 16.7 | 570 | sedimentary-clastics |
| Kane fan | 13 | 78 | 5 to 585 | 7.2 | 165 | sedimentary-clastics |
| Merced | 24 | 151 | 0.2 to 3000 | 16.0 | 300 | igneous intrusive |
| Mountain-front | 10 | 61 | 7 to 2000 | 5.6 | 640 | igneous intrusive |
| Transition | 14 | 88 | 7 to 2000 | 8.3 | 400 | igneous intrusive |
| Ventura | 9 | 53 | 0.7 to 80 | 15.0 | 360 | sedimentary-clastics |

Chronosequences shipped with the package. {.table .table .pedo}

## From percentages to stocks

The model works in kg m⁻³ of fine earth.
[`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)
converts a mass percentage \\(x\_\\%\\) with the bulk density
\\(\rho_b\\) (g cm⁻³) and the coarse fragments \\(c\\) (%):

\\\[ x = \frac{x\_\\%}{100}\\; 1000\\,\rho_b \left(1 -
\frac{c}{100}\right). \\\]

A missing bulk density takes the median of its profile, then the median
of the table, and is flagged; missing coarse fragments count as none.

\
`ven`` ``<-`` ``usgs1590_profiles``[``usgs1590_profiles``$``chronosequence`` ``==`` ``"Ventura"``, ``]`\
`ven`` ``<-`` ``ven``[`[`order`](https://rdrr.io/r/base/order.html)`(``ven``$``age``)``, ``]`\
`h`` ``<-`` ``usgs1590_horizons``[``usgs1590_horizons``$``profile_id`` `[`%in%`](https://rdrr.io/r/base/match.html)` ``ven``$``profile_id``, ``]`\
`h`` ``<-`` `[`pg_harmonize`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)`(``h``, profile ``=`` ``"profile_id"``, oc ``=`` ``"oc_pct"``, clay ``=`` ``"clay_pct"``,`\
`                  bd ``=`` ``"bd"``, coarse ``=`` ``"coarse_pct"``)`\
`h`` ``<-`` ``h``[``h``$``top`` ``<`` ``300``, ``]`\
`h``$``bottom`` ``<-`` `[`pmin`](https://rdrr.io/r/base/Extremes.html)`(``h``$``bottom``, ``300``)`\
`h``$``profile`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``h``$``profile_id``, ``ven``$``profile_id``)`

| Profile | Horizon | Top (cm) | Bottom (cm) | Carbon (%) | Clay (%) | Bulk density (g cm⁻³) | Carbon (kg m⁻³) | Clay (kg m⁻³) |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|
| 3 | A11 | 0 | 17 | 2.32 | 20.4 | 1.40 | 32.48 | 285.60 |
| 3 | A12 | 17 | 53 | 1.17 | 20.6 | 1.40 | 16.38 | 288.40 |
| 3 | A13 | 53 | 82 | 0.61 | 18.7 | 1.38 | 8.42 | 258.06 |
| 3 | A+C | 82 | 120 | 0.45 | 16.5 | 1.32 | 5.94 | 217.80 |
| 3 | C1ca | 120 | 160 | 0.24 | 18.0 | 1.52 | 3.65 | 273.60 |
| 1 | A | 0 | 5 | 2.74 | 18.1 | 1.34 | 36.72 | 242.54 |

First horizons of the Ventura soils. {.table .table .pedo}

## Comparing a simulation with horizons

Observed horizons have arbitrary depths; the model has fixed layers. The
simulated value of horizon \\(h\\), from \\(t_h\\) to \\(b_h\\), is the
mean of the layers it overlaps, weighted by the overlap:

\\\[ \hat x_h = \sum_i W\_{hi}\\, x_i, \qquad W\_{hi} =
\frac{\left\|\[t_h, b_h\] \cap \[z\_{i-1}, z_i\]\right\|}{b_h - t_h},
\qquad \sum_i W\_{hi} = 1 . \\\]

This respects the measurement support, like the equal-area spline
(Bishop et al. 1999), and is linear, so it is differentiable and cheap.
[`pg_horizon_weights()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md)
builds \\(W\\);
[`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
builds it once with the observed values, and
[`pg_observe()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)
applies it to a simulation:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`W`` ``<-`` `[`pg_horizon_weights`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizon_weights.md)`(``g``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.17``, ``0.53``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.17``, ``0.53``, ``0.82``)``)`\
[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``W``)`\
`#> [1] 1 1 1`\
`obs`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1``, ``1``)``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``17``, ``53``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``17``, ``53``, ``82``)``,`\
`                  soc ``=`` ``NA``, clay ``=`` ``NA``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``2e4``, steps ``=`` ``50``)`\
`seen`` ``<-`` `[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sim``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, ``g``)``)`\
[`lapply`](https://rdrr.io/r/base/lapply.html)`(``seen``, ``num``)`\
`#> $soc`\
`#> [1] 40.890361 12.634235  1.084072`\
`#> `\
`#> $clay`\
`#> [1]  78.11520  99.34606 163.16779`

![Figure 1. A horizon sees the mean of the layers it
overlaps.](inversion_files/figure-html/weights-1.png)

Figure 1. A horizon sees the mean of the layers it overlaps.

## Fitting: a twin experiment

[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
finds the maximum a posteriori parameters by gradient descent (Adam;
Kingma and Ba 2014) on the unconstrained scale \\(u\\). The loss is the
squared error of the log observations plus Gaussian priors:

\\\[ \mathcal{L}(u) = \sum\_{h,v} \frac{\left(\ln \hat y\_{hv}(u) - \ln
y\_{hv}\right)^2}{2\\,\sigma_v^2} + \sum_k \frac{(u_k -
u\_{k,0})^2}{2\\,\sigma\_\mathrm{prior}^2}. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(y\_{hv}, \hat y\_{hv}\\) | variable \\(v\\) of horizon \\(h\\), measured and simulated | kg m⁻³ | from `obs` |
| \\(\sigma_v\\) | error of the observations, `sigma` | log units | 0.1 |
| \\(u_k\\) | parameter \\(k\\), unconstrained | log or logit | estimated |
| \\(u\_{k,0}\\) | start and centre of its prior, `start` | log or logit | [`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md) |
| \\(\sigma\_\mathrm{prior}\\) | width of the prior, `prior_sd` | log or logit | 2 |

Symbols. {.table .table .pedo}

Parameters in `fit` are shared by all profiles; those in `local` are one
per profile (with `fit_age = TRUE`, so is the age, with its own prior).
`fit_initial` adds the parent material (initial clay and primary
minerals) as shared unknowns.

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
`              iter ``=`` ``60``, lr ``=`` ``0.1``)`

| Rate | Process | Truth (yr⁻¹) | Start (yr⁻¹) | Estimate (yr⁻¹) | Error (%) |
|:---|:---|---:|---:|---:|---:|
| `ks` | Decay of the slow carbon | 0.003 | 0.004 | 0.00295 | -1.8 |
| `kw` | Weathering | 4e-05 | 2e-05 | 4e-05 | -0.1 |
| `kd` | Clay mobilisation | 0.0002 | 0.0003 | 0.000197 | -1.5 |

Rates recovered in the twin experiment. {.table .table .pedo}

![Figure 2. Sixty iterations bring three wrong rates back to the
truth.](inversion_files/figure-html/loss-1.png)

Figure 2. Sixty iterations bring three wrong rates back to the truth.

Steps of the twin are coarse (20 per profile) to keep this vignette
fast; real fits use 50 or more.
[`pg_predict_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)
simulates new horizons with the fitted parameters, at any age:

\
`new`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``30``, ``60``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``30``, ``60``, ``100``)``,`\
`                  soc ``=`` ``NA``, clay ``=`` ``NA``)`\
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
`fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``h``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``3``, ``0.05``)``, age ``=`` ``ven``$``age``,`\
`              fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"lambda"``, ``"zb"``, ``"D0"``, ``"ks"``, ``"kw"``, ``"kd"``, ``"phi"``)``,`\
`              initial ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay ``=`` ``192``, primary ``=`` ``300``)``,`\
`              fit_initial ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"clay"``, ``"primary"``)``,`\
`              forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` ``0.3``, B ``=`` ``9``)``,`\
`              steps ``=`` ``50``, sigma ``=`` ``0.15``, lr ``=`` ``0.05``, iter ``=`` ``2000``)`

The fitted values, from `design/m4-results.md`:

| Parameter                | Unit    | Cowlitz River |  Honcut |  Merced | Ventura |
|:-------------------------|:--------|--------------:|--------:|--------:|--------:|
| `lambda`                 | m       |         0.349 |   1.031 |   0.839 |   0.710 |
| `zb`                     | m       |          1.30 |    0.84 |    2.54 |   0.018 |
| `D0`                     | m² yr⁻¹ |       2.33e-6 | 2.55e-6 | 3.73e-6 | 1.54e-5 |
| `ks`                     | yr⁻¹    |       0.00279 | 0.00348 | 0.00609 | 0.00307 |
| `kw`                     | yr⁻¹    |       1.33e-5 | 4.87e-6 | 1.18e-5 | 3.03e-5 |
| `kd`                     | yr⁻¹    |       3.99e-4 | 7.44e-5 | 1.35e-4 | 8.71e-5 |
| `phi`                    | m⁻¹     |          18.3 |     4.9 |     3.2 |    19.5 |
| Initial clay             | kg m⁻³  |          24.9 |   240.0 |    51.8 |   206.4 |
| Initial primary minerals | kg m⁻³  |          1337 |     945 |     769 |     826 |

Fitted parameters of four chronosequences. {.table .table .pedo}

Simulate the nine Ventura soils with these values, each at its age, and
observe them at the measured horizons:

\
`g3`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``3``, ``0.05``)`\
`B`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``ven``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``lambda ``=`` ``0.710``, zb ``=`` ``0.0179``, D0 ``=`` ``1.54e-5``, ks ``=`` ``0.00307``, kw ``=`` ``3.03e-5``,`\
`               kd ``=`` ``8.71e-5``, phi ``=`` ``19.49``, B ``=`` ``B``)`\
`sv`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g3``, years ``=`` ``ven``$``age``, steps ``=`` ``50``,`\
`                  forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` ``0.3``, B ``=`` ``B``)``,`\
`                  state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g3``, clay ``=`` ``206.4``, primary ``=`` ``826``, B ``=`` ``B``)``)`\
`modelled`` ``<-`` `[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sv``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``h``, ``g3``)``)`

With \\(r_h = \ln \hat y_h - \ln y_h\\) over the \\(n\\) horizons with a
measurement, the fit is summarised by

\\\[ \mathrm{RMSLE} = \sqrt{\frac1n \sum_h r_h^2}, \qquad \mathrm{bias}
= \frac1n \sum_h r_h, \qquad r = \mathrm{cor}\left(\ln y,\\ \ln \hat
y\right). \\\]

An RMSLE of \\(s\\) is a typical error of a factor \\(e^{s}\\), and the
bias in per cent is \\(100\\,(e^{\mathrm{bias}} - 1)\\).

\
`fit_statistics`` ``<-`` ``function``(``y``, ``yhat``)`` ``{`\
`  ``ok`` ``<-`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``y``)`` ``&`` ``y`` ``>`` ``0`\
`  ``r`` ``<-`` `[`log`](https://rdrr.io/r/base/Log.html)`(``yhat``[``ok``]`` ``/`` ``y``[``ok``]``)`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``n ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``ok``)``, rmsle ``=`` `[`sqrt`](https://rdrr.io/r/base/MathFun.html)`(`[`mean`](https://rdrr.io/r/base/mean.html)`(``r``^``2``)``)``, bias ``=`` `[`mean`](https://rdrr.io/r/base/mean.html)`(``r``)``,`\
`    r ``=`` `[`cor`](https://rdrr.io/r/stats/cor.html)`(`[`log`](https://rdrr.io/r/base/Log.html)`(``y``[``ok``]``)``, `[`log`](https://rdrr.io/r/base/Log.html)`(``yhat``[``ok``]``)``)``)`\
`}`\
`st`` ``<-`` `[`rbind`](https://rdrr.io/r/base/cbind.html)`(``clay ``=`` ``fit_statistics``(``h``$``clay``, ``num``(``modelled``$``clay``)``)``,`\
`            soc ``=`` ``fit_statistics``(``h``$``soc``, ``num``(``modelled``$``soc``)``)``)`

| Variable       | Horizons, n | RMSLE | Typical error (factor) | Bias (%) | r (logs) |
|:---------------|------------:|------:|-----------------------:|---------:|---------:|
| Clay           |          52 |  0.32 |                   1.37 |     0.00 |     0.74 |
| Organic carbon |          52 |  0.52 |                   1.68 |     0.63 |     0.89 |

Fit to the Ventura horizons. {.table .table .pedo}

![Figure 3. Measured against modelled, 52 horizons of nine Ventura
soils.](inversion_files/figure-html/measured-1.png)

Figure 3. Measured against modelled, 52 horizons of nine Ventura soils.

The line is one to one and the band one RMSLE wide on each side. These
horizons are those the rates were fitted on, so the figure shows how
well nine soils share one set of rates, not how well a new soil is
predicted (that is the next section). One carbon input and one decay
rate serve every horizon, but the richest topsoils hold about twice the
modelled carbon. The two youngest soils, with five horizons, have the
largest errors.

![Figure 4. Measured horizons (bars) and the modelled soil (lines) at
each age.](inversion_files/figure-html/profiles-1.png)

Figure 4. Measured horizons (bars) and the modelled soil (lines) at each
age.

## Out of sample

[`pg_cv_chronosequence()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)
leaves each profile out in turn (Stone 1974), fits the others, predicts
the held-out profile at its age, and compares with the classical
chronofunction: at the mid-depth \\(z\\) of each held-out horizon, a
regression of the log property on log age \\(t\\) across the training
profiles,

\\\[ \ln y(z, t) = a(z) + b(z)\\,\ln t + \varepsilon . \\\]

On the twin data:

\
`cv`` ``<-`` `[`pg_cv_chronosequence`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)`(``obs``, ``ages``, ``g``, vars ``=`` ``"clay"``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"kw"``, ``"kd"``)``,`\
`                           steps ``=`` ``20``, iter ``=`` ``30``, lr ``=`` ``0.1``, sigma ``=`` ``0.05``)`

| Age left out | Horizons | Model | Chronofunction |
|:-------------|---------:|------:|---------------:|
| 1 kyr        |        5 | 0.056 |          0.331 |
| 5 kyr        |        5 | 0.036 |          0.096 |
| 20 kyr       |        5 | 0.071 |          0.289 |
| 100 kyr      |        5 | 0.164 |          0.491 |

Clay of held-out twin profiles (RMSLE). {.table .table .pedo}

On the measured chronosequences, with 1000 iterations per fold, the
mechanistic model beats the chronofunction for clay at Cowlitz River and
Ventura, ties at Merced and loses at Honcut (lower is better):

| Chronosequence | Clay, model | Clay, chronofunction | Profiles where the model wins (clay) | Carbon, model | Carbon, chronofunction |
|:---|---:|---:|---:|---:|---:|
| Cowlitz River | 0.824 | 1.126 | 8 of 11 | 0.496 | 0.591 |
| Honcut | 0.404 | 0.337 | 3 of 18 | 0.590 | 0.476 |
| Merced | 0.507 | 0.506 | 11 of 23 | 0.820 | 0.753 |
| Ventura | 0.399 | 0.516 | 5 of 9 | 0.539 | 0.608 |

Held-out profiles, real chronosequences (RMSLE). {.table .table .pedo}

The chronofunction cannot extrapolate beyond the ages it was fitted on;
the model can, because its rates are physical. That is the case where it
gains most: predicting the youngest or the oldest profile. The options
of the fit, with its checks, are in the article of
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit.html).

## References

- Bishop TFA, McBratney AB, Laslett GM (1999). Modelling soil attribute
  depth functions with equal-area quadratic smoothing splines.
  *Geoderma* 91, 27–45.
  [doi](https://doi.org/10.1016%2FS0016-7061%2899%2900003-8)
- Huggett RJ (1998). Soil chronosequences, soil development, and soil
  evolution: a critical review. *Catena* 32, 155–172.
  [doi](https://doi.org/10.1016%2FS0341-8162%2898%2900053-8)
- Kingma DP, Ba J (2014). Adam: a method for stochastic optimization.
  *arXiv*. [doi](https://doi.org/10.48550%2FarXiv.1412.6980)
- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
- Stone M (1974). Cross-validatory choice and assessment of statistical
  predictions. *Journal of the Royal Statistical Society B* 36, 111–133.
  [doi](https://doi.org/10.1111%2Fj.2517-6161.1974.tb00994.x)
