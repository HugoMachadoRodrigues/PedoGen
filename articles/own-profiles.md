# Your own profiles: from a table to a fitted model

This vignette goes once through the whole workflow with data in the form
you are likely to have them: one table of horizons and one table of
sites, read from files. It fits the model to the profiles, estimates the
age of a profile that has none, and runs the fitted soil forward: into
the future and under a change of land use. The other vignettes explain
each step in depth; this one strings them together.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`

## 1. Your data

Two tables. The horizons: one row per horizon, with the profile it
belongs to, its depth limits in cm, and what was measured. The sites:
one row per profile, with its climate and, where it is known, its age.
Here we write five profiles of the Cowlitz River chronosequence (USGS
Bulletin 1590, Rogness et al. 2024, shipped with the package) to CSV
files, as if they were yours, and read them back.

\
`sites`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``dir``, ``"sites.csv"``)``)`\
`horizons`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``dir``, ``"horizons.csv"``)``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``sites``)`\
`#> [1] "id"  "mat" "map" "age"`\
[`names`](https://rdrr.io/r/base/names.html)`(``horizons``)`\
`#>  [1] "id"         "top"        "bottom"     "hzn"        "oc_pct"    `\
`#>  [6] "clay_pct"   "bd"         "gravel_pct" "ph"         "bs"`

| Profile | Top (cm) | Bottom (cm) | Horizon | Organic carbon (%) | Clay (%) | Bulk density (g cm⁻³) | Gravel (vol. %) | pH | Base saturation (%) |
|:---|---:|---:|:---|---:|---:|---:|---:|---:|---:|
| CW10 | 0 | 10 | A | 3.09 | 27 | 1.2 |  | 5.82 |  |
| CW10 | 10 | 30 | B11 | 1.07 | 32 |  |  | 5.21 | 12.5 |
| CW10 | 30 | 54 | B12 | 0.57 | 32.8 | 1.42 |  | 5.42 |  |
| CW10 | 54 | 100 | B2t |  | 54.3 | 1.48 |  | 5.71 | 30.1 |
| CW10 | 100 | 260 | 2B3t |  | 12.5 | 1.68 |  | 6.21 | 43.9 |

Horizons of one profile, 225 kyr old. {.table .table .pedo}

Any of the measurements may be missing in any horizon; missing bulk
densities are filled.

## 2. From percentages to stocks

The model works in kg m⁻³ of fine earth.
[`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)
converts organic carbon and clay, \\(x\\) in % of the fine earth, with
the bulk density \\(\rho_b\\) (g cm⁻³) and the coarse fragments \\(g\\)
(volume %):

\\\[ X = \frac{x}{100}\\;1000\\,\rho_b\\,\left(1 - \frac{g}{100}\right)
\qquad \[\mathrm{kg\\,m^{-3}}\]. \\\]

The profiles are numbered 1 to \\(B\\) in the order of the site table.
pH and base saturation pass unchanged.

\
`h`` ``<-`` `[`pg_harmonize`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)`(``horizons``, profile ``=`` ``"id"``, oc ``=`` ``"oc_pct"``, clay ``=`` ``"clay_pct"``,`\
`                  bd ``=`` ``"bd"``, coarse ``=`` ``"gravel_pct"``)`\
`h``$``profile`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``h``$``id``, ``sites``$``id``)`\
`h`` ``<-`` ``h``[``h``$``top`` ``<`` ``200``, ``]`\
`h``$``bottom`` ``<-`` `[`pmin`](https://rdrr.io/r/base/Extremes.html)`(``h``$``bottom``, ``200``)`\
`obs`` ``<-`` ``h``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"profile"``, ``"top"``, ``"bottom"``, ``"soc"``, ``"clay"``, ``"ph"``, ``"bs"``)``]`\
`# errors are on the log scale: a horizon recorded with 0 % clay is a missing value`\
`obs``$``clay``[``obs``$``clay`` ``<=`` ``0``]`` ``<-`` ``NA`

The column names `soc`, `clay`, `ph` and `bs` are those the model knows
([`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md));
other columns are ignored.

## 3. Climate

Temperature drives every rate through the Arrhenius factor; the water
that percolates drives leaching and illuviation.
[`pg_percolation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)
estimates it from the mean annual precipitation and temperature (Turc
1954).

\
`perc`` ``<-`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``sites``$``map``, ``sites``$``mat``)`\
`forcing`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``sites``$``mat``, perc ``=`` ``perc``, B ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``sites``)``)`

| Profile | Age (kyr) | Horizons above 2 m | Temperature (°C) | Precipitation (mm/yr) | Percolation (mm/yr) |
|:---|---:|---:|---:|---:|---:|
| CW6 | 0.25 | 3 | 10.6 | 1375 | 801 |
| CW3 | 14 | 4 | 10.6 | 1375 | 801 |
| CW7 | 60 | 8 | 10.6 | 1375 | 801 |
| CW10 | 225 | 5 | 10.6 | 1375 | 801 |
| CW2 | 500 | 5 | 10.6 | 1375 | 801 |

The five sites. {.table .table .pedo}

## 4. Fitting

With dated profiles, the ages are fixed and the rates are estimated,
shared by the five profiles (one soil formed over different times).
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit.html)
minimises the negative log posterior by gradient descent through the
whole simulation (Adam, Kingma and Ba 2014):

\\\[ \mathcal{L}(\theta) =
\underbrace{\frac{1}{2}\sum\_{v}\sum\_{h}\left(\frac{\ln \hat
y\_{v,h}(\theta) - \ln y\_{v,h}}{\sigma_v}\right)^{2}}\_{\text{horizons
} h \text{ of each variable } v} +
\underbrace{\frac{1}{2}\sum_k\left(\frac{\theta_k -
\theta\_{k}^0}{s}\right)^{2}}\_{\text{prior}}, \qquad \theta_k =
\ln(\text{rate}\_k). \\\]

The prior is centred on the starting values \\(\theta^0\\), with \\(s =
2\\): a factor of about 7 either way. The errors \\(\sigma_v\\) are on
the log scale: 0.15 is about 15 %, and pH, which varies little in log
units, gets 0.03.

Besides carbon and clay, the pH and base saturation are fitted too, with
the leaching of bases simulated (`"leaching"`), and with them the
concentration of bases in the leaching water, `cb`. The clay of the
parent material is estimated as well. Its weatherable primary minerals
are set at 800 kg m⁻³, a little more than half the mass of the soil:
with five profiles they trade off with the weathering rate `kw`, and a
free estimate can exceed the mass of the soil.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"leaching"``, ``"bioturbation"``)`\
`errors`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``soc ``=`` ``0.15``, clay ``=`` ``0.15``, ph ``=`` ``0.03``, bs ``=`` ``0.3``)`\
`fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``obs``, ``g``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"kw"``, ``"kd"``, ``"cb"``)``, age ``=`` ``sites``$``age``,`\
`              initial ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay ``=`` ``50``, primary ``=`` ``800``)``, fit_initial ``=`` ``"clay"``,`\
`              forcing ``=`` ``forcing``, steps ``=`` ``40``, processes ``=`` ``proc``,`\
`              sigma ``=`` ``errors``, iter ``=`` ``150``, lr ``=`` ``0.05``)`

![Figure 1. The loss falls, and the rates move away from their
defaults.](own-profiles_files/figure-html/loss-1.png)

Figure 1. The loss falls, and the rates move away from their defaults.

| Name | Meaning                     | Start | Estimate | Unit        |
|:-----|:----------------------------|------:|---------:|:------------|
| `ks` | Decay of the slow carbon    | 0.004 |  0.00342 | yr⁻¹        |
| `kw` | Weathering at 10 °C         | 2e-05 | 5.78e-06 | yr⁻¹        |
| `kd` | Clay mobilisation           | 3e-04 | 1.63e-05 | yr⁻¹        |
| `cb` | Bases in the leaching water |   0.1 |  0.00699 | mol_(c) m⁻³ |
| clay | Clay of the parent material |    50 |     90.9 | kg m⁻³      |

What was estimated. {.table .table .pedo}

150 iterations keep this vignette short; let yours run until the loss is
flat.

How good is the fit? The fitted soil is simulated at the five ages and
averaged over the measured horizons:

\
`clay0`` ``<-`` ``fit``$``initial``$``clay``[``1``]``        ``# the fitted parent material`\
`primary0`` ``<-`` ``fit``$``initial``$``primary``[``1``]`\
`parent`` ``<-`` ``function``(``B``)`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``clay0``, primary ``=`` ``primary0``, B ``=`` ``B``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``fit``$``params``, ``g``, years ``=`` ``sites``$``age``, steps ``=`` ``40``, forcing ``=`` ``forcing``,`\
`                   state ``=`` ``parent``(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``sites``)``)``, processes ``=`` ``proc``)`\
`pred`` ``<-`` `[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sim``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, ``g``)``)`

![Figure 2. The five profiles: measured horizons (bars) and fitted model
(lines).](own-profiles_files/figure-html/check-depth-1.png)

Figure 2. The five profiles: measured horizons (bars) and fitted model
(lines).

![Figure 3. Simulated against measured, horizon by horizon; dashed, one
to one.](own-profiles_files/figure-html/check-plot-1.png)

Figure 3. Simulated against measured, horizon by horizon; dashed, one to
one.

RMSLE is the root mean square error of the logarithm; a triangle marks a
simulated value beyond the axis. Base saturation fits poorly: simulated,
it falls too far in the oldest profile and too little in the younger
ones.

## 5. A profile with no age

Most soils have no dated surface. Give such a profile a prior on its
age, a median \\(t_0\\) and a spread \\(s_t\\) on the log scale, and let
the fitted rates tell how old it must be to look as it does. The rates
are now fixed, and the age is the only unknown:

\\\[ \mathcal{L}(t) = \frac{1}{2}\sum\_{v}\sum\_{h}\left(\frac{\ln \hat
y\_{v,h}(t) - \ln y\_{v,h}}{\sigma_v}\right)^{2} +
\frac{1}{2}\left(\frac{\ln t - \ln t_0}{s_t}\right)^{2}. \\\]

Here the third profile is treated as undated, with a prior of 20 kyr
give or take a factor of \\(e^2\\) (about 7):

\
`p3`` ``<-`` ``obs``[``obs``$``profile`` ``==`` ``3``, ``]`\
`p3``$``profile`` ``<-`` ``1`\
`start`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``pg_params``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fit``$``params``, ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``[``1``]``)``)``)`\
`age_fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``p3``, ``g``, fit ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, age ``=`` ``2e4``, fit_age ``=`` ``TRUE``, age_sd ``=`` ``2``,`\
`                  start ``=`` ``start``, initial ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay ``=`` ``clay0``, primary ``=`` ``primary0``)``,`\
`                  forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``sites``$``mat``[``3``]``, perc ``=`` ``perc``[``3``]``)``,`\
`                  steps ``=`` ``40``, processes ``=`` ``proc``, sigma ``=`` ``errors``,`\
`                  iter ``=`` ``150``, lr ``=`` ``0.05``)`

| Prior: median (one spread each way) | Estimate | Dated |
|------------------------------------:|---------:|------:|
|                     20 (2.7 to 148) |    106.2 |    60 |

The age of the third profile (kyr). {.table .table .pedo}

The estimate rests on what changes with age in the fitted model: clay
accumulates and bases leave; carbon reaches equilibrium within centuries
and says little. Its uncertainty is large, and it is the reason the
model is fitted to dated profiles first.

## 6. Forward: the future and a change of land use

The fitted soil is a starting point. Here the oldest profile is run 50
kyr further under the same climate:

\
`B`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``sites``)`\
`old`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fit``$``params``, ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``[``B``]``)``)`\
`fut`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`do.call`](https://rdrr.io/r/base/do.call.html)`(``pg_params``, `[`c`](https://rdrr.io/r/base/c.html)`(``old``, `[`list`](https://rdrr.io/r/base/list.html)`(``B ``=`` ``2``)``)``)``, ``g``,`\
`                   years ``=`` ``sites``$``age``[``B``]`` ``+`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``5e4``)``, steps ``=`` ``40``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``sites``$``mat``[``B``]``, perc ``=`` ``perc``[``B``]``, B ``=`` ``2``)``,`\
`                   state ``=`` ``parent``(``2``)``, processes ``=`` ``proc``)`

![Figure 4. The oldest profile now and 50 kyr
later.](own-profiles_files/figure-html/forward-plot-1.png)

Figure 4. The oldest profile now and 50 kyr later.

And the youngest is put under cropland for a century
([`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)):

\
`young`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``pg_params``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fit``$``params``, ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``[``1``]``)``)``)`\
`cf`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(``young``, ``g``, age ``=`` ``sites``$``age``[``1``]``,`\
`                        land_use ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``native ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"native"``)``,`\
`                                        cropland ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``)``)``,`\
`                        horizon ``=`` ``100``, steps ``=`` ``40``, processes ``=`` ``proc``,`\
`                        forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``sites``$``mat``[``1``]``, perc ``=`` ``perc``[``1``]``)``,`\
`                        state ``=`` ``parent``(``1``)``)`\
`s`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``cf``)`

| Land use | Carbon (kg m⁻²) | Change in the century (%) | Carbon, whole profile (kg m⁻²) | Base saturation (%) | pH |
|:---|---:|---:|---:|---:|---:|
| native | 8.29 | 19.5 | 9.75 | 29.4 | 5.38 |
| cropland | 5.21 | -24.9 | 6.42 | 8.6 | 5.03 |

The top 30 cm after a century. {.table .table .pedo}

## 7. Classification

With [soilKey](https://github.com/HugoMachadoRodrigues/soilKey)
installed,
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
classifies the simulated profiles in WRB, SiBCS and Soil Taxonomy
([`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md)),
now and in the future. What the model does not simulate comes from the
site: its moisture and temperature regimes, and clay films where the
clay increases with depth (the evidence of illuviation a field
description would record):

\
`films`` ``<-`` ``function``(``h``)`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``h``$``clay_pct`` ``>`` ``1.2`` ``*`` ``h``$``clay_pct``[``1``]``, ``"common"``, ``NA``)`\
`site`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``soil_moisture_regime ``=`` ``"udic"``, soil_temperature_regime ``=`` ``"mesic"``)`\
`classes`` ``<-`` `[`pg_classify`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)`(``fut``, systems ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"usda"``, ``"wrb2022"``)``,`\
`                       static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay_films_amount ``=`` ``films``)``, site ``=`` ``site``)`

| Time      | Soil Taxonomy order | WRB reference group |
|:----------|:--------------------|:--------------------|
| now       | Alfisols            | Alisols             |
| in 50 kyr | Ultisols            | Alisols             |

The oldest profile, classified. {.table .table .pedo}

## Where to go from here

- Many sites with different climates: learn the rates from the
  soil-forming factors instead of fitting them site by site
  ([`pg_fit_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit_dpl.md),
  [`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)).
  A topsoil sample of a new soil then improves the prediction of its
  subsoil carbon
  ([`pg_topsoil_input()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)).
- Which parameters your data can inform:
  [`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
  and
  [`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md).
- More processes (iron oxides and colour, calcite, sodium, clay
  minerals) and the observations that inform them:
  [`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md),
  [`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md).
- Where each default comes from:
  [`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md).

## References

- Kingma DP, Ba J (2014). Adam: a method for stochastic optimization.
  *arXiv*. [doi](https://doi.org/10.48550%2FarXiv.1412.6980)
- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
- Turc L (1954). Le bilan d’eau des sols: relations entre les
  précipitations, l’évaporation et l’écoulement. *Annales Agronomiques*
  5, 491–596.
