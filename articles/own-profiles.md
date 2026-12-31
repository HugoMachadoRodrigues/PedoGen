# Your own profiles: from a table to a fitted model

This vignette goes once through the whole workflow with data in the form
you are likely to have them: one table of horizons and one table of
sites, read from files. It fits the model to the profiles, estimates the
age of a profile that has none, and runs the fitted soil forward: into
the future and under a change of land use. The other vignettes explain
each step in depth; this one strings them together.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`num`` ``<-`` ``function``(``x``)`` ``if`` ``(`[`is.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``)``)`` ``x`` ``else`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``)`

## 1. Your data

Two tables. The horizons: one row per horizon, with the profile it
belongs to, its depth limits in cm, and what was measured. The sites:
one row per profile, with its climate and, where it is known, its age.
Here we write five profiles of the Cowlitz River chronosequence (USGS
Bulletin 1590, shipped with the package) to CSV files, as if they were
yours, and read them back.

\
`sites`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``dir``, ``"sites.csv"``)``)`\
`horizons`` ``<-`` `[`read.csv`](https://rdrr.io/r/utils/read.table.html)`(`[`file.path`](https://rdrr.io/r/base/file.path.html)`(``dir``, ``"horizons.csv"``)``)`\
`sites`\
`#>                                id  mat  map    age`\
`#> 1  Cowlitz River|Cowlitz|CW6_1978 10.6 1375    250`\
`#> 2  Cowlitz River|Cowlitz|CW3_1978 10.6 1375  14000`\
`#> 3  Cowlitz River|Cowlitz|CW7_1978 10.6 1375  60000`\
`#> 4 Cowlitz River|Cowlitz|CW10_1978 10.6 1375 225000`\
`#> 5  Cowlitz River|Cowlitz|CW2_1978 10.6 1375 500000`\
[`head`](https://rdrr.io/r/utils/head.html)`(``horizons``)`\
`#>                                id top bottom  hzn oc_pct clay_pct   bd`\
`#> 1 Cowlitz River|Cowlitz|CW10_1978   0     10    A   3.09     27.0 1.20`\
`#> 2 Cowlitz River|Cowlitz|CW10_1978  10     30  B11   1.07     32.0   NA`\
`#> 3 Cowlitz River|Cowlitz|CW10_1978  30     54  B12   0.57     32.8 1.42`\
`#> 4 Cowlitz River|Cowlitz|CW10_1978  54    100  B2t     NA     54.3 1.48`\
`#> 5 Cowlitz River|Cowlitz|CW10_1978 100    260 2B3t     NA     12.5 1.68`\
`#> 6 Cowlitz River|Cowlitz|CW10_1978 260    380 3Cox     NA     28.2   NA`\
`#>   gravel_pct   ph       bs`\
`#> 1         NA 5.82       NA`\
`#> 2         NA 5.21 12.48555`\
`#> 3         NA 5.42       NA`\
`#> 4         NA 5.71 30.12766`\
`#> 5         NA 6.21 43.92000`\
`#> 6         NA 5.48 52.55725`

The columns that matter: organic carbon and clay (mass %), bulk density
(g cm⁻³; missing values are filled), coarse fragments (volume %), pH in
water and base saturation (%). Any of the measurements may be missing in
any horizon.

## 2. From percentages to stocks

The model works in kg m⁻³ of fine earth.
[`pg_harmonize()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)
converts organic carbon and clay, and the profiles are numbered 1 to B
in the order of the site table. pH and base saturation pass unchanged.

\
`h`` ``<-`` `[`pg_harmonize`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_harmonize.md)`(``horizons``, profile ``=`` ``"id"``, oc ``=`` ``"oc_pct"``, clay ``=`` ``"clay_pct"``,`\
`                  bd ``=`` ``"bd"``, coarse ``=`` ``"gravel_pct"``)`\
`h``$``profile`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``h``$``id``, ``sites``$``id``)`\
`h`` ``<-`` ``h``[``h``$``top`` ``<`` ``200``, ``]`\
`h``$``bottom`` ``<-`` `[`pmin`](https://rdrr.io/r/base/Extremes.html)`(``h``$``bottom``, ``200``)`\
`obs`` ``<-`` ``h``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"profile"``, ``"top"``, ``"bottom"``, ``"soc"``, ``"clay"``, ``"ph"``, ``"bs"``)``]`\
`# errors are on the log scale: a horizon recorded with 0 % clay is a missing value`\
`obs``$``clay``[``obs``$``clay`` ``<=`` ``0``]`` ``<-`` ``NA`\
[`head`](https://rdrr.io/r/utils/head.html)`(``obs``)`\
`#>   profile top bottom    soc   clay   ph       bs`\
`#> 1       4   0     10 37.080 324.00 5.82       NA`\
`#> 2       4  10     30 15.515 464.00 5.21 12.48555`\
`#> 3       4  30     54  8.094 465.76 5.42       NA`\
`#> 4       4  54    100     NA 803.64 5.71 30.12766`\
`#> 5       4 100    200     NA 210.00 6.21 43.92000`\
`#> 7       5   0     20 35.855 318.15 5.80 41.35593`

The column names `soc`, `clay`, `ph` and `bs` are those the model knows
([`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md));
other columns are ignored.

## 3. Climate

Temperature drives every rate through the Arrhenius factor; the water
that percolates drives leaching and illuviation.
[`pg_percolation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)
estimates it from the mean annual precipitation and temperature (Turc).

\
`perc`` ``<-`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``sites``$``map``, ``sites``$``mat``)`\
`forcing`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``sites``$``mat``, perc ``=`` ``perc``, B ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``sites``)``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``id ``=`` ``sites``$``id``, mat ``=`` ``sites``$``mat``, map ``=`` ``sites``$``map``, percolation_m ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``num``(``perc``)``, ``3``)``)`\
`#>                                id  mat  map percolation_m`\
`#> 1  Cowlitz River|Cowlitz|CW6_1978 10.6 1375         0.801`\
`#> 2  Cowlitz River|Cowlitz|CW3_1978 10.6 1375         0.801`\
`#> 3  Cowlitz River|Cowlitz|CW7_1978 10.6 1375         0.801`\
`#> 4 Cowlitz River|Cowlitz|CW10_1978 10.6 1375         0.801`\
`#> 5  Cowlitz River|Cowlitz|CW2_1978 10.6 1375         0.801`

## 4. Fitting

With dated profiles, the ages are fixed and the rates are estimated,
shared by the five profiles (one soil formed over different times).
Besides carbon and clay, the pH and base saturation are fitted too, with
the leaching of bases simulated (`"leaching"`), and with them the
concentration of bases in the leaching water, `cb`. The clay of the
parent material is estimated as well; its weatherable primary minerals
are set at 800 kg m⁻³, a little more than half the mass of the soil
(with five profiles they trade off with the weathering rate `kw`, and a
free estimate can exceed the mass of the soil). Observation errors are
on the log scale: 0.15 is about 15 %, and pH, which varies little in log
units, gets 0.03.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"leaching"``, ``"bioturbation"``)`\
`fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``obs``, ``g``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"kw"``, ``"kd"``, ``"cb"``)``, age ``=`` ``sites``$``age``,`\
`              initial ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay ``=`` ``50``, primary ``=`` ``800``)``, fit_initial ``=`` ``"clay"``,`\
`              forcing ``=`` ``forcing``, steps ``=`` ``40``, processes ``=`` ``proc``,`\
`              sigma ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``soc ``=`` ``0.15``, clay ``=`` ``0.15``, ph ``=`` ``0.03``, bs ``=`` ``0.3``)``,`\
`              iter ``=`` ``150``, lr ``=`` ``0.05``)`\
`fit`\
`#> <pg_fit> 4 parameter(s), final loss 712.9`\
`#>            ks           kw           kd          cb    age initial_clay`\
`#> 1 0.003424293 5.776323e-06 1.632022e-05 0.006994299    250     90.92638`\
`#> 2 0.003424293 5.776323e-06 1.632022e-05 0.006994299  14000     90.92638`\
`#> 3 0.003424293 5.776323e-06 1.632022e-05 0.006994299  60000     90.92638`\
`#> 4 0.003424293 5.776323e-06 1.632022e-05 0.006994299 225000     90.92638`\
`#> 5 0.003424293 5.776323e-06 1.632022e-05 0.006994299 500000     90.92638`

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``fit``$``loss``, type ``=`` ``"l"``, log ``=`` ``"y"``, xlab ``=`` ``"Iteration"``, ylab ``=`` ``"Negative log posterior"``,`\
`     col ``=`` ``pal``[``1``]``, lwd ``=`` ``2``)`

![Figure 1. Loss against
iteration.](own-profiles_files/figure-html/loss-1.png)

Figure 1. Loss against iteration.

How good is the fit? Simulated against measured, horizon by horizon:

\
`# the fitted parent material, one value for all profiles`\
`clay0`` ``<-`` ``num``(``fit``$``initial``$``clay``)``[``1``]`\
`primary0`` ``<-`` ``num``(``fit``$``initial``$``primary``)``[``1``]`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``fit``$``params``, ``g``, years ``=`` ``sites``$``age``, steps ``=`` ``40``, forcing ``=`` ``forcing``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``clay0``, primary ``=`` ``primary0``,`\
`                                            B ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``sites``)``)``,`\
`                   processes ``=`` ``proc``)`\
`pred`` ``<-`` `[`pg_observe`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_observe.md)`(``sim``, `[`pg_obs_design`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)`(``obs``, ``g``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``2``, ``1``)``)`\
`labs`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``soc ``=`` ``"Organic carbon (kg m-3)"``, clay ``=`` ``"Clay (kg m-3)"``, ph ``=`` ``"pH"``, bs ``=`` ``"Base saturation (%)"``)`\
`for`` ``(``v`` ``in`` `[`names`](https://rdrr.io/r/base/names.html)`(``labs``)``)`` ``{`\
`  ``o`` ``<-`` ``obs``[[``v``]``]`\
`  ``s`` ``<-`` ``num``(``pred``[[``v``]``]``)`\
`  ``lim`` ``<-`` `[`range`](https://rdrr.io/r/base/range.html)`(``o``, na.rm ``=`` ``TRUE``)`\
`  ``if`` ``(``v`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc"``, ``"clay"``)``)`` ``lim`` ``<-`` ``lim`` ``*`` `[`c`](https://rdrr.io/r/base/c.html)`(``1`` ``/`` ``3``, ``3``)`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``o``, `[`pmin`](https://rdrr.io/r/base/Extremes.html)`(`[`pmax`](https://rdrr.io/r/base/Extremes.html)`(``s``, ``lim``[``1``]``)``, ``lim``[``2``]``)``, xlim ``=`` ``lim``, ylim ``=`` ``lim``, pch ``=`` ``19``, col ``=`` ``pal``[``obs``$``profile``]``, xlab ``=`` ``"Measured"``,`\
`       ylab ``=`` ``"Simulated"``, main ``=`` ``labs``[[``v``]``]``, log ``=`` ``if`` ``(``v`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc"``, ``"clay"``)``)`` ``"xy"`` ``else`` ``""``)`\
`  `[`abline`](https://rdrr.io/r/graphics/abline.html)`(``0``, ``1``, col ``=`` ``"grey60"``)`\
`}`

![Figure 2. Simulated against measured horizons, coloured by the age of
the profile. Grey: one to
one.](own-profiles_files/figure-html/check-1.png)

Figure 2. Simulated against measured horizons, coloured by the age of
the profile. Grey: one to one.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

\
`fit``$``estimates``[``1``, `[`c`](https://rdrr.io/r/base/c.html)`(``"ks"``, ``"kw"``, ``"kd"``, ``"cb"``, ``"initial_clay"``)``]`\
`#>            ks           kw           kd          cb initial_clay`\
`#> 1 0.003424293 5.776323e-06 1.632022e-05 0.006994299     90.92638`

## 5. A profile with no age

Most soils have no dated surface. Give such a profile a prior on its
age, a median and a spread on the log scale, and let the fitted rates
tell how old it must be to look as it does. Here the third profile is
treated as undated, with a prior of 20 kyr give or take a factor of e²
(about 7):

\
`p3`` ``<-`` ``obs``[``obs``$``profile`` ``==`` ``3``, ``]`\
`p3``$``profile`` ``<-`` ``1`\
`start`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``pg_params``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fit``$``params``, ``function``(``x``)`` ``num``(``x``[``1``]``)``)``)`\
`age_fit`` ``<-`` `[`pg_fit`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)`(``p3``, ``g``, fit ``=`` `[`character`](https://rdrr.io/r/base/character.html)`(``)``, age ``=`` ``2e4``, fit_age ``=`` ``TRUE``, age_sd ``=`` ``2``,`\
`                  start ``=`` ``start``, initial ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay ``=`` ``clay0``, primary ``=`` ``primary0``)``,`\
`                  forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``sites``$``mat``[``3``]``, perc ``=`` ``perc``[``3``]``)``, steps ``=`` ``40``,`\
`                  processes ``=`` ``proc``, sigma ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``soc ``=`` ``0.15``, clay ``=`` ``0.15``, ph ``=`` ``0.03``, bs ``=`` ``0.3``)``,`\
`                  iter ``=`` ``150``, lr ``=`` ``0.05``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``estimated_kyr ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``age_fit``$``age`` ``/`` ``1000``, ``1``)``, dated_kyr ``=`` ``sites``$``age``[``3``]`` ``/`` ``1000``)`\
`#> estimated_kyr     dated_kyr `\
`#>         106.2          60.0`

The estimate rests on what changes with age in the fitted model: clay
accumulates and bases leave; carbon reaches equilibrium within centuries
and says little. Its uncertainty is large, and it is the reason the
model is fitted to dated profiles first.

## 6. Forward: the future and a change of land use

The fitted soil is a starting point. Here the oldest profile is run 50
kyr further under the same climate, and the youngest is put under
cropland for a century
([`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)):

\
`B`` ``<-`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``sites``)`\
`old`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fit``$``params``, ``function``(``x``)`` ``num``(``x``[``B``]``)``)`\
`p_old`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``pg_params``, `[`c`](https://rdrr.io/r/base/c.html)`(``old``, `[`list`](https://rdrr.io/r/base/list.html)`(``B ``=`` ``2``)``)``)`\
`init`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``clay0``, primary ``=`` ``primary0``, B ``=`` ``2``)`\
`fut`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p_old``, ``g``, years ``=`` ``sites``$``age``[``B``]`` ``+`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``5e4``)``, steps ``=`` ``40``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``sites``$``mat``[``B``]``, perc ``=`` ``perc``[``B``]``, B ``=`` ``2``)``,`\
`                   state ``=`` ``init``, processes ``=`` ``proc``)`\
`z`` ``<-`` ``g``$``mid`` ``*`` ``100`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``1``)``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``num``(``fut``$``state``$``Cl``)``, ``2``)``)``, ``z``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``:``2``]``, ylim ``=`` `[`rev`](https://rdrr.io/r/base/rev.html)`(`[`range`](https://rdrr.io/r/base/range.html)`(``z``)``)``,`\
`        xlab ``=`` ``"Clay (kg m-3)"``, ylab ``=`` ``"Depth (cm)"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"now"``, ``"+50 kyr"``)``, col ``=`` ``pal``[``1``:``2``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(``100`` ``*`` `[`t`](https://rdrr.io/r/base/t.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``num``(`[`pg_base_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)`(``fut``)``)``, ``2``)``)``, ``z``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``[``1``:``2``]``,`\
`        ylim ``=`` `[`rev`](https://rdrr.io/r/base/rev.html)`(`[`range`](https://rdrr.io/r/base/range.html)`(``z``)``)``, xlab ``=`` ``"Base saturation (%)"``, ylab ``=`` ``""``)`

![Figure 3. Clay and base saturation of the oldest profile now and 50
kyr later.](own-profiles_files/figure-html/forward-1.png)

Figure 3. Clay and base saturation of the oldest profile now and 50 kyr
later.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

\
`young`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``pg_params``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(``fit``$``params``, ``function``(``x``)`` ``num``(``x``[``1``]``)``)``)`\
`cf`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(``young``, ``g``, age ``=`` ``sites``$``age``[``1``]``,`\
`                        land_use ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``native ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"native"``)``, cropland ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``)``)``,`\
`                        horizon ``=`` ``100``, steps ``=`` ``40``, processes ``=`` ``proc``,`\
`                        forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``sites``$``mat``[``1``]``, perc ``=`` ``perc``[``1``]``)``,`\
`                        state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``clay0``, primary ``=`` ``primary0``)``)`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``cf``)`\
`#>   profile      use age  soc_top soc_total soc_top_change    bs_top   ph_top`\
`#> 1       1   native 350 8.288107  9.749981       19.48277 29.415942 5.375682`\
`#> 2       1 cropland 350 5.207525  6.422565      -24.92743  8.636885 5.034991`\
`#>   bs_top_change ph_top_change soc_top_vs_ref bs_top_vs_ref ph_top_vs_ref`\
`#> 1     -3.857357   -0.04164974        0.00000       0.00000     0.0000000`\
`#> 2    -24.636414   -0.38234094      -37.16871     -20.77906    -0.3406912`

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
`static`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay_films_amount ``=`` ``function``(``h``)`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``h``$``clay_pct`` ``>`` ``1.2`` ``*`` ``h``$``clay_pct``[``1``]``, ``"common"``, ``NA``)``)`\
`site`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``soil_moisture_regime ``=`` ``"udic"``, soil_temperature_regime ``=`` ``"mesic"``)`\
[`pg_classify`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)`(``fut``, systems ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"usda"``, ``"wrb2022"``)``, static ``=`` ``static``, site ``=`` ``site``)``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"id"``, ``"usda_order"``, ``"wrb2022_rsg"``)``]`\
`#>     id usda_order wrb2022_rsg`\
`#> 1 p001   Alfisols     Alisols`\
`#> 2 p002   Ultisols     Alisols`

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
