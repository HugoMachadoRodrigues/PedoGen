# Horizons, classification and taxonomic trajectories

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``, ``"#56B4E9"``)`

Functions covered:
[`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md),
[`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md),
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md),
[`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md),
[`pg_onset()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md).

A simulated profile can be classified at any age, which gives its
taxonomic trajectory: when did this soil become a Luvisol, an Alfisol,
an Argissolo? Classification uses the keys of the
[soilKey](https://github.com/HugoMachadoRodrigues/soilKey) package (WRB
2022, SiBCS and USDA Soil Taxonomy), which is suggested, not required.

## From layers to horizons

A key reads genetic horizons, not a stack of thin layers: the WRB argic
horizon, for example, needs its clay increase within 15 cm of
transition, so a smooth gradient cut into 5-cm layers never passes.
[`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)
cuts each profile into `k` contiguous horizons of at least
`min_thickness` cm by optimal one-dimensional segmentation. With
\\(y_i\\) the standardised log clay and log organic carbon of layer
\\(i\\), it chooses the boundaries \\(0 = b_0 \< b_1 \< \dots \< b_k =
N\\) that minimise

\\\[ \sum\_{j=1}^{k}\\ \sum\_{i = b\_{j-1}+1}^{b_j} \left\lVert y_i -
\bar y_j \right\rVert^2, \\\]

by dynamic programming (exact, \\(O(kN^2)\\)). Each horizon takes the
mean of its layers, so stocks are conserved.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``100``)`\
`layers`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``3``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``0.6``, ``2``, ``0.6``)``, oma ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``3.6``, ``0``, ``0``)``, las ``=`` ``1``)`\
`for`` ``(``k`` ``in`` `[`c`](https://rdrr.io/r/base/c.html)`(``3``, ``5``, ``7``)``)`` ``{`\
`  ``hz`` ``<-`` `[`pg_horizonate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)`(``sim``, k ``=`` ``k``)`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``layers``$``clay_pct``, ``(``layers``$``top`` ``+`` ``layers``$``bottom``)`` ``/`` ``2``, type ``=`` ``"l"``, col ``=`` ``"grey50"``,`\
`       ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``200``, ``0``)``, xlim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, `[`max`](https://rdrr.io/r/base/Extremes.html)`(``layers``$``clay_pct``)``)``, xlab ``=`` ``"Clay (%)"``, ylab ``=`` ``""``,`\
`       yaxt ``=`` ``if`` ``(``k`` ``==`` ``3``)`` ``"s"`` ``else`` ``"n"``, main ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``"k ="``, ``k``)``, font.main ``=`` ``1``)`\
`  `[`rect`](https://rdrr.io/r/graphics/rect.html)`(``0``, ``hz``$``bottom``, ``hz``$``clay_pct``, ``hz``$``top``, col ``=`` `[`adjustcolor`](https://rdrr.io/r/grDevices/adjustcolor.html)`(``pal``[``2``]``, ``0.35``)``, border ``=`` ``pal``[``2``]``)`\
`}`\
[`mtext`](https://rdrr.io/r/graphics/mtext.html)`(``"Depth (cm)"``, side ``=`` ``2``, outer ``=`` ``TRUE``, line ``=`` ``2.4``, las ``=`` ``0``)`

![Figure 1. Clay of a 100 kyr profile (thin line) and its horizons for k
= 3, 5 and 7.](classification_files/figure-html/horizonate-1.png)

Figure 1. Clay of a 100 kyr profile (thin line) and its horizons for k =
3, 5 and 7.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`pg_horizonate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)`(``sim``, k ``=`` ``5``)``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"horizon"``, ``"top"``, ``"bottom"``, ``"clay_pct"``, ``"soc_pct"``)``]``,`\
`             digits ``=`` ``2``)`

| horizon | top | bottom | clay_pct | soc_pct |
|--------:|----:|-------:|---------:|--------:|
|       1 |   0 |     40 |     3.69 |    1.95 |
|       2 |  40 |     65 |     6.74 |    0.22 |
|       3 |  65 |     90 |    14.84 |    0.04 |
|       4 |  90 |    145 |    23.35 |    0.00 |
|       5 | 145 |    200 |    15.44 |    0.00 |

`k = 5` is the default; results should be checked for several `k`.

## Pedons

[`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)
turns the horizons into
[`soilKey::PedonRecord`](https://hugomachadorodrigues.github.io/soilKey/reference/PedonRecord.html)s.
Clay, organic carbon and, when simulated, CEC, base saturation, pH,
exchangeable Al and bases, calcite, sodium, iron and kaolinite come from
the model and are recorded with provenance `inferred_prior`. Anything
else a key reads must be given in `static` (a value, one per horizon, or
a function of the horizon table) and is recorded as `user_assumed`, so
that the evidence grade of the classification shows it. Site attributes,
such as the moisture and temperature regimes of Soil Taxonomy, go in
`site`.

\
`static`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`\
`  silt_pct ``=`` ``30``,`\
`  ``# clay films where illuviation has enriched a horizon in clay`\
`  clay_films_amount ``=`` ``function``(``h``)`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``h``$``clay_pct`` ``>`` ``1.2`` ``*`` ``h``$``clay_pct``[``1``]``, ``"common"``, ``NA``)`\
`)`\
`site`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``soil_moisture_regime ``=`` ``"udic"``, soil_temperature_regime ``=`` ``"mesic"``)`

## Classifying a batch

[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
classifies every profile of a simulation, in each system, and evaluates
named diagnostics:

\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``, ``"bioturbation"``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``1e4``, ``3e5``)`\
`sim_b`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, B ``=`` ``3``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``100``,`\
`                     forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``3``)``, processes ``=`` ``proc``)`\
`cl`` ``<-`` `[`pg_classify`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)`(``sim_b``, systems ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"wrb2022"``, ``"usda"``, ``"sibcs"``)``, static ``=`` ``static``, site ``=`` ``site``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(``cl``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"age"``, ``"wrb2022"``, ``"usda"``, ``"sibcs"``, ``"argic"``)``]``)`

| age | wrb2022 | usda | sibcs | argic |
|---:|:---|:---|:---|:---|
| 1e+03 | Hypereutric Regosol (Loamic, Humic) | Typic Udorthents | \[Ordem indeterminada no SiBCS: Neossolos, Espodossolos, Plintossolos, ou não classificado\] | FALSE |
| 1e+04 | Haplic Luvisol (Loamic, Cutanic, Epidystric, Epic, Humic, Profondic) | Typic Hapludalfs | \[Ordem indeterminada no SiBCS: Neossolos, Espodossolos, Plintossolos, ou não classificado\] | TRUE |
| 3e+05 | Haplic Alisol (Loamic, Cutanic, Differentic, Hyperdystric, Endic, Humic, Profondic) | Typic Paleudults | Argissolos (cor a determinar) | TRUE |

## Taxonomic trajectories

[`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)
simulates one profile at a vector of ages, in one batch (each age in
`steps` steps), and classifies each state.
[`pg_onset()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md)
gives the age range of each class.

\
`ages`` ``<-`` ``10``^`[`seq`](https://rdrr.io/r/base/seq.html)`(``2.5``, ``5.75``, by ``=`` ``0.25``)`\
`tr`` ``<-`` `[`pg_trajectory`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, ages ``=`` ``ages``,`\
`                    forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``)``, steps ``=`` ``100``, processes ``=`` ``proc``,`\
`                    systems ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"wrb2022"``, ``"usda"``, ``"sibcs"``)``, static ``=`` ``static``, site ``=`` ``site``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`pg_onset`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md)`(``tr``, by ``=`` ``"usda_order"``)``, row.names ``=`` ``FALSE``)`

| value    |   first_age |   last_age |
|:---------|------------:|-----------:|
| Entisols |    316.2278 |   3162.278 |
| Alfisols |   5623.4133 |  56234.133 |
| Ultisols | 100000.0000 | 562341.325 |

\
`# one colour per stage of development, the same in every system`\
`stage`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``Regosols ``=`` ``1``, Entisols ``=`` ``1``, Cambisols ``=`` ``4``, Inceptisols ``=`` ``4``, Luvisols ``=`` ``2``,`\
`           Alfisols ``=`` ``2``, Argissolos ``=`` ``2``, Alisols ``=`` ``3``, Acrisols ``=`` ``3``, Ultisols ``=`` ``3``)`\
`colour_of`` ``<-`` ``function``(``v``)`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``v`` `[`%in%`](https://rdrr.io/r/base/match.html)` `[`names`](https://rdrr.io/r/base/names.html)`(``stage``)``, ``pal``[``stage``[``v``]``]``, ``pal``[``5``]``)`\
`rows`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``WRB ``=`` ``"wrb2022_rsg"``, USDA ``=`` ``"usda_order"``, SiBCS ``=`` ``"sibcs_order"``)`\
`la`` ``<-`` `[`log10`](https://rdrr.io/r/base/Log.html)`(``tr``$``age``)`\
`edges`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``la``[``1``]`` ``-`` ``0.125``, ``(``la``[``-``1``]`` ``+`` ``la``[``-`[`length`](https://rdrr.io/r/base/length.html)`(``la``)``]``)`` ``/`` ``2``, ``la``[`[`length`](https://rdrr.io/r/base/length.html)`(``la``)``]`` ``+`` ``0.125``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``5``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`range`](https://rdrr.io/r/base/range.html)`(``edges``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, ``3.5``)``, axes ``=`` ``FALSE``, xlab ``=`` ``"Age (yr)"``, ylab ``=`` ``""``)`\
`for`` ``(``r`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``rows``)``)`` ``{`\
`  ``v`` ``<-`` ``tr``[[``rows``[``r``]``]``]`\
`  ``for`` ``(``i`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``v``)``)`` ``{`\
`    ``col`` ``<-`` ``if`` ``(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``v``[``i``]``)``)`` ``"grey92"`` ``else`` ``colour_of``(``v``[``i``]``)`\
`    `[`rect`](https://rdrr.io/r/graphics/rect.html)`(``edges``[``i``]``, ``r`` ``-`` ``0.38``, ``edges``[``i`` ``+`` ``1``]``, ``r`` ``+`` ``0.38``, col ``=`` ``col``, border ``=`` ``NA``)`\
`  ``}`\
`  ``runs`` ``<-`` `[`rle`](https://rdrr.io/r/base/rle.html)`(`[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(`[`is.na`](https://rdrr.io/r/base/NA.html)`(``v``)``, ``""``, ``v``)``)`\
`  ``ends`` ``<-`` `[`cumsum`](https://rdrr.io/r/base/cumsum.html)`(``runs``$``lengths``)``; ``starts`` ``<-`` ``ends`` ``-`` ``runs``$``lengths`` ``+`` ``1`\
`  ``for`` ``(``j`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``runs``$``values``)``)`` ``{`\
`    ``if`` ``(`[`nzchar`](https://rdrr.io/r/base/nchar.html)`(``runs``$``values``[``j``]``)``)`` ``{`\
`      `[`text`](https://rdrr.io/r/graphics/text.html)`(``(``edges``[``starts``[``j``]``]`` ``+`` ``edges``[``ends``[``j``]`` ``+`` ``1``]``)`` ``/`` ``2``, ``r``, ``runs``$``values``[``j``]``, col ``=`` ``"white"``, cex ``=`` ``0.85``)`\
`    ``}`\
`  ``}`\
`}`\
[`axis`](https://rdrr.io/r/graphics/axis.html)`(``1``, at ``=`` ``3``:``5``, labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"1 kyr"``, ``"10 kyr"``, ``"100 kyr"``)``)`\
[`axis`](https://rdrr.io/r/graphics/axis.html)`(``2``, at ``=`` ``1``:``3``, labels ``=`` `[`names`](https://rdrr.io/r/base/names.html)`(``rows``)``, tick ``=`` ``FALSE``)`

![Figure 2. Taxonomic trajectory of one profile in three systems: the
age ranges of its classes. Colours mark the stage: no B horizon (blue),
argic horizon (orange), argic and acid (green); grey where the key
returns no class. The argic horizon appears after 2-5 kyr; the base
saturation of the subsoil falls below the Alisol and Ultisol limits
between 56 and 100
kyr.](classification_files/figure-html/timeline-1.png)

Figure 2. Taxonomic trajectory of one profile in three systems: the age
ranges of its classes. Colours mark the stage: no B horizon (blue),
argic horizon (orange), argic and acid (green); grey where the key
returns no class. The argic horizon appears after 2-5 kyr; the base
saturation of the subsoil falls below the Alisol and Ultisol limits
between 56 and 100 kyr.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

The profile goes from a Regosol (Entisol) to a Luvisol (Alfisol) when
its argic horizon forms, and to an Alisol (Ultisol) when leaching takes
the base saturation of its subsoil below 50 % (WRB) and 35 % (USDA). The
SiBCS key needs more than the simulated attributes for the youngest
stages; there the class is missing.

## How it compares with the field

On three USGS chronosequences with published Alfisols and Ultisols
(Honcut, Merced, Cowlitz River), with the rates fitted in
[`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md)
and the exchange complex of
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md),
the simulated profiles fall on the published side of the Alfisol-Ultisol
boundary for 24 of 25 profiles (Honcut 10 of 10, Merced 9 of 9, Cowlitz
River 5 of 6). The scripts are `dev/m6_bases.R` and `dev/m6_kb.R` in the
repository; the report is `design/m6-kb-results.md`.
