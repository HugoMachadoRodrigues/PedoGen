# Getting started with PedoGen

PedoGen simulates how a soil profile forms. It follows a one-dimensional
column of soil from fresh parent material through thousands to millions
of years: organic carbon builds up, primary minerals weather into clay,
clay moves down into a textural B horizon, bases are leached and the
profile acidifies, iron oxides redden it. The model is written in
[torch](https://torch.mlverse.org/), so every simulated property is a
differentiable function of the rates, the climate and the age. That is
what lets the package fit process rates to observed profiles by gradient
descent, learn them from soil-forming factors, and ask what a profile
would look like under another land use.

This vignette runs the model end to end. The other vignettes take one
theme each, with its equations:

| Vignette | Topic |
|----|----|
| [`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md) | Carbon input and decay, mixing by soil fauna |
| [`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md) | Weathering, clay formation and illuviation, kaolinite and gibbsite |
| [`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md) | Exchange complex, leaching, biocycling, pH, calcite and sodium |
| [`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md) | Iron oxides, hematite and goethite, Munsell hue |
| [`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md) | Parameters, gradients and what profiles can tell |
| [`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md) | Fitting rates to measured chronosequences |
| [`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md) | Learning rates from climate across sites |
| [`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md) | Horizons, soil classification and taxonomic trajectories |
| [`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md) | Land-use counterfactuals |

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`

## The soil column

A profile is a stack of `N` layers of thickness `dz`. Every state
variable is a matrix with one row per profile and one column per layer,
so a batch of `B` profiles, each with its own parameters, climate and
age, runs in one call.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``2``, dz ``=`` ``0.05``)`\
`g`\
`#> <pg_grid> 40 layers of 0.05 m, 0-2 m`

![Figure 1. The processes of the column model, numbered in the order a
time step applies them.](PedoGen_files/figure-html/schematic-1.png)

Figure 1. The processes of the column model, numbered in the order a
time step applies them.

Within a step the model applies, in order: carbon input and decay,
weathering (with iron oxides, kaolinite and gibbsite when requested),
clay illuviation, bioturbation, then biocycling and leaching of bases.
The carbon pools and the exchangeable bases turn over fast, so
bioturbation mixes them within their own process, solved together with
it. Reactions are integrated exactly over the step, and transport
implicitly, so the step can be decades to thousands of years long
without the scheme becoming unstable.

### State variables

| State | Unit | Meaning | Process |
|----|----|----|----|
| `Cf`, `Cs` | kg C m⁻³ | Fast and slow organic carbon | carbon |
| `Cd`, `Cm`, `Ci` | kg C m⁻³ | Deep carbon, carbon held by the clay, inherited carbon | carbon (`f_doc`, `f_min`, `c_inh` above 0) |
| `Rf`, `Rs`, `Rd`, `Rm`, `Ri` | kg C m⁻³ | Carbon of each pool times its fraction modern | radiocarbon |
| `P` | kg m⁻³ | Weatherable primary minerals | weathering |
| `Ps` | kg m⁻³ | Slow primary minerals (beside `P`) | slow_minerals |
| `Cl` | kg m⁻³ | Clay (all clay minerals) | weathering, illuviation |
| `Fi` | kg m⁻³ | Fine clay (part of the clay) | fine_clay |
| `Kc`, `Gb` | kg m⁻³ | Kaolinite and gibbsite (part of the clay) | kaolinisation, gibbsite |
| `Fo`, `Fp`, `Fg` | kg Fe m⁻³ | Iron oxides; iron of resistant and of fast-weathering minerals | iron_oxides |
| `Fm` | kg Fe m⁻³ | Iron oxides in redox concentrations (part of `Fo`) | redox |
| `Bx` | molc m⁻³ | Exchangeable bases (Ca, Mg, K, Na) | leaching, biocycling |
| `Cc`, `Ns` | molc m⁻³ | Calcite; sodium salts (part of `Cc`) | carbonates, sodium |
| `Na` | molc m⁻³ | Exchangeable sodium (part of `Bx`) | sodium |

## Parameters and climate

[`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
returns every parameter at its default, as a tensor with one value per
profile. Any of them can be set, with one value or one per profile.
[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
lists them with their units; the full table is in
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md).

\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2e-4``, ``4e-4``)``, B ``=`` ``2``)`\
`p``$``kd`\
`#> torch_tensor`\
`#> 0.0001 *`\
`#>  2.0000`\
`#>  4.0000`\
`#> [ CPUDoubleType{2} ]`\
[`head`](https://rdrr.io/r/utils/head.html)`(`[`pg_param_table`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"name"``, ``"process"``, ``"default"``, ``"unit"``)``]``, ``8``)`\
`#>     name      process default          unit`\
`#> 1  I_tot       carbon 0.30000 kg C m-2 yr-1`\
`#> 2 lambda       carbon 0.15000             m`\
`#> 3     kf       carbon 0.50000          yr-1`\
`#> 4     ks       carbon 0.00400          yr-1`\
`#> 5      h       carbon 0.15000             -`\
`#> 6     D0 bioturbation 0.00010       m2 yr-1`\
`#> 7     zb bioturbation 0.15000             m`\
`#> 8     kw   weathering 0.00002          yr-1`

The climate of a profile is its mean annual temperature (°C) and the
water that percolates below the root zone (m yr⁻¹).
[`pg_percolation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)
estimates percolation (m yr⁻¹) from precipitation `P` (mm) and
temperature `T` with Turc’s actual evapotranspiration:

\\\[ \mathrm{AET} = \frac{P}{\sqrt{0.9 + P^2 / L^2}}, \qquad L = 300 +
25\\,T + 0.05\\,T^3, \qquad q = P - \mathrm{AET} \quad (\mathrm{mm}).
\\\]

With `cv > 0` the precipitation of a year varies around its mean
(lognormal), and the mean percolation is integrated over that spread:
wet years percolate far more than dry years compensate.

\
`map`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``200``, ``2000``, by ``=`` ``50``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``map``, ``1000`` ``*`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``map``, ``15``)``, type ``=`` ``"l"``, lwd ``=`` ``2``, col ``=`` ``"#0072B2"``,`\
`     xlab ``=`` ``"Mean annual precipitation (mm)"``, ylab ``=`` ``"Percolation (mm/yr)"``, las ``=`` ``1``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``map``, ``1000`` ``*`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``map``, ``15``, cv ``=`` ``0.3``)``, lwd ``=`` ``2``, col ``=`` ``"#D55E00"``, lty ``=`` ``2``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``map``, ``1000`` ``*`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``map``, ``25``)``, lwd ``=`` ``2``, col ``=`` ``"#009E73"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topleft"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"15 °C"``, ``"15 °C, cv 0.3"``, ``"25 °C"``)``, lwd ``=`` ``2``, bty ``=`` ``"n"``,`\
`       col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``)``, lty ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``, ``1``)``)`

![Figure 2. Annual percolation from Turc's evapotranspiration, for a
constant climate and for precipitation that varies between
years.](PedoGen_files/figure-html/percolation-1.png)

Figure 2. Annual percolation from Turc’s evapotranspiration, for a
constant climate and for precipitation that varies between years.

[`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
holds the climate of each profile:

\
`f`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``900``, ``15``)``, B ``=`` ``4``)`\
`f``$``perc`\
`#> torch_tensor`\
`#>  0.2695`\
`#>  0.2695`\
`#>  0.2695`\
`#>  0.2695`\
`#> [ CPUDoubleType{4} ]`

## A first chronosequence

Four profiles of the same parent material, 1 kyr to 300 kyr old, in one
batch. With `steps`, each profile runs in the same number of steps, each
of length `age / steps`; the age is then a smooth input of the model.

\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``1e4``, ``1e5``, ``3e5``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``4``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``200``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``4``)``)`\
`sim`\
`#> <pg_sim> 4 profile(s), 1000-3e+05 yr in 200 steps of 5-1500 yr, 1 recorded time(s)`\
`#> SOC stock (kg C m-2): 11.64 11.85 11.85 11.85`

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc_pct"``, ``"clay_pct"``, ``"primary"``)``)`

![Figure 3. Organic carbon and clay of the four profiles. Clay grows
with age, is washed out of the topsoil and accumulates as a textural B
horizon.](PedoGen_files/figure-html/chrono-plot-1.png)

Figure 3. Organic carbon and clay of the four profiles. Clay grows with
age, is washed out of the topsoil and accumulates as a textural B
horizon.

[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
turns a simulation into a horizon table in centimetres, the convention
of `aqp` (with `spc = TRUE` it returns a `SoilProfileCollection`):

\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`knitr``::`[`kable`](https://rdrr.io/pkg/knitr/man/kable.html)`(`[`head`](https://rdrr.io/r/utils/head.html)`(``h``[``h``$``id`` ``==`` ``"p004"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"id"``, ``"top"``, ``"bottom"``, ``"soc_pct"``, ``"clay_pct"``, ``"age"``)``]``, ``6``)``,`\
`             digits ``=`` ``2``)`

|     | id   | top | bottom | soc_pct | clay_pct |   age |
|:----|:-----|----:|-------:|--------:|---------:|------:|
| 121 | p004 |   0 |      5 |    3.32 |     0.97 | 3e+05 |
| 122 | p004 |   5 |     10 |    3.06 |     0.97 | 3e+05 |
| 123 | p004 |  10 |     15 |    2.66 |     0.99 | 3e+05 |
| 124 | p004 |  15 |     20 |    2.18 |     1.02 | 3e+05 |
| 125 | p004 |  20 |     25 |    1.69 |     1.06 | 3e+05 |
| 126 | p004 |  25 |     30 |    1.24 |     1.12 | 3e+05 |

Summaries of the whole profile are tensors with one value per profile:

\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``age ``=`` ``ages``,`\
`           soc_stock ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``sim``)``)``,`\
`           mineral_mass ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``sim``)``)``,`\
`           textural_ratio ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``sim``)``)``)`\
`#>     age soc_stock mineral_mass textural_ratio`\
`#> 1 1e+03  11.64228     795.9390       1.129781`\
`#> 2 1e+04  11.85000     762.2930       1.811538`\
`#> 3 1e+05  11.85000     588.7232       7.835574`\
`#> 4 3e+05  11.85000     495.1506      36.424914`

and the simulation keeps the cumulative mass budgets (kg m⁻²): carbon
put in and respired, mineral mass dissolved by weathering, clay leached
below the column.

\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``age ``=`` ``ages``,`\
`           input ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``input``)``, respired ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``respired``)``,`\
`           dissolved ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``dissolved``)``, clay_leached ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``leached``)``)`\
`#>     age input   respired  dissolved clay_leached`\
`#> 1 1e+03   300   288.3577   4.001014   0.05999523`\
`#> 2 1e+04  3000  2988.1500  37.071268   0.63569579`\
`#> 3 1e+05 30000 29988.1500 203.081447   8.19530551`\
`#> 4 3e+05 90000 89988.1500 279.193542  25.65588893`

## More processes

The default run has four processes. The exchange complex, the soil
reaction, clay mineralogy, iron oxides, soil colour, redox, calcite,
decalcification, sodium and the hillslope catena are opt-in. With
leaching and biocycling the profile acidifies from the top down:

\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``, ``"bioturbation"``)`\
`sim_b`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``4``, kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``ages``, steps ``=`` ``200``,`\
`                     forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``4``)``, processes ``=`` ``proc``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim_b``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"bs_pct"``, ``"ph_h2o"``, ``"cec_cmol"``)``)`

![Figure 4. Base saturation and pH once bases are leached and cycled by
roots. A depletion front moves down with
age.](PedoGen_files/figure-html/acid-1.png)

Figure 4. Base saturation and pH once bases are leached and cycled by
roots. A depletion front moves down with age.

The values of `kb` and `cb` here are the ones chosen on four USGS
chronosequences
([`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)).

## Following one profile through time

`record_every` keeps the state every so many years; `time` picks which
one to read.

\
`one`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, dt ``=`` ``500``, record_every ``=`` ``25000``)`\
`one``$``times``[``, ``1``]`\
`#> [1]  25000  50000  75000 100000`\
`cols`` ``<-`` `[`hcl.colors`](https://rdrr.io/r/grDevices/palettes.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``one``$``times``)`` ``+`` ``1``, ``"YlOrBr"``, rev ``=`` ``TRUE``)``[``-``1``]`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``1``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``30``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``200``, ``0``)``, xlab ``=`` ``"Clay (%)"``, ylab ``=`` ``"Depth (cm)"``, las ``=`` ``1``)`\
`for`` ``(``k`` ``in`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``one``$``times``)``)``)`` ``{`\
`  ``d`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``one``, time ``=`` ``k``, spc ``=`` ``FALSE``)`\
`  `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``d``$``clay_pct``, ``(``d``$``top`` ``+`` ``d``$``bottom``)`` ``/`` ``2``, col ``=`` ``cols``[``k``]``, lwd ``=`` ``2``)`\
`}`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``one``$``times``[``, ``1``]`` ``/`` ``1000``, ``"kyr"``)``, col ``=`` ``cols``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`

![Figure 5. One profile recorded every 25 kyr: clay of each recorded
time.](PedoGen_files/figure-html/history-1.png)

Figure 5. One profile recorded every 25 kyr: clay of each recorded time.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

## Gradients

Every number the model returns is a torch tensor that remembers how it
was computed. Mark the parameters you want gradients for (on the
unconstrained scale on which they are fitted,
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)),
simulate, and call `$backward()`:

\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`raw``$``kd``$``requires_grad_``(``TRUE``)`\
`#> torch_tensor`\
`#> -8.1117`\
`#> [ CPUDoubleType{1} ][ requires_grad = TRUE ]`\
`raw``$``kw``$``requires_grad_``(``TRUE``)`\
`#> torch_tensor`\
`#> -10.8198`\
`#> [ CPUDoubleType{1} ][ requires_grad = TRUE ]`\
`s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``100``)`\
`tr`` ``<-`` `[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``s``)`\
`tr``$``backward``(``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``textural_ratio ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``tr``)``,`\
`  d_dlog_kd ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``raw``$``kd``$``grad``)``, d_dlog_kw ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``raw``$``kw``$``grad``)``)`\
`#> textural_ratio      d_dlog_kd      d_dlog_kw `\
`#>       7.608423      10.726283       1.770890`

Doubling `kd` (clay mobilisation) raises the textural ratio by about
`log(2)` times its derivative; doubling `kw` (weathering) by less. These
gradients are what
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
descends.

## Time step

Illuviation and the mixing of the clay take the step in turn (operator
splitting), which is first-order in the step: the error falls in
proportion to `1 / steps`. The figure compares the textural ratio at 100
kyr with a run of 3200 steps.

\
`ref`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``3200``)``)``)`\
`n`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``25``, ``50``, ``100``, ``200``, ``400``, ``800``)`\
`err`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(``n``, ``function``(``k``)`` ``{`\
`  `[`abs`](https://rdrr.io/r/base/MathFun.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``k``)``)``)`` ``-`` ``ref``)`` ``/`` ``ref`\
`}``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.5``, ``1``, ``1``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``n``, ``100`` ``*`` ``err``, log ``=`` ``"xy"``, pch ``=`` ``19``, col ``=`` ``"#0072B2"``, las ``=`` ``1``,`\
`     xlab ``=`` ``"Number of steps"``, ylab ``=`` ``"Relative error (%)"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``n``, ``100`` ``*`` ``err``[``1``]`` ``*`` ``n``[``1``]`` ``/`` ``n``, lty ``=`` ``2``)`

![Figure 6. Error of the textural ratio against the number of steps (log
scales). The dashed line has slope
-1.](PedoGen_files/figure-html/convergence-1.png)

Figure 6. Error of the textural ratio against the number of steps (log
scales). The dashed line has slope -1.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

200 steps are within a few per cent of the converged answer for clay;
the exchange complex, with its own coupled step, converges faster
([`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)).

## Where to go next

- The equations of each process: the process vignettes, including
  [`vignette("hillslope")`](https://hugomachadorodrigues.github.io/PedoGen/articles/hillslope.md)
  for profiles chained down a slope.
- Fitting the model to measured profiles:
  [`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md).
- Classifying simulated profiles:
  [`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md).
- The design document, `design/design.md` in the source repository, is
  the contract between the equations and the code, with every
  calibration decision and its evidence.
