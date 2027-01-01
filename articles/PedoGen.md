# Getting started with PedoGen

PedoGen simulates how a soil profile forms. It follows a one-dimensional
column of soil from fresh parent material through thousands to millions
of years. Organic carbon builds up, primary minerals weather into clay,
clay moves down into a textural B horizon, bases are leached and the
profile acidifies, iron oxides redden it.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`

A soil through time takes one call. Five profiles start from the same
parent material and differ only in age:

\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``1e4``, ``1e5``, ``3e5``, ``1e6``)`\
`soil`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`\
`  `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``5``, kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``,       ``# rates; B profiles`\
`  `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``2``, dz ``=`` ``0.025``)``,                 ``# 2 m in layers of 2.5 cm`\
`  years ``=`` ``ages``, steps ``=`` ``200``,`\
`  forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``20``, B ``=`` ``5``)``,         ``# climate`\
`  processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"iron_oxides"``, ``"illuviation"``, ``"biocycling"``,`\
`                ``"leaching"``, ``"bioturbation"``, ``"colour"``)``)`

![Figure 1. Under a dark topsoil, clay moves down and the subsoil
reddens.](PedoGen_files/figure-html/soil-plot-1.png)

Figure 1. Under a dark topsoil, clay moves down and the subsoil reddens.

The hue follows the hematite (Torrent et al. 1983), the value and the
chroma follow the carbon and the oxides
([`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)).

The model is written in [torch](https://torch.mlverse.org/), so every
simulated property is a differentiable function of the rates, the
climate and the age (automatic differentiation, Baydin et al. 2015).
That lets the package fit process rates to observed profiles by gradient
descent, learn them from soil-forming factors, and ask what a profile
would look like under another land use.

This vignette runs the model end to end. The others take one theme each,
with its equations:

| Vignette | Topic |
|:---|:---|
| [`vignette("own-profiles")`](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.md) | From your tables to a fitted model |
| [`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md) | Carbon input and decay, mixing by soil fauna |
| [`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md) | Weathering, clay formation and illuviation, kaolinite and gibbsite |
| [`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md) | Exchange complex, leaching, biocycling, pH, calcite and sodium |
| [`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md) | Iron oxides, hematite and goethite, Munsell colour |
| [`vignette("hillslope")`](https://hugomachadorodrigues.github.io/PedoGen/articles/hillslope.md) | Profiles chained down a slope |
| [`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md) | Parameters, gradients and what profiles can tell |
| [`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md) | Fitting rates to measured chronosequences |
| [`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md) | Learning rates from climate across sites |
| [`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md) | Horizons, soil classification and taxonomic trajectories |
| [`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md) | Land-use counterfactuals |

The other vignettes. {.table .table .pedo}

## The soil column

A profile is a stack of `N` layers of thickness `dz`. Every state
variable is a matrix with one row per profile and one column per layer,
so a batch of `B` profiles, each with its own parameters, climate and
age, runs in one call.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``depth ``=`` ``2``, dz ``=`` ``0.05``)`\
`g`\
`#> <pg_grid> 40 layers of 0.05 m, 0-2 m`

![Figure 2. The processes, numbered in the order a time step applies
them.](PedoGen_files/figure-html/schematic-1.png)

Figure 2. The processes, numbered in the order a time step applies them.

Within a step the model applies, in order: carbon input and decay,
weathering (with iron oxides, kaolinite and gibbsite when requested),
clay illuviation, bioturbation, then biocycling and leaching of bases.
The carbon pools and the exchangeable bases turn over fast, so
bioturbation mixes them within their own process, solved together with
it. Reactions are integrated exactly over the step, and transport
implicitly, so a step can last decades to thousands of years without the
scheme becoming unstable.

### State variables

| State | Unit | Meaning | Process |
|:---|:---|:---|:---|
| `Cf`, `Cs` | kg C m⁻³ | Fast and slow organic carbon | carbon |
| `Cd`, `Cm`, `Ci` | kg C m⁻³ | Deep carbon, carbon held by the clay, inherited carbon | carbon (`f_doc`, `f_min`, `c_inh` above 0) |
| `Rf`, `Rs`, `Rd`, `Rm`, `Ri` | kg C m⁻³ | Carbon of each pool times its fraction modern | radiocarbon |
| `P` | kg m⁻³ | Weatherable primary minerals | weathering |
| `Ps` | kg m⁻³ | Slow primary minerals (beside `P`) | slow_minerals |
| `Cl` | kg m⁻³ | Clay (all clay minerals) | weathering, illuviation |
| `Fi` | kg m⁻³ | Fine clay (part of the clay) | fine_clay |
| `Kc`, `Gb` | kg m⁻³ | Kaolinite and gibbsite (part of the clay) | kaolinisation, gibbsite |
| `Fo`, `Fp`, `Fg` | kg Fe m⁻³ | Iron oxides; iron of resistant and of fast-weathering minerals | iron_oxides |
| `Fm` | kg Fe m⁻³ | Iron oxides in redox concentrations (part of `Fo`) | redox |
| `Bx` | mol_(c) m⁻³ | Exchangeable bases (Ca, Mg, K, Na) | leaching, biocycling |
| `Cc`, `Ns` | mol_(c) m⁻³ | Calcite; sodium salts (part of `Cc`) | carbonates, sodium |
| `Na` | mol_(c) m⁻³ | Exchangeable sodium (part of `Bx`) | sodium |

What the model follows in each layer. {.table .table .pedo}

## Parameters and climate

[`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_params.html)
returns every parameter at its default, as a tensor with one value per
profile. Any of them can be set, with one value or one per profile.

\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2e-4``, ``4e-4``)``, B ``=`` ``2``)`\
`p``$``kd`\
`#> torch_tensor`\
`#> 0.0001 *`\
`#>  2.0000`\
`#>  4.0000`\
`#> [ CPUDoubleType{2} ]`

[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
lists them with their units; the full table is in
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md).
The first ones:

| Name | Meaning | Process | Default | Unit |
|:---|:---|:---|---:|:---|
| `I_tot` | Total carbon input to the column | carbon | 0.3 | kg C m⁻² yr⁻¹ |
| `lambda` | e-folding depth of the carbon input profile | carbon | 0.15 | m |
| `kf` | Decay rate of the fast SOC pool | carbon | 0.5 | yr⁻¹ |
| `ks` | Decay rate of the slow SOC pool | carbon | 0.004 | yr⁻¹ |
| `h` | Fraction of decayed fast carbon transferred to the slow pool | carbon | 0.15 | – |
| `D0` | Bioturbation diffusivity at the surface | bioturbation | 1e-04 | m² yr⁻¹ |
| `zb` | e-folding depth of bioturbation | bioturbation | 0.15 | m |
| `kw` | Weathering rate of primary minerals at the surface and at 10 °C | weathering | 2e-05 | yr⁻¹ |

Eight of the parameters. {.table .table .pedo}

The climate of a profile is its mean annual temperature (°C) and the
water that percolates below the root zone (m yr⁻¹).
[`pg_percolation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)
estimates percolation from precipitation \\(P\\) (mm) and temperature
\\(T\\) (°C) with Turc’s actual evapotranspiration (AET):

\\\[ \mathrm{AET} = \frac{P}{\sqrt{0.9 + P^2 / L^2}}, \qquad L = 300 +
25\\,T + 0.05\\,T^3, \qquad q(P) = \max(P - \mathrm{AET},\\ 0) \quad
(\mathrm{mm}). \\\]

With `cv > 0` the precipitation of a year is \\(mP\\), with \\(m\\)
lognormal of mean 1 and coefficient of variation `cv`, and the
percolation is the mean over the years:

\\\[ \bar q = \mathrm{E}\left\[q(mP)\right\], \qquad \ln m \sim
\mathcal{N}\\!\left(-\tfrac{s^2}{2},\\ s^2\right), \qquad s^2 = \ln(1 +
\mathrm{cv}^2). \\\]

Percolation curves upwards with precipitation, so wet years add more
than dry years take away, and \\(\bar q \> q(P)\\).

![Figure 3. Turc's water balance, and what warmth and variable rain do
to it.](PedoGen_files/figure-html/percolation-1.png)

Figure 3. Turc’s water balance, and what warmth and variable rain do to
it.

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

[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
turns a simulation into a horizon table in centimetres, the convention
of `aqp` (with `spc = TRUE` it returns a `SoilProfileCollection`), ready
to plot. `plot(sim)` draws the profiles directly.

\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`

![Figure 4. Carbon settles in about a thousand years; clay keeps
moving.](PedoGen_files/figure-html/chrono-plot-1.png)

Figure 4. Carbon settles in about a thousand years; clay keeps moving.

Clay grows with age, is washed out of the topsoil and accumulates as a
textural B horizon. Six layers of the oldest profile:

| Top (cm) | Bottom (cm) | Organic carbon (%) | Clay (%) | Primary minerals (kg m⁻³) |
|---------:|------------:|-------------------:|---------:|--------------------------:|
|        0 |           5 |               3.32 |     0.97 |                      1.03 |
|       20 |          25 |               1.69 |     1.06 |                      1.04 |
|       45 |          50 |               0.27 |     1.75 |                      1.15 |
|       95 |         100 |               0.01 |    15.86 |                      5.60 |
|      145 |         150 |               0.00 |    33.12 |                     35.03 |
|      195 |         200 |               0.00 |    20.38 |                     82.05 |

The 300 kyr profile by depth. {.table .table .pedo}

Summaries of the whole profile are tensors with one value per profile
([`pg_stock()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md),
[`pg_mineral_mass()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md),
[`pg_textural_ratio()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)),
and the simulation keeps the cumulative mass budgets. The mineral budget
closes: the mass lost since the start is what weathering dissolved plus
the clay leached below the column.

\\\[ \underbrace{\sum_i (P_i + C\_{l,i})\\,\Delta z}\_{\text{at age } t}
\\;=\\; \underbrace{\sum_i (P_i + C\_{l,i})\\,\Delta z}\_{\text{at age }
0} \\;-\\; \text{dissolved} \\;-\\; \text{clay leached} \\\]

\
`budget`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(`\
`  age ``=`` ``ages`` ``/`` ``1000``,`\
`  soc_stock ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``sim``)``)``,`\
`  textural_ratio ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``sim``)``)``,`\
`  mineral_mass ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_mineral_mass`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_mineral_mass.md)`(``sim``)``)``,`\
`  dissolved ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``dissolved``)``,`\
`  clay_leached ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``leached``)``,`\
`  carbon_input ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``input``)``,`\
`  carbon_respired ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``respired``)``)`

| Age (kyr) | Carbon stock | Textural ratio (–) | Mineral mass | Dissolved | Clay leached | Carbon input | Carbon respired |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 11.64 | 1.1 | 796 | 4 | 0 | 300 | 288 |
| 10 | 11.85 | 1.8 | 762 | 37 | 1 | 3000 | 2988 |
| 100 | 11.85 | 7.8 | 589 | 203 | 8 | 30000 | 29988 |
| 300 | 11.85 | 36.4 | 495 | 279 | 26 | 90000 | 89988 |

Summaries and mass budgets (kg m⁻²). {.table .table .pedo}

## More processes

The default run has four processes. The exchange complex, the soil
reaction, clay mineralogy, iron oxides, soil colour, redox, calcite,
decalcification, sodium and the hillslope catena are opt-in. With
leaching and biocycling the profile acidifies from the top down:

\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``,`\
`          ``"bioturbation"``)`\
`sim_b`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``4``, kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``ages``,`\
`                     steps ``=`` ``200``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``4``)``, processes ``=`` ``proc``)`

![Figure 5. A front of base depletion moves down, and the pH follows
it.](PedoGen_files/figure-html/acid-plot-1.png)

Figure 5. A front of base depletion moves down, and the pH follows it.

The values of `kb` and `cb` here are the ones chosen on four USGS
chronosequences
([`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)).

## Following one profile through time

`record_every` keeps the state every so many years, and `time` picks
which one to read. One profile, recorded every 1000 years for 100 kyr:

\
`one`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, dt ``=`` ``500``, record_every ``=`` ``1000``)`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``one``$``times``)`\
`#> [1] 100   1`\
`clay_20`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``one``, time ``=`` ``20``, spc ``=`` ``FALSE``)``$``clay_pct``   ``# at 20 kyr`

![Figure 6. The layer richest in clay fills up and
sinks.](PedoGen_files/figure-html/history-plot-1.png)

Figure 6. The layer richest in clay fills up and sinks.

## Gradients

Every number the model returns is a torch tensor that remembers how it
was computed. Mark the parameters you want gradients for (on the
unconstrained scale on which they are fitted,
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)),
simulate, and call `$backward()`:

\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`for`` ``(``k`` ``in`` `[`c`](https://rdrr.io/r/base/c.html)`(``"kd"``, ``"kw"``)``)`` ``raw``[[``k``]``]``$``requires_grad_``(``TRUE``)`\
`s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``100``)`\
`tr`` ``<-`` `[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``s``)`\
`tr``$``backward``(``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``textural_ratio ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``tr``)``,`\
`  d_dlog_kd ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``raw``$``kd``$``grad``)``, d_dlog_kw ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``raw``$``kw``$``grad``)``)`\
`#> textural_ratio      d_dlog_kd      d_dlog_kw `\
`#>       7.608423      10.726283       1.770890`

The rates are positive and fitted as logarithms, so these are
\\(\partial\\,\mathrm{TR} / \partial \ln k\\). One backward pass gives
them all; a finite difference needs two more runs for each parameter,

\\\[ \frac{\partial\\,\mathrm{TR}}{\partial \ln k} \approx
\frac{\mathrm{TR}(k\\,e^{\epsilon}) -
\mathrm{TR}(k\\,e^{-\epsilon})}{2\epsilon}, \qquad \epsilon = 10^{-3},
\\\]

and agrees:

| Parameter               | Backpropagation | Finite difference |
|:------------------------|----------------:|------------------:|
| `kd`, clay mobilisation |         10.7263 |           10.7263 |
| `kw`, weathering        |          1.7709 |            1.7709 |

Gradient of the textural ratio, two ways. {.table .table .pedo}

A small increase of `kd` raises the textural ratio more than the same
relative increase of `kw`. These gradients are what
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
descends.

## Time step

Illuviation and the mixing of the clay take the step in turn (operator
splitting), which is first-order in the step \\(\Delta t\\): the error
falls in proportion to \\(1/n\\), with \\(n\\) the number of steps,

\\\[ \varepsilon(n) = \frac{\left\|\mathrm{TR}\_n -
\mathrm{TR}\_{3200}\right\|}{\mathrm{TR}\_{3200}} \\;\propto\\;
\frac{1}{n} . \\\]

\
`ratio`` ``<-`` ``function``(``n``)`` ``{`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``n``)``)``)`\
`}`\
`ref`` ``<-`` ``ratio``(``3200``)`\
`n`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``25``, ``50``, ``100``, ``200``, ``400``, ``800``)`\
`err`` ``<-`` `[`abs`](https://rdrr.io/r/base/MathFun.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``n``, ``ratio``)`` ``-`` ``ref``)`` ``/`` ``ref`

![Figure 7. Twice the steps, half the
error.](PedoGen_files/figure-html/convergence-plot-1.png)

Figure 7. Twice the steps, half the error.

200 steps are within 3 % of the converged answer for clay; the exchange
complex, with its own coupled step, converges faster
([`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)).

## Where to go next

- Your own data, from a table to a fitted model:
  [`vignette("own-profiles")`](https://hugomachadorodrigues.github.io/PedoGen/articles/own-profiles.md).
- The equations of each process: the process vignettes, including
  [`vignette("hillslope")`](https://hugomachadorodrigues.github.io/PedoGen/articles/hillslope.md)
  for profiles chained down a slope.
- Fitting the model to measured profiles:
  [`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md).
- Classifying simulated profiles:
  [`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md).
- One article for each function: [the list on the
  website](https://hugomachadorodrigues.github.io/PedoGen/articles/index.html).
- The design document, `design/design.md` in the source repository, is
  the contract between the equations and the code, with every
  calibration decision and its evidence.

## References

- Baydin AG, Pearlmutter BA, Radul AA, Siskind JM (2015). Automatic
  differentiation in machine learning: a survey. *arXiv*.
  [doi](https://doi.org/10.48550%2FarXiv.1502.05767)
- Torrent J, Schwertmann U, Fechter H, Alférez F (1983). Quantitative
  relationships between soil color and hematite content. *Soil Science*
  136, 354–358.
  [doi](https://doi.org/10.1097%2F00010694-198312000-00004)
- Turc L (1954). Le bilan d’eau des sols: relations entre les
  précipitations, l’évaporation et l’écoulement. *Annales Agronomiques*
  5, 491–596.
