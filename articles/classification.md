# Horizons, classification and taxonomic trajectories

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`

Functions covered:
[`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md),
[`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md),
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md),
[`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md),
[`pg_onset()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md).

A simulated profile can be classified at any age, which gives its
taxonomic trajectory: when did this soil become a Luvisol, an Alfisol,
an Argissolo? Classification uses the keys of the
[soilKey](https://github.com/HugoMachadoRodrigues/soilKey) package
(Rodrigues 2026; WRB 2022, SiBCS and USDA Soil Taxonomy), which is
suggested, not required. The classes below are those of soilKey 0.9.496
or later; earlier versions, with other rules, give other classes for the
same soil.

## From layers to horizons

A key reads genetic horizons, not a stack of thin layers: the WRB argic
horizon, for example, needs its clay increase within 15 cm of
transition, so a smooth gradient cut into 5-cm layers never passes.
[`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)
cuts each profile into \\(k\\) contiguous horizons of at least
`min_thickness` cm by optimal one-dimensional segmentation (Fisher 1958;
Bellman 1961). With \\(y_i\\) the standardised log clay and log organic
carbon of layer \\(i\\), \\(\bar y_j\\) their mean in horizon \\(j\\)
and \\(N\\) the number of layers, it chooses the boundaries \\(0 = b_0
\< b_1 \< \dots \< b_k = N\\) that minimise

\\\[ \sum\_{j=1}^{k}\\ \sum\_{i = b\_{j-1}+1}^{b_j} \left\lVert y_i -
\bar y_j \right\rVert^2, \\\]

by dynamic programming (exact, \\(O(kN^2)\\)): with \\(c(i, j)\\) the
inner sum over layers \\(i\\) to \\(j\\), the best cost of cutting the
first \\(j\\) layers into \\(m\\) horizons is

\\\[ D_m(j) = \min\_{i \< j}\left\[D\_{m-1}(i) + c(i + 1, j)\right\],
\qquad D_1(j) = c(1, j). \\\]

Each horizon takes the mean of its layers, so stocks are conserved.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``100``)`\
`hz`` ``<-`` `[`pg_horizonate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)`(``sim``, k ``=`` ``5``)`

![Figure 1. Clay of one 100 kyr soil, by layer and by
horizon.](classification_files/figure-html/horizonate-figure-1.png)

Figure 1. Clay of one 100 kyr soil, by layer and by horizon.

| Horizon | Top (cm) | Bottom (cm) | Clay (%) | Organic carbon (%) |
|--------:|---------:|------------:|---------:|-------------------:|
|       1 |        0 |          40 |     3.69 |               1.95 |
|       2 |       40 |          65 |     6.74 |               0.22 |
|       3 |       65 |          90 |    14.84 |               0.04 |
|       4 |       90 |         145 |    23.35 |               0.00 |
|       5 |      145 |         200 |    15.44 |               0.00 |

The five horizons of this soil. {.table .table .pedo}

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
that the evidence grade of the classification shows it. The model does
not simulate clay films: `films` below is an assumption, and it decides
when the argic horizon appears (see the last table of the trajectories).
Site attributes, such as the moisture and temperature regimes of Soil
Taxonomy, go in `site`.

\
`# assumed: clay films where a horizon has 1.2 times the clay of the surface`\
`films`` ``<-`` ``function``(``h``)`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``h``$``clay_pct`` ``>`` ``1.2`` ``*`` ``h``$``clay_pct``[``1``]``, ``"common"``, ``NA``)`\
`static`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``, clay_films_amount ``=`` ``films``)`\
`site`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``soil_moisture_regime ``=`` ``"udic"``, soil_temperature_regime ``=`` ``"mesic"``)`

## Classifying a batch

[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
classifies every profile of a simulation, in each system, and evaluates
named diagnostics:

\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``,`\
`          ``"bioturbation"``)`\
`sim_b`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, B ``=`` ``3``)``, ``g``,`\
`                     years ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``1e4``, ``3e5``)``, steps ``=`` ``100``,`\
`                     forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``3``)``, processes ``=`` ``proc``)`\
`cl`` ``<-`` `[`pg_classify`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)`(``sim_b``, systems ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"wrb2022"``, ``"usda"``, ``"sibcs"``)``, static ``=`` ``static``,`\
`                  site ``=`` ``site``)`

| Age | WRB 2022 | Soil Taxonomy | SiBCS (order) | Argic horizon |
|:---|:---|:---|:---|:---|
| 1 kyr | Hypereutric Regosol (Loamic, Humic) | Typic Udorthents | not determined | no |
| 10 kyr | Haplic Luvisol (Loamic, Cutanic, Epidystric, Epic, Humic, Profondic) | Typic Hapludalfs | not determined | yes |
| 300 kyr | Haplic Alisol (Loamic, Cutanic, Differentic, Hyperdystric, Endic, Humic, Profondic) | Typic Paleudults | Argissolos | yes |

One soil at three ages, in three systems. {.table .table .pedo}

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
`                    systems ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"wrb2022"``, ``"usda"``, ``"sibcs"``)``, static ``=`` ``static``,`\
`                    site ``=`` ``site``)`\
`on`` ``<-`` `[`pg_onset`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md)`(``tr``, by ``=`` ``"usda_order"``)`

| Order    | First seen (kyr) | Last seen (kyr) |
|:---------|-----------------:|----------------:|
| Entisols |              0.3 |             3.2 |
| Alfisols |              5.6 |            56.2 |
| Ultisols |            100.0 |           562.3 |

Age range of each order, Soil Taxonomy. {.table .table .pedo}

Two quantities of the subsoil decide the last step. With \\(B\\) the
exchangeable bases, \\(\mathrm{Al}\\) the exchangeable aluminium and
\\(\mathrm{CEC}\\) the exchange capacity (cmol_(c) kg⁻¹), a Luvisol
becomes an Alisol when there is more aluminium than bases (left) in at
least half of the thickness between 50 and 100 cm, and an Alfisol
becomes an Ultisol when the base saturation of the deep subsoil is low
(right):

\\\[ \frac{\mathrm{Al}}{B + \mathrm{Al}} \> 0.50 \qquad\qquad
\frac{B}{\mathrm{CEC}} \< 0.35 . \\\]

The WRB rule compares aluminium with the bases, not the bases with the
CEC: this soil is still a Luvisol at 56 kyr, when its base saturation
between 50 and 100 cm is 21 %.

![Figure 2. The classes one soil goes through, and what decides the last
step.](classification_files/figure-html/timeline-1.png)

Figure 2. The classes one soil goes through, and what decides the last
step.

With the assumed clay films, the profile goes from a Regosol to a
Luvisol between 1.8 and 3.2 kyr and from an Entisol to an Alfisol
between 3.2 and 5.6 kyr. It becomes an Alisol and an Ultisol when
leaching has taken the bases of its subsoil, between 56 and 100 kyr. At
the last age the WRB class is a Regosol again: the argic horizon then
starts below 100 cm, too deep for an Alisol. The SiBCS key needs more
than the simulated attributes for the youngest stages; there the class
is missing.

The early dates rest on the clay films. The same soil, classified
without them from 32 kyr on (before that it has no argic horizon
either):

\
`bare`` ``<-`` `[`pg_trajectory`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, ages ``=`` ``ages``[``ages`` ``>`` ``3e4``]``,`\
`                      forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``)``, steps ``=`` ``100``, processes ``=`` ``proc``,`\
`                      systems ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"wrb2022"``, ``"usda"``)``, static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``)``,`\
`                      site ``=`` ``site``)`

| System        | Class   | With assumed films | Without films |
|:--------------|:--------|-------------------:|--------------:|
| WRB           | Luvisol |                3.2 |            56 |
| WRB           | Alisol  |                100 |           100 |
| Soil Taxonomy | Alfisol |                5.6 |         never |
| Soil Taxonomy | Ultisol |                100 |         never |

First age of each class (kyr). {.table .table .pedo}

Without films, WRB accepts the argic horizon only once the clay increase
alone is large and sharp enough, between 32 and 56 kyr, and Soil
Taxonomy, which asks for films as evidence of illuviation, keeps the
soil an Entisol to the last age, 560 kyr. The date of the Alisol does
not depend on them.

## How it compares with the field

On three USGS chronosequences with published Alfisols and Ultisols
(Honcut, Merced, Cowlitz River), with the rates fitted in
[`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md)
and the exchange complex of
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md),
the simulated profiles fall on the published side of the Alfisol-Ultisol
boundary for 24 of 25 profiles. Clay films were assumed there by the
same rule:

| Chronosequence | Profiles | Order as published |
|:---------------|---------:|-------------------:|
| Honcut         |       10 |                 10 |
| Merced         |        9 |                  9 |
| Cowlitz River  |        6 |                  5 |
| All            |       25 |                 24 |

Profiles on the published side. {.table .table .pedo}

The scripts are `dev/m6_bases.R` and `dev/m6_kb.R` in the repository;
the report is `design/m6-kb-results.md`. The options of the trajectory
are in the article of
[`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_trajectory.html).

## References

- Bellman R (1961). On the approximation of curves by line segments
  using dynamic programming. *Communications of the ACM* 4, 284.
  [doi](https://doi.org/10.1145%2F366573.366611)
- Fisher WD (1958). On grouping for maximum homogeneity. *Journal of the
  American Statistical Association* 53, 789–798.
  [doi](https://doi.org/10.1080%2F01621459.1958.10501479)
- IUSS Working Group WRB (2022). *World Reference Base for Soil
  Resources*, 4th ed. International Union of Soil Sciences, Vienna.
- Rodrigues H (2026). *soilKey: Automated soil profile classification
  per WRB 2022, SiBCS 5, and USDA Soil Taxonomy 13*. R package.
- Santos HG, Jacomine PKT, Anjos LHC, et al. (2018). *Sistema Brasileiro
  de Classificação de Solos*, 5th ed. Embrapa, Brasília.
- Soil Survey Staff (2014). *Keys to Soil Taxonomy*, 12th ed. USDA
  Natural Resources Conservation Service, Washington, DC.
