# pg_classify(): name simulated soils in three systems

**In one line.** It runs the keys of WRB 2022, SiBCS and USDA Soil
Taxonomy, as written in the package soilKey, on every simulated profile.

\
[`pg_classify`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)`(``sim``, systems ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"wrb2022"``, ``"sibcs"``, ``"usda"``)``, diagnostics ``=`` ``"argic"``,`\
`            static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``)``, site ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``)``)`\
`# one row per profile: id, age, and for each system the name, the class, the grade`

## The equations

The function describes each profile by horizons, builds the pedon and
hands it to the key. A key is an ordered list of groups \\(g_1, g_2,
\dots\\), each with a test \\(T\\) that can be true, false or undecided.
The class is the first whose test is true:

\\\[ \mathrm{class}(P) = g\_{m}, \qquad m = \min\\{\\, i : T_i(P) =
\mathrm{true} \\,\\}, \qquad P =
\mathrm{pedon}\big(\mathrm{horizons}(S),\\ \texttt{static},\\
\texttt{site}\big). \\\]

An undecided test, for want of an attribute, does not stop the key. The
test that matters most here is the argic horizon. In WRB, clay films can
prove it, or a clay increase from the horizon above (\\(c_a\\)) to the
one below (\\(c_b\\)), within 15 cm:

\\\[ c_b \\;\ge\\; \begin{cases} c_a + 6 & c_a \< 15\\ \\% \\\\
1.4\\,c_a & 15 \le c_a \< 50\\ \\% \\\\ c_a + 20 & c_a \ge 50\\ \\%.
\end{cases} \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| `systems` | keys to run | – | wrb2022, sibcs, usda |
| `diagnostics` | diagnostic horizons to report as true or false | – | argic, B_textural |
| `static` | attributes the model does not simulate | as in soilKey | none |
| `site` | soil moisture and temperature regimes, for USDA | – | none |
| `k` | horizons per profile | – | 5 |
| \\(c\\) | clay of a horizon | % | simulated |

Arguments and symbols. {.table .table .pedo}

## What it looks like

One soil on a grid of ages, with exchangeable bases. The model does not
simulate clay films. The first run says nothing of them; the second
assumes them where a horizon has 1.2 times the clay of the surface.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`ages`` ``<-`` ``10``^`[`seq`](https://rdrr.io/r/base/seq.html)`(``3``, ``5.5``, length.out ``=`` ``16``)`\
`B`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``,`\
`          ``"bioturbation"``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, B ``=`` ``B``)``, ``g``, years ``=`` ``ages``,`\
`                   steps ``=`` ``50``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``B ``=`` ``B``)``, processes ``=`` ``proc``)`\
`site`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``soil_moisture_regime ``=`` ``"udic"``, soil_temperature_regime ``=`` ``"mesic"``)`\
`films`` ``<-`` ``function``(``h``)`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``h``$``clay_pct`` ``>`` ``1.2`` ``*`` ``h``$``clay_pct``[``1``]``, ``"common"``, ``NA``)`\
`plain`` ``<-`` `[`pg_classify`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)`(``sim``, static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``)``, site ``=`` ``site``)`\
`filmy`` ``<-`` `[`pg_classify`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)`(``sim``, static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``, clay_films_amount ``=`` ``films``)``,`\
`                     site ``=`` ``site``)`

![The same simulated soil, named in three systems along
time.](pg_classify_files/figure-html/figure-1.png)

The same simulated soil, named in three systems along time.

In WRB the assumption brings the Luvisol forward by tens of thousands of
years. USDA asks for clay films as evidence, so without them this soil
stays an Entisol.

## In numbers

| Age | WRB 2022 | USDA | SiBCS | Grade |
|:---|:---|:---|:---|:---|
| 1 kyr | Hypereutric Regosol (Loamic, Humic) | Typic Udorthents | no class | E |
| 22 kyr | Haplic Luvisol (Loamic, Cutanic, Epidystric, Epic, Humic, Profondic) | Typic Hapludalfs | Argissolos (cor a determinar) | E |
| 100 kyr | Haplic Alisol (Loamic, Cutanic, Differentic, Hyperdystric, Endic, Humic) | Typic Hapludults | Argissolos (cor a determinar) | E |
| 320 kyr | Haplic Alisol (Loamic, Cutanic, Differentic, Hyperdystric, Endic, Humic, Profondic) | Typic Paleudults | Argissolos (cor a determinar) | E |

Full names, with assumed clay films. {.table .table .pedo}

SiBCS gives no class to the young soil: its key does not choose between
the remaining orders with these attributes, and the column is `NA`.
Grade E means that at least one value was assumed.

## Checked

| Check                                               |   Result |
|:----------------------------------------------------|---------:|
| Argic horizon against the rule above, no clay films | 16 of 16 |
| WRB names against a direct call to soilKey          | 16 of 16 |
| Grade with nothing assumed                          |        D |

Numerical checks. {.table .table .pedo}

## Limits

The name is only as good as the attributes. The model has no structure,
no redox colours unless asked, no coarse fragments. Groups that need
them stay undecided and the key goes past them. Change `static` and `k`
and see what holds.

## Where next

[`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)
simulates and classifies one soil along time in one call.
[`pg_as_pedons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)
shows what the key receives.
[`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md)
compares the classes with those of real chronosequences.

## References

- IUSS Working Group WRB (2022). *World Reference Base for Soil
  Resources*, 4th ed. International Union of Soil Sciences, Vienna.
- Rodrigues H (2026). *soilKey: Automated soil profile classification
  per WRB 2022, SiBCS 5, and USDA Soil Taxonomy 13*. R package.
- Santos HG, Jacomine PKT, Anjos LHC, et al. (2018). *Sistema Brasileiro
  de Classificação de Solos*, 5th ed. Embrapa, Brasília.
- Soil Survey Staff (2014). *Keys to Soil Taxonomy*, 12th ed. USDA
  Natural Resources Conservation Service, Washington, DC.
