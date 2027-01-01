# pg_as_pedons(): simulated soils the keys can read

**In one line.** It writes each simulated profile as a soil description
for the package soilKey, and marks every value as simulated or assumed.

\
`pedons`` ``<-`` `[`pg_as_pedons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)`(``sim``, static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``)``, site ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``)``, k ``=`` ``5``)`\
`pedons``[[``1``]``]``$``horizons``     ``# one row per horizon, in the units of the keys`\
`pedons``[[``1``]``]``$``provenance``   ``# where each value comes from`

## The equations

The model works in mass per volume of soil, the keys in mass per mass of
fine earth. With one bulk density \\(\rho\\) and the horizons of
[`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md):

\\\[ \mathrm{clay} = \frac{100\\,C}{\rho}, \qquad \mathrm{OC} =
\frac{100\\,\mathrm{SOC}}{\rho}, \qquad \mathrm{CEC}\_\mathrm{cmol} =
\frac{100\\,\mathrm{CEC}}{\rho}, \qquad \mathrm{BS} =
\frac{100\\,B}{\mathrm{CEC}} . \\\]

The model has one pool of exchangeable bases, \\(B\\), with sodium apart
when it is simulated. The keys want four cations, but the rules use
their sum, so the pool is written as calcium. If you give the silt, the
sand is the rest:

\\\[ \mathrm{Ca} = B - \mathrm{Na}, \quad \mathrm{Mg} = \mathrm{K} = 0,
\qquad \mathrm{sand} = \max(0,\\ 100 - \mathrm{clay} - \mathrm{silt}).
\\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\rho\\) | bulk density | kg m⁻³ | 1400 |
| \\(C\\), SOC | clay and organic carbon of a horizon | kg m⁻³ | from `sim` |
| CEC, \\(B\\), Na | exchange capacity, bases and sodium | molc m⁻³ | from `sim` |
| `static` | attributes the model does not simulate | as in soilKey | none |
| `site` | moisture and temperature regimes, for example | – | none |

Symbols. {.table .table .pedo}

## What it looks like

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``,`\
`          ``"bioturbation"``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)``, ``g``, years ``=`` ``1e5``, steps ``=`` ``100``,`\
`                   processes ``=`` ``proc``)`\
`films`` ``<-`` ``function``(``h``)`` `[`ifelse`](https://rdrr.io/r/base/ifelse.html)`(``h``$``clay_pct`` ``>`` ``1.2`` ``*`` ``h``$``clay_pct``[``1``]``, ``"common"``, ``NA``)`\
`pd`` ``<-`` `[`pg_as_pedons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_pedons.md)`(``sim``, static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``, clay_films_amount ``=`` ``films``)``)``[[``1``]``]`\
`pd``$``horizons``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"top_cm"``, ``"bottom_cm"``, ``"clay_pct"``, ``"ca_cmol"``, ``"clay_films_amount"``)``]`\
`#>    top_cm bottom_cm  clay_pct   ca_cmol clay_films_amount`\
`#>     <num>     <num>     <num>     <num>            <char>`\
`#> 1:      0        40  3.689809 0.1896038              <NA>`\
`#> 2:     40        65  6.738237 0.2056821            common`\
`#> 3:     65        90 14.843253 0.5184049            common`\
`#> 4:     90       145 23.353527 1.2503663            common`\
`#> 5:    145       200 15.440933 1.2704089            common`

![The pedon of a soil of 100 kyr, as the keys receive
it.](pg_as_pedons_files/figure-html/figure-1.png)

The pedon of a soil of 100 kyr, as the keys receive it.

## In numbers

An attribute in `static` can be one value, one value per horizon, or a
function of the horizons, as `films` above. All of them are recorded as
assumed.

| Value | Source in soilKey | Grade | Attributes | Names |
|:---|:---|:---|---:|:---|
| simulated | `inferred_prior` | D | 10 | `clay_pct`, `oc_pct`, `cec_cmol`, `bs_pct`, `ph_h2o`, `al_cmol`, `ca_cmol`, `k_cmol`, `mg_cmol`, `na_cmol` |
| assumed | `user_assumed` | E | 3 | `silt_pct`, `clay_films_amount`, `sand_pct` |

What the pedon carries. {.table .table .pedo}

soilKey grades evidence from A (measured) to E (assumed), and a
classification takes the worst grade of its pedon. A simulated soil is
never better than D.

## Checked

| Check                                       |  Result |
|:--------------------------------------------|--------:|
| Clay (%) against \\(100\\,C/\rho\\)         | 2.2e-16 |
| Base saturation against Ca over CEC         | 2.2e-16 |
| Bases and Al against the CEC, largest ratio |   0.729 |
| Sand, silt and clay, sum (%)                |     100 |
| Values without a source                     |       0 |

Numerical checks. {.table .table .pedo}

Bases and aluminium do not fill the whole CEC where the pH leaves room
for exchangeable H.

## Where next

[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
builds the pedons and runs the keys in one call;
[`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)
explains the horizons.
[`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md)
puts the steps together.

## References

- IUSS Working Group WRB (2022). *World Reference Base for Soil
  Resources*, 4th ed. International Union of Soil Sciences, Vienna.
- Rodrigues H (2026). *soilKey: Automated soil profile classification
  per WRB 2022, SiBCS 5, and USDA Soil Taxonomy 13*. R package.
- Santos HG, Jacomine PKT, Anjos LHC, et al. (2018). *Sistema Brasileiro
  de Classificação de Solos*, 5th ed. Embrapa, Brasília.
- Soil Survey Staff (2014). *Keys to Soil Taxonomy*, 12th ed. USDA
  Natural Resources Conservation Service, Washington, DC.
