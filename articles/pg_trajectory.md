# pg_trajectory(): the class of a soil along time

**In one line.** It simulates one soil to each of a list of ages and
classifies every state, so the class becomes a function of time.

\
[`pg_trajectory`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)`(``params``, ``grid``, ``ages``, ``forcing``, steps ``=`` ``200``, systems ``=`` ``"wrb2022"``)`\
`# the table of pg_classify(), one row per age`

## The equations

The class is a composition of the simulator \\(\mathcal{S}\\), the
description by horizons \\(\mathcal{H}\\) and the key \\(\mathcal{K}\\):

\\\[ \kappa(t) = \mathcal{K}\big(\mathcal{H}(\mathcal{S}(\theta,
t))\big), \qquad t \in \\{t_1, \dots, t_A\\}. \\\]

The soil changes smoothly with time and \\(\kappa\\) is a step function:
it changes only when a property crosses a limit. The ages are
independent simulations in one batch, each with the same number of
steps, so the time step grows with the age:

\\\[ \Delta t_a = \frac{t_a}{n}, \qquad a = 1, \dots, A . \\\]

Two limits of WRB make the path below. The first is the clay increase of
the argic horizon. The second separates Luvisols from Alisols: more
exchangeable aluminium than bases in at least half of the soil between
50 and 100 cm.

\\\[ I = \max\_{\text{horizons}} \frac{c_b - c_a}{\Delta c\_{\min}(c_a)}
\ge 1, \qquad Q = \operatorname\*{median}\_{50-100\\ \mathrm{cm}}
\frac{\mathrm{Al}}{B} \> 1 . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(t_a\\) | ages to classify | yr | `ages` |
| \\(n\\) | time steps for each age, `steps` | – | 200 |
| \\(c_a\\), \\(c_b\\) | clay of a horizon and of one below, at most 15 cm apart | % | simulated |
| \\(\Delta c\_{\min}\\) | increase asked for: 6 points under 15 % clay, 0.4 \\(c_a\\) up to 50 % | % | WRB 2022 |
| Al, \\(B\\) | exchangeable aluminium and bases | cmol kg⁻¹ | simulated |

Symbols. {.table .table .pedo}

## What it looks like

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``,`\
`          ``"bioturbation"``)`\
`ages`` ``<-`` ``10``^`[`seq`](https://rdrr.io/r/base/seq.html)`(``3.5``, ``5.5``, length.out ``=`` ``33``)`\
`tr`` ``<-`` `[`pg_trajectory`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)`(``p``, ``g``, ages ``=`` ``ages``, steps ``=`` ``50``, processes ``=`` ``proc``,`\
`                    systems ``=`` ``"wrb2022"``, static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``)``)`\
`tr``[`[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``20``, ``33``)``, `[`c`](https://rdrr.io/r/base/c.html)`(``"age"``, ``"wrb2022_rsg"``, ``"argic"``, ``"wrb2022_grade"``)``]`\
`#>           age wrb2022_rsg argic wrb2022_grade`\
`#> 1    3162.278    Regosols FALSE             E`\
`#> 20  48696.753    Luvisols  TRUE             E`\
`#> 33 316227.766     Alisols  TRUE             E`

![Two properties cross two limits, and the name changes
twice.](pg_trajectory_files/figure-html/figure-1.png)

Two properties cross two limits, and the name changes twice.

The drops on the left are not in the soil. They come when the best cut
into horizons moves to other depths.

## In numbers

| Age | Clay, top (%) | Clay, largest (%) | Al, 50–100 cm | Bases, 50–100 cm | WRB |
|---:|---:|---:|---:|---:|:---|
| 3.2 kyr | 6.5 | 8.2 | 0.1 | 2.0 | Regosols |
| 10 kyr | 6.2 | 10.2 | 0.2 | 2.1 | Regosols |
| 32 kyr | 5.8 | 14.7 | 0.6 | 1.8 | Regosols |
| 49 kyr | 5.5 | 17.4 | 1.0 | 1.5 | Luvisols |
| 75 kyr | 4.7 | 20.6 | 1.8 | 1.0 | Alisols |
| 150 kyr | 2.9 | 27.0 | 3.3 | 0.2 | Alisols |
| 320 kyr | 1.4 | 32.1 | 3.0 | 0.0 | Alisols |

The soil behind the names. {.table .table .pedo}

Aluminium and bases are in cmol kg⁻¹.

## Checked

| Check                                      |   Result |
|:-------------------------------------------|---------:|
| Classes given by the two limits alone      | 33 of 33 |
| Classes with 200 steps against 50          | 33 of 33 |
| One age alone against the batch, full name |     same |

Numerical checks. {.table .table .pedo}

## Limits

The names hang on what is given in `static`. With clay films assumed,
the Luvisol of this soil comes much earlier: see
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md).
A class can also come back. When the argic horizon sinks below 100 cm,
WRB no longer names the soil by it.

## Where next

[`pg_onset()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md)
turns the table into the first and last age of each class.
[`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md)
follows a soil in three systems.

## References

- IUSS Working Group WRB (2022). *World Reference Base for Soil
  Resources*, 4th ed. International Union of Soil Sciences, Vienna.
- Rodrigues H (2026). *soilKey: Automated soil profile classification
  per WRB 2022, SiBCS 5, and USDA Soil Taxonomy 13*. R package.
