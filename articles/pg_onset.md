# pg_onset(): when a class first appears

**In one line.** It reads a trajectory and gives, for each class, the
first and the last age at which it was seen.

\
[`pg_onset`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md)`(``trajectory``, by ``=`` ``"wrb2022_rsg"``)``   ``# or "argic", "usda_order", ...`\
`# value, first_age, last_age`

## The equation

The class \\(\kappa\\) is known only at the ages \\(t_1 \< \dots \<
t_A\\) of the trajectory. For a class \\(c\\):

\\\[ \hat\tau_c = \min\\{\\,t_i : \kappa(t_i) = c\\,\\}, \qquad
\hat\omega_c = \max\\{\\,t_i : \kappa(t_i) = c\\,\\}. \\\]

The true onset \\(\tau_c\\) lies between that age and the one before it.
The estimate is never early, and is late by at most one step of the
grid. With ages in geometric progression, of ratio \\(r\\):

\\\[ t\_{i-1} \< \tau_c \le \hat\tau_c = t_i \quad\Longrightarrow\quad 1
\le \frac{\hat\tau_c}{\tau_c} \< r . \\\]

If the onset can fall anywhere in the step on the log scale,
\\(\ln(\hat\tau_c/\tau_c)\\) is uniform on \\(\[0, \ln r)\\). Its mean
is \\(\tfrac12\ln r\\) and its standard deviation \\(\ln r/\sqrt{12}\\),
so the geometric mean of the two ages removes the bias:

\\\[ \tilde\tau_c = \sqrt{t\_{i-1}\\,t_i}, \qquad r^{-1/2} \le
\frac{\tilde\tau_c}{\tau_c} \< r^{1/2} . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\kappa(t)\\) | class at age \\(t\\) | – | column `by` |
| \\(\tau_c\\), \\(\hat\tau_c\\) | true and estimated onset of class \\(c\\) | yr | `first_age` |
| \\(\hat\omega_c\\) | last age with class \\(c\\) | yr | `last_age` |
| \\(r\\) | ratio of one age to the one before | – | from the trajectory |
| `by` | column to read | – | wrb2022_rsg |

Symbols. {.table .table .pedo}

## What it looks like

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"biocycling"``, ``"leaching"``,`\
`          ``"bioturbation"``)`\
`path`` ``<-`` ``function``(``ages``)`` ``{`\
`  `[`pg_trajectory`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)`(``p``, ``g``, ages ``=`` ``ages``, steps ``=`` ``50``, processes ``=`` ``proc``, systems ``=`` ``"wrb2022"``,`\
`                static ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``silt_pct ``=`` ``30``)``, diagnostics ``=`` ``"argic"``)`\
`}`\
`fine`` ``<-`` ``path``(``10``^`[`seq`](https://rdrr.io/r/base/seq.html)`(``4``, ``5.4``, length.out ``=`` ``57``)``)`\
[`pg_onset`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_onset.md)`(``fine``)`\
`#>      value first_age  last_age`\
`#> 1 Regosols  10000.00  33496.54`\
`#> 2 Luvisols  35481.34  63095.73`\
`#> 3  Alisols  66834.39 251188.64`

![A coarse grid sees the Luvisol late, never
early.](pg_onset_files/figure-html/figure-1.png)

A coarse grid sees the Luvisol late, never early.

## In numbers

How many ages per factor of ten in time, for the error you accept:

| Ages per decade | Ratio \\(r\\) | `first_age`, late by at most (%) | Geometric mean, off by at most (%) |
|---:|---:|---:|---:|
| 2 | 3.16 | 216 | 78 |
| 4 | 1.78 | 78 | 33 |
| 8 | 1.33 | 33 | 15 |
| 16 | 1.15 | 15 | 7 |
| 32 | 1.07 | 7 | 4 |

Error of the onset by time grid. {.table .table .pedo}

It is cheaper to look twice than to use a fine grid. Take the step where
the class changes and divide it again:

\
`bracket`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e4``, ``1e5``)`\
`for`` ``(``round`` ``in`` ``1``:``3``)`` ``{`\
`  ``tr`` ``<-`` ``path``(``10``^`[`seq`](https://rdrr.io/r/base/seq.html)`(`[`log10`](https://rdrr.io/r/base/Log.html)`(``bracket``[``1``]``)``, `[`log10`](https://rdrr.io/r/base/Log.html)`(``bracket``[``2``]``)``, length.out ``=`` ``7``)``)`\
`  ``i`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(``tr``$``argic``)``[``1``]`\
`  ``bracket`` ``<-`` ``tr``$``age``[`[`c`](https://rdrr.io/r/base/c.html)`(``i`` ``-`` ``1``, ``i``)``]`\
`}`\
`bracket`\
`#> [1] 35180.04 35557.07`

Eighteen new ages narrow a decade to a ratio of \\(10^{1/216}\\), about
1 %.

## Checked

| Check                                                   |            Result |
|:--------------------------------------------------------|------------------:|
| 500 known onsets: outside the bound                     |                 0 |
| Mean log error, found and \\(\tfrac12\ln r\\)           |      0.140, 0.144 |
| Its standard deviation, found and \\(\ln r/\sqrt{12}\\) |      0.084, 0.083 |
| Simulated soil, coarser grids outside the bound         |           0 of 54 |
| Fine grid, onset between (yr)                           |   33497 and 35481 |
| Refined search, onset between (yr)                      |   35180 and 35557 |
| The two agree                                           | yes, they overlap |

Numerical checks. {.table .table .pedo}

## Limits

`first_age` and `last_age` are the ends of a range, not a promise that
the class held all the way: a class that goes and comes back has a range
that covers the others. A class that lasts less than one step of the
grid can be missed. Ages at which the key gives no class have a row of
their own, `NA`. A grid that starts too late gives its first age as the
onset of the first class.

## Where next

[`pg_trajectory()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_trajectory.md)
makes the table.
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
shows how much an onset depends on the assumed attributes, for this soil
more than on the grid.
[`vignette("classification")`](https://hugomachadorodrigues.github.io/PedoGen/articles/classification.md)
has the three systems.
