# pg_parent_clay(): the clay a soil started from

**In one line.** It works back from the clay of a horizon today, a deep
one as a rule, to the clay of the parent material, by undoing the
weathering of all the years between.

\
[`pg_parent_clay`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)`(``model``, ``obs``, ``grid``, ``age``, ``covariates``, ``forcing``)`\
`` # one value per profile, in kg/m3: the `initial_clay` of pg_predict_dpl() ``

## The equations

The unknown is \\(\eta = \ln C_0\\), one per profile. What the
covariates say of it is its prior; the clay \\(y_h\\) of the horizons
given is the evidence:

\\\[ \eta \sim N\\!\left(\eta\_\ast,\\ \sigma_c^2\right),\quad
\eta\_\ast = \ln C\_\mathrm{ref} + \gamma + \tilde x^\top w, \qquad \ln
y_h \sim N\\!\left(\ln \hat y_h(\eta, t),\\ \sigma^2\right). \\\]

The answer is the most probable value, the minimum of

\\\[ J(\eta) = \frac{1}{\sigma^2}\sum_h r_h(\eta)^2 + \frac{(\eta -
\eta\_\ast)^2}{\sigma_c^2}, \qquad r_h = \ln \hat y_h(\eta, t) - \ln y_h
, \\\]

found by Gauss-Newton steps, each halved if it makes \\(J\\) worse. The
slope \\(r_h'\\) comes from one more simulation:

\\\[ \Delta\eta = -\\,\frac{\sigma^{-2}\sum_h r_h' r_h +
\sigma_c^{-2}(\eta - \eta\_\ast)}{\sigma^{-2}\sum_h r_h'^2 +
\sigma_c^{-2}} . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(C\_\mathrm{ref}\\) | `initial$clay` of the fit | kg m⁻³ | geometric mean of the fit |
| \\(\gamma\\), \\(w\\) | factor (log) and weights learned by the fit | – | from `model` |
| \\(\sigma_c\\) | prior sd of the log clay, `clay_sd` of the fit | – | 1 |
| \\(\sigma\\) | error of the log clay of a horizon | – | 0.15 |
| \\(t\\) | age of the soil | yr | from `age` |
| `iter` | largest number of steps | – | 10 |

Symbols. {.table .table .pedo}

## What it looks like

A synthetic model is fitted to eight soils whose parent material
differs. Then five new soils of different age, all from a material with
100 kg/m³ of clay, are given by their deepest horizon alone.

\
`deepest`` ``<-`` ``new``[``new``$``bottom`` ``==`` ``200``, ``]`\
`site`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``15``, ``5``)``)`\
`climate`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, B ``=`` ``5``)`\
`start_clay`` ``<-`` `[`pg_parent_clay`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)`(``model``, ``deepest``, ``g``, age ``=`` ``age``, covariates ``=`` ``site``,`\
`                             forcing ``=`` ``climate``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``age ``=`` ``kyr``(``age``)``, deepest ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``deepest``$``clay``)``, start ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``start_clay``)``)`\
`#>       age deepest start`\
`#> 1   1 kyr     101   100`\
`#> 2  10 kyr     113   101`\
`#> 3  30 kyr     138   102`\
`#> 4 100 kyr     216   103`\
`#> 5 300 kyr     359   103`

![Taking the deepest horizon as the parent material fails in old
soils.](pg_parent_clay_files/figure-html/figure-1.png)

Taking the deepest horizon as the parent material fails in old soils.

## In numbers

The answer depends on the age it is given. For the same horizons:

| Age | Deepest horizon | Estimate | Given twice the age | Given half the age | With \\(\sigma\\) = 0.5 |
|---:|---:|---:|---:|---:|---:|
| 1 kyr | 101 | 100 | 99 | 101 | 103 |
| 10 kyr | 113 | 101 | 90 | 107 | 103 |
| 30 kyr | 138 | 102 | 74 | 118 | 105 |
| 100 kyr | 216 | 103 | 53 | 147 | 107 |
| 300 kyr | 359 | 103 | 58 | 170 | 108 |

Clay of the parent material (kg/m³), truth 100. {.table .table .pedo}

Without any horizon the covariates alone give 114 kg/m³. A larger
\\(\sigma\\) draws the answer towards that value. On the regional soils
of California, Oregon and Washington, 0.5 predicted the rest of the
profile better than the default.

## Checked

| Check                                                     |  Result |
|:----------------------------------------------------------|--------:|
| Largest error of the start, 1 to 300 kyr                  |   3.1 % |
| Smallest rise of \\(J\\) at 1 % either side of the answer |  0.0010 |
| A profile without clay, against its prior                 | 8.9e-16 |

Numerical checks. {.table .table .pedo}

## Where next

The result is the `initial_clay` of
[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md).
The model must come from `pg_fit_dpl(fit_clay = TRUE)`.
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
tells when the parent clay is worth fitting.

## References

Finding the most probable value by Gauss-Newton steps is treated by
Tarantola (2005).

- Tarantola A (2005). *Inverse Problem Theory and Methods for Model
  Parameter Estimation*. SIAM, Philadelphia.
  [doi](https://doi.org/10.1137%2F1.9780898717921)
