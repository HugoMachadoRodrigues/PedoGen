# pg_cv_chronosequence(): test the model on unseen soils

**In one line.** Leaves out each soil of a chronosequence in turn,
predicts it from the others, and compares the error with that of a
simple regression on age.

\
[`pg_cv_chronosequence`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)`(``obs``, ``ages``, ``grid``, vars ``=`` ``"clay"``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"kw"``, ``"kd"``)``)`\
`# one row per soil and variable: n, rmsle_model, rmsle_chronofunction`

## The equations

Soil \\(b\\) is predicted from a fit to all the others, and the error is
taken over its \\(n_b\\) horizons on the log scale:

\\\[ \hat{\theta}\_{-b} = \arg\min\_\theta \mathcal{L}\left(\theta;\\
\\{y\_{b'} : b' \ne b\\}\right), \qquad \mathrm{RMSLE}\_b =
\sqrt{\frac{1}{n_b}\sum\_{h=1}^{n_b}\left(\ln
\hat{y}\_h(\hat{\theta}\_{-b}, t_b) - \ln y_h\right)^2} . \\\]

The baseline is the classical chronofunction. At the middle \\(z\\) of
each held-out horizon, a straight line through the other soils, by least
squares:

\\\[ \ln y(z, t) = \alpha_z + \beta_z \ln t . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(t_b\\) | age of soil \\(b\\) (`ages`) | yr | given |
| \\(\mathcal{L}\\) | loss of [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md); its arguments go in `...` | 1 | see [`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md) |
| \\(\alpha_z\\), \\(\beta_z\\) | intercept and slope at depth \\(z\\) | log units | fitted |
| \\(\mathrm{RMSLE}\\) | root mean squared log error; 0.1 is about 10 % | 1 | returned |
| \\(T\\), \\(q\\) | climate, one for all (`temp`, `perc`) | °C, m yr⁻¹ | 15 and 0.3 |

Symbols. {.table .table .pedo}

The regression has two free numbers at every depth. The model has the
same few rates for all depths and ages.

## What it looks like

Nine profiles on the marine terraces of Ventura, California, 0.7 to 80
kyr old. Nine fits of four rates and the parent material:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.1``)`\
`cv`` ``<-`` `[`pg_cv_chronosequence`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cv_chronosequence.md)`(`\
`  ``obs``, ``pr``$``age``, ``g``, vars ``=`` ``"clay"``, fit ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"D0"``, ``"kw"``, ``"kd"``, ``"phi"``)``,`\
`  initial ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``clay ``=`` ``192``, primary ``=`` ``600``)``, fit_initial ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"clay"``, ``"primary"``)``,`\
`  processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"weathering"``, ``"illuviation"``, ``"bioturbation"``)``,`\
`  sigma ``=`` ``0.15``, steps ``=`` ``15``, iter ``=`` ``40``, lr ``=`` ``0.1``)`

![Clay of the Ventura terraces, each soil predicted from the other
eight.](pg_cv_chronosequence_files/figure-html/figure-1.png)

Clay of the Ventura terraces, each soil predicted from the other eight.

## In numbers

| Soil | Age (kyr) | Horizons | Model | Chronofunction | Closer         |
|:-----|----------:|---------:|------:|---------------:|:---------------|
| V2   |       0.7 |        3 |  0.14 |           0.32 | model          |
| V7   |       0.7 |        2 |  1.01 |           0.85 | chronofunction |
| V1   |       2.0 |        5 |  0.19 |           1.23 | model          |
| V6   |       2.0 |        4 |  0.19 |           0.21 | model          |
| V4   |      40.0 |        7 |  0.45 |           0.42 | chronofunction |
| V5   |      40.0 |        9 |  0.46 |           0.56 | model          |
| V5N  |      40.0 |        4 |  0.37 |           0.38 | model          |
| V8   |      80.0 |        7 |  0.43 |           0.34 | chronofunction |
| V9   |      80.0 |        6 |  0.36 |           0.31 | chronofunction |

Error of each held-out soil (RMSLE). {.table .table .pedo}

On average the model errs by 0.40 and the chronofunction by 0.51; by the
median, 0.37 and 0.38. The model is closer for 5 of the 9 soils. The gap
comes from V1: below a metre the other young soils have few horizons, so
the regression there is a line through the old terraces, stretched back
to 2 kyr.

## Checked

| Check                                                     |    Result |
|:----------------------------------------------------------|----------:|
| Model error of one soil, by pg_fit() and pg_predict_fit() |     exact |
| Chronofunction error of the same soil, by lm()            |     exact |
| Horizons predicted, and horizons measured                 | 47 and 47 |

Numerical checks. {.table .table .pedo}

## How to read it

The soils of one terrace have near twins of the same age, so this tests
how well soils of known ages are described, more than a leap to an age
never seen. These fits are short, 40 iterations on layers of 10 cm. With
1000 iterations for each soil on layers of 5 cm, and carbon fitted too,
the clay errors at Ventura are 0.40 for the model and 0.52 for the
chronofunction. The model also wins at Cowlitz River, ties at Merced and
loses at Honcut
([`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md)).

## Where next

[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
and
[`pg_predict_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_fit.md)
are the two halves of each round;
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
leaves out whole sites instead of soils.

## References

- Huggett RJ (1998). Soil chronosequences, soil development, and soil
  evolution: a critical review. *Catena* 32, 155–172.
  [doi](https://doi.org/10.1016%2FS0341-8162%2898%2900053-8)
- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
- Schaetzl RJ, Barrett LR, Winkler JA (1994). Choosing models for soil
  chronofunctions and fitting them to data. *European Journal of Soil
  Science* 45, 219–232.
  [doi](https://doi.org/10.1111%2Fj.1365-2389.1994.tb00503.x)
- Stone M (1974). Cross-validatory choice and assessment of statistical
  predictions. *Journal of the Royal Statistical Society B* 36, 111–133.
  [doi](https://doi.org/10.1111%2Fj.2517-6161.1974.tb00994.x)
