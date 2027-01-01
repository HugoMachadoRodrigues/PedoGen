# pg_topsoil_input(): carbon input from a topsoil sample

**In one line.** It finds the carbon input with which the model comes
near the carbon measured in a topsoil, so that the subsoil can be
predicted from it.

\
`input`` ``<-`` `[`pg_topsoil_input`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)`(``model``, ``obs``, ``grid``, ``age``, ``covariates``, ``initial_clay``, ``forcing``)`\
`# one value per profile, in kg C/m2/yr`\
`# for pg_predict_dpl(..., fixed = list(I_tot = input))`

## The equation

The unknown is \\(\eta = \ln I\\). The input of the fit, \\(I_0\\), is
the centre of its prior, and the measured carbon \\(y\\) of the lowest
horizon of the sample corrects it. The answer is the root of the
derivative of the log posterior:

\\\[ \frac{1}{\sigma^2}\\, \frac{\partial \ln \hat y}{\partial
\eta}\Big\[\ln \hat y(\eta) - \ln y\Big\] + \frac{\eta - \ln
I_0}{\sigma_I^2} = 0 . \\\]

It is solved by Gauss-Newton steps, with the derivative from a second
simulation. Where the carbon is in proportion to its input, as with the
default pools, \\(\partial \ln \hat y/\partial\eta = 1\\) and the root
has a closed form, a shrunken ratio of measured to predicted:

\\\[ \boxed{\\;\hat I = I_0 \left(\frac{y}{\hat y(I_0)}\right)^{\omega},
\qquad \omega = \frac{\sigma_I^2}{\sigma_I^2 + \sigma^2}\\;} \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(I_0\\) | carbon input of the fit | kg C m⁻² yr⁻¹ | 0.3 |
| \\(y\\), \\(\hat y\\) | carbon of the horizon, measured and simulated | kg m⁻³ | from `obs` |
| \\(\sigma\\) | error of the log carbon of a horizon | – | 0.5 |
| \\(\sigma_I\\) | sd of the log input between soils, `input_sd` | – | 0.7 |
| \\(\omega\\) | share of the misfit given to the input | – | 0.66 |

Symbols. {.table .table .pedo}

## What it looks like

A synthetic model learned the decay of carbon from the temperature of
six sites. The new soils differ in something it cannot know: their input
varies with a log sd of 0.7, and each horizon is measured with a log
error of 0.3.

\
`soil`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``profile ``=`` ``1``, top ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``20``, ``50``)``, bottom ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``20``, ``50``, ``100``)``,`\
`                   soc ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``80``, ``NA``, ``NA``)``)`\
`site`` ``<-`` `[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``temp ``=`` ``12``)`\
`f`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``12``)`\
`input`` ``<-`` `[`pg_topsoil_input`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_topsoil_input.md)`(``model``, ``soil``, ``g``, age ``=`` ``5000``, covariates ``=`` ``site``,`\
`                          initial_clay ``=`` ``100``, forcing ``=`` ``f``)`\
`input`\
`#> [1] 0.3780887`\
[`pg_predict_dpl`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)`(``model``, ``soil``, ``g``, age ``=`` ``5000``, covariates ``=`` ``site``, initial_clay ``=`` ``100``,`\
`               forcing ``=`` ``f``, vars ``=`` ``"soc"``, fixed ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(``I_tot ``=`` ``input``)``)`\
`#>   profile top bottom soc  pred_soc`\
`#> 1       1   0     20  80 71.093280`\
`#> 2       1  20     50  NA 23.850444`\
`#> 3       1  50    100  NA  1.672032`

![The topsoil tells what the climate cannot: how much carbon this soil
gets.](pg_topsoil_input_files/figure-html/figure-1.png)

The topsoil tells what the climate cannot: how much carbon this soil
gets.

## In numbers

| Depth | Climate alone | Default \\(\sigma\\) = 0.5 | \\(\sigma\\) = 0.3, the true one | True input known |
|:---|---:|---:|---:|---:|
| 20 to 50 cm | 0.76 | 0.42 | 0.39 | 0.27 |
| 50 to 100 cm | 0.78 | 0.46 | 0.43 | 0.30 |

Error of the carbon below the sample (log). {.table .table .pedo}

These soils differ only by their input, so the gain is larger than in
the field. On real soils of California, Oregon and Washington left out
of the fit, the sample took the error below 30 cm from 0.82 to 0.74.

## Checked

| Check                                       |  Result |
|:--------------------------------------------|--------:|
| Against the closed form, \\(\sigma\\) = 0.5 | 4.9e-15 |
| Against the closed form, \\(\sigma\\) = 0.1 | 2.1e-14 |
| True input recovered from an exact sample   | 3.6e-06 |

Numerical checks. {.table .table .pedo}

## Limits

An input is the simplest reading of such an error, not a measurement:
the bulk density or the laboratory can also raise the carbon of a whole
profile. With several horizons in the sample only the lowest is used,
because it tells more of the soil below; `horizons = "all"` uses them
all. Where the clay holds carbon (`f_min`), the closed form no longer
applies, and `fixed = list(n_min = 1)` lets the capacity of the clay
follow the input.

## Where next

[`pg_predict_dpl()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_predict_dpl.md)
takes the input.
[`pg_parent_clay()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_parent_clay.md)
does the same for the clay a soil started from.
[`vignette("dpl")`](https://hugomachadorodrigues.github.io/PedoGen/articles/dpl.md)
has the test on real soils.

## References

Finding the most probable value by Gauss-Newton steps is treated by
Tarantola (2005).

- Tarantola A (2005). *Inverse Problem Theory and Methods for Model
  Parameter Estimation*. SIAM, Philadelphia.
  [doi](https://doi.org/10.1137%2F1.9780898717921)
