# pg_time_symmetry(): why profiles cannot date themselves

**In one line.** The direction in which rates and age change together
and the soil does not change at all.

\
[`pg_time_symmetry`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md)`(``names``)``   ``# a unit vector, one entry per unknown`

## The equations

In the default processes every rate is multiplied by time. A soil made
\\(c\\) times faster in \\(1/c\\) of the time is the same soil:

\\\[ y(c\\,k,\\ t/c) = y(k,\\ t) \qquad \text{for any } c \> 0, \qquad k
= (I\_\mathrm{tot}, k_f, k_s, D_0, k_w, k_d). \\\]

On the log scale this is a straight line. Its direction, scaled to
length one, is what the function returns, and no observation changes
along it:

\\\[ v_k = \frac{1}{\sqrt{m}} \begin{cases} +1 & \text{rate} \\\\ -1 &
\text{log age} \\\\ 0 & \text{anything else,} \end{cases} \qquad
\mathbf{J}\\,v = \mathbf{0} \\;\Rightarrow\\; v^\top \mathbf{F}\\,v = 0
. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(k\\) | the six rates of the default processes | per year | [`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md) |
| \\(t\\) | age of the soil | yr | names that start with `log_age` |
| \\(m\\) | number of rates and ages among the names | count | from `names` |
| \\(\mathbf{J}\\), \\(\mathbf{F}\\) | Jacobian and Fisher information | 1 | [`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md) |

Symbols. {.table .table .pedo}

Depths and shares, such as `lambda` or `h`, have no time in them and get
a zero.

## What it looks like

A soil of 20 kyr is the target. The model runs again with all rates
times one factor and the age times another, and the misfit is
\\(\tfrac{1}{2}\sum (\Delta \ln y / 0.1)^2\\) over the carbon and clay
of five horizons:

![The misfit around a soil of 20 kyr with the default
rates.](pg_time_symmetry_files/figure-html/figure-1.png)

The misfit around a soil of 20 kyr with the default rates.

## In numbers

| Age (kyr) | `kw` (yr⁻¹) | `kd` (yr⁻¹) | `ks` (yr⁻¹) | Carbon (kg m⁻²) | Largest clay (kg m⁻³) |
|---:|---:|---:|---:|---:|---:|
| 60 | 6.7e-06 | 0.0001 | 0.0013 | 11.8500 | 182.5853 |
| 20 | 2e-05 | 0.0003 | 0.004 | 11.8500 | 182.5853 |
| 6.7 | 6e-05 | 0.0009 | 0.012 | 11.8500 | 182.5853 |
| 2 | 0.0002 | 0.003 | 0.04 | 11.8500 | 182.5853 |

Four histories, one soil. {.table .table .pedo}

## Checked

| Check                                        |   Result |
|:---------------------------------------------|---------:|
| Length of the vector                         |        1 |
| Largest change of a log observation, \|J v\| |  2.8e-16 |
| Layers of the four soils of the table        |  1.9e-15 |
| Cosine with the last eigenvector of F        | 1.000000 |
| Kaolinite, the six rates times 3             |  6.7e-01 |
| Kaolinite, its own rate `kk` times 3 too     |  4.4e-16 |

Numerical checks. {.table .table .pedo}

The last two lines mark the limit of the function. It knows the six
rates of the default processes. An optional process brings its own rate,
here `kk`, and the soil stays the same only if that rate is scaled as
well.

## Try it

\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`pg_time_symmetry`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_time_symmetry.md)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"I_tot"``, ``"ks"``, ``"kw"``, ``"lambda"``, ``"log_age[1]"``)``)``, ``3``)`\
`#>      I_tot         ks         kw     lambda log_age[1] `\
`#>        0.5        0.5        0.5        0.0       -0.5`

One dated surface, or one rate known from elsewhere, breaks the
symmetry. That is why rates are fitted on chronosequences.

## Where next

[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
finds this direction from the data alone;
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
needs an age or a prior to pin it;
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)
tells the whole story.
