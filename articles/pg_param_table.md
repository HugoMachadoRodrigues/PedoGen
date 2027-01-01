# pg_param_table(): every parameter, its unit and default

**In one line.** The list of all parameters of the model: name, process,
unit, default, and the scale on which each one is fitted.

\
[`pg_param_table`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``   ``# a data frame, one row per parameter`

## The equations

The column `transform` names the map \\(u = g(\theta)\\) from the
physical value \\(\theta\\) to the unconstrained value \\(u\\) that a
fit moves:

\\\[ \begin{aligned} \texttt{log}:&& u &= \ln\theta, & \theta &= e^{u},
& \frac{d\theta}{du} &= \theta && (\theta \> 0) \\\\ \texttt{logit}:&& u
&= \ln\frac{\theta}{1-\theta}, & \theta &= \frac{1}{1+e^{-u}}, &
\frac{d\theta}{du} &= \theta(1-\theta) && (0\<\theta\<1) \\\\
\texttt{identity}:&& u &= \theta, & \theta &= u, & \frac{d\theta}{du} &=
1 && (\theta \in \mathbb{R}) \end{aligned} \\\]

A step of the same size in \\(u\\) is then the same relative change for
a rate of 10 yr⁻¹ and for one of 10⁻⁷ yr⁻¹, and no step can make a rate
negative or a share larger than one.

| Transform | Used for | Parameters | Default 0 | For instance |
|:---|:---|---:|---:|:---|
| log | rates, depths, amounts | 71 | 5 | `I_tot`, `lambda`, `kf`, `ks` |
| logit | shares | 17 | 3 | `h`, `y`, `yfe`, `fmo` |
| identity | either sign, or a switch at 0 | 13 | 10 | `ph_cal`, `ph_na`, `g_na` |

The three scales. {.table .table .pedo}

18 of the 101 defaults are 0: they switch an option off. 8 of these are
on a log or logit scale, where 0 is \\(u = -\infty\\). To fit one of
them, start it above 0.

## What it looks like

![Left: the parameters of each process. Right: 1/k of each rate, at the
default.](pg_param_table_files/figure-html/figure-1.png)

Left: the parameters of each process. Right: 1/k of each rate, at the
default.

## In numbers

The parameters of the processes that run by default, options at 0 left
out:

| Name | Meaning | Unit | Default | \\(u = g(\theta)\\) |
|:---|:---|:---|---:|---:|
| `I_tot` | Total carbon input to the column | kg C m⁻² yr⁻¹ | 0.3 | -1.20 |
| `lambda` | e-folding depth of the carbon input profile | m | 0.15 | -1.90 |
| `kf` | Decay rate of the fast SOC pool | yr⁻¹ | 0.5 | -0.69 |
| `ks` | Decay rate of the slow SOC pool | yr⁻¹ | 0.004 | -5.52 |
| `h` | Fraction of decayed fast carbon transferred to the slow pool | none | 0.15 | -1.73 |
| `D0` | Bioturbation diffusivity at the surface | m² yr⁻¹ | 1e-04 | -9.21 |
| `zb` | e-folding depth of bioturbation | m | 0.15 | -1.90 |
| `kw` | Weathering rate of primary minerals at the surface and at 10 degC | yr⁻¹ | 2e-05 | -10.82 |
| `Ea` | Apparent activation energy of weathering | kJ mol⁻¹ | 60 | 4.09 |
| `zw` | e-folding depth of weathering intensity | m | 1 | 0.00 |
| `y` | Clay yield: weathered mass fraction that becomes clay | none | 0.5 | 0.00 |
| `kd` | Clay mobilisation rate at the surface and at reference percolation | yr⁻¹ | 3e-04 | -8.11 |
| `zd` | e-folding depth of clay mobilisation | m | 0.25 | -1.39 |
| `phi` | Filter coefficient for suspended clay | m⁻¹ | 3 | 1.10 |

Default processes, their parameters. {.table .table .pedo}

## Checked

| Check                                                           |  Result |
|:----------------------------------------------------------------|--------:|
| There and back again, \\(g^{-1}(g(\theta))\\), defaults above 0 | 8.9e-16 |
| The same, defaults of 0 (largest difference)                    |   exact |
| \\(d\theta/du\\) by backpropagation against the formula         | 8.9e-16 |
| Names that appear twice                                         |       0 |
| Parameters without a unit or a meaning                          |       0 |

Numerical checks. {.table .table .pedo}

## An example

It is a plain data frame, so it can be searched like one:

\
`tb`` ``<-`` `[`pg_param_table`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`tb``[``tb``$``process`` ``==`` ``"illuviation"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"name"``, ``"default"``, ``"unit"``)``]`\
`#>    name default unit`\
`#> 12   kd  0.0003 yr-1`\
`#> 13   zd  0.2500    m`\
`#> 14  phi  3.0000  m-1`\
`tb``$``name``[`[`grepl`](https://rdrr.io/r/base/grep.html)`(``"e-folding depth"``, ``tb``$``description``)``]`\
`#>  [1] "lambda"  "zb"      "zw"      "zd"      "zr"      "z_creep" "z_lat"  `\
`#>  [8] "zb_zr"   "f_lit"   "z_cap"`

## Where next

[`pg_params()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
turns the table into the parameters of a run;
[`pg_unconstrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
and
[`pg_constrain()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)
apply the maps above;
[`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)
adds where each default comes from; see
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md).
