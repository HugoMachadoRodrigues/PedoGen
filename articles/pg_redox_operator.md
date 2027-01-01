# pg_redox_operator(): how iron moves in wet soils

**In one line.** The matrix that carries the iron oxides of a wet soil
through one time step: reduced where it is saturated, moved, and
precipitated again where there is air.

\
`op`` ``<-`` `[`pg_redox_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_redox_operator.md)`(``p``, ``forcing``, ``grid``, ``dt``)`\
`op``$``E``            ``# [profiles, layers, layers]: oxides after a step per unit at its start`\
`op``$``keep``         ``# [profiles, layers]: share of the matrix oxides never reduced`\
`op``$``rate``         ``# reduction rate r, in 1/yr`\
`op``$``saturation``   ``# share of the year under water`

## The equations

Microbes that breathe fresh carbon reduce the oxides of a saturated
layer at the rate

\\\[ r_i = k\_\mathrm{red}\\,\exp\\!\left\[-\frac{E_a}{R}\left(\frac1T -
\frac{1}{T\_\mathrm{ref}}\right)\right\] s_i\\,\frac{I_i}{I_i +
o\_\mathrm{red}} . \\\]

The dissolved iron \\(c\\) lives for days to months, so within a step
its transport is at steady state. Reduction feeds it; dispersion,
percolation, oxidation and groundwater take it away:

\\\[ \underbrace{-D\\,\partial\_{zz} c + \frac{q}{\rho_f}\\,\partial_z
c + \big\[k\_\mathrm{ox}(1 - s) +
k\_\mathrm{lat}\\,s\big\]c}\_{\mathbf{K}\\,c} = r\\,F
\quad\Rightarrow\quad c = \mathbf{K}^{-1}\\,\mathrm{diag}(r)\\,F . \\\]

What oxidises returns to the soil. The oxides \\(F\\) then follow a
linear system, which the matrix exponential solves exactly for a step of
any length:

\\\[ \frac{dF}{dt} = \mathbf{Q}F, \qquad \mathbf{Q} =
\left(\mathrm{diag}\big\[k\_\mathrm{ox}(1 - s)\big\]\\,\mathbf{K}^{-1} -
\mathbf{I}\right)\mathrm{diag}(r), \qquad \mathbf{E} =
e^{\mathbf{Q}\\,\Delta t}, \qquad \mathrm{keep}\_i = e^{-r_i\\,\Delta
t}. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(k\_\mathrm{red}\\) | rate of reduction with ample carbon, at 10 °C | yr⁻¹ | 0.001 |
| \\(o\_\mathrm{red}\\) | carbon input at half of that rate | kg C m⁻³ yr⁻¹ | 0.01 |
| \\(s\\), \\(I\\) | share of the year under water; carbon input | none; kg C m⁻³ yr⁻¹ | computed |
| \\(k\_\mathrm{ox}\\) | rate of oxidation in aerated soil | yr⁻¹ | 10 |
| \\(k\_\mathrm{lat}\\) | export by groundwater | yr⁻¹ | 0.01 |
| \\(D\\) | dispersion of dissolved iron, `d_fe` | m² yr⁻¹ | 0.01 |
| \\(\rho_f\\) | retardation of dissolved iron, `r_fe` | none | 30 |
| \\(E_a\\) | activation energy, as for weathering | kJ mol⁻¹ | 60 |

Symbols. {.table .table .pedo}

These defaults were chosen, not fitted: the calibration data hold almost
no gleyed horizon.

## What it looks like

![Iron leaves the wet matrix and gathers where air
returns.](pg_redox_operator_files/figure-html/figure-1.png)

Iron leaves the wet matrix and gathers where air returns.

Below 110 cm the soil is wet all year. Nothing oxidises there, so the
iron rises by dispersion or leaves with the groundwater.

## In numbers

| Layer (cm) | Months wet | Half-life (kyr) | Never reduced (%) | Precipitated again (%) | Lost (%) |
|---:|---:|---:|---:|---:|---:|
| 20 to 25 | 0.0 |  | 100 | 0 | 0.0 |
| 45 to 50 | 3.7 | 1.6 | 12 | 88 | 0.1 |
| 70 to 75 | 6.2 | 1.4 | 8 | 91 | 0.4 |
| 95 to 100 | 8.9 | 2.6 | 26 | 71 | 2.9 |
| 120 to 125 | 12.0 | 8.3 | 66 | 25 | 8.8 |
| 145 to 150 | 12.0 | 41.8 | 92 | 4 | 3.5 |

Fate of the oxides after 5 kyr. {.table .table .pedo}

The reduction needs fresh carbon, so it fades below the roots even where
the soil is always wet. Real gley horizons stay grey at depth; this is a
known limit of the model.

## Try it

\
`grid`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.2``)`\
`op`` ``<-`` `[`pg_redox_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_redox_operator.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``wt ``=`` ``0.5``, wt_amp ``=`` ``0.3``)``,`\
`                        ``grid``, dt ``=`` ``1000``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.matrix`](https://rdrr.io/r/base/matrix.html)`(``op``$``E``[``1``, , ``]``)``, ``3``)``     ``# rows: to; columns: from`\
`#>      [,1]  [,2]  [,3]  [,4]  [,5]`\
`#> [1,]    1 0.012 0.001 0.000 0.000`\
`#> [2,]    0 0.973 0.028 0.003 0.002`\
`#> [3,]    0 0.013 0.938 0.054 0.034`\
`#> [4,]    0 0.001 0.031 0.927 0.291`\
`#> [5,]    0 0.000 0.000 0.000 0.582`

## Checked

Three steps must equal one step three times as long,
\\(\mathbf{E}(\Delta t) = \mathbf{E}(\Delta t/3)^3\\). \\(\mathbf{Q}\\)
has no negative entry off its diagonal, so no oxide can become negative.
A closed column, without export and percolation, must keep all its iron.

| Check                                                |   Result |
|:-----------------------------------------------------|---------:|
| Rate against the equation                            |  2.2e-16 |
| Largest difference between one step and three thirds |  1.3e-15 |
| Smallest entry of E                                  |        0 |
| Largest column sum of E (at most 1)                  | 1.000000 |
| Closed column, iron kept                             |  3.4e-12 |
| Water table at 5 m, largest change                   |        0 |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)
gives \\(s\\). In
[`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)
the process is `"redox"`, and
[`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)
shows the grey matrix and the mottles it makes.

## References

The chemistry behind the reduction is reviewed by Ponnamperuma (1972),
the features it leaves by Vepraskas and Lindbo (2012).

- Ponnamperuma FN (1972). The chemistry of submerged soils. *Advances in
  Agronomy* 24, 29–96.
  [doi](https://doi.org/10.1016%2FS0065-2113%2808%2960633-1)
- Vepraskas MJ, Lindbo DL (2012). Redoximorphic features as related to
  soil hydrology and hydric soils. In *Hydropedology*, 143–172.
  [doi](https://doi.org/10.1016%2FB978-0-12-386941-8.00005-8)
