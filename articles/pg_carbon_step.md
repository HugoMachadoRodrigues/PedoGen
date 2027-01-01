# pg_carbon_step(): one step of the carbon pools

**In one line.** Adds the carbon input, decays the pools and returns the
new stocks and the CO₂ respired, for a step of any length.

\
`s`` ``<-`` `[`pg_carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)`(``Cf``, ``Cs``, ``p``, ``input``, ``dt``)`\
`s``$``Cf``; ``s``$``Cs``; ``s``$``respired``   ``# [profiles, layers] tensors, in kg C per m3`

## The equations

A fast pool takes the input and passes the share \\(h\\) of its decay to
a slow pool; the rest is respired:

\\\[ \frac{dC_f}{dt} = I - k_f C_f, \qquad \frac{dC_s}{dt} = h\\,k_f
C_f - k_s C_s . \\\]

The step solves the first exactly. The second is solved exactly for the
mean transfer \\(S\\) of the step:

\\\[ \begin{aligned} C_f^{1} &= C_f^{0}e^{-k_f\Delta
t}+\frac{I}{k_f}\left(1-e^{-k_f\Delta t}\right), \qquad S =
\frac{h}{\Delta t}\left(C_f^{0}+I\Delta t-C_f^{1}\right),\\\\ C_s^{1} &=
C_s^{0}e^{-k_s\Delta t}+\frac{S}{k_s}\left(1-e^{-k_s\Delta t}\right).
\end{aligned} \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(k_f\\) | decay rate of the fast pool | yr⁻¹ | 0.5 |
| \\(k_s\\) | decay rate of the slow pool | yr⁻¹ | 0.004 |
| \\(h\\) | share of the fast decay passed to the slow pool | 0 to 1 | 0.15 |
| \\(I\\) | input, `I_tot` times the profile | kg C m⁻³ yr⁻¹ | from `input` |
| \\(C_f\\), \\(C_s\\) | fast and slow carbon | kg C m⁻³ | state |

Symbols. {.table .table .pedo}

Four more pools are followed when their state is given. Each has the
same form, \\(dC/dt = \text{source} - k\\,C\\):

| State | What it is | Source | Rate \\(k\\) |
|:---|:---|:---|:---|
| `Cp` | occluded in aggregates, a part of \\(C_s\\) | \\(f\_\mathrm{ag}\\,S\\) | \\(k_s\\) |
| `Cd` | sorbed dissolved carbon | dissolved carbon sorbed in the layer | \\(k\_\mathrm{doc}\\) |
| `Ci` | inherited from the parent material | none | \\(k\_\mathrm{inh}\\) |
| `Cm` | held by the clay | \\(M = f\_\mathrm{min}\times\\) decay of \\(C_s\\) and \\(C_d\\) | \\(k\_\mathrm{min} + M/Q\\) |

The optional pools. {.table .table .pedo}

\\(Q = q\_\mathrm{min}\\,\mathrm{clay}\\) is the capacity of the clay
when `n_min` is 0, its default.

## What it looks like

![Carbon of a column from bare parent material, and the error of the
step.](pg_carbon_step_files/figure-html/figure-1.png)

Carbon of a column from bare parent material, and the error of the step.

## In numbers

At steady state \\(C_f^{\*}=I/k_f\\) and \\(C_s^{\*}=h\\,I/k_s\\), so
the column holds \\(I\_\mathrm{tot}\\,(1/k_f+h/k_s)\\) whatever the
step:

| \\(k_s\\) (yr⁻¹) | Mean life (yr) | Fast (kg C m⁻²) | Slow (kg C m⁻²) | Total (kg C m⁻²) | 95 % reached in (yr) |
|---:|---:|---:|---:|---:|---:|
| 0.02 | 50 | 0.6 | 2.2 | 2.9 | 140 |
| 0.01 | 100 | 0.6 | 4.5 | 5.1 | 289 |
| 0.004 | 250 | 0.6 | 11.2 | 11.8 | 738 |
| 0.002 | 500 | 0.6 | 22.5 | 23.1 | 1487 |
| 0.001 | 1000 | 0.6 | 45.0 | 45.6 | 2984 |

Steady carbon for five slow decay rates. {.table .table .pedo}

## Checked

| Check                                                        |  Result |
|:-------------------------------------------------------------|--------:|
| Fast pool, 12 steps of 100 years, against the exact solution |   exact |
| Steady state, steps of 250 years, against \\(I/k_f\\)        |   exact |
| Steady state, steps of 250 years, against \\(h I/k_s\\)      | 4.4e-16 |
| Carbon budget, all pools together                            | 2.2e-16 |

Numerical checks. {.table .table .pedo}

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`input`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)`\
`s`` ``<-`` `[`pg_carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)`(``s``$``Cf``, ``s``$``Cs``, ``p``, ``input``, dt ``=`` ``100``)`\
`# kg C per m2: what entered, what stayed, what was respired`\
[`c`](https://rdrr.io/r/base/c.html)`(``input ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``p``$``I_tot``)`` ``*`` ``100``, stock ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``(``s``$``Cf`` ``+`` ``s``$``Cs``)``$``sum``(``)``)`` ``*`` ``g``$``dz``,`\
`  respired ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``s``$``respired``$``sum``(``)``)`` ``*`` ``g``$``dz``)`\
`#>     input     stock  respired `\
`#> 30.000000  4.234721 25.765279`

## Where next

[`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)
adds bioturbation to the step,
[`pg_doc_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md)
feeds the deep pool and
[`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)
reads the age; see
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md).

## References

The two-pool model with a humified share is that of Andrén and Kätterer
(1997).

- Andrén O, Kätterer T (1997). ICBM: the introductory carbon balance
  model for exploration of soil carbon balances. *Ecological
  Applications* 7, 1226–1236.
  [doi](https://doi.org/10.1890%2F1051-0761%281997%29007%5B1226%3AITICBM%5D2.0.CO%3B2)
