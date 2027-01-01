# pg_radiocarbon(): the radiocarbon of each layer

**In one line.** Reads the Δ¹⁴C of the organic carbon of each layer from
a simulation: negative where the carbon is old, positive where it took
up bomb carbon.

\
[`pg_radiocarbon`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)`(``sim``)``   ``# a [profiles, layers] tensor, in per mil`

## The equations

Each pool \\(p\\) carries its carbon \\(C_p\\) and its radiocarbon
\\(R_p = F_p\\,C_p\\), where \\(F\\) is the ¹⁴C ratio to the standard
(fraction modern). The layer is the sum of its pools:

\\\[ \Delta^{14}\mathrm{C} \\;=\\; 1000\left(\frac{\sum_p R_p}{\sum_p
C_p} - 1\right) \\;=\\; 1000\left(\sum_p \frac{C_p}{C}\\,F_p - 1\right).
\\\]

[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
moves \\(R_p\\) with the carbon and lets it decay with the mean life
\\(\tau\_{14}\\). A pool of decay rate \\(k\\), fed by an atmosphere
with \\(F = 1\\), then reaches

\\\[ \frac{dR}{dt} = s - \left(k+\frac{1}{\tau\_{14}}\right)R
\quad\Rightarrow\quad F^{\*} = \frac{k}{k+1/\tau\_{14}}, \qquad t\_{14}
= -\tau\_{14}\ln F . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\tau\_{14}\\) | mean life of ¹⁴C (half-life 5730 yr) | yr | 8267 |
| \\(F\\) | fraction modern, 1 in the air before 1850 | ratio | state |
| \\(t\_{14}\\) | radiocarbon age | yr | computed |
| \\(k\\) | decay rate: \\(k_f\\), \\(k_s\\), \\(k\_\mathrm{doc}\\) | yr⁻¹ | 0.5, 0.004, 0.001 |
| \\(C_p\\), \\(R_p\\) | carbon of a pool, the same times \\(F\\) | kg C m⁻³ | state |

Symbols. {.table .table .pedo}

The model has no isotopic fractionation, so its \\(F\\) compares with
measurements normalised for it, as reported by convention (Stuiver and
Polach 1977).

## What it looks like

![Left: one soil of 10 kyr with a deep pool. Right: a pool at steady
state.](pg_radiocarbon_files/figure-html/figure-1.png)

Left: one soil of 10 kyr with a deep pool. Right: a pool at steady
state.

## In numbers

The radiocarbon age is younger than the residence time. \\(F\\) is the
mean of \\(e^{-a/\tau\_{14}}\\) over the ages \\(a\\) of the carbon, and
young carbon weighs most in that mean.

| Residence time (yr) | \\(F\\) | \\(\Delta^{14}\mathrm{C}\\) (‰) | Age, \\(-8267\ln F\\) (yr) | Conventional age, \\(-8033\ln F\\) (yr) |
|---:|---:|---:|---:|---:|
| 100 | 0.988 | -12 | 99 | 97 |
| 250 | 0.971 | -29 | 246 | 239 |
| 1000 | 0.892 | -108 | 944 | 917 |
| 3000 | 0.734 | -266 | 2560 | 2487 |
| 10000 | 0.453 | -547 | 6554 | 6369 |
| 30000 | 0.216 | -784 | 12668 | 12309 |

A pool at steady state, before the bomb. {.table .table .pedo}

Laboratories report the conventional age, with the older Libby mean life
of 8033 years (Stuiver and Polach 1977).

## Checked

| Check                                                |  Result |
|:-----------------------------------------------------|--------:|
| Slow pool, \\(F_f^{\*}\\,k_s/(k_s+1/\tau\_{14})\\)   | 2.2e-16 |
| Layer, against the carbon-weighted mean of its pools | 1.6e-14 |
| Carbon kept for one half-life, 5730 years (‰)        | -499.99 |

Numerical checks. {.table .table .pedo}

The slow pool is fed by the fast one, so its carbon has already aged a
little when it arrives: the two factors multiply.

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``f_doc ``=`` ``0.04``, k_doc ``=`` ``0.002``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``1e4``, steps ``=`` ``50``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``year ``=`` ``2000``)``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"bioturbation"``, ``"radiocarbon"``)``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_radiocarbon`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)`(``sim``)``)``)`\
`#>  [1]  23   7  -5 -13 -18 -22 -25 -27 -29 -30`

Without `year`, the air keeps \\(F = 1\\) and no bomb carbon enters. A
stock alone gives the ratio of input to decay rate; the radiocarbon
gives the rate (Trumbore 2000).

## Where next

[`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)
is the atmosphere behind the bomb carbon and
[`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)
takes measured Δ¹⁴C into a fit; see
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md).

## References

- Stuiver M, Polach HA (1977). Discussion: reporting of ¹⁴C data.
  *Radiocarbon* 19, 355–363.
  [doi](https://doi.org/10.1017%2FS0033822200003672)
- Trumbore S (2000). Age of soil organic matter and soil respiration:
  radiocarbon constraints on belowground C dynamics. *Ecological
  Applications* 10, 399–411.
  [doi](https://doi.org/10.1890%2F1051-0761%282000%29010%5B0399%3AAOSOMA%5D2.0.CO%3B2)
