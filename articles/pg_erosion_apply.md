# pg_erosion_apply(): what erosion takes away

**In one line.** Moves one state variable up by the lowering of the
surface and returns the new profile and the amount that left.

\
`out`` ``<-`` `[`pg_erosion_apply`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)`(``op``, ``x``, ``parent``)`\
`out``$``x``        ``# [profiles, layers]: the profile after the step, per m3`\
`out``$``eroded``   ``# [profiles]: what left through the surface, per m2`

## The equations

For each of the \\(n\\) sub-steps of
[`pg_erosion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md),
with the parent material below the last layer \\(N\\):

\\\[ x_i' = x_i + f\\,(x\_{i+1} - x_i), \qquad x\_{N+1} = x_p, \qquad E
= \sum\_{k=1}^{n} f\\,\Delta z\\,x_1^{(k)} . \\\]

Here \\(x_1^{(k)}\\) is the surface layer before sub-step \\(k\\).
Summed over the column, the exchanges between layers cancel. What is
left is the mass balance:

\\\[ \underbrace{\Delta z \sum_i x_i'}\_{\text{after}} \\;=\\;
\underbrace{\Delta z \sum_i x_i}\_{\text{before}} \\;-\\;
\underbrace{E}\_{\text{eroded}} \\;+\\; \underbrace{n f\\,\Delta
z\\,x_p}\_{\text{enters at the base}} . \\\]

With \\(0 \le f \le \tfrac12\\) each new value is a weighted mean of two
old ones, so it stays between the smallest and the largest of the column
and the parent material, and never becomes negative.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(x_i\\) | carbon, clay, minerals or bases of layer \\(i\\) | per m³ | state |
| \\(x_p\\) | the same in the parent material, `parent` | per m³ | given |
| \\(f\\), \\(n\\) | share moved per sub-step, and sub-steps | share, count | from `op` |
| \\(E\\) | amount eroded in the step, `eroded` | per m² | computed |

Symbols. {.table .table .pedo}

## What it looks like

A soil of 20 000 years with a clay-rich B horizon, then eroded at 1.54
mm yr⁻¹, the median of conventionally tilled fields (Montgomery 2007).
Erosion acts alone: no new carbon, no weathering.

![Lines: the operator. Dashed lines: the starting profile, shifted
exactly.](pg_erosion_apply_files/figure-html/figure-1.png)

Lines: the operator. Dashed lines: the starting profile, shifted
exactly.

## In numbers

| Rate (mm yr⁻¹) | Years | Soil lost (cm) | Carbon lost (kg m⁻²) | Of the stock (%) | Clay, 0-30 cm (kg m⁻³) |
|---:|---:|---:|---:|---:|---:|
| 0.082 | 50 | 0.4 | 0.26 | 1.6 | 78 |
| 0.082 | 100 | 0.8 | 0.51 | 3.2 | 78 |
| 0.082 | 300 | 2.5 | 1.52 | 9.6 | 79 |
| 1.540 | 50 | 7.7 | 4.58 | 29.0 | 83 |
| 1.540 | 100 | 15.4 | 8.36 | 52.9 | 91 |
| 1.540 | 300 | 46.2 | 14.83 | 93.8 | 148 |

Losses from a stock of 15.8 kg C m⁻². {.table .table .pedo}

## An example

\
`grid`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`rate`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``e_rate ``=`` ``1.54e-3``)``$``e_rate``$``requires_grad_``(``TRUE``)`\
`carbon`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``$``lambda``, ``grid``)`` ``*`` ``10``   ``# 10 kg C m-2`\
`decade`` ``<-`` `[`pg_erosion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)`(``rate``, ``grid``, dt ``=`` ``10``)`\
`out`` ``<-`` `[`pg_erosion_apply`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md)`(``decade``, ``carbon``, parent ``=`` ``carbon``[``, ``grid``$``n``]``)`\
[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``out``$``eroded``)``   ``# kg C m-2 lost in 10 years`\
`#> [1] 0.7502925`\
`out``$``eroded``$``backward``(``)`\
`# one sub-step: dE/de = dt times the carbon of the surface layer`\
[`c`](https://rdrr.io/r/base/c.html)`(``gradient ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``rate``$``grad``)``, by_hand ``=`` ``10`` ``*`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``carbon``[``1``, ``1``]``)``)`\
`#> gradient  by_hand `\
`#> 487.2029 487.2029`

## Checked

| Check | Result |
|:---|---:|
| Mass balance over 300 years | 1.1e-15 |
| Profile against the binomial sum of the start | 8.9e-16 |
| New values within the range of the old ones | yes |
| Carbon lost, against the top 46.2 cm of the start | 1.3e-02 |
| Same loss from [`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md), budget `carbon_eroded` | 4.4e-16 |

Numerical checks. {.table .table .pedo}

The fourth line is not a rounding error: it is the numerical diffusion
of the scheme, explained in the article of
[`pg_erosion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_erosion_operator.md).

## Limits

The whole soil leaves, with no preference for fine particles, and
nothing is deposited downslope.

## Where next

`pg_simulate(processes = "erosion")` applies this to every state
variable; `pg_land_use(erosion = )` sets the rate of a field;
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
adds the carbon input that partly replaces the loss.

## References

- Montgomery DR (2007). Soil erosion and agricultural sustainability.
  *PNAS* 104, 13268–13272.
  [doi](https://doi.org/10.1073%2Fpnas.0611508104)
