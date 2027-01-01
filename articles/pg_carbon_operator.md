# pg_carbon_operator(): decay and mixing solved together

**In one line.** Prepares the matrices with which
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
decays the carbon pools while bioturbation mixes them.

\
`op`` ``<-`` `[`pg_carbon_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)`(``p``, ``grid``, ``dt``)`\
[`pg_carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)`(``Cf``, ``Cs``, ``p``, ``input``, ``dt``, operator ``=`` ``op``)`

## The equations

Each pool \\(x\\) decays, receives a source and is mixed:

\\\[ \frac{\partial x}{\partial t} = s - k\\,x +
\frac{\partial}{\partial z}\\!\left(D_0e^{-z/z_b}\\,\frac{\partial
x}{\partial z}\right). \\\]

On the layers, mixing is a matrix \\(\mathbf{M}\\) with rows and columns
that sum to zero. The flux between layers is taken at the end of the
step and, given that flux, each layer decays exactly. The new pool
solves

\\\[ \left\[\operatorname{diag}(e+k)+\mathbf{M}\right\]x^{1} =
e\\,x^{0}+s,\qquad e=\frac{k}{e^{k\Delta t}-1}, \\\]

\\\[ \mathbf{M}\_{i,i\pm1} = -\frac{D_0\\,e^{-z\_{i\pm1/2}/z_b}}{\Delta
z^2},\qquad \mathbf{M}\_{ii} = -\sum\_{j\ne i}\mathbf{M}\_{ij}. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(D_0\\) | bioturbation diffusivity at the surface | m² yr⁻¹ | 0.0001 |
| \\(z_b\\) | depth over which it falls to 1/e | m | 0.15 |
| \\(k\\) | decay rate of the pool: \\(k_f\\), \\(k_s\\) | yr⁻¹ | 0.5, 0.004 |
| \\(z\_{i\pm1/2}\\) | depth of the interface between two layers | m | from `grid` |
| \\(s\\) | source of the pool during the step | kg C m⁻³ yr⁻¹ | from the step |

Symbols. {.table .table .pedo}

Two limits show what the scheme does. Without mixing,
\\(\mathbf{M}=0\\), it is the exact decay. At steady state
\\(x^1=x^0\\), the terms in \\(e\\) cancel and
\\((k+\mathbf{M})\\,x=s\\): the step length drops out.

## What it looks like

![Decay and mixing in one solve, against one after the
other.](pg_carbon_operator_files/figure-html/figure-1.png)

Decay and mixing in one solve, against one after the other.

## In numbers

| Decay and mixing    | Steps | 0-5 cm | 35-40 cm | 75-80 cm |
|:--------------------|------:|-------:|---------:|---------:|
| Together            |  4000 |  46.58 |     8.35 |     0.46 |
| Together            |    10 |  46.58 |     8.35 |     0.46 |
| One after the other |    10 |  35.96 |    12.80 |     0.49 |
| One after the other |    50 |  43.23 |     9.28 |     0.46 |
| One after the other |   500 |  46.07 |     8.43 |     0.46 |

Carbon after 10 kyr (kg C m⁻³). {.table .table .pedo}

## Checked

| Check                                                     |  Result |
|:----------------------------------------------------------|--------:|
| Without mixing, against the exact decay                   | 2.2e-16 |
| Steady state \\((k+\mathbf{M})x=s\\), steps of 1000 years | 4.4e-16 |
| Carbon budget of a step of 1000 years                     | 2.2e-16 |
| Smallest carbon or loss in that step (kg C m⁻³)           |   0.006 |

Numerical checks. {.table .table .pedo}

## Try it

The operator holds one inverse for each pool of constant rate. It must
be used with the same `p` and `dt` as the step.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`input`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`\
`op`` ``<-`` `[`pg_carbon_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)`(``p``, ``g``, dt ``=`` ``250``)`\
[`names`](https://rdrr.io/r/base/names.html)`(``op``$``pools``)`\
`#> [1] "Cf" "Cs"`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)`\
`for`` ``(``i`` ``in`` ``1``:``40``)`` ``s`` ``<-`` `[`pg_carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)`(``s``$``Cf``, ``s``$``Cs``, ``p``, ``input``, dt ``=`` ``250``, operator ``=`` ``op``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``s``$``Cf`` ``+`` ``s``$``Cs``)``, ``1``)`\
`#>  [1] 45.0 33.9 20.4 10.2  4.7  2.2  1.1  0.6  0.3  0.1`

A pool whose rate changes during the run (the slow pool with `b_clay`,
the carbon held by the clay) is not prepared here: it is solved in each
step.

## Where next

[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)
mixes what does not decay, such as clay;
[`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)
builds this operator by itself. See
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md).

## References

Mixing as a diffusion beside the decay of the pools follows Elzein and
Balesdent (1995); Koven et al. (2013) do the same in a land model.

- Elzein A, Balesdent J (1995). Mechanistic simulation of vertical
  distribution of carbon concentrations and residence times in soils.
  *Soil Science Society of America Journal* 59, 1328–1335.
  [doi](https://doi.org/10.2136%2Fsssaj1995.03615995005900050019x)
- Koven CD, Riley WJ, Subin ZM, et al. (2013). The effect of vertically
  resolved soil biogeochemistry and alternate soil C and N models on C
  dynamics of CLM4. *Biogeosciences* 10, 7109–7131.
  [doi](https://doi.org/10.5194%2Fbg-10-7109-2013)
