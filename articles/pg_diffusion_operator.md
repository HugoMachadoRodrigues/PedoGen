# pg_diffusion_operator(): mixing by soil animals and roots

**In one line.** The matrix that mixes a profile over one time step as a
diffusion that weakens with depth, without gaining or losing mass.

\
`op`` ``<-`` `[`pg_diffusion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)`(``D0``, ``zb``, ``grid``, ``dt``)``   ``# [profiles, layers, layers]`\
[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``op``, ``x``)``                       ``# the mixed profile`

## The equations

\\\[ \frac{\partial C}{\partial t} = \frac{\partial}{\partial
z}\\!\left(D(z)\\,\frac{\partial C}{\partial z}\right), \qquad D(z) =
D_0\\,e^{-z/z_b}, \qquad D\\,\frac{\partial C}{\partial
z}\bigg\|\_{z=0,\\,L} = 0 . \\\]

On layers of thickness \\(\Delta z\\) the flux through the interface
\\(i+\tfrac12\\) is \\(D\_{i+1/2}\\,(C\_{i+1}-C_i)/\Delta z\\). Taking
the fluxes at the end of the step (backward Euler) gives a linear
system, whose inverse is what the function returns:

\\\[ \mathbf{A}\\,C^{1} = C^{0},\qquad \mathbf{A}\_{i,i\pm1} =
-\kappa\_{i\pm1/2},\quad \mathbf{A}\_{ii} =
1+\kappa\_{i-1/2}+\kappa\_{i+1/2},\quad \kappa = \frac{D\\,\Delta
t}{\Delta z^{2}} . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(D_0\\) | diffusivity at the surface | m² yr⁻¹ | 0.0001 |
| \\(z_b\\) | depth over which it falls to 1/e | m | 0.15 |
| \\(\kappa\_{i\pm1/2}\\) | exchange at an interface, 0 at the surface and base | ratio | computed |
| \\(\Delta t\\), \\(\Delta z\\) | time step, thickness of a layer | yr, m | given |

Symbols. {.table .table .pedo}

**Why it is safe for any step.** \\(\mathbf{A}\\) is symmetric, its rows
and columns sum to one, its off-diagonal elements are not positive and
its diagonal dominates, so \\(\mathbf{A}^{-1}\ge 0\\). From
\\(\mathbf{1}^{\\!\top}\mathbf{A}=\mathbf{1}^{\\!\top}\\) follows
\\(\mathbf{1}^{\\!\top}\mathbf{A}^{-1}=\mathbf{1}^{\\!\top}\\): mass is
conserved. From \\(\mathbf{A}\mathbf{1}=\mathbf{1}\\), each new value is
a weighted mean of the old ones, so \\(\min C^0 \le C^1_i \le \max
C^0\\) (the maximum principle).

## What it looks like

![A surface tracer mixed down, and the error of the time
step.](pg_diffusion_operator_files/figure-html/figure-1.png)

A surface tracer mixed down, and the error of the time step.

## In numbers

In a soil with constant \\(D\\), a tracer spreads over
\\(\sigma=\sqrt{2Dt}\\). The first, second and last diffusivities are
the lowest, median and highest effective values that Jagercikova et
al. (2015) fitted to ¹³⁷Cs profiles:

| Diffusivity                        | \\(D\\) (cm² yr⁻¹) | 10 yr | 100 yr | 1000 yr |
|:-----------------------------------|-------------------:|------:|-------:|--------:|
| ¹³⁷Cs, lowest                      |               0.02 |   0.6 |    2.0 |     6.3 |
| ¹³⁷Cs, median                      |               0.64 |   3.6 |   11.3 |    35.8 |
| Default of PedoGen, at the surface |               1.00 |   4.5 |   14.1 |    44.7 |
| ¹³⁷Cs, highest                     |               4.44 |   9.4 |   29.8 |    94.2 |

How far mixing reaches, σ (cm). {.table .table .pedo}

## Checked

The profile \\(\cos(\pi z/L)\\) keeps its shape under constant \\(D\\)
and decays as \\(e^{-D(\pi/L)^2t}\\).

| Check | Result |
|:---|---:|
| Mass after a step of 1000 years | 2.6e-15 |
| Smallest element of the matrix | 9.0e-04 |
| Range before and after (maximum principle) | 10.4 to 39.8, 21.4 to 27.3 |
| Order of convergence in time, expected 1 | 1.03 |
| Order of convergence in depth, expected 2 | 2.00 |
| Variance of a tracer after one step, against \\(2D\Delta t\\) | 3.0e-09 |

Numerical checks. {.table .table .pedo}

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``0.5``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`op`` ``<-`` `[`pg_diffusion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)`(``p``$``D0``, ``p``$``zb``, ``g``, dt ``=`` ``100``)`\
`clay`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``100``)``$``Cl`\
`clay``[``1``, ``1``:``4``]`` ``<-`` ``300``                ``# a clayey layer laid on top, 20 cm thick`\
`mixed`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``op``, ``clay``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``mixed``)``)`\
`#>  [1] 291 288 278 250 162 122 106 102 100 100`\
[`c`](https://rdrr.io/r/base/c.html)`(``before ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``clay``$``sum``(``)``)``, after ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``mixed``$``sum``(``)``)``)`\
`#> before  after `\
`#>   1800   1800`

## Limits

A diffusion only smooths. Animals also sort grains and move soil over
long distances, and some mixing builds horizons instead of erasing them
(Johnson et al. 1987); the operator does none of that.

## Where next

[`pg_apply_transport()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)
applies the matrix,
[`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)
mixes the pools that decay and
[`pg_tillage_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_tillage_operator.md)
is the plough; see
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md).

## References

- Jagercikova M, Cornu S, Le Bas C, Evrard O (2015). Vertical
  distributions of ¹³⁷Cs in soils: a meta-analysis. *Journal of Soils
  and Sediments* 15, 81–95.
  [doi](https://doi.org/10.1007%2Fs11368-014-0982-5)
- Johnson DL, Watson-Stegner D, Johnson DN, Schaetzl RJ (1987).
  Proisotropic and proanisotropic processes of pedoturbation. *Soil
  Science* 143, 278–292.
  [doi](https://doi.org/10.1097%2F00010694-198704000-00005)
