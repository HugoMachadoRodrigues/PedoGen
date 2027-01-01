# pg_doc_operator(): where dissolved carbon is sorbed

**In one line.** The matrix that carries the dissolved organic carbon of
each layer down the profile and says how much of it every layer below
retains.

\
`A`` ``<-`` `[`pg_doc_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md)`(``lambda_doc``, ``grid``)``   ``# [profiles, layers + 1, layers]`\
`A``[``1``, ``i``, ``j``]``       ``# share of what layer j releases that layer i sorbs`\
`A``[``1``, ``N`` ``+`` ``1``, ``j``]``   ``# what passes the base, in kg C per m2 for 1 kg C per m3 released`

## The equations

Carbon released at the midpoint \\(m_j\\) of layer \\(j\\) is sorbed as
it moves, so that \\(e^{-x/\lambda\_\mathrm{doc}}\\) of it is left after
a distance \\(x\\). Layer \\(i\\), between \\(z\_{i-1}\\) and \\(z_i\\),
keeps the difference between what enters and what leaves:

\\\[ A\_{ij} = \begin{cases} 1 - e^{-\Delta z/(2\lambda\_\mathrm{doc})}
& i = j\\\\ e^{-(z\_{i-1}-m_j)/\lambda\_\mathrm{doc}} -
e^{-(z_i-m_j)/\lambda\_\mathrm{doc}} & i \> j\\\\ 0 & i \< j,
\end{cases} \qquad A\_{N+1,j} = \Delta z\\;
e^{-(L-m_j)/\lambda\_\mathrm{doc}} . \\\]

The source \\(S\\) is the share \\(f\_\mathrm{doc}\\) of the decay of
the fast pool. The layers sorb \\(D = A\_{1..N}\\,S\\) and the column
loses \\(A\_{N+1}\\,S\\). The sum over a column telescopes to the budget

\\\[ \sum\_{i=1}^{N} A\_{ij} + \frac{A\_{N+1,j}}{\Delta z} = 1 . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\lambda\_\mathrm{doc}\\) | distance over which 1/e is left dissolved | m | 0.3 |
| \\(f\_\mathrm{doc}\\) | share of the fast decay that dissolves | 0 to 1 | 0 |
| \\(S_j\\) | dissolved carbon released in layer \\(j\\) | kg C m⁻³ | from [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md) |
| \\(D_i\\) | dissolved carbon sorbed in layer \\(i\\) | kg C m⁻³ | computed |
| \\(L\\), \\(\Delta z\\) | depth of the column, thickness of a layer | m | from `grid` |

Symbols. {.table .table .pedo}

## What it looks like

![Left: the matrix, layers of 5 cm. Right: the source and what is
sorbed.](pg_doc_operator_files/figure-html/figure-1.png)

Left: the matrix, layers of 5 cm. Right: the source and what is sorbed.

The source on the right is that of a soil at steady state under the
default input with \\(f\_\mathrm{doc}\\) = 0.04, a flux of 12 g C m⁻²
yr⁻¹.

## In numbers

| \\(\lambda\_\mathrm{doc}\\) (cm) | Mean depth of sorption (cm) | Sorbed below 50 cm (g C m⁻² yr⁻¹) | Leached (g C m⁻² yr⁻¹) | Leached (%) |
|---:|---:|---:|---:|---:|
| 10 | 25.0 | 1.1 | 0.0 | 0.0 |
| 20 | 34.8 | 2.6 | 0.0 | 0.2 |
| 30 | 43.3 | 4.0 | 0.2 | 1.3 |
| 60 | 58.5 | 5.5 | 1.3 | 11.0 |
| 100 | 67.0 | 5.3 | 3.2 | 26.3 |

Fate of the dissolved carbon, 1.5 m column. {.table .table .pedo}

## Checked

| Check | Result |
|:---|---:|
| Against the equation, all elements | 4.4e-16 |
| Budget of every source layer | 8.9e-16 |
| Mean distance travelled in a 6 m column (cm), given 30 | 29.99 |
| Sorbed where it is released when \\(\lambda\_\mathrm{doc} \to 0\\) | yes |

Numerical checks. {.table .table .pedo}

## Try it

The last row is already multiplied by \\(\Delta z\\): divide by it to
close the budget in shares.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`A`` ``<-`` `[`pg_doc_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``lambda_doc ``=`` ``0.3``)``$``lambda_doc``, ``g``)`\
[`dim`](https://rdrr.io/r/base/dim.html)`(``A``)`\
`#> [1]  1 11 10`\
`sorbed`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``A``[``1``, ``1``:``10``, ``1``]``)`\
`leached`` ``<-`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``A``[``1``, ``11``, ``1``]``)`` ``/`` ``g``$``dz`\
[`round`](https://rdrr.io/r/base/Round.html)`(``sorbed``, ``3``)`\
`#>  [1] 0.154 0.240 0.172 0.123 0.088 0.063 0.045 0.032 0.023 0.017`\
[`c`](https://rdrr.io/r/base/c.html)`(``sorbed ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``sorbed``)``, leached ``=`` ``leached``, total ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``sorbed``)`` ``+`` ``leached``)`\
`#>     sorbed    leached      total `\
`#> 0.95785616 0.04214384 1.00000000`

## Limits

Carbon is sorbed once and then stays, until it decays at `k_doc`. In
real subsoils it is sorbed, transformed and released again many times on
its way down (Kaiser and Kalbitz 2012). The distance
\\(\lambda\_\mathrm{doc}\\) stands for all of that, and it does not
depend on the water flow or on the clay.

## Where next

[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
uses the matrix when the pool `Cd` is given;
[`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)
shows how old that pool makes the subsoil. See
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md).

## References

- Kaiser K, Kalbitz K (2012). Cycling downwards: dissolved organic
  matter in soils. *Soil Biology and Biochemistry* 52, 29–32.
  [doi](https://doi.org/10.1016%2Fj.soilbio.2012.04.002)
