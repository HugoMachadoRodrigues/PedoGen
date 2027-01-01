# pg_illuviation_operator(): where the moving clay stops

**In one line.** The two fixed pieces of a clay illuviation step: the
share of clay each layer releases, and the matrix that routes it down
the profile.

\
`op`` ``<-`` `[`pg_illuviation_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_operator.md)`(``p``, ``forcing``, ``grid``, ``dt``)`\
`op``$``mobile``   ``# [profiles, layers]: share of the clay released in one step`\
`op``$``route``    ``# [profiles, layers, layers]: the routing matrix T`

## The equations

Water releases clay, most of it near the surface, and the soil below
filters it:

\\\[ m_i = 1 -
\exp\\!\left(-k_d\\,\frac{q}{q\_\mathrm{ref}}\\,e^{-z_i/z_d}\\,\Delta
t\right), \qquad F_i = s\\,(F\_{i-1} + M_i),\quad s = e^{-\phi\\,\Delta
z},\quad M_i = m_i\\,C_i . \\\]

The recursion is linear, so it unrolls into one lower-triangular matrix,
built once per simulation:

\\\[ F = \mathbf{T} M, \qquad T\_{ij} = \begin{cases} s^{\\,i-j+1} & j
\le i \\\\ 0 & j \> i. \end{cases} \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(k_d\\) | rate of release at the surface | yr⁻¹ | 0.0003 |
| \\(z_d\\) | depth over which the release falls to 1/e | m | 0.25 |
| \\(\phi\\) | filter coefficient | m⁻¹ | 3 |
| \\(q\\) | percolation; \\(q\_\mathrm{ref}\\) = 0.3 | m yr⁻¹ | from `forcing` |
| \\(C_i\\), \\(M_i\\) | clay of layer \\(i\\), and what is released of it | kg m⁻³ | state |
| \\(F_i\\) | flux that leaves layer \\(i\\) downwards | kg m⁻³ per step | computed |

Symbols. {.table .table .pedo}

## What it looks like

![Left: the matrix \$\mathbf{T}\$. Right: its columns, for three
filters.](pg_illuviation_operator_files/figure-html/figure-1.png)

Left: the matrix \\(\mathbf{T}\\). Right: its columns, for three
filters.

## In numbers

The clay in suspension travels a mean distance of \\(1/\phi\\), and half
of it stops within \\(\ln 2/\phi\\):

| \\(\phi\\) (m⁻¹) | Mean, \\(1/\phi\\) (cm) | Half stops by (cm) | Read from the matrix (cm) |
|---:|---:|---:|---:|
| 2 | 50.0 | 34.7 | 34.7 |
| 5 | 20.0 | 13.9 | 14.0 |
| 15 | 6.7 | 4.6 | 5.0 |

How far the clay travels. {.table .table .pedo}

## Checked

The clay deposited plus the clay that leaves the base must equal the
clay released, \\(\sum_i D_i + F_N = \sum_i M_i\\), and the matrix must
equal the layer-by-layer recursion.

| Check                          |  Result |
|:-------------------------------|--------:|
| Mass before and after one step |   exact |
| Matrix against the recursion   | 3.3e-16 |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_illuviation_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md)
applies the operator;
[`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md)
shows the textural B horizon it builds.

## References

- Opolot E, Yu YY, Finke PA (2015). Modeling soil genesis at pedon and
  landscape scales: achievements and problems. *Quaternary
  International* 376, 34–46.
  [doi](https://doi.org/10.1016%2Fj.quaint.2014.02.017)
