# pg_catena(): chain soil profiles down a hillslope

**In one line.** A description of a hillslope: how long and how steep
the segment of each profile is, and which profile lies below it.

\
[`pg_catena`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)`(``length``, ``slope``, receiver ``=`` ``NULL``)``   ``# a list: length, slope, receiver, B`

## The equations

Profile \\(d\\) drains to the profile \\(r(d)\\) below it, or to a
stream when it has no receiver. The chain is a matrix with at most one 1
in each column:

\\\[ R\_{bd} = \begin{cases} 1 & r(d) = b \\\\ 0 &
\text{otherwise,}\end{cases} \qquad r(d) \> d \\;\Rightarrow\\;
\mathbf{R}\\ \text{strictly lower triangular}, \quad \mathbf{R}^B =
\mathbf{0}. \\\]

Because \\(\mathbf{R}\\) is nilpotent, its powers sum to a finite
matrix. That matrix says who drains through whom, and gives the length
that drains through each profile:

\\\[ \mathbf{D} = \sum\_{k=0}^{B-1} \mathbf{R}^k = (\mathbf{I} -
\mathbf{R})^{-1}, \qquad A = \mathbf{D}\\,L, \qquad H_b = S_b\\,L_b .
\\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(L_b\\) | horizontal length of the segment (`length`) | m | given |
| \\(S_b\\) | gradient of the segment (`slope`) | m m⁻¹ | given |
| \\(r(b)\\) | profile below (`receiver`), `NA` at the foot | index | next one |
| \\(B\\) | number of profiles | count | from `slope` |
| \\(D\_{bd}\\) | 1 when the water of \\(d\\) passes through \\(b\\) | 0 or 1 | computed here |
| \\(A_b\\) | length that drains through \\(b\\) | m | computed here |
| \\(H_b\\) | fall over the segment | m | computed here |

Symbols. {.table .table .pedo}

[`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)
checks and stores \\(L\\), \\(S\\) and \\(r\\). The processes of
[`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)
build \\(\mathbf{R}\\) from them.

## What it looks like

![Left: one chain of five profiles. Right: two slopes that meet at
profile 5.](pg_catena_files/figure-html/figure-1.png)

Left: one chain of five profiles. Right: two slopes that meet at profile
5.

## In numbers

| Profile | Length (m) | Gradient (%) | Angle (°) | Fall (m) | Receives from | Length drained (m) |
|---:|---:|---:|---:|---:|:---|---:|
| 1 | 20 | 2 | 1.1 | 0.4 | none | 20 |
| 2 | 20 | 15 | 8.5 | 3.0 | 1 | 40 |
| 3 | 20 | 25 | 14.0 | 5.0 | 2 | 60 |
| 4 | 20 | 10 | 5.7 | 2.0 | 3 | 80 |
| 5 | 20 | 2 | 1.1 | 0.4 | 4 | 100 |

The hillslope of the left panel. {.table .table .pedo}

## Checked

| Check                                        | Result |
|:---------------------------------------------|-------:|
| Largest entry of R to the power B            |      0 |
| Sum of the powers of R against the inverse   |      0 |
| Length drained at the foot against the total |  exact |
| A receiver upslope is refused                |    yes |

Numerical checks. {.table .table .pedo}

## Try it

Two slopes that meet, as in the right panel. Profiles are numbered from
the top, so a receiver always has a larger index:

\
[`pg_catena`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)`(``length ``=`` ``20``, slope ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.05``, ``0.20``, ``0.05``, ``0.10``, ``0.08``, ``0.02``)``,`\
`          receiver ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``5``, ``4``, ``5``, ``6``, ``NA``)``)`\
`#> <pg_catena> 6 profile(s), 1 foot(s)`\
`#>   profile length slope receiver`\
`#> 1       1     20  0.05        2`\
`#> 2       2     20  0.20        5`\
`#> 3       3     20  0.05        4`\
`#> 4       4     20  0.10        5`\
`#> 5       5     20  0.08        6`\
`#> 6       6     20  0.02       NA`

The chain has one dimension per slope: water does not spread or converge
in plan except where two slopes join.

## Where next

[`pg_catena_water()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)
routes the water down the chain; `pg_simulate(processes = "catena")`
adds the bases and the soil creep, as in
[`vignette("hillslope")`](https://hugomachadorodrigues.github.io/PedoGen/articles/hillslope.md).

## References

- Milne G (1935). Some suggested units of classification and mapping,
  particularly for East African soils. *Soil Research* 4, 183–198.
