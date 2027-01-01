# pg_percolation(): the water that leaves the root zone

**In one line.** Estimates the annual percolation from the mean annual
rain and temperature, with Turc’s formula.

\
[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``map ``=`` ``800``, mat ``=`` ``15``)``             ``# m per year, from mm and °C`\
[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``map ``=`` ``300``, mat ``=`` ``15``, cv ``=`` ``0.3``)``   ``# with rain that varies between years`

## The equations

Percolation is the rain that does not evaporate. Turc gives the actual
evapotranspiration \\(E\\) from the rain \\(P\\) and an evaporative
limit \\(L\\) that depends on the temperature:

\\\[ q(P, T) = \max\\!\left(P - E,\\; 0\right), \qquad E =
\frac{P}{\sqrt{0.9 + P^2/L^2}}, \qquad L = 300 + 25\\,T + 0.05\\,T^3 .
\\\]

It follows that \\(q = 0\\) when \\(P \le \sqrt{0.1}\\,L\\), and that
\\(q \to P - L\\) when the rain is large.

Rain varies between years, and \\(q\\) is convex in \\(P\\): a wet year
adds more than a dry year takes away. With `cv` above 0 the rain is
lognormal with mean \\(P\\), and \\(q\\) is averaged over the years by
Gauss-Hermite quadrature:

\\\[ \bar q = \int\_{-\infty}^{\infty} q\\!\left(P\\,e^{\sigma x -
\sigma^2/2},\\, T\right) \frac{e^{-x^2/2}}{\sqrt{2\pi}}\\,dx
\\;\approx\\; \sum\_{k=1}^{K} w_k\\; q\\!\left(P\\,e^{\sigma x_k -
\sigma^2/2},\\, T\right), \qquad \sigma^2 = \ln(1 + c_v^2). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(P\\) | mean annual precipitation, `map` | mm | given |
| \\(T\\) | mean annual temperature, `mat` | °C | given |
| \\(c_v\\) | coefficient of variation of the rain, `cv` | none | 0 |
| \\(L\\) | evapotranspiration when water is not limiting | mm | computed |
| \\(q\\) | percolation, returned in m yr⁻¹ | mm | computed |
| \\(x_k\\), \\(w_k\\) | nodes and weights of the quadrature | none | 7 nodes |

Symbols. {.table .table .pedo}

## What it looks like

![Left: Turc's formula. Right: the mean over variable years, near the
dry limit.](pg_percolation_files/figure-html/figure-1.png)

Left: Turc’s formula. Right: the mean over variable years, near the dry
limit.

## In numbers

| Rain (mm yr⁻¹) | 5 °C | 15 °C | 25 °C | 15 °C, \\(c_v\\) = 0.3 | Share of the rain at 15 °C (%) |
|---:|---:|---:|---:|---:|---:|
| 300 | 45 | 4 | 0 | 9 | 1 |
| 500 | 166 | 53 | 0 | 64 | 11 |
| 800 | 416 | 204 | 44 | 222 | 25 |
| 1200 | 792 | 498 | 184 | 517 | 42 |
| 2000 | 1577 | 1217 | 674 | 1229 | 61 |

Percolation of five rainfalls (mm yr⁻¹). {.table .table .pedo}

The formula is for mean annual temperatures above about -10 °C. Colder
than that, \\(L\\) is taken as 0 and nothing evaporates.

## Checked

| Check | Result |
|:---|---:|
| Largest relative difference from the formula | exact |
| Percolation at \\(P = \sqrt{0.1}\\,L\\), 15 °C (mm) | 0.0e+00 |
| \\(q - (P - L)\\) at 50 m of rain, 15 °C (share of \\(P\\)) | 2.16e-06 |
| Mean and variance of the quadrature nodes (0 and 1) | 0.0e+00 and 1.000000 |
| Quadrature against the integral, 800 mm, \\(c_v\\) = 0.3 | 1.7e-06 |
| The same at the dry limit, 300 mm | 6.1e-03 |

Numerical checks. {.table .table .pedo}

## An example

\
[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``map ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``300``, ``800``, ``1500``)``, mat ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``15``, ``15``, ``22``)``)`\
`#> [1] 0.003886127 0.203547001 0.459280396`\
`# into a simulation`\
`f`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``, perc ``=`` `[`pg_percolation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_percolation.md)`(``800``, ``15``)``, prec ``=`` ``0.8``)`\
[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``f``$``perc``)`\
`#> [1] 0.203547`

## Where next

[`pg_forcing()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)
takes the result;
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
shows why the variation of the rain matters where the soil is dry.

## References

- Golub GH, Welsch JH (1969). Calculation of Gauss quadrature rules.
  *Mathematics of Computation* 23, 221–230.
  [doi](https://doi.org/10.1090%2FS0025-5718-69-99647-1)
- Turc L (1954). Le bilan d’eau des sols: relations entre les
  précipitations, l’évaporation et l’écoulement. *Annales Agronomiques*
  5, 491–596.
