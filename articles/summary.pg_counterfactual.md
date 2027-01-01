# summary.pg_counterfactual(): the effect of a land use, measured

**In one line.** One row per profile and land use: topsoil carbon, base
saturation and pH, and their change against two references.

\
[`summary`](https://rdrr.io/r/base/summary.html)`(``cf``)``                             ``# at the end, topsoil 0-30 cm`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``cf``, time ``=`` ``3``, top ``=`` ``0.1``)``        ``# third recorded time, 0-10 cm`\
[`summary`](https://rdrr.io/r/base/summary.html)`(``cf``, reference ``=`` ``"pasture"``)``      ``# changes against pasture`

## The equations

With \\(w_i\\) the thickness of layer \\(i\\) that lies above the depth
\\(z\_\mathrm{top}\\) (so \\(\sum_i w_i = z\_\mathrm{top}\\)):

\\\[ S = \sum_i w_i\\,C_i, \qquad \mathrm{BS} = 100\\,\frac{\sum_i
w_i\\,B\_{x,i}}{\sum_i w_i\\,\mathrm{CEC}\_i}, \qquad \mathrm{pH} =
\frac{1}{z\_\mathrm{top}} \sum_i w_i\\,\mathrm{pH}\_i . \\\]

Base saturation is a ratio of sums, not a mean of ratios. The pH is a
mean over the layers. Carbon changes are in percent, against the soil at
conversion (\\(S_0\\)) or against the reference at the same time
(\\(S\_\mathrm{ref}\\)); base saturation and pH changes are plain
differences:

\\\[ c = 100\left(\frac{S(t)}{S_0} - 1\right), \qquad v =
100\left(\frac{S(t)}{S\_\mathrm{ref}(t)} - 1\right), \qquad 1 +
\frac{c}{100} = \left(1 + \frac{v}{100}\right)\left(1 +
\frac{d}{100}\right), \\\]

where \\(d\\) is the change of the reference itself since conversion.
The two answers agree only when the native soil stands still, \\(d =
0\\).

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(z\_\mathrm{top}\\) | depth of the topsoil, `top` | m | 0.3 |
| \\(t\\) | recorded time, `time` | row | the last |
| ref | land use compared with, `reference` | name | native |
| \\(c\\) | change since conversion, `soc_top_change` | % | computed |
| \\(v\\) | change against the reference, `soc_top_vs_ref` | % | computed |
| \\(C_i\\), \\(B\_{x,i}\\) | carbon; exchangeable bases | kg m⁻³; molc m⁻³ | state |

Symbols. {.table .table .pedo}

## What it looks like

![Left: a soil converted at 200 years. Right: a soil converted at 10 000
years.](summary.pg_counterfactual_files/figure-html/figure-1.png)

Left: a soil converted at 200 years. Right: a soil converted at 10 000
years.

The plough moves surface carbon down, so a shallow topsoil shows a
larger loss than the soil has. Compare studies at the same depth, below
the plough.

## In numbers

| Age at conversion (yr) | Native (kg m⁻²) | Cropland (kg m⁻²) | Native change, \\(d\\) (%) | Cropland change, \\(c\\) (%) | Against native, \\(v\\) (%) |
|---:|---:|---:|---:|---:|---:|
| 100 | 7.73 | 4.72 | 58.2 | -3.4 | -39.0 |
| 200 | 9.60 | 5.94 | 24.3 | -23.1 | -38.1 |
| 500 | 12.19 | 7.65 | 4.6 | -34.3 | -37.2 |
| 1000 | 13.10 | 8.26 | 0.5 | -36.6 | -37.0 |
| 10000 | 13.23 | 8.34 | 0.0 | -36.9 | -36.9 |

Cropland after 100 years, by age at conversion. {.table .table .pedo}

## An example

With the exchange complex in the run, bases and pH come too:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`full`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kb ``=`` ``1e-4``, cb ``=`` ``0.0562``, I_tot ``=`` ``0.4``)``, ``g``, age ``=`` ``5000``,`\
`                          processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"biocycling"``, ``"leaching"``,`\
`                                        ``"bioturbation"``)``,`\
`                          forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.2``)``, steps ``=`` ``100``, spinup ``=`` ``200``)`\
`sm`` ``<-`` `[`summary`](https://rdrr.io/r/base/summary.html)`(``full``)`\
`sm``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"use"``, ``"soc_top"``, ``"soc_top_vs_ref"``, ``"bs_top"``, ``"bs_top_vs_ref"``, ``"ph_top_vs_ref"``)``]`\
`#>        use   soc_top soc_top_vs_ref   bs_top bs_top_vs_ref ph_top_vs_ref`\
`#> 1   native 13.227475       0.000000 24.67210      0.000000    0.00000000`\
`#> 2 cropland  8.343582     -36.922335 16.37684     -8.295257   -0.12338782`\
`#> 3  pasture 12.250970      -7.382394 25.83515      1.163046    0.01256427`

## Checked

| Check                                                |  Result |
|:-----------------------------------------------------|--------:|
| Stock at 0-30 cm, summed by hand                     | 2.2e-16 |
| Stock at 0-32 cm, a cut layer                        | 2.2e-16 |
| Base saturation as a ratio of sums                   | 2.2e-16 |
| pH as a mean of the layers                           | 2.2e-16 |
| \\((1 + c)\\) against \\((1 + v)(1 + d)\\), all rows | 3.3e-16 |
| Swapped reference: product of the two ratios         |   exact |

Numerical checks. {.table .table .pedo}

## Limits

The stocks are to a fixed depth, not to a fixed mass of soil. Without a
land use named as in `reference`, the columns against the reference are
left out.

## Where next

[`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
makes the runs;
[`pg_classify()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_classify.md)
tells which futures change the name of the soil;
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
plots the changes through time.

## References

Meta-analyses report changes against a reference land use, the
counterpart of \\(v\\):

- Don A, Schumacher J, Freibauer A (2011). Impact of tropical land-use
  change on soil organic carbon stocks: a meta-analysis. *Global Change
  Biology* 17, 1658–1670.
  [doi](https://doi.org/10.1111%2Fj.1365-2486.2010.02336.x)
- Poeplau C, Don A, Vesterdal L, et al. (2011). Temporal dynamics of
  soil organic carbon after land-use change in the temperate zone.
  *Global Change Biology* 17, 2415–2427.
  [doi](https://doi.org/10.1111%2Fj.1365-2486.2011.02408.x)
