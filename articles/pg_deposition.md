# pg_deposition(): bases and sodium brought by the rain

**In one line.** The base cations and the sodium that rain and dust
bring to the soil each year, from the precipitation and the distance to
the ocean.

\
[`pg_deposition`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)`(``prec``, ``coast_km``, dust ``=`` ``0``, dry ``=`` ``0``, dry_na ``=`` ``dry``)`\
`# a data frame with bdep (Ca + Mg + K) and ndep (Na), in molc/m2/yr`

## The equations

The concentration of the sea salts in the rain falls exponentially
inland. Calcium and potassium are a regional background:

\\\[ c\_\mathrm{Na}(x) = 1.74 + 36.7\\,e^{-x/71}, \qquad
c\_\mathrm{Mg}(x) = 0.63 + 7.6\\,e^{-x/71}, \qquad c\_\mathrm{Ca} =
1.81, \qquad c\_\mathrm{K} = 0.51 . \\\]

The deposition is that concentration times the water, plus what falls
dry:

\\\[ b\_\mathrm{dep} = 10^{-6}P\\,(c\_\mathrm{Ca} + c\_\mathrm{K} +
c\_\mathrm{Mg})\\,(1 + \delta) + D, \qquad n\_\mathrm{dep} =
10^{-6}P\\,c\_\mathrm{Na}\\,(1 + \delta\_\mathrm{Na}). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(P\\) | annual precipitation, `prec` | mm yr⁻¹ | to give |
| \\(x\\) | distance to the open coast, `coast_km` | km | to give |
| \\(c\\) | concentration in the rain | µeq L⁻¹ | fixed in the function |
| \\(D\\) | bases in dust, `dust` | mol_(c) m⁻² yr⁻¹ | 0 |
| \\(\delta\\) | dry deposition of the bases, share of the wet one, `dry` | none | 0 |
| \\(\delta\_\mathrm{Na}\\) | the same for sodium, `dry_na` | none | equal to `dry` |

Symbols. {.table .table .pedo}

The coefficients come from the volume-weighted means of 17 rain stations
in Oregon, Washington and California, 36 to 520 km from the Pacific.
They describe that region. Elsewhere, use local rain chemistry.

## What it looks like

![Sea salt matters within some 200 km of the coast; rain scales
everything.](pg_deposition_files/figure-html/figure-1.png)

Sea salt matters within some 200 km of the coast; rain scales
everything.

## In numbers

The four chronosequences used in the package, with the rain and the
distances of its scenarios:

| Site | Rain (mm) | Coast (km) | Bases (mmol_(c) m⁻²) | Na (mmol_(c) m⁻²) | Na (kg ha⁻¹) |
|:---|---:|---:|---:|---:|---:|
| Cowlitz River | 1375 | 104 | 6.5 | 14.1 | 3.2 |
| Honcut | 570 | 190 | 2.0 | 2.4 | 0.6 |
| Merced | 300 | 136 | 1.2 | 2.1 | 0.5 |
| Ventura | 360 | 8 | 3.5 | 12.4 | 2.9 |

Yearly wet deposition at four sites. {.table .table .pedo}

Ventura, 8 km from the ocean, is outside the range of the stations.
Close to the coast sea spray also falls dry, and this function leaves it
out unless `dry_na` is given.

## Try it

The result goes into the parameters of a simulation:

\
`rain`` ``<-`` `[`pg_deposition`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)`(``prec ``=`` ``1375``, coast_km ``=`` ``104``)`\
`rain`\
`#>          bdep       ndep`\
`#> 1 0.006471525 0.01405574`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``bdep ``=`` ``rain``$``bdep``, ndep ``=`` ``rain``$``ndep``)`\
`# with dust, and with dry deposition of half the wet one`\
[`pg_deposition`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_deposition.md)`(``1375``, ``104``, dust ``=`` ``0.01``, dry ``=`` ``0.5``)`\
`#>         bdep       ndep`\
`#> 1 0.01970729 0.02108361`

## Checked

The marine part falls by half every \\(71 \ln 2\\) = 49 km. A straight
line through \\(\ln(c - c\_\infty)\\) must give the length back:

| Check                                  |           Result |
|:---------------------------------------|-----------------:|
| Cowlitz River against the equation     |            exact |
| Length read back from the curve (km)   | 71.000, given 71 |
| Far inland, sodium in the rain (µeq/L) | 1.74, given 1.74 |
| Twice the rain, twice the deposition   |            exact |

Numerical checks. {.table .table .pedo}

## Where next

The bases of the rain set the lowest base saturation a soil can reach,
\\(b\_\mathrm{dep}/(q\\,c_b)\\): see
[`pg_base_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)
and
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md).

## References

The rain chemistry comes from the National Trends Network (Lamb and
Bowersox 2000).

- Lamb D, Bowersox V (2000). The national atmospheric deposition
  program: an overview. *Atmospheric Environment* 34, 1661–1663.
  [doi](https://doi.org/10.1016%2FS1352-2310%2899%2900425-2)
