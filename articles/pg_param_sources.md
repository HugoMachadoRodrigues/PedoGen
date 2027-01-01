# pg_param_sources(): where each default comes from

**In one line.** For every parameter, the kind of evidence behind its
default, the source, and the soils it suits.

\
[`pg_param_sources`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)`(``)``                       ``# every parameter, one row each`\
[`pg_param_sources`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)`(``"order of magnitude"``)``   ``# only one kind of evidence`

## The statistic

Each parameter \\(j\\) of the \\(P\\) parameters has one kind of
evidence \\(b_j\\). The count and the share of a kind are

\\\[ n_k = \sum\_{j=1}^{P} \mathbf{1}\[b_j = k\], \qquad \hat p_k =
\frac{n_k}{P}, \qquad \sum_k n_k = P . \\\]

Where the literature gives a range \\(\[\ell_j, u_j\]\\) of the same
quantity, the default \\(\theta^0_j\\) is compared with it on a relative
scale. It lies inside when

\\\[ \frac{\ell_j}{\theta^0_j} \\;\le\\; 1 \\;\le\\;
\frac{u_j}{\theta^0_j} . \\\]

| `basis` | Meaning | \\(n_k\\) | \\(\hat p_k\\) (%) |
|:---|:---|---:|---:|
| measured | a relation fitted on measured horizons | 20 | 20 |
| calibrated | chosen by simulating dated soils | 2 | 2 |
| fitted at one site | chosen at a single dated soil | 2 | 2 |
| literature | a published value or range | 13 | 13 |
| order of magnitude | a plausible size, meant to be fitted | 45 | 45 |
| off | 0: the option does not run | 19 | 19 |

The six kinds of evidence. {.table .table .pedo}

## What it looks like

![Left: the kinds of evidence. Right: published ranges, relative to the
default.](pg_param_sources_files/figure-html/figure-1.png)

Left: the kinds of evidence. Right: published ranges, relative to the
default.

## In numbers

| Name | Meaning | Unit | Default | Published | Inside |
|:---|:---|:---|---:|---:|:---|
| `I_tot` | Total carbon input to the column | kg C m⁻² yr⁻¹ | 0.3 | 0.06 to 0.3 | yes |
| `lambda` | e-folding depth of the carbon input profile | m | 0.15 | 0.11 to 0.41 | yes |
| `kf` | Decay rate of the fast SOC pool | yr⁻¹ | 0.5 | 0.3 to 10 | yes |
| `ks` | Decay rate of the slow SOC pool | yr⁻¹ | 0.004 | 0.006 to 0.02 | no |
| `h` | Fraction of decayed fast carbon transferred to the slow pool | none | 0.15 | 0.125 to 0.34 | yes |
| `D0` | Bioturbation diffusivity at the surface | m² yr⁻¹ | 1e-04 | 4e-05 to 2.1e-04 | yes |
| `Ea` | Apparent activation energy of weathering | kJ mol⁻¹ | 60 | 38 to 80 | yes |
| `yb` | Base cations released per kg of weathered primary minerals | mol_(c) kg⁻¹ | 2 | 3.1 to 11 | no |
| `a_om` | Exchange capacity of organic carbon | cmol_(c) kg⁻¹ | 300 | 172 to 860 | yes |
| `zr` | e-folding depth of root uptake | m | 0.3 | 0.11 to 0.41 | yes |

Defaults against published ranges. {.table .table .pedo}

Two defaults lie outside. `ks` is below the rates of the slow pools of
other models, and `yb` is below the bases of a whole granite, part of
which stays in feldspars and micas that hardly weather.

## Checked

| Check                                              |     Result |
|:---------------------------------------------------|-----------:|
| Parameters of the model without a source row       |          0 |
| Sum of the counts against the number of parameters | 101 of 101 |
| Defaults at 0 that are not marked `off`            |          0 |
| Inside or outside: the ranges against the text     |  all agree |
| Parameters searched in the literature              |         42 |
| with a comparable range: inside, outside           |   19 and 2 |
| with nothing comparable                            |         21 |

Checks and counts. {.table .table .pedo}

45 % of the defaults are orders of magnitude. For a real site, treat
them as starting values and fit them.

## An example

\
`s`` ``<-`` `[`pg_param_sources`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)`(`[`c`](https://rdrr.io/r/base/c.html)`(``"calibrated"``, ``"fitted at one site"``)``)`\
`s``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"name"``, ``"default"``, ``"unit"``, ``"basis"``, ``"valid_for"``)``]`\
`#>   name default     unit              basis`\
`#> 1   cb    0.10 molc m-3         calibrated`\
`#> 2  fmo    0.35        -         calibrated`\
`#> 3 s_na  100.00        - fitted at one site`\
`#> 4 c_na    1.00 molc m-3 fitted at one site`\
`#>                                                                           valid_for`\
`#> 1        Western US chronosequences of USGS Bulletin 1590 (M6 scenarios use 0.0562)`\
`#> 2 Granitic and sedimentary parent materials of USGS Bulletin 1590 (Merced, Ventura)`\
`#> 3                                        Merced chronosequence (USGS Bulletin 1590)`\
`#> 4                                       Ventura chronosequence (USGS Bulletin 1590)`

## Where next

[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
has the meaning and the scale of each parameter;
[`pg_sensitivity()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_sensitivity.md)
shows which ones matter for your question;
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
estimates them from profiles; see
[`vignette("parameters-identifiability")`](https://hugomachadorodrigues.github.io/PedoGen/articles/parameters-identifiability.md)
and
[`vignette("inversion")`](https://hugomachadorodrigues.github.io/PedoGen/articles/inversion.md).

## References

The works behind the ranges in the figure that are journal articles; the
column `source` has them all.

- Andrén O, Kätterer T (1997). ICBM: the introductory carbon balance
  model for exploration of soil carbon balances. *Ecological
  Applications* 7, 1226–1236.
  [doi](https://doi.org/10.1890%2F1051-0761%281997%29007%5B1226%3AITICBM%5D2.0.CO%3B2)
- Astete CE, Constant WD, Thibodeaux LJ, Seals RK, Selim HM (2015).
  Bioturbation-driven particle transport in surface soil. *Soil Science*
  180, 2–9. [doi](https://doi.org/10.1097%2FSS.0000000000000109)
- Hanson PJ, Edwards NT, Garten CT, Andrews JA (2000). Separating root
  and soil microbial contributions to soil respiration.
  *Biogeochemistry* 48, 115–146.
  [doi](https://doi.org/10.1023%2FA%3A1006244819642)
- Jackson RB, Canadell J, Ehleringer JR, Mooney HA, Sala OE, Schulze ED
  (1996). A global analysis of root distributions for terrestrial
  biomes. *Oecologia* 108, 389–411.
  [doi](https://doi.org/10.1007%2FBF00333714)
- Opolot E, Yu YY, Finke PA (2015). Modeling soil genesis at pedon and
  landscape scales: achievements and problems. *Quaternary
  International* 376, 34–46.
  [doi](https://doi.org/10.1016%2Fj.quaint.2014.02.017)
- Parton WJ, Schimel DS, Cole CV, Ojima DS (1987). Analysis of factors
  controlling soil organic matter levels in Great Plains grasslands.
  *Soil Science Society of America Journal* 51, 1173–1179.
  [doi](https://doi.org/10.2136%2Fsssaj1987.03615995005100050015x)
- White AF, Blum AE (1995). Effects of climate on chemical weathering in
  watersheds. *Geochimica et Cosmochimica Acta* 59, 1729–1747.
  [doi](https://doi.org/10.1016%2F0016-7037%2895%2900078-E)
- White AF, Blum AE, Bullen TD, et al. (1999). The effect of temperature
  on experimental and natural chemical weathering rates of granitoid
  rocks. *Geochimica et Cosmochimica Acta* 63, 3277–3291.
  [doi](https://doi.org/10.1016%2FS0016-7037%2899%2900250-1)
