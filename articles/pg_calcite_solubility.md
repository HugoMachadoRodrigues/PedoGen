# pg_calcite_solubility(): how much calcite water can carry

**In one line.** The calcium that soil water holds in equilibrium with
calcite, from the CO₂ pressure and the temperature.

\
[`pg_calcite_solubility`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md)`(``pco2``, ``p``, ``forcing``)``   ``# a [profiles, layers] tensor, in molc/m3`\
`# pco2: CO2 of the soil air in atm, from pg_soil_co2()`

## The equation

\\\[ c =
c\_\mathrm{cal}\\,\left(\frac{p\_{\mathrm{CO}\_2}}{0.01}\right)^{1/3}
e^{-0.015\\,(T - 10)} . \\\]

The cube root comes from the chemistry. Calcite dissolves as
\\(\mathrm{CaCO_3 + CO_2 + H_2O \rightleftharpoons Ca^{2+} +
2\\,HCO_3^-}\\), so each calcium comes with two bicarbonates,
\\(\[\mathrm{HCO_3^-}\] = 2\\,\[\mathrm{Ca^{2+}}\]\\). With \\(K_C\\),
\\(K_H\\), \\(K_1\\), \\(K_2\\) the constants of calcite, of CO₂ and of
carbonic acid, and \\(\gamma_1\\), \\(\gamma_2\\) the activity
coefficients,

\\\[ \[\mathrm{Ca^{2+}}\]^3 =
\frac{K_C\\,K_H\\,K_1}{4\\,K_2\\,\gamma_1^2\\,\gamma_2}\\;p\_{\mathrm{CO}\_2}.
\\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(p\_{\mathrm{CO}\_2}\\) | CO₂ pressure of the soil air | atm | from [`pg_soil_co2()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md) |
| \\(c\_\mathrm{cal}\\) | solubility at 1 % CO₂ and 10 °C | mol_(c) m⁻³ | 3 |
| \\(T\\) | mean annual temperature | °C | from `forcing` |

Symbols. {.table .table .pedo}

## What it looks like

The circles are the full equilibrium: the temperature equations of
Plummer and Busenberg (1982) for the four constants, with activities
after Davies.

![The function has the right shape, and a lower level than pure
chemistry.](pg_calcite_solubility_files/figure-html/figure-1.png)

The function has the right shape, and a lower level than pure chemistry.

At 1 % CO₂ and 10 °C the equilibrium gives 4.16 mol_(c) m⁻³ and the
default is 3, 28 % less. Set `c_cal` to 4.2 for water that reaches
equilibrium.

## In numbers

| Temperature (°C) | Free air, 0.042 % CO₂ | 0.2 % CO₂ | 1 % CO₂ | 3 % CO₂ |
|-----------------:|----------------------:|----------:|--------:|--------:|
|                0 |                    61 |       102 |     174 |     251 |
|               10 |                    52 |        88 |     150 |     216 |
|               20 |                    45 |        76 |     129 |     186 |
|               30 |                    39 |        65 |     111 |     160 |

Calcite dissolved by a litre (mg CaCO₃). {.table .table .pedo}

One mol_(c) m⁻³ is 50 mg of CaCO₃ per litre. With 300 mm of percolation
a year, 100 mg per litre is 30 g of CaCO₃ lost from each square metre.

## Try it

From the CO₂ of a profile to the calcite its water can carry:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.2``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`f`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``10``)`\
`microbes`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`` ``*`` ``p``$``I_tot``      ``# kg C/m3/yr`\
`co2`` ``<-`` `[`pg_soil_co2`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md)`(``microbes``, ``p``, ``f``, ``g``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``depth_cm ``=`` ``g``$``mid`` ``*`` ``100``, co2_pct ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``100`` ``*`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``co2``)``, ``3``)``,`\
`           molc_m3 ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_calcite_solubility`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md)`(``co2``, ``p``, ``f``)``)``, ``2``)``)`\
`#>   depth_cm co2_pct molc_m3`\
`#> 1       10   0.358    2.13`\
`#> 2       30   0.613    2.55`\
`#> 3       50   0.680    2.64`\
`#> 4       70   0.697    2.66`\
`#> 5       90   0.701    2.66`

## Checked

| Check                                            |  Result |
|:-------------------------------------------------|--------:|
| Slope of ln c against ln pCO₂, function          |  0.3333 |
| The same, equilibrium without activities         |  0.3333 |
| The same, equilibrium with activities            |  0.3587 |
| Change of ln c per °C, function                  | -0.0150 |
| Change of ln c per °C, equilibrium               | -0.0172 |
| Gradient for pCO₂, autograd against c / (3 pCO₂) |   exact |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_soil_co2()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md)
gives the pressure,
[`pg_calcite_front()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md)
the depth that decalcification has reached. See
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md).

## References

- Davies CW (1938). The extent of dissociation of salts in water.
  Part VIII. An equation for the mean ionic activity coefficient of an
  electrolyte in water, and a revision of the dissociation constants of
  some sulphates. *Journal of the Chemical Society*, 2093–2098.
  [doi](https://doi.org/10.1039%2Fjr9380002093)
- Plummer LN, Busenberg E (1982). The solubilities of calcite, aragonite
  and vaterite in CO₂-H₂O solutions between 0 and 90 °C. *Geochimica et
  Cosmochimica Acta* 46, 1011–1040.
  [doi](https://doi.org/10.1016%2F0016-7037%2882%2990056-4)
