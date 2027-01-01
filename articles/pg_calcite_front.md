# pg_calcite_front(): how deep the lime is washed out

**In one line.** The depth of the first layer that still holds calcite,
read from a simulated profile.

\
[`pg_calcite_front`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md)`(``sim``, threshold ``=`` ``0.5``, time ``=`` `[`nrow`](https://rdrr.io/r/base/nrow.html)`(``sim``$``times``)``, rho ``=`` ``1400``)`\
`# one depth per profile, in cm; NA where no layer reaches the threshold`

## The equations

The function turns the calcite of each layer, \\(C\_{c,i}\\) in mol_(c)
m⁻³, into a percentage of the fine earth and takes the top of the first
layer that reaches the threshold \\(\theta\\):

\\\[ z_f = \min\left\\{\\, z^{\mathrm{top}}\_i \\;:\\; \frac{100 \times
0.05\\;C\_{c,i}}{\rho} \ge \theta \\,\right\\}. \\\]

The simplest theory for its movement is a mass balance. Water that is
saturated with calcite removes \\(c\_\mathrm{cal}\\,q\\) each year, and
every metre of soil holds \\(C\_{c,0}\\):

\\\[ z_f(t) = \frac{c\_\mathrm{cal}\\,q}{C\_{c,0}}\\;t . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(C\_{c}\\) | calcite; one mol_(c) is 0.05 kg CaCO₃ | mol_(c) m⁻³ | state `Cc` |
| \\(\theta\\) | content that marks the front, `threshold` | % CaCO₃ | 0.5 |
| \\(\rho\\) | density of the fine earth, `rho` | kg m⁻³ | 1400 |
| \\(c\_\mathrm{cal}\\) | solubility of calcite | mol_(c) m⁻³ | 3 |
| \\(q\\) | percolation | m yr⁻¹ | from `forcing` |

Symbols. {.table .table .pedo}

## What it looks like

![The front moves at a nearly steady speed that the CO₂ of the soil
sets.](pg_calcite_front_files/figure-html/figure-1.png)

The front moves at a nearly steady speed that the CO₂ of the soil sets.

The parent material holds 20 % CaCO₃ and the climate is humid: 10 °C,
800 mm of rain and 311 mm of percolation. The depth goes in steps of one
layer, 5 cm here, because the function returns the top of a layer.

## In numbers

| CaCO₃ at the start (%) | Mass balance | Constant solubility | Solubility from CO₂ |
|-----------------------:|-------------:|--------------------:|--------------------:|
|                     10 |          333 |                 335 |                 290 |
|                     20 |          167 |                 170 |                 145 |
|                     40 |           83 |                  90 |                  80 |

Front after 10 kyr (cm). {.table .table .pedo}

Half the lime, twice the depth. Arkley (1963) already calculated the
movement of carbonate in soils from the water that climate sends through
them. In dry climates the model takes the front too deep: it does not
let the topsoil lose water by evaporation (design document, section
4.10.3).

## Try it

\
`grid`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.1``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``grid``, years ``=`` ``4000``, steps ``=`` ``40``, record_every ``=`` ``10``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``10``, perc ``=`` ``0.3``, prec ``=`` ``0.8``)``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``grid``, calcite ``=`` ``2800``)``,    ``# 10 % CaCO3`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"leaching"``, ``"carbonates"``)``)`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``sim``$``times``)``)``, ``function``(``k``)`` `[`pg_calcite_front`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md)`(``sim``, time ``=`` ``k``)``)`\
`#>  [1]   0  10  10  20  20  30  30  30  40  40  40  50  50  50  60  60  60  60  70`\
`#> [20]  70  70  80  80  80  80  90  90  90 100 100 100 100 110 110 110 120 120 120`\
`#> [39] 130 130`\
[`pg_calcite_front`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_front.md)`(``sim``, threshold ``=`` ``50``)``     ``# never reached`\
`#> [1] NA`

## Checked

The front of the 20 % profile must sink at the speed of the mass
balance, \\(c\_\mathrm{cal}\\,q/C\_{c,0}\\), and the function must agree
with a direct reading of the profile.

| Check                                           |                  Result |
|:------------------------------------------------|------------------------:|
| Speed, constant solubility (cm per kyr)         | 16.2, mass balance 16.7 |
| Against a direct reading of three profiles      |                   exact |
| Front with a threshold of 0.1 % and of 5 % (cm) |             145 and 145 |
| The front never moves up                        |      true at every time |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_calcite_solubility()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md)
and
[`pg_soil_co2()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md)
set the speed.
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
shows calcite, sodium and pH together.

## References

- Arkley RJ (1963). Calculation of carbonate and water movement in soil
  from climatic data. *Soil Science* 96, 239–248.
  [doi](https://doi.org/10.1097%2F00010694-196310000-00003)
