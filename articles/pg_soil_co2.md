# pg_soil_co2(): the carbon dioxide of the soil air

**In one line.** The CO₂ pressure in the middle of each layer, where the
CO₂ made by roots and microbes diffuses out through the surface.

\
[`pg_soil_co2`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md)`(``respired``, ``p``, ``forcing``, ``grid``)``   ``# a [profiles, layers] tensor, in atm`\
`# respired: respiration of the microbes, [profiles, layers], in kg C/m3/yr`

## The equations

At steady state, diffusion carries away what each depth produces. The
surface is open to the air and the base is closed:

\\\[ -D\\,\frac{d^2 C}{dz^2} = \Pi(z), \qquad C(0) = C\_\mathrm{atm},
\qquad \left.\frac{dC}{dz}\right\|\_{H} = 0, \qquad \Pi(z) =
\frac{R_h(z) + f\_\mathrm{root}\\,I(z)}{0.012011}. \\\]

Integrating twice gives the pressure, with \\(n\_\mathrm{air} =
P_0/(RT)\\) the moles of air in a cubic metre:

\\\[ p(z) = p\_\mathrm{atm} + \frac{1}{n\_\mathrm{air}
D}\int_0^z\\!\\!\int\_{z'}^{H} \Pi(z'')\\,dz''\\,dz' . \\\]

The function computes both integrals exactly for a production that is
constant within each layer. At the base they reduce to the total
production \\(\Pi_T\\) times its mean depth \\(\bar z\\):

\\\[ p(H) - p\_\mathrm{atm} = \frac{\Pi_T\\,\bar
z}{n\_\mathrm{air}\\,D}. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(R_h\\) | respiration of the microbes | kg C m⁻³ yr⁻¹ | argument `respired` |
| \\(I\\) | carbon input at depth \\(z\\) | kg C m⁻³ yr⁻¹ | from `I_tot`, `lambda` |
| \\(f\_\mathrm{root}\\) | respiration of the roots, relative to \\(I\\) | none | 1 |
| \\(D\\) | diffusivity of CO₂ in the soil, `d_co2` | m² yr⁻¹ | 30 |
| \\(p\_\mathrm{atm}\\) | CO₂ of the atmosphere | atm | 0.00042 |
| \\(P_0\\) | air pressure | Pa | 101325 |

Symbols. {.table .table .pedo}

## What it looks like

For a production \\(\Pi_0 e^{-z/\lambda}\\) the solution is known, and
the circles show it:

\\\[ C(z) - C\_\mathrm{atm} =
\frac{\Pi_0\lambda}{D}\left\[\lambda\left(1 - e^{-z/\lambda}\right) -
z\\,e^{-H/\lambda}\right\]. \\\]

![Slow diffusion and deep production both raise the CO₂ of the
subsoil.](pg_soil_co2_files/figure-html/figure-1.png)

Slow diffusion and deep production both raise the CO₂ of the subsoil.

The model of diffusion with production is the one Cerling (1984) used
for soil CO₂.

## In numbers

| Depth (cm) | \\(D\\) = 10 m² yr⁻¹ | \\(D\\) = 30 m² yr⁻¹ | \\(D\\) = 90 m² yr⁻¹ |
|-----------:|---------------------:|---------------------:|---------------------:|
|          5 |                 0.54 |                 0.21 |                 0.10 |
|         10 |                 0.89 |                 0.32 |                 0.14 |
|         25 |                 1.45 |                 0.51 |                 0.20 |
|         50 |                 1.72 |                 0.60 |                 0.23 |
|        100 |                 1.78 |                 0.62 |                 0.24 |

CO₂ in the soil air (%), at 10 °C. {.table .table .pedo}

The carbon input is the default, 0.3 kg C m⁻² yr⁻¹, and the microbes
respire all of it. The diffusivity is constant with depth and does not
follow the water content, so seasonal peaks are not represented.

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.2``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`microbes`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`` ``*`` ``p``$``I_tot``   ``# kg C/m3/yr`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``depth_cm ``=`` ``g``$``mid`` ``*`` ``100``,`\
`           co2_atm ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_soil_co2`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_soil_co2.md)`(``microbes``, ``p``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``10``)``, ``g``)``)``)`\
`#>   depth_cm     co2_atm`\
`#> 1       10 0.003575707`\
`#> 2       30 0.006133277`\
`#> 3       50 0.006800184`\
`#> 4       70 0.006968718`\
`#> 5       90 0.007005882`

## Checked

| Check                                                      |  Result |
|:-----------------------------------------------------------|--------:|
| Largest error, layers of 1.25 cm (atm)                     | 3.4e-06 |
| Order of convergence in the layer thickness                |    2.00 |
| Rise at the base against total production times mean depth | 6.7e-16 |
| No respiration gives the atmosphere (atm)                  | 0.00042 |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_calcite_solubility()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_calcite_solubility.md)
turns this pressure into the calcite that the water can carry.
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
shows both at work in a calcareous soil.

## References

- Cerling TE (1984). The stable isotopic composition of modern soil
  carbonate and its relationship to climate. *Earth and Planetary
  Science Letters* 71, 229–240.
  [doi](https://doi.org/10.1016%2F0012-821X%2884%2990089-X)
