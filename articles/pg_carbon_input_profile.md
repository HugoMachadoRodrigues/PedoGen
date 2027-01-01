# pg_carbon_input_profile(): where carbon enters the soil

**In one line.** The share of the yearly carbon input that each layer
receives, from roots that thin out with depth and, optionally, litter on
top.

\
`# a [profiles, layers] tensor, in 1/m`\
[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``lambda``, ``grid``, f_lit ``=`` ``NULL``)`

## The equation

Roots follow an exponential, integrated exactly over each layer
\\(\[z\_{i-1}, z_i\]\\) and normalised over the column of depth \\(L\\):

\\\[ w_i \\;=\\; \frac{1}{\Delta
z}\\,\frac{e^{-z\_{i-1}/\lambda}-e^{-z_i/\lambda}}{1-e^{-L/\lambda}},
\qquad \sum_i w_i\\,\Delta z = 1 . \\\]

With `f_lit`, that share of the input falls on the surface layer and the
rest follows the roots:

\\\[ w_i' \\;=\\; (1-f\_\mathrm{lit})\\,w_i + \begin{cases}
f\_\mathrm{lit}/\Delta z & i = 1 \\\\ 0 & i \> 1, \end{cases} \qquad I_i
= I\_\mathrm{tot}\\,w_i' . \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(\lambda\\) | depth over which the input falls to 1/e | m | 0.15 |
| \\(f\_\mathrm{lit}\\) | share of the input that is surface litter | 0 to 1 | 0 |
| \\(I\_\mathrm{tot}\\) | carbon input of the column | kg C m⁻² yr⁻¹ | 0.3 |
| \\(w_i\\) | share of the input per metre of soil | m⁻¹ | computed |
| \\(I_i\\) | input of layer \\(i\\), used by [`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md) | kg C m⁻³ yr⁻¹ | computed |

Symbols. {.table .table .pedo}

## What it looks like

![The carbon input by depth, without litter (left) and with it
(right).](pg_carbon_input_profile_files/figure-html/figure-1.png)

The carbon input by depth, without litter (left) and with it (right).

## In numbers

Root studies often report the coefficient \\(\beta\\) of \\(Y =
1-\beta^{d}\\), the share of roots above \\(d\\) centimetres. It is the
same curve, with

\\\[ \lambda = -\frac{1}{\ln \beta}\\ \text{cm}. \\\]

The values of \\(\beta\\) are those of Jackson et al. (1996); the shares
come from the function in a 2 m column.

| Biome | \\(\beta\\) | \\(\lambda\\) (cm) | Above 10 cm (%) | Above 30 cm (%) | Above 100 cm (%) |
|:---|---:|---:|---:|---:|---:|
| Tundra | 0.913 | 11 | 60 | 93 | 100 |
| Boreal forest, temperate grassland | 0.943 | 17 | 44 | 83 | 100 |
| All ecosystems | 0.966 | 29 | 29 | 65 | 97 |
| Desert | 0.975 | 39 | 23 | 54 | 93 |
| Temperate coniferous forest | 0.976 | 41 | 22 | 52 | 92 |

Input by depth under different roots. {.table .table .pedo}

Using a root profile for the carbon input assumes that roots die and
exude in proportion to their mass at every depth.

## Checked

Because each layer holds an integral and not a value at its midpoint,
the thickness of the layers does not change the share above a given
depth.

| Check                                                        |    Result |
|:-------------------------------------------------------------|----------:|
| Shares sum to one, with and without litter                   |   6.7e-16 |
| Share above 20 cm from the closed form, layers of 1 to 20 cm |   3.3e-16 |
| The same from midpoint values, layers of 10 cm               | 1.8 % off |
| \\(1-\beta^{30}\\) against the function, all biomes          |   4.4e-16 |

Numerical checks. {.table .table .pedo}

## Try it

The result is differentiable: here, how the input below 30 cm answers to
\\(\lambda\\).

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`lambda`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``lambda ``=`` ``0.15``)``$``lambda``$``requires_grad_``(``TRUE``)`\
`w`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``lambda``, ``g``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``w``)``, ``2``)`\
`#>  [1] 4.87 2.50 1.28 0.66 0.34 0.17 0.09 0.05 0.02 0.01`\
`below30`` ``<-`` ``w``[``1``, ``4``:``10``]``$``sum``(``)`` ``*`` ``g``$``dz`\
`below30``$``backward``(``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``below_30cm ``=`` ``below30``$``item``(``)``, per_cm_of_lambda ``=`` ``lambda``$``grad``$``item``(``)`` ``/`` ``100``)`\
`#>       below_30cm per_cm_of_lambda `\
`#>       0.13423348       0.01757738`

## Where next

[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
turns the input into stocks and
[`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)
mixes them;
[`vignette("carbon-bioturbation")`](https://hugomachadorodrigues.github.io/PedoGen/articles/carbon-bioturbation.md)
shows both in a whole soil.

## References

- Jackson RB, Canadell J, Ehleringer JR, Mooney HA, Sala OE, Schulze ED
  (1996). A global analysis of root distributions for terrestrial
  biomes. *Oecologia* 108, 389–411.
  [doi](https://doi.org/10.1007%2FBF00333714)
