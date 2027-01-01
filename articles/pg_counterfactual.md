# pg_counterfactual(): one soil, several futures

**In one line.** Grows a soil under its native vegetation, then
continues that same soil under several land uses, so that their
difference is the effect of the land use alone.

\
`cf`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(``params``, ``grid``, ``age``, ``land_use``, horizon ``=`` ``100``)`\
`cf``$``native``   ``# the soil up to conversion`\
`cf``$``sim``      ``# the futures, profiles x land uses in one batch`\
`cf``$``design``   ``# which profile and which land use each one is`

## The equations

Write \\(\Phi\_\theta^{t}\\) for the model run over \\(t\\) years with
the parameters \\(\theta\\), and \\(x_p\\) for the parent material. The
soil at conversion, of age \\(A\\), is made in two parts, long steps
first and then a spin-up of \\(\tau\\) years with the short step of the
futures:

\\\[ x_A = \Phi\_{\theta}^{\tau,\\,\Delta t}\\!\left(\Phi\_{\theta}^{A -
\tau,\\ \text{long steps}}(x_p)\right), \qquad \tau = \min(\tau_0,\\,
A/2). \\\]

Every land use \\(u\\) starts from this state with its own parameters
\\(\theta_u\\), set by
[`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md).
For any property \\(Y\\) of the soil, a stock or a pH, the effect after
\\(t\\) years is

\\\[ x_u(t) = \Phi\_{\theta_u}^{t}(x_A), \qquad \delta_u(t) =
Y\big(x_u(t)\big) - Y\big(x\_\mathrm{native}(t)\big), \qquad \delta_u(0)
= 0 . \\\]

The two runs share the whole past and everything the land use does not
change. This is not the change since conversion: the native soil also
moves in those years.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(A\\) | age at conversion, `age` | yr | given |
| \\(\tau_0\\) | spin-up with the short step, `spinup` | yr | 500 |
| \\(t\\) | years after conversion, `horizon` | yr | 100 |
| \\(\Delta t\\) | step after conversion, `dt` | yr | 1 |
| `steps` | long steps before the spin-up | count | 200 |
| \\(\theta_u\\) | parameters under the land use \\(u\\) | as \\(\theta\\) | [`pg_land_use()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md) |

Symbols. {.table .table .pedo}

## What it looks like

![A soil of 10 000 years converted to three uses. Right: cropland minus
native.](pg_counterfactual_files/figure-html/figure-1.png)

A soil of 10 000 years converted to three uses. Right: cropland minus
native.

## In numbers

| Years | Native (kg m⁻²) | Pasture (kg m⁻²) | Cropland (kg m⁻²) | Pasture effect (%) | Cropland effect (%) | Cropland, 0-5 cm (kg m⁻³) | Cropland, 20-25 cm (kg m⁻³) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 13.23 | 13.07 | 11.98 | -1.2 | -9.4 | -18.7 | 11.8 |
| 10 | 13.23 | 13.01 | 10.83 | -1.7 | -18.1 | -23.3 | 7.2 |
| 20 | 13.23 | 12.91 | 9.72 | -2.4 | -26.5 | -27.7 | 2.8 |
| 50 | 13.23 | 12.64 | 8.90 | -4.5 | -32.7 | -30.8 | -0.2 |
| 100 | 13.23 | 12.25 | 8.34 | -7.4 | -36.9 | -32.7 | -2.1 |

Carbon at 0-30 cm, and the effects. {.table .table .pedo}

Paired sites in the temperate zone reach a new equilibrium 17 to 23
years after conversion to cropland, with 32 to 36 % less carbon (Poeplau
et al. 2011). This soil has lost 27 % after 20 years and 37 % after 100.
The pace is not a test, because the release rate of the aggregate carbon
was chosen on those sites. The size is.

## An example, with its gradient

The whole chain is differentiable, the native past included. How much
does the cropland loss depend on the slow decay rate \\(k_s\\)?

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`uses`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``native ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"native"``)``,`\
`             crop ``=`` `[`pg_land_use`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use.md)`(``"cropland"``, export ``=`` ``0``, fertiliser ``=`` ``0``, nitrate ``=`` ``0``)``)`\
`effect`` ``<-`` ``function``(``raw``)`` ``{`\
`  ``cf`` ``<-`` `[`pg_counterfactual`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, ``g``, age ``=`` ``1000``, land_use ``=`` ``uses``, horizon ``=`` ``50``,`\
`                          processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"bioturbation"``)``, steps ``=`` ``20``, dt ``=`` ``1``,`\
`                          spinup ``=`` ``50``)`\
`  ``stock`` ``<-`` `[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``cf``$``sim``)`\
`  ``(``stock``[``2``]`` ``/`` ``stock``[``1``]`` ``-`` ``1``)`` ``*`` ``100``       ``# % of the native stock`\
`}`\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``I_tot ``=`` ``0.4``)``)`\
`raw``$``ks`` ``<-`` ``raw``$``ks``$``requires_grad_``(``TRUE``)`\
`y`` ``<-`` ``effect``(``raw``)`\
`y``$``backward``(``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``effect ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``y``)``, d_effect_d_ln_ks ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``raw``$``ks``$``grad``)``)`\
`#>           effect d_effect_d_ln_ks `\
`#>       -29.030619        -4.859272`

## Checked

| Check | Result |
|:---|---:|
| Two native futures of one soil differ by | exact |
| Native future against a run never interrupted | exact |
| Cropland run alone against run in the batch | exact |
| Input less respiration against the change of stock (kg m⁻²) | 1.6e-13 |
| Gradient against finite differences | 5.7e-10 |
| Drift of base saturation, no spin-up and 500 yr (points) | -0.001, -0.001 |

Numerical checks. {.table .table .pedo}

The native future is the control. In this soil it hardly drifts with or
without the spin-up, which is kept because it costs little.

## Limits

One change at one time: no rotation, fallow or return to forest. The
effect is that of the model and its settings, not a causal estimate from
paired sites.

## Where next

[`summary.pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/summary.pg_counterfactual.md)
gives the changes against conversion and against native;
[`pg_land_use_draws()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_draws.md)
adds the uncertainty of the settings;
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md)
follows carbon, bases and pH.

## References

- Poeplau C, Don A, Vesterdal L, et al. (2011). Temporal dynamics of
  soil organic carbon after land-use change in the temperate zone.
  *Global Change Biology* 17, 2415–2427.
  [doi](https://doi.org/10.1111%2Fj.1365-2486.2011.02408.x)
