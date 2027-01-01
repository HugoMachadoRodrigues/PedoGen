# pg_cec(): the charge that holds the bases

**In one line.** The cation exchange capacity of each layer, as a
weighted sum of its clay and its organic carbon.

\
[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``sim``)``             ``# final state of a simulation`\
[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``state``, ``params``)``   ``# any state; a [profiles, layers] tensor, molc/m3`

## The equation

\\\[ \mathrm{CEC} = \frac{1}{100}\Big\[\\,a\_\mathrm{clay}\\,(C_l -
K_c - G_b) + a\_\mathrm{kaol}\\,K_c + a\_\mathrm{gib}\\,G_b +
a\_\mathrm{om}\\,C\\,\Big\] \\\]

The factor 1/100 turns cmol_(c) into mol_(c). Divided by the density
\\(\rho\\) of the fine earth it gives the unit of the laboratory,
\\(\mathrm{CEC}\_m = 100\\,\mathrm{CEC}/\rho\\) in cmol_(c) kg⁻¹, which
no longer depends on \\(\rho\\) when clay and carbon are given in %.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(a\_\mathrm{clay}\\) | capacity of the 2:1 clay | cmol_(c) kg⁻¹ | 40 |
| \\(a\_\mathrm{kaol}\\) | capacity of kaolinite | cmol_(c) kg⁻¹ | 8 |
| \\(a\_\mathrm{gib}\\) | capacity of gibbsite | cmol_(c) kg⁻¹ | 1 |
| \\(a\_\mathrm{om}\\) | capacity of organic carbon | cmol_(c) kg⁻¹ | 300 |
| \\(C_l\\) | all the clay | kg m⁻³ | state `Cl` |
| \\(K_c\\), \\(G_b\\) | kaolinite and gibbsite, parts of the clay | kg m⁻³ | states `Kc`, `Gb`, or 0 |
| \\(C\\) | organic carbon, all pools | kg m⁻³ | states `Cf` + `Cs` + … |

Symbols. {.table .table .pedo}

## What it looks like

The points are the 183 horizons of the USGS chronosequences with
measured clay, carbon and sum of exchangeable cations.

![One set of capacities does not fit every parent
material.](pg_cec_files/figure-html/figure-1.png)

One set of capacities does not fit every parent material.

## In numbers

The comparison by site, with the capacities a least-squares fit without
intercept would give, \\(\min\_{a}\sum_h(\mathrm{CEC}\_h -
a\_\mathrm{clay}\\,\mathrm{clay}\_h -
a\_\mathrm{om}\\,\mathrm{OC}\_h)^2\\):

| Site | n | RMSE | Bias | r | Fitted \\(a\_\mathrm{clay}\\) | Fitted \\(a\_\mathrm{om}\\) |
|:---|---:|---:|---:|---:|---:|---:|
| Colorado | 25 | 2.68 | -0.62 | 0.98 | 62 | 268 |
| Cowlitz River | 26 | 12.21 | -10.73 | 0.58 | 52 | 585 |
| Merced | 79 | 4.34 | -0.30 | 0.73 | 30 | 609 |
| Ventura | 53 | 11.06 | -9.86 | 0.93 | 81 | 316 |
| All | 183 | 8.11 | -4.59 | 0.78 | 55 | 358 |

Default against measured CEC. {.table .table .pedo}

RMSE, bias (model minus measured) and capacities are in cmol_(c) kg⁻¹.
The bias is close to zero at Merced and in Colorado. At Cowlitz River
and Ventura the defaults are too low, so set `a_clay` and `a_om` when
exchange data exist.

## Try it

Kaolinite holds much less than 2:1 clay. The same soil, with none, half
and all of its clay turned into kaolinite:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.1``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``400``)``          ``# kg/m3, about 29 % at 1400 kg/m3`\
`s``$``Cs`` ``<-`` ``s``$``Cl`` ``*`` ``0.03``                           ``# organic carbon, kg/m3`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.5``, ``1``)``, ``function``(``share``)`` ``{`\
`  ``s``$``Kc`` ``<-`` ``s``$``Cl`` ``*`` ``share`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_cec`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_cec.md)`(``s``, `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)``[``1``, ``1``]``)``    ``# molc/m3`\
`}``)`\
`#> [1] 196 132  68`

## Checked

The capacity is linear in its parameters, so its gradient is known:
\\(\partial\\,\mathrm{CEC}/\partial a\_\mathrm{clay} = C_l/100\\) and
\\(\partial\\,\mathrm{CEC}/\partial a\_\mathrm{om} = C/100\\).

| Check                                             |  Result |
|:--------------------------------------------------|--------:|
| Largest relative difference from the equation     | 2.2e-16 |
| Half the clay as kaolinite, against the equation  |   exact |
| Gradient for the clay, autograd against Cl / 100  |   exact |
| Gradient for the carbon, autograd against C / 100 |   exact |

Numerical checks. {.table .table .pedo}

## Where next

[`pg_base_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_base_saturation.md)
fills this capacity with bases and
[`pg_ph()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_ph.md)
reads the pH from it.
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
follows both through time.

## References

- Helling CS, Chesters G, Corey RB (1964). Contribution of organic
  matter and clay to soil cation-exchange capacity as affected by the pH
  of the saturating solution. *Soil Science Society of America Journal*
  28, 517–520.
  [doi](https://doi.org/10.2136%2Fsssaj1964.03615995002800040020x)
- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
