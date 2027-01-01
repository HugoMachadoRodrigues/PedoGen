# Organic carbon and bioturbation

How organic carbon enters a soil, decays, and is mixed by its fauna.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`

Functions covered:
[`pg_carbon_input_profile()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md),
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md),
[`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md),
[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md),
[`pg_apply_transport()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md),
[`pg_stock()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md),
[`pg_doc_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md),
[`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md),
[`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md).
Each has [its own
article](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_carbon_step.html).

## Carbon input

Roots and litter put carbon into the soil at a rate that falls with
depth, as roots do (Jackson et al. 1996); here exponentially. Layer
\\(i\\), spanning \\(\[z\_{i-1}, z_i\]\\), receives

\\\[ I_i = \frac{I\_\mathrm{tot}}{\Delta z}\\,
\frac{e^{-z\_{i-1}/\lambda} - e^{-z_i/\lambda}}{\sum_j
\left(e^{-z\_{j-1}/\lambda} - e^{-z_j/\lambda}\right)} \qquad
\[\mathrm{kg\\,C\\,m^{-3}\\,yr^{-1}}\], \\\]

the exponential profile integrated exactly over the layer and normalised
over the column, so that the column receives exactly
\\(I\_\mathrm{tot}\\) (kg C m⁻² yr⁻¹) whatever its depth and resolution.
[`pg_carbon_input_profile()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)
returns the shares \\(I_i / I\_\mathrm{tot}\\):

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.02``)`\
`lambda`` ``<-`` ``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``0.15``, ``0.35``)``, dtype ``=`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)``)`\
`W`` ``<-`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(`[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``lambda``, ``g``)``)`\
[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``W``)`` ``*`` ``g``$``dz``   ``# each profile integrates to one`\
`#> [1] 1 1 1`

![Figure 1. The deeper the roots, the deeper the carbon
enters.](carbon-bioturbation_files/figure-html/input-plot-1.png)

Figure 1. The deeper the roots, the deeper the carbon enters.

## Two pools, integrated exactly

Organic carbon is a fast pool \\(C_f\\) (litter, young organic matter)
and a slow pool \\(C_s\\) (humus), as in the ICBM model (Andrén and
Kätterer 1997). A share \\(h\\) of the fast carbon that decays becomes
slow carbon; the rest is respired:

\\\[ \frac{dC_f}{dt} = I(z) - k_f C_f, \qquad \frac{dC_s}{dt} = h\\,k_f
C_f - k_s C_s . \\\]

Over a step of length \\(\Delta t\\) both pools are integrated exactly
for a constant input, so the step may be much longer than the turnover
time of the fast pool:

\\\[ C_f^{n+1} = C_f^n e^{-k_f \Delta t} + \frac{I}{k_f}\left(1 -
e^{-k_f \Delta t}\right), \qquad S = \frac{h}{\Delta t}\left(C_f^n +
I\Delta t - C_f^{n+1}\right), \\\]

\\\[ C_s^{n+1} = C_s^n e^{-k_s \Delta t} + \frac{S}{k_s}\left(1 -
e^{-k_s \Delta t}\right). \\\]

\\(S\\) is the mean humification flux of the step, which keeps the
carbon budget exact: input = change in stock + respiration.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(I\_\mathrm{tot}\\) | carbon input to the column | kg C m⁻² yr⁻¹ | 0.3 |
| \\(\lambda\\) | depth over which the input falls to 1/e | m | 0.15 |
| \\(k_f\\) | decay rate of the fast pool | yr⁻¹ | 0.5 |
| \\(k_s\\) | decay rate of the slow pool | yr⁻¹ | 0.004 |
| \\(h\\) | share of the decayed fast carbon that becomes slow | – | 0.15 |
| \\(D_0\\) | bioturbation diffusivity at the surface | m² yr⁻¹ | 1e-04 |
| \\(z_b\\) | depth over which the mixing falls to 1/e | m | 0.15 |

Symbols. {.table .table .pedo}

[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
applies one step to a batch:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kf ``=`` ``0.5``, ks ``=`` ``0.004``)`\
`input`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)`\
`out`` ``<-`` `[`pg_carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)`(``s``$``Cf``, ``s``$``Cs``, ``p``, ``input``, dt ``=`` ``100``)`

| Input | In the soil | Respired | Not accounted for |
|------:|------------:|---------:|------------------:|
|    30 |       4.235 |   25.765 |            -7e-15 |

Carbon budget of the step (kg C m⁻²). {.table .table .pedo}

### Steady state and approach to it

Without anything else, every layer tends to \\(C_f^\* = I/k_f\\) and
\\(C_s^\* = h I / k_s\\), and the column to the stock

\\\[ C^\*\_\mathrm{tot} = I\_\mathrm{tot}\left(\frac{1}{k_f} +
\frac{h}{k_s}\right). \\\]

Mixing does not change this total: it moves carbon without creating or
destroying it, and decay is the same at every depth. Starting from no
carbon, the column total follows

\\\[ C_f(t) = \frac{I\_\mathrm{tot}}{k_f}\left(1 - e^{-k_f t}\right),
\qquad C_s(t) = h I\_\mathrm{tot}\left\[\frac{1 - e^{-k_s t}}{k_s} -
\frac{e^{-k_f t} - e^{-k_s t}}{k_s - k_f}\right\]. \\\]

The simulation reproduces it, even with steps of 50 years, 25 times the
turnover time of the fast pool:

\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``3000``, dt ``=`` ``50``, record_every ``=`` ``100``)`\
`t`` ``<-`` ``sim``$``times``[``, ``1``]`\
`stock`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_along`](https://rdrr.io/r/base/seq.html)`(``t``)``, ``function``(``k``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``sim``$``history``[[``k``]``]``, ``g``)``)``)`

![Figure 2. The fast pool fills in years, the slow pool in
centuries.](carbon-bioturbation_files/figure-html/approach-plot-1.png)

Figure 2. The fast pool fills in years, the slow pool in centuries.

The largest difference between the points and the solution is 1.4e-03 in
relative terms. The defaults (`kf` 0.5 yr⁻¹, `ks` 0.004 yr⁻¹, `h` 0.15,
`I_tot` 0.3 kg C m⁻² yr⁻¹) give a stock of 11.85 kg C m⁻², 95 % of it in
the slow pool.

### Carbon occluded in aggregates

Part of the slow pool is particulate carbon occluded in aggregates. The
model follows it as \\(C_p\\), which receives the share
\\(f\_\mathrm{ag}\\) (0.35) of the humified transfer and decays at
\\(k_s\\) like the rest of the slow pool, so it changes nothing unless
the soil is ploughed:

\\\[ \frac{dC_p}{dt} = f\_\mathrm{ag}\\,h\\,k_f C_f - k_s C_p
\quad\Rightarrow\quad C_p = f\_\mathrm{ag}\\,C_s . \\\]

The plough breaks the aggregates and releases it to the fast pool
([`pg_aggregate_release()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md));
see
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md).

## Bioturbation

Earthworms, ants, termites and roots mix the soil. The model treats
mixing as diffusion (Elzein and Balesdent 1995) of every state variable,
strongest near the surface:

\\\[ \frac{\partial C}{\partial t} = \frac{\partial}{\partial
z}\left(D(z)\\,\frac{\partial C}{\partial z}\right), \qquad D(z) =
D_0\\, e^{-z/z_b}, \\\]

with no flux through the surface or the base of the column. On the grid,
the flux between layers \\(i\\) and \\(i+1\\) is
\\(D\_{i+1/2}(C\_{i+1} - C_i)/\Delta z\\); with \\(\kappa\_{i+1/2} =
D\_{i+1/2}\Delta t/\Delta z^2\\), one backward-Euler step solves

\\\[ -\kappa\_{i-1/2}\\, C\_{i-1}^{n+1} + \left(1 + \kappa\_{i-1/2} +
\kappa\_{i+1/2}\right) C_i^{n+1} - \kappa\_{i+1/2}\\, C\_{i+1}^{n+1} =
C_i^n . \\\]

The matrix \\(A\\) of this system does not change in time, so
[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)
inverts it once per simulation and
[`pg_apply_transport()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)
applies \\(A^{-1}\\) to the whole batch with a matrix product. The
columns of \\(A\\) sum to one, so mass is conserved exactly. The step is
stable for any \\(\Delta t\\); an explicit step would need \\(\Delta t
\le \Delta z^2/2D\\), 2 years at 2 cm resolution with the default
\\(D_0\\).

A tracer put into one layer spreads, and its total stays the same:

\
`f64`` ``<-`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)`\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.01``)`\
`mix`` ``<-`` `[`pg_diffusion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)`(``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(``1e-3``, dtype ``=`` ``f64``)``,`\
`                             ``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(``0.3``, dtype ``=`` ``f64``)``, ``g``, dt ``=`` ``10``)`\
`x`` ``<-`` ``torch``::`[`torch_zeros`](https://torch.mlverse.org/docs/reference/torch_zeros.html)`(``1``, ``g``$``n``, dtype ``=`` ``f64``)`\
`x``[``1``, ``41``:``45``]`` ``<-`` ``1``                               ``# at 40-45 cm`\
`tracer`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(``x``)`\
`for`` ``(``i`` ``in`` ``1``:``100``)`` ``tracer``[[``i`` ``+`` ``1``]``]`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``mix``, ``tracer``[[``i``]``]``)`

![Figure 3. A tracer placed at 40 to 45 cm spreads further up than
down.](carbon-bioturbation_files/figure-html/tracer-plot-1.png)

Figure 3. A tracer placed at 40 to 45 cm spreads further up than down.

| Years | Total | Mean depth (cm) |
|------:|------:|----------------:|
|     0 |     5 |            42.5 |
|    10 |     5 |            41.7 |
|   100 |     5 |            37.7 |
|   300 |     5 |            39.1 |
|  1000 |     5 |            45.7 |

The tracer moves, its total does not. {.table .table .pedo}

The tracer first rises, towards the faster mixing. Then it fills the
column, and its mean depth drifts back towards the middle.

### Mixing shapes the carbon profile

Without mixing the carbon profile follows the input. Mixing carries
carbon below the roots. The fast pool turns over in a few years and
stays where it is put; the slow pool lives long enough to be mixed.
Decay is the same at every depth, so the stock of the column does not
change; only where the carbon sits does.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.02``)`\
`D0`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e-7``, ``1e-5``, ``1e-4``, ``1e-3``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``D0 ``=`` ``D0``, zb ``=`` ``0.3``, B ``=`` ``4``)``, ``g``, years ``=`` ``5000``, dt ``=`` ``25``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"bioturbation"``)``)`

![Figure 4. Organic carbon after 5000 years under four rates of
mixing.](carbon-bioturbation_files/figure-html/mixing-plot-1.png)

Figure 4. Organic carbon after 5000 years under four rates of mixing.

| D₀ (cm² yr⁻¹) | Stock (kg C m⁻²) | Below 30 cm (%) |
|--------------:|-----------------:|----------------:|
|         0.001 |            11.85 |              14 |
|           0.1 |            11.85 |              14 |
|             1 |            11.85 |              20 |
|            10 |            11.85 |              41 |

The same stock, deeper. {.table .table .pedo}

### Decay and mixing in one step

A run of 100 kyr in 40 steps has steps of 2500 years, a thousand times
the life of the fast pool. Decay over the step followed by mixing over
the step would carry fresh carbon much deeper than it lives to go. The
carbon pools therefore decay and are mixed together: the mixing flux
between layers is taken at the end of the step and, given that flux,
each layer decays exactly. For a pool with the decay rate \\(k_i\\) and
the source \\(s_i\\), and with \\(M\\) the exchange between layers (\\(M
C\\) is what each layer loses to its neighbours),

\\\[ (e_i + k_i)\\, C_i^{n+1} + (M C^{n+1})\_i = e_i\\, C_i^n + s_i,
\qquad e_i = \frac{k_i}{e^{k_i \Delta t} - 1} . \\\]

Without mixing this is the exact step above; at steady state it does not
depend on \\(\Delta t\\).
[`pg_carbon_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_operator.md)
prepares the inverse of each pool, once per simulation, and
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
applies it. The number of steps then hardly matters:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`soc`` ``<-`` ``function``(``steps``)`` ``{`\
`  ``s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``1e5``, steps ``=`` ``steps``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"bioturbation"``)``)``$``state`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``s``$``Cf`` ``+`` ``s``$``Cs``)`\
`}`\
`# one after the other, for comparison`\
`input`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`\
`soc_apart`` ``<-`` ``function``(``steps``)`` ``{`\
`  ``s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)`\
`  ``dt`` ``<-`` ``1e5`` ``/`` ``steps`\
`  ``mix`` ``<-`` `[`pg_diffusion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)`(``p``$``D0``, ``p``$``zb``, ``g``, dt ``=`` ``dt``)`\
`  ``for`` ``(``i`` ``in`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``steps``)``)`` ``{`\
`    ``out`` ``<-`` `[`pg_carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)`(``s``$``Cf``, ``s``$``Cs``, ``p``, ``input``, dt ``=`` ``dt``)`\
`    ``s``$``Cf`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``mix``, ``out``$``Cf``)`\
`    ``s``$``Cs`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``mix``, ``out``$``Cs``)`\
`  ``}`\
`  `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``s``$``Cf`` ``+`` ``s``$``Cs``)`\
`}`

![Figure 5. Solved together, 40 steps are as good as
1000.](carbon-bioturbation_files/figure-html/together-plot-1.png)

Figure 5. Solved together, 40 steps are as good as 1000.

### Clay and the other states are mixed too

Bioturbation mixes clay, primary minerals and iron oxides with
[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md),
and the exchangeable bases in the step that leaches and cycles them
([`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)).
It therefore competes with clay illuviation: strong mixing erases a
textural B horizon, as observed under intense faunal activity
([`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md)).

## Carbon at depth and its radiocarbon

Below the roots the two pools leave almost no carbon, while real
subsoils hold carbon that is thousands of years old. Three more pools
can hold it. Each is off until its first parameter is set above 0:

| Pool | State | Switched on by | What it is |
|:---|:---|:---|:---|
| Deep | `Cd` | `f_doc` | Dissolved carbon from the fast pool, sorbed on its way down |
| Held by the clay | `Cm` | `f_min` | Carbon from the slow and deep pools, sorbed on the clay |
| Inherited | `Ci` | `c_inh` | Carbon the sediment brought with it, in every layer at the start; it only decays |

Three pools that hold old carbon. {.table .table .pedo}

**Deep.** The share \\(f\_\mathrm{doc}\\) of the decay of the fast pool
leaves as dissolved carbon. The share still moving after a distance
\\(x\\) is \\(e^{-x/\lambda\_\mathrm{doc}}\\), so layer \\(i\\) sorbs,
from every layer \\(j\\) above it with midpoint \\(\bar z_j\\)
([`pg_doc_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md)),

\\\[ \frac{dC\_{d,i}}{dt} = f\_\mathrm{doc} \sum\_{j \le i}
\left(e^{-(z\_{i-1} - \bar z_j)^+/\lambda\_\mathrm{doc}} - e^{-(z_i -
\bar z_j)/\lambda\_\mathrm{doc}}\right) k_f C\_{f,j} \\;-\\;
k\_\mathrm{doc}\\,C\_{d,i} . \\\]

**Held by the clay.** The share \\(f\_\mathrm{min}\\) of what the slow
and deep pools decompose is the supply \\(S_m\\). The clay holds at most
\\(Q\\), and new carbon displaces the old in proportion to how full it
is:

\\\[ \frac{dC_m}{dt} = S_m - \left(k\_\mathrm{min} +
\frac{S_m}{Q}\right) C_m, \qquad S_m = f\_\mathrm{min}\left(k_s C_s +
k\_\mathrm{doc} C_d\right), \qquad Q = q\_\mathrm{min}\\,C_l
\left(\frac{I\_\mathrm{tot}}{I\_\mathrm{ref}}\right)^{n\_\mathrm{min}} .
\\\]

The clay holds the first carbon it meets until it fills; then the
exchange keeps the held carbon young. With `x_min` above 0 that share of
the carbon meeting occupied sites is turned away instead (sorption
hysteresis): the stocks stay the same and the held carbon gets older.
With `n_min` = 1 the capacity follows the carbon input: a soil with
twice the input then holds twice the carbon on the same clay, where a
full clay would hold no more.

**Inherited.** \\(dC_i/dt = -k\_\mathrm{inh}\\,C_i\\), from \\(C_i(0) =
c\_\mathrm{inh}\\) in every layer.

Within the fast and slow pools, `f_lit` puts a share of the input on the
surface as litter, `kz` slows the decay with depth and `b_clay` slows
that of the slow pool in clayey layers.

Stocks alone cannot tell a small input that stays long from a large one
that leaves soon; the age of the carbon can (Trumbore 2000). With the
process `"radiocarbon"` every pool \\(C\\) carries its ¹⁴C as \\(R = F
C\\), with \\(F\\) the fraction modern. It takes the same inputs and
transfers and also decays radioactively (mean life 8267 years), and
[`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)
gives the Δ¹⁴C of each layer (Stuiver and Polach 1977):

\\\[ \frac{dR}{dt} = F\_\mathrm{in}\\,(\text{input of } C) - \left(k +
\frac{1}{8267}\right) R, \qquad \Delta^{14}\mathrm{C} =
1000\left(\frac{\sum R}{\sum C} - 1\right) \quad (‰). \\\]

0 ‰ is the atmosphere before 1850, −100 ‰ some 900 years of age, −500 ‰
some 5700. The bomb tests of the 1950s and 60s doubled the ¹⁴C of the
air
([`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md);
Graven et al. 2017, Sierra 2018); with the year of sampling in
`pg_forcing(year = )`, the topsoil takes it up.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``f_doc ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.04``, ``0.04``)``, k_doc ``=`` ``0.002``, f_min ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``, ``0.1``)``,`\
`               x_min ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``, ``0.5``)``, B ``=`` ``3``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``year ``=`` ``2000``, B ``=`` ``3``)``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``,`\
`                                 ``"bioturbation"``, ``"radiocarbon"``)``)`

![Figure 6. A little carbon held by the clay makes the subsoil look
old.](carbon-bioturbation_files/figure-html/radiocarbon-plot-1.png)

Figure 6. A little carbon held by the clay makes the subsoil look old.

After 20 kyr, sampled in 2000:

| Pools | Carbon, 0–5 cm | Carbon, 45–50 cm | Carbon, 95–100 cm | Δ¹⁴C, 0–5 cm | Δ¹⁴C, 45–50 cm | Δ¹⁴C, 95–100 cm |
|:---|---:|---:|---:|---:|---:|---:|
| fast and slow pools | 46.5 | 3.81 | 0.120 | 37 | 9 | 19 |
| \+ deep pool | 53.4 | 10.55 | 1.622 | 26 | -20 | -30 |
| \+ held by the clay | 57.4 | 15.98 | 5.887 | 19 | -116 | -452 |

Carbon (kg C m⁻³) and Δ¹⁴C (‰). {.table .table .pedo}

Measured Δ¹⁴C enters a fit as the column `d14c` of the observations
([`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)),
beside the carbon and the clay.

## Parameters of this vignette

| Name | Meaning | Process | Default | Unit |
|:---|:---|:---|---:|:---|
| `I_tot` | Total carbon input to the column | carbon | 0.3 | kg C m⁻² yr⁻¹ |
| `lambda` | e-folding depth of the carbon input profile | carbon | 0.15 | m |
| `kf` | Decay rate of the fast SOC pool | carbon | 0.5 | yr⁻¹ |
| `ks` | Decay rate of the slow SOC pool | carbon | 0.004 | yr⁻¹ |
| `h` | Fraction of decayed fast carbon transferred to the slow pool | carbon | 0.15 | – |
| `D0` | Bioturbation diffusivity at the surface | bioturbation | 1e-04 | m² yr⁻¹ |
| `zb` | e-folding depth of bioturbation | bioturbation | 0.15 | m |
| `f_ag` | Share of the slow carbon occluded in aggregates (particulate carbon; a part of the slow pool, exposed by the plough) | carbon | 0.35 | – |
| `f_lit` | Share of the carbon input that enters the surface layer as aboveground litter (the rest follows the roots, e-folding depth lambda); 0: none | carbon | 0 | – |
| `kz` | Decrease of the decay rates with depth: kf and ks times exp(-kz z); 0: none | carbon | 0 | m⁻¹ |
| `b_clay` | Mineral protection: the slow decay rate ks times (clay / 200 kg m⁻³)^-b_clay in each layer; 0: none | carbon | 0 | – |
| `f_doc` | Share of the decay of the fast pool leached as dissolved organic carbon and sorbed deeper, in the deep pool Cd; at most 1 - h; 0: no deep pool | carbon | 0 | – |
| `lambda_doc` | Distance over which the dissolved organic carbon is sorbed as it moves down: the share left falls as exp(-distance / lambda_doc) | carbon | 0.3 | m |
| `k_doc` | Decay rate of the deep pool Cd of sorbed dissolved carbon (mean residence 1000 yr) | carbon | 0.001 | yr⁻¹ |
| `c_inh` | Organic carbon inherited from the parent material (sediment): in every layer at the start and in the parent material that enters the column, state Ci; 0: none | carbon | 0 | kg C m⁻³ |
| `k_inh` | Decay rate of the inherited carbon Ci (mean residence 10 000 yr) | carbon | 1e-04 | yr⁻¹ |
| `f14_inh` | Fraction modern of the inherited carbon when the sediment was deposited (0.5: a radiocarbon age of 5700 yr) | carbon | 0.5 | – |
| `f_min` | Share of the carbon decomposed in the slow and deep pools that is sorbed on the clay as mineral-associated carbon, state Cm; 0: no mineral pool | carbon | 0 | – |
| `q_min` | Capacity of the clay for mineral-associated carbon: the share of the supply that meets occupied sites displaces what is held or, with x_min, is turned away | carbon | 0.05 | kg C kg⁻¹ |
| `k_min` | Decay rate of the mineral-associated carbon Cm (mean residence 100 000 yr) | carbon | 1e-05 | yr⁻¹ |
| `x_min` | Share of the carbon meeting occupied sites of the clay that is turned away instead of displacing what is held (sorption hysteresis): the same stocks, older held carbon; 0: full exchange; 1: what is held leaves only by its decay | carbon | 0 | – |
| `n_min` | Power of the carbon input on the capacity of the clay, q_min (I_tot / I_ref)^n_min; 1: the held carbon is in proportion to the input; 0: one capacity whatever the input | carbon | 0 | – |
| `I_ref` | Carbon input at which the capacity of the clay is q_min (with n_min) | carbon | 0.3 | kg C m⁻² yr⁻¹ |

Defaults and units. {.table .table .pedo}

## References

- Andrén O, Kätterer T (1997). ICBM: the introductory carbon balance
  model for exploration of soil carbon balances. *Ecological
  Applications* 7, 1226–1236.
  [doi](https://doi.org/10.1890%2F1051-0761%281997%29007%5B1226%3AITICBM%5D2.0.CO%3B2)
- Elzein A, Balesdent J (1995). Mechanistic simulation of vertical
  distribution of carbon concentrations and residence times in soils.
  *Soil Science Society of America Journal* 59, 1328–1335.
  [doi](https://doi.org/10.2136%2Fsssaj1995.03615995005900050019x)
- Graven H, Allison CE, Etheridge DM, et al. (2017). Compiled records of
  carbon isotopes in atmospheric CO₂ for historical simulations in
  CMIP6. *Geoscientific Model Development* 10, 4405–4417.
  [doi](https://doi.org/10.5194%2Fgmd-10-4405-2017)
- Jackson RB, Canadell J, Ehleringer JR, Mooney HA, Sala OE, Schulze ED
  (1996). A global analysis of root distributions for terrestrial
  biomes. *Oecologia* 108, 389–411.
  [doi](https://doi.org/10.1007%2FBF00333714)
- Sierra CA (2018). Forecasting atmospheric radiocarbon decline to
  pre-bomb values. *Radiocarbon* 60, 1055–1066.
  [doi](https://doi.org/10.1017%2FRDC.2018.33)
- Stuiver M, Polach HA (1977). Discussion: reporting of ¹⁴C data.
  *Radiocarbon* 19, 355–363.
  [doi](https://doi.org/10.1017%2FS0033822200003672)
- Trumbore S (2000). Age of soil organic matter and soil respiration:
  radiocarbon constraints on belowground C dynamics. *Ecological
  Applications* 10, 399–411.
  [doi](https://doi.org/10.1890%2F1051-0761%282000%29010%5B0399%3AAOSOMA%5D2.0.CO%3B2)
