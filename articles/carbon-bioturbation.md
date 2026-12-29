# Organic carbon and bioturbation

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`f64`` ``<-`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`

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

## Carbon input

Roots and litter put carbon into the soil at a rate that falls
exponentially with depth. Layer `i`, spanning \\(\[z\_{i-1}, z_i\]\\),
receives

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
`lambdas`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``0.15``, ``0.35``)`\
`w`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(``lambdas``, dtype ``=`` ``f64``)``, ``g``)`\
`W`` ``<-`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``w``)`\
[`rowSums`](https://rdrr.io/r/base/colSums.html)`(``W``)`` ``*`` ``g``$``dz`` ``# each profile integrates to one`\
`#> [1] 1 1 1`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``1``)``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``W``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``0``)``, las ``=`` ``1``,`\
`        col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``)``,`\
`        xlab ``=`` ``"Share of the input (m-1)"``, ylab ``=`` ``"Depth (cm)"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"lambda ="``, ``lambdas``, ``"m"``)``, lwd ``=`` ``2``, bty ``=`` ``"n"``,`\
`       col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``)``)`

![Figure 1. Distribution of the carbon input with depth for three
e-folding depths.](carbon-bioturbation_files/figure-html/input-1.png)

Figure 1. Distribution of the carbon input with depth for three
e-folding depths.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

## Two pools, integrated exactly

Organic carbon is a fast pool \\(C_f\\) (litter, young organic matter)
and a slow pool \\(C_s\\) (humus). A share \\(h\\) of the fast carbon
that decays becomes slow carbon; the rest is respired:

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
[`pg_carbon_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)
applies one step to a batch:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``kf ``=`` ``0.5``, ks ``=`` ``0.004``)`\
`input`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)`\
`out`` ``<-`` `[`pg_carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)`(``s``$``Cf``, ``s``$``Cs``, ``p``, ``input``, dt ``=`` ``100``)`\
`# carbon budget of the step (kg C m-2): input = stock + respired`\
[`c`](https://rdrr.io/r/base/c.html)`(``input ``=`` ``num``(``p``$``I_tot``)`` ``*`` ``100``,`\
`  stock ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``out``$``Cf`` ``+`` ``out``$``Cs``)``)`` ``*`` ``g``$``dz``,`\
`  respired ``=`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``out``$``respired``)``)`` ``*`` ``g``$``dz``)`\
`#>     input     stock  respired `\
`#> 30.000000  4.234721 25.765279`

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

The simulation reproduces it, even with steps of 50 years, a hundred
times the turnover time of the fast pool:

\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``3000``, dt ``=`` ``50``, record_every ``=`` ``100``)`\
`t`` ``<-`` ``sim``$``times``[``, ``1``]`\
`stock`` ``<-`` `[`sapply`](https://rdrr.io/r/base/lapply.html)`(`[`seq_along`](https://rdrr.io/r/base/seq.html)`(``t``)``, ``function``(``k``)`` ``num``(`[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``sim``$``history``[[``k``]``]``, ``g``)``)``)`\
`pr`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`Itot`` ``<-`` ``num``(``pr``$``I_tot``)``; ``kf`` ``<-`` ``num``(``pr``$``kf``)``; ``ks`` ``<-`` ``num``(``pr``$``ks``)``; ``h`` ``<-`` ``num``(``pr``$``h``)`\
`tt`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0``, ``3000``, by ``=`` ``10``)`\
`analytic`` ``<-`` ``Itot`` ``/`` ``kf`` ``*`` ``(``1`` ``-`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``kf`` ``*`` ``tt``)``)`` ``+`\
`  ``h`` ``*`` ``Itot`` ``*`` ``(``(``1`` ``-`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``ks`` ``*`` ``tt``)``)`` ``/`` ``ks`` ``-`` ``(`[`exp`](https://rdrr.io/r/base/Log.html)`(``-``kf`` ``*`` ``tt``)`` ``-`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``ks`` ``*`` ``tt``)``)`` ``/`` ``(``ks`` ``-`` ``kf``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``1``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``tt``, ``analytic``, type ``=`` ``"l"``, lwd ``=`` ``2``, col ``=`` ``"grey40"``, las ``=`` ``1``,`\
`     xlab ``=`` ``"Time (yr)"``, ylab ``=`` ``"Carbon stock (kg C m-2)"``)`\
[`points`](https://rdrr.io/r/graphics/points.html)`(``t``, ``stock``, pch ``=`` ``19``, col ``=`` ``"#D55E00"``)`\
[`abline`](https://rdrr.io/r/graphics/abline.html)`(``h ``=`` ``Itot`` ``*`` ``(``1`` ``/`` ``kf`` ``+`` ``h`` ``/`` ``ks``)``, lty ``=`` ``2``)`\
[`text`](https://rdrr.io/r/graphics/text.html)`(``3000``, ``Itot`` ``*`` ``(``1`` ``/`` ``kf`` ``+`` ``h`` ``/`` ``ks``)``, ``"steady state"``, adj ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``1.5``)``, cex ``=`` ``0.85``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"simulation, 50-yr steps"``, ``"analytical"``)``, pch ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``19``, ``NA``)``,`\
`       lty ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``NA``, ``1``)``, lwd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``NA``, ``2``)``, col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#D55E00"``, ``"grey40"``)``, bty ``=`` ``"n"``, inset ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.08``)``)`

![Figure 2. Carbon stock of the column against time: simulation with
50-year steps (points) and the analytical solution
(line).](carbon-bioturbation_files/figure-html/approach-1.png)

Figure 2. Carbon stock of the column against time: simulation with
50-year steps (points) and the analytical solution (line).

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

The defaults (`kf` 0.5 yr⁻¹, `ks` 0.004 yr⁻¹, `h` 0.15, `I_tot` 0.3 kg C
m⁻² yr⁻¹) give a stock of 11.85 kg C m⁻², 95 % of it in the slow pool.

### Carbon occluded in aggregates

Part of the slow pool is particulate carbon occluded in aggregates. The
model follows it as \\(C_p\\), which receives the share
\\(f\_\mathrm{ag}\\) (0.35) of the humified transfer and decays at
\\(k_s\\) like the rest of the slow pool, so it changes nothing unless
the soil is ploughed: \\(C_p = f\_\mathrm{ag} C_s\\). The plough breaks
the aggregates and releases it to the fast pool
([`pg_aggregate_release()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_aggregate_release.md));
see
[`vignette("land-use")`](https://hugomachadorodrigues.github.io/PedoGen/articles/land-use.md).

## Bioturbation

Earthworms, ants, termites and roots mix the soil. The model treats
mixing as diffusion of every state variable, strongest near the surface:

\\\[ \frac{\partial C}{\partial t} = \frac{\partial}{\partial
z}\left(D(z)\\,\frac{\partial C}{\partial z}\right), \qquad D(z) =
D_0\\, e^{-z/z_b}, \\\]

with no flux through the surface or the base of the column. On the grid,
the flux between layers \\(i\\) and \\(i+1\\) is
\\(D\_{i+1/2}(C\_{i+1} - C_i)/\Delta z\\); with \\(k\_{i+1/2} =
D\_{i+1/2}\Delta t/\Delta z^2\\), one backward-Euler step solves

\\\[ -k\_{i-1/2}\\, C\_{i-1}^{n+1} + \left(1 + k\_{i-1/2} +
k\_{i+1/2}\right) C_i^{n+1} - k\_{i+1/2}\\, C\_{i+1}^{n+1} = C_i^n .
\\\]

The matrix \\(A\\) of this system does not change in time, so
[`pg_diffusion_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)
inverts it once per simulation and
[`pg_apply_transport()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)
applies \\(A^{-1}\\) to the whole batch with a matrix product. The
columns of \\(A\\) sum to one, so mass is conserved exactly; the step is
stable for any \\(\Delta t\\) (an explicit step would need \\(\Delta t
\le \Delta z^2/2D\\), a fraction of a year at 2 cm resolution).

A tracer put into one layer spreads, and its total stays the same:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.01``)`\
`op_d`` ``<-`` `[`pg_diffusion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)`(``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(``1e-3``, dtype ``=`` ``f64``)``,`\
`                              ``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(``0.3``, dtype ``=`` ``f64``)``, ``g``, dt ``=`` ``10``)`\
`x`` ``<-`` ``torch``::`[`torch_zeros`](https://torch.mlverse.org/docs/reference/torch_zeros.html)`(``1``, ``g``$``n``, dtype ``=`` ``f64``)`\
`x``[``1``, ``41``:``45``]`` ``<-`` ``1`\
`steps`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``10``, ``30``, ``100``)`\
`cols`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``1``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``num``(``x``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"s"``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``0``)``, las ``=`` ``1``, col ``=`` ``"grey60"``,`\
`     xlab ``=`` ``"Tracer (relative concentration)"``, ylab ``=`` ``"Depth (cm)"``)`\
`y`` ``<-`` ``x`\
`k0`` ``<-`` ``0`\
`mass`` ``<-`` `[`numeric`](https://rdrr.io/r/base/numeric.html)`(``)`\
`for`` ``(``k`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``steps``)``)`` ``{`\
`  ``for`` ``(``i`` ``in`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(``steps``[``k``]`` ``-`` ``k0``)``)`` ``y`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``op_d``, ``y``)`\
`  ``k0`` ``<-`` ``steps``[``k``]`\
`  `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``num``(``y``)``, ``g``$``mid`` ``*`` ``100``, col ``=`` ``cols``[``k``]``, lwd ``=`` ``2``)`\
`  ``mass``[``k``]`` ``<-`` `[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``y``)``)`\
`}`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"start"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``steps`` ``*`` ``10``, ``"yr"``)``)``, col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"grey60"``, ``cols``)``,`\
`       lwd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``, ``2``, ``2``, ``2``)``, bty ``=`` ``"n"``)`

![Figure 3. A tracer placed at 40-45 cm, mixed for 10 to 1000 years with
D0 = 1e-3 m2/yr and zb = 0.3 m. Mixing is faster above the tracer than
below, so it spreads further upward; the total stays the
same.](carbon-bioturbation_files/figure-html/tracer-1.png)

Figure 3. A tracer placed at 40-45 cm, mixed for 10 to 1000 years with
D0 = 1e-3 m2/yr and zb = 0.3 m. Mixing is faster above the tracer than
below, so it spreads further upward; the total stays the same.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``years ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``steps`` ``*`` ``10``)``, tracer ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`[`sum`](https://rdrr.io/r/base/sum.html)`(``num``(``x``)``)``, ``mass``)``)`\
`#>   years tracer`\
`#> 1     0      5`\
`#> 2    10      5`\
`#> 3   100      5`\
`#> 4   300      5`\
`#> 5  1000      5`

### Mixing shapes the carbon profile

Without mixing the carbon profile follows the input. Mixing carries
carbon below the roots. Decay is the same at every depth, so the stock
of the column does not change; only where the carbon sits does.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.02``)`\
`D0`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e-7``, ``1e-5``, ``1e-4``, ``1e-3``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``D0 ``=`` ``D0``, zb ``=`` ``0.3``, B ``=`` ``4``)``, ``g``, years ``=`` ``5000``, dt ``=`` ``25``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"bioturbation"``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"soc_pct"``, ``"soc_fast"``, ``"soc_slow"``)``, labels ``=`` `[`paste`](https://rdrr.io/r/base/paste.html)`(``"D0 ="``, `[`format`](https://rdrr.io/r/base/format.html)`(``D0``)``)``,`\
`     ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``150``, ``0``)``)`

![Figure 4. Organic carbon after 5000 years for four bioturbation rates.
The fast pool turns over in a few years and stays where it is put; the
slow pool lives long enough to be mixed. The stock does not
change.](carbon-bioturbation_files/figure-html/mixing-1.png)

Figure 4. Organic carbon after 5000 years for four bioturbation rates.
The fast pool turns over in a few years and stays where it is put; the
slow pool lives long enough to be mixed. The stock does not change.

\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``D0 ``=`` ``D0``, stock ``=`` ``num``(`[`pg_stock`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_stock.md)`(``sim``)``)``)`\
`#>      D0 stock`\
`#> 1 1e-07 11.85`\
`#> 2 1e-05 11.85`\
`#> 3 1e-04 11.85`\
`#> 4 1e-03 11.85`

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
`input`` ``<-`` `[`pg_carbon_input_profile`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md)`(``p``$``lambda``, ``g``)`\
`soc`` ``<-`` ``function``(``steps``)`` ``{`\
`  ``s`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``1e5``, steps ``=`` ``steps``, processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"bioturbation"``)``)``$``state`\
`  ``num``(``s``$``Cf`` ``+`` ``s``$``Cs``)`\
`}`\
`# one after the other, for comparison`\
`apart`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``)`\
`mix`` ``<-`` `[`pg_diffusion_operator`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_diffusion_operator.md)`(``p``$``D0``, ``p``$``zb``, ``g``, dt ``=`` ``2500``)`\
`for`` ``(``i`` ``in`` ``1``:``40``)`` ``{`\
`  ``out`` ``<-`` `[`pg_carbon_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_step.md)`(``apart``$``Cf``, ``apart``$``Cs``, ``p``, ``input``, dt ``=`` ``2500``)`\
`  ``apart``$``Cf`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``mix``, ``out``$``Cf``)`\
`  ``apart``$``Cs`` ``<-`` `[`pg_apply_transport`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_apply_transport.md)`(``mix``, ``out``$``Cs``)`\
`}`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``1``)``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``soc``(``40``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"l"``, lwd ``=`` ``2``, col ``=`` ``"#0072B2"``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``100``, ``0``)``, xlim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``50``)``,`\
`     las ``=`` ``1``, xlab ``=`` `[`expression`](https://rdrr.io/r/base/expression.html)`(``"Organic carbon (kg C "``*``m``^``-``3``*``")"``)``, ylab ``=`` ``"Depth (cm)"``)`\
[`points`](https://rdrr.io/r/graphics/points.html)`(``soc``(``1000``)``, ``g``$``mid`` ``*`` ``100``, col ``=`` ``"#0072B2"``)`\
[`lines`](https://rdrr.io/r/graphics/lines.html)`(``num``(``apart``$``Cf`` ``+`` ``apart``$``Cs``)``, ``g``$``mid`` ``*`` ``100``, lty ``=`` ``2``, lwd ``=`` ``2``, col ``=`` ``"#D55E00"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"together, 40 steps"``, ``"together, 1000 steps"``, ``"one after the other, 40 steps"``)``,`\
`       col ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#0072B2"``, ``"#D55E00"``)``, lwd ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``NA``, ``2``)``, lty ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``NA``, ``2``)``,`\
`       pch ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``NA``, ``1``, ``NA``)``, bty ``=`` ``"n"``)`

![Figure 5. Organic carbon after 100 kyr with 40 and with 1000 steps,
decay and mixing solved together (lines and points), and with 40 steps
when each step decays the pools and then mixes them
(dashed).](carbon-bioturbation_files/figure-html/together-1.png)

Figure 5. Organic carbon after 100 kyr with 40 and with 1000 steps,
decay and mixing solved together (lines and points), and with 40 steps
when each step decays the pools and then mixes them (dashed).

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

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
|----|----|----|----|
| Deep | `Cd` | `f_doc` | The share `f_doc` of the decay of the fast pool leaves as dissolved carbon, is sorbed over the distance `lambda_doc` on its way down ([`pg_doc_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_doc_operator.md)) and decays at `k_doc` |
| Held by the clay | `Cm` | `f_min` | A share of what the slow and deep pools decompose is sorbed on the clay, up to `q_min` per kg of clay, and decays at `k_min` |
| Inherited | `Ci` | `c_inh` | Carbon the sediment brought with it, in every layer at the start; it only decays, at `k_inh` |

The clay holds the first carbon it meets until it fills; then new carbon
displaces the old, which keeps the held carbon young. With `x_min` above
0 that share of the carbon meeting occupied sites is turned away instead
(sorption hysteresis): the stocks stay the same and the held carbon gets
older. With `n_min` = 1 the capacity follows the carbon input (`I_tot`
over `I_ref`): a soil with twice the input then holds twice the carbon
on the same clay, where a full clay would hold no more. Within the fast
and slow pools, `f_lit` puts a share of the input on the surface as
litter, `kz` slows the decay with depth and `b_clay` slows that of the
slow pool in clayey layers.

Stocks alone cannot tell a small input that stays long from a large one
that leaves soon; the age of the carbon can. With the process
`"radiocarbon"` every pool carries its ¹⁴C, which also decays (mean life
8267 years), and
[`pg_radiocarbon()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)
gives the Δ¹⁴C of each layer: 0 ‰ is the atmosphere before 1850, −100 ‰
some 900 years of age, −500 ‰ some 5700. The bomb tests of the 1950s and
60s doubled the ¹⁴C of the air
([`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md));
with the year of sampling in `pg_forcing(year = )`, the topsoil takes it
up.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1.5``, ``0.05``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``f_doc ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0.04``, ``0.04``)``, k_doc ``=`` ``0.002``, f_min ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``, ``0.1``)``,`\
`               x_min ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``0``, ``0.5``)``, B ``=`` ``3``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``2e4``, steps ``=`` ``100``, forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``year ``=`` ``2000``, B ``=`` ``3``)``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"illuviation"``, ``"bioturbation"``, ``"radiocarbon"``)``)`\
`s`` ``<-`` ``sim``$``state`\
`carbon`` ``<-`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``s``$``Cf`` ``+`` ``s``$``Cs`` ``+`` ``s``$``Cd`` ``+`` ``s``$``Cm``)`\
`d14c`` ``<-`` ``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(`[`pg_radiocarbon`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_radiocarbon.md)`(``sim``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4``, ``1``, ``1``)``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``carbon``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``150``, ``0``)``, las ``=`` ``1``,`\
`        xlab ``=`` `[`expression`](https://rdrr.io/r/base/expression.html)`(``"Organic carbon (kg C "``*``m``^``-``3``*``")"``)``, ylab ``=`` ``"Depth (cm)"``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomright"``, `[`c`](https://rdrr.io/r/base/c.html)`(``"fast and slow"``, ``"+ deep pool"``, ``"+ held by the clay"``)``, col ``=`` ``pal``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`\
[`matplot`](https://rdrr.io/r/graphics/matplot.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(``d14c``)``, ``g``$``mid`` ``*`` ``100``, type ``=`` ``"l"``, lty ``=`` ``1``, lwd ``=`` ``2``, col ``=`` ``pal``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``150``, ``0``)``, las ``=`` ``1``,`\
`        xlab ``=`` `[`expression`](https://rdrr.io/r/base/expression.html)`(``Delta``^``14``*``"C (per mil)"``)``, ylab ``=`` ``""``)`

![Figure 6. Organic carbon (left) and its radiocarbon (right) after 20
kyr, sampled in 2000: with the fast and slow pools alone, with the deep
pool, and with carbon held by the clay too. A few kg of carbon per m3
held by the clay change the radiocarbon of the subsoil by hundreds of
per mil.](carbon-bioturbation_files/figure-html/radiocarbon-1.png)

Figure 6. Organic carbon (left) and its radiocarbon (right) after 20
kyr, sampled in 2000: with the fast and slow pools alone, with the deep
pool, and with carbon held by the clay too. A few kg of carbon per m3
held by the clay change the radiocarbon of the subsoil by hundreds of
per mil.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

Measured Δ¹⁴C enters a fit as the column `d14c` of the observations
([`pg_obs_design()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_obs_design.md)),
beside the carbon and the clay.

## Parameters of this vignette

| name | default | unit | description |
|:---|---:|:---|:---|
| I_tot | 0.30000 | kg C m-2 yr-1 | Total carbon input to the column |
| lambda | 0.15000 | m | e-folding depth of the carbon input profile |
| kf | 0.50000 | yr-1 | Decay rate of the fast SOC pool |
| ks | 0.00400 | yr-1 | Decay rate of the slow SOC pool |
| h | 0.15000 | \- | Fraction of decayed fast carbon transferred to the slow pool |
| D0 | 0.00010 | m2 yr-1 | Bioturbation diffusivity at the surface |
| zb | 0.15000 | m | e-folding depth of bioturbation |
| f_ag | 0.35000 | \- | Share of the slow carbon occluded in aggregates (particulate carbon; a part of the slow pool, exposed by the plough) |
| f_lit | 0.00000 | \- | Share of the carbon input that enters the surface layer as aboveground litter (the rest follows the roots, e-folding depth lambda); 0: none |
| kz | 0.00000 | m-1 | Decrease of the decay rates with depth: kf and ks times exp(-kz z); 0: none |
| b_clay | 0.00000 | \- | Mineral protection: the slow decay rate ks times (clay / 200 kg m-3)^-b_clay in each layer; 0: none |
| f_doc | 0.00000 | \- | Share of the decay of the fast pool leached as dissolved organic carbon and sorbed deeper, in the deep pool Cd; at most 1 - h; 0: no deep pool |
| lambda_doc | 0.30000 | m | Distance over which the dissolved organic carbon is sorbed as it moves down: the share left falls as exp(-distance / lambda_doc) |
| k_doc | 0.00100 | yr-1 | Decay rate of the deep pool Cd of sorbed dissolved carbon (mean residence 1000 yr) |
| c_inh | 0.00000 | kg C m-3 | Organic carbon inherited from the parent material (sediment): in every layer at the start and in the parent material that enters the column, state Ci; 0: none |
| k_inh | 0.00010 | yr-1 | Decay rate of the inherited carbon Ci (mean residence 10 000 yr) |
| f14_inh | 0.50000 | \- | Fraction modern of the inherited carbon when the sediment was deposited (0.5: a radiocarbon age of 5700 yr) |
| f_min | 0.00000 | \- | Share of the carbon decomposed in the slow and deep pools that is sorbed on the clay as mineral-associated carbon, state Cm; 0: no mineral pool |
| q_min | 0.05000 | kg C kg-1 | Capacity of the clay for mineral-associated carbon: the share of the supply that meets occupied sites displaces what is held or, with x_min, is turned away |
| k_min | 0.00001 | yr-1 | Decay rate of the mineral-associated carbon Cm (mean residence 100 000 yr) |
| x_min | 0.00000 | \- | Share of the carbon meeting occupied sites of the clay that is turned away instead of displacing what is held (sorption hysteresis): the same stocks, older held carbon; 0: full exchange; 1: what is held leaves only by its decay |
| n_min | 0.00000 | \- | Power of the carbon input on the capacity of the clay, q_min (I_tot / I_ref)^n_min; 1: the held carbon is in proportion to the input; 0: one capacity whatever the input |
| I_ref | 0.30000 | kg C m-2 yr-1 | Carbon input at which the capacity of the clay is q_min (with n_min) |
