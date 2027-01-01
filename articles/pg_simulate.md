# pg_simulate(): a soil from its parent material

**In one line.** Runs the model forward in time for a batch of soils,
and returns their state, their history and the mass that came in and
went out.

\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)``, years ``=`` ``1e4``)`\
`sim``$``state``     ``# the final state: carbon, primary minerals, clay, [soils, layers]`\
`sim``$``history``   ``# the recorded states, at the ages in sim$times`

## The equations

The four processes that run by default act on four variables, each a
function of depth and time:

\\\[ \begin{aligned} \frac{\partial C_f}{\partial t} &= I\\,w(z) - k_f
C_f + \mathcal{B}C_f, & \frac{\partial C_s}{\partial t} &= h\\,k_f C_f -
k_s C_s + \mathcal{B}C_s, \\\\\[4pt\] \frac{\partial P}{\partial t} &=
-k(z,T)\\,P + \mathcal{B}P, & \frac{\partial C}{\partial t} &=
y\\,k(z,T)\\,P - \mu(z)\\,C + \phi F + \mathcal{B}C , \end{aligned} \\\]

with mixing by animals and roots, and a flux \\(F\\) of clay in
suspension that the soil filters on its way down:

\\\[ \mathcal{B}x = \frac{\partial}{\partial
z}\\!\left(D_0\\,e^{-z/z_b}\\,\frac{\partial x}{\partial z}\right),
\qquad \frac{\partial F}{\partial z} = \mu\\,C - \phi F, \qquad \mu(z) =
k_d\\,\frac{q}{q\_\mathrm{ref}}\\,e^{-z/z_d} . \\\]

A step of length \\(\Delta t\\) applies one process after the other,
each with a method that is stable for any \\(\Delta t\\) (operator
splitting). For the minerals,

\\\[ u^{n+1} = \underbrace{\left(\mathbf{I} + \Delta
t\\,\mathbf{M}\right)^{-1}}\_{\text{mixing}}\\;\underbrace{\left(\mathbf{I} -
\mathbf{m} +
\mathbf{R}\\,\mathbf{m}\right)}\_{\text{illuviation}}\\;\underbrace{e^{\Delta
t\\,\mathbf{K}}}\_{\text{weathering}}\\;u^n, \qquad u = (P, C), \\\]

where \\(\mathbf{M}\\) is the finite-volume matrix of
\\(-\mathcal{B}\\), \\(\mathbf{m}\\) the share of the clay released in a
step and \\(\mathbf{R}\\) the share of it deposited in each layer. The
carbon pools can turn over faster than a step, so their decay and their
mixing are solved in one system. For each pool, with source \\(s\\),
rate \\(k\\) and \\(\varepsilon = k/(e^{k\Delta t}-1)\\),

\\\[ \left(\varepsilon + k + \mathbf{M}\right) x^{n+1} =
\varepsilon\\,x^n + s , \\\]

which gives the exact steady state \\((k + \mathbf{M})\\,x = s\\) for
any \\(\Delta t\\).

**The error.** Two processes \\(\mathbf{A}\\) and \\(\mathbf{B}\\)
applied in turn miss the way they act on each other within the step, and
backward Euler adds a term of the same order:

\\\[ \begin{aligned} e^{\Delta t\mathbf{B}}\\,e^{\Delta t\mathbf{A}} -
e^{\Delta t(\mathbf{A}+\mathbf{B})} &= \frac{\Delta
t^2}{2}\left(\mathbf{B}\mathbf{A} - \mathbf{A}\mathbf{B}\right) +
O(\Delta t^3), \\\\\[2pt\] (\mathbf{I}+\Delta t\\,\mathbf{M})^{-1} -
e^{-\Delta t\\,\mathbf{M}} &= \frac{\Delta t^2}{2}\\,\mathbf{M}^2 +
O(\Delta t^3). \end{aligned} \\\]

Over \\(t/\Delta t\\) steps these add up to an error proportional to
\\(\Delta t\\): the method is of first order.

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(C_f\\), \\(C_s\\) | fast and slow organic carbon, `Cf` and `Cs` | kg m⁻³ | 0 at the start |
| \\(P\\), \\(C\\) | primary minerals and clay, `P` and `Cl` | kg m⁻³ | 300 and 100 at the start |
| \\(I\\), \\(h\\) | carbon input, and share that becomes slow | kg m⁻² yr⁻¹, none | 0.3 and 0.15 |
| \\(w(z)\\) | distribution of the input with depth | m⁻¹ | [`pg_carbon_input_profile()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_carbon_input_profile.md) |
| \\(k_f\\), \\(k_s\\) | decay rates | yr⁻¹ | 0.5 and 0.004 |
| \\(k(z,T)\\) | weathering rate | yr⁻¹ | [`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md) |
| \\(y\\) | share of the weathered mass that becomes clay | none | 0.5 |
| \\(k_d\\), \\(z_d\\) | release of clay, and its depth | yr⁻¹, m | 0.0003 and 0.25 |
| \\(\phi\\) | filter coefficient | m⁻¹ | 3 |
| \\(D_0\\), \\(z_b\\) | mixing at the surface, and its depth | m² yr⁻¹, m | 0.0001 and 0.15 |
| \\(\Delta t\\) | time step, `dt`, or `years / steps` | yr | 10 |

Symbols. {.table .table .pedo}

## What it looks like

One soil through time, everything at its default. Each vertical line of
the picture is the soil at one age:

![The default soil from 100 years to 100 000 years, depth against
age.](pg_simulate_files/figure-html/time-1.png)

The default soil from 100 years to 100 000 years, depth against age.

And how well a given step solves it, for the default soil at 20 000
years:

![Left: error against the step. Right: the clay with 20 steps and at the
limit.](pg_simulate_files/figure-html/convergence-1.png)

Left: error against the step. Right: the clay with 20 steps and at the
limit.

## In numbers

| Age | Carbon (kg m⁻²) | Minerals weathered (%) | Clay (kg m⁻²) | Largest clay (%) | at depth (cm) | Textural ratio |
|:---|---:|---:|---:|---:|---:|---:|
| 100 yr | 4.2 | 0.1 | 200 | 7.2 | none | 1.02 |
| 1 kyr | 11.6 | 1.3 | 204 | 7.6 | 58 | 1.13 |
| 10 kyr | 11.8 | 12.4 | 236 | 10.6 | 78 | 1.81 |
| 100 kyr | 11.9 | 67.7 | 395 | 25.8 | 108 | 7.95 |

The default soil at four ages. {.table .table .pedo}

How long may the step be? The error of the same soil at 20 kyr, as a
share of the largest value of each variable:

| Steps | \\(\Delta t\\) (yr) | Primary minerals | Clay | Textural ratio |
|------:|--------------------:|-----------------:|-----:|---------------:|
|    20 |                1000 |           0.0705 | 1.17 |           3.40 |
|    40 |                 500 |           0.0357 | 0.59 |           1.72 |
|    80 |                 250 |           0.0180 | 0.29 |           0.87 |
|   160 |                 125 |           0.0090 | 0.15 |           0.44 |
|   320 |                  62 |           0.0045 | 0.07 |           0.22 |
|   640 |                  31 |           0.0023 | 0.04 |           0.11 |

Largest error at 20 kyr (%). {.table .table .pedo}

## Checked

| Check | Result |
|:---|---:|
| Order in time of the primary minerals (theory: 1) | 1.00 |
| Order in time of the clay | 1.00 |
| Order in time of the textural ratio | 1.00 |
| Carbon at 20 kyr, steps of 1000 yr, against \\((k + \mathbf{M})\\,x = s\\) | 6.7e-16 |
| Carbon in = stock + respired | exact |
| Minerals at the start = left + dissolved + leached | 1.1e-16 |

Numerical checks. {.table .table .pedo}

## An example

Three climates in one call, 200 steps each, and the budgets that come
with them:

\
`f`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``8``, ``15``, ``25``)``, perc ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.4``, ``0.3``, ``0.8``)``, B ``=`` ``3``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``3``)``, `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)``, years ``=`` ``1e4``, steps ``=`` ``200``,`\
`                   forcing ``=`` ``f``)`\
`sim`\
`#> <pg_sim> 3 profile(s), 10000 yr in 200 steps of 50 yr, 1 recorded time(s)`\
`#> SOC stock (kg C m-2): 11.85 11.85 11.85`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``ratio ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(`[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(``sim``)``)``,`\
`           dissolved ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``dissolved``)``, leached ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``sim``$``leached``)``)`\
`#>      ratio dissolved   leached`\
`#> 1 2.333261  20.66128 0.7941636`\
`#> 2 1.811538  37.07127 0.6356958`\
`#> 3 3.759887  77.24609 1.7844997`

The age can be a tensor, and the output can be differentiated with
respect to it. This is how a fit finds the age of a soil:

\
`t`` ``<-`` ``torch``::`[`torch_tensor`](https://torch.mlverse.org/docs/reference/torch_tensor.html)`(``1e4``, dtype ``=`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)``, requires_grad ``=`` ``TRUE``)`\
`r`` ``<-`` `[`pg_textural_ratio`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_textural_ratio.md)`(`[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``, ``g``, years ``=`` ``t``, steps ``=`` ``200``)``)`\
`r``$``backward``(``)`\
[`c`](https://rdrr.io/r/base/c.html)`(``ratio ``=`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``r``)``, per_1000_years ``=`` ``1000`` ``*`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``t``$``grad``)``)`\
`#>          ratio per_1000_years `\
`#>     1.81153842     0.06331218`

## Where next

[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) read the
result. The argument `processes` adds bases, iron, carbonates, sodium,
redox and more: see
[`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md),
[`vignette("bases-ph")`](https://hugomachadorodrigues.github.io/PedoGen/articles/bases-ph.md)
and
[`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md).
[`pg_fit()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_fit.md)
runs it backwards, from soils to parameters.

## References

- Elzein A, Balesdent J (1995). Mechanistic simulation of vertical
  distribution of carbon concentrations and residence times in soils.
  *Soil Science Society of America Journal* 59, 1328–1335.
  [doi](https://doi.org/10.2136%2Fsssaj1995.03615995005900050019x)
- Finke PA, Hutson JL (2008). Modelling soil genesis in calcareous
  loess. *Geoderma* 145, 462–479.
  [doi](https://doi.org/10.1016%2Fj.geoderma.2008.01.017)
- Hoosbeek MR, Bryant RB (1992). Towards the quantitative modeling of
  pedogenesis: a review. *Geoderma* 55, 183–210.
  [doi](https://doi.org/10.1016%2F0016-7061%2892%2990083-J)
- Minasny B, Finke P, Stockmann U, Vanwalleghem T, McBratney AB (2015).
  Resolving the integral connection between pedogenesis and landscape
  evolution. *Earth-Science Reviews* 150, 102–120.
  [doi](https://doi.org/10.1016%2Fj.earscirev.2015.07.004)
- Opolot E, Yu YY, Finke PA (2015). Modeling soil genesis at pedon and
  landscape scales: achievements and problems. *Quaternary
  International* 376, 34–46.
  [doi](https://doi.org/10.1016%2Fj.quaint.2014.02.017)
- Shen C, Appling AP, Gentine P, et al. (2023). Differentiable modelling
  to unify machine learning and physical models for geosciences. *Nature
  Reviews Earth & Environment* 4, 552–567.
  [doi](https://doi.org/10.1038%2Fs43017-023-00450-9)
- Strang G (1968). On the construction and comparison of difference
  schemes. *SIAM Journal on Numerical Analysis* 5, 506–517.
  [doi](https://doi.org/10.1137%2F0705041)
