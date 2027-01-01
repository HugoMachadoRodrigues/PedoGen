# pg_weathering_rate(): how fast minerals weather

**In one line.** The first-order rate at which primary minerals weather
in each layer, from the temperature and the depth.

\
[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(``p``, ``forcing``, ``grid``)``   ``# a [profiles, layers] tensor, in 1/yr`

## The equation

\\\[ k(z, T) \\;=\\; k_w
\\;\underbrace{\exp\\!\left\[-\frac{E_a}{R}\left(\frac{1}{T}-\frac{1}{T\_\mathrm{ref}}\right)\right\]}\_{\text{Arrhenius}}\\;\underbrace{\exp\\!\left(-\frac{z}{z_w}\right)}\_{\text{depth}},
\qquad T\_\mathrm{ref} = 283.15\\ \mathrm{K}. \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(k_w\\) | rate at the surface at 10 °C | yr⁻¹ | 2e-05 |
| \\(E_a\\) | apparent activation energy | kJ mol⁻¹ | 60 |
| \\(z_w\\) | depth over which the rate falls to 1/e | m | 1 |
| \\(R\\) | gas constant | kJ mol⁻¹ K⁻¹ | 0.008314 |
| \\(T\\) | mean annual temperature | K | from `forcing` |

Symbols. {.table .table .pedo}

## What it looks like

![The rate doubles every 8 °C or so and fades with
depth.](pg_weathering_rate_files/figure-html/figure-1.png)

The rate doubles every 8 °C or so and fades with depth.

## In numbers

How long half of the minerals last, \\(t\_{1/2} = \ln 2 / k\\):

| Temperature (°C) | Surface | 50 cm | 100 cm | 200 cm |
|-----------------:|--------:|------:|-------:|-------:|
|                5 |      55 |    90 |    149 |    405 |
|               10 |      35 |    57 |     94 |    256 |
|               15 |      22 |    37 |     61 |    165 |
|               20 |      15 |    24 |     39 |    107 |
|               25 |      10 |    16 |     26 |     71 |

Half-life of the primary minerals (kyr). {.table .table .pedo}

## Checked

| Check                                                |               Result |
|:-----------------------------------------------------|---------------------:|
| Largest relative difference from the equation        |                exact |
| Activation energy read back from the line (kJ mol⁻¹) | 60.000, given 60.000 |

Numerical checks. {.table .table .pedo}

## Its gradient

Backpropagation gives how a small change of each parameter moves the
rate. For \\(k_w\\) the answer is exactly one:

\\\[ \frac{\partial \ln k}{\partial \ln k_w} = 1, \qquad \frac{\partial
\ln k}{\partial \ln E_a} =
-\frac{E_a}{R}\left(\frac{1}{T}-\frac{1}{T\_\mathrm{ref}}\right), \qquad
\frac{\partial \ln k}{\partial \ln z_w} = \frac{z}{z_w}. \\\]

\
`raw`` ``<-`` `[`pg_unconstrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)``)`\
`for`` ``(``n`` ``in`` `[`c`](https://rdrr.io/r/base/c.html)`(``"kw"``, ``"Ea"``, ``"zw"``)``)`` ``raw``[[``n``]``]``$``requires_grad_``(``TRUE``)`\
`r`` ``<-`` `[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(`[`pg_constrain`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_unconstrain.md)`(``raw``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``20``)``, ``g``)``[``1``, ``10``]``$``log``(``)`\
`r``$``backward``(``)`\
`# d ln k / d ln parameter`\
[`sapply`](https://rdrr.io/r/base/lapply.html)`(``raw``[`[`c`](https://rdrr.io/r/base/c.html)`(``"kw"``, ``"Ea"``, ``"zw"``)``]``, ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``x``$``grad``)``)`\
`#>        kw        Ea        zw `\
`#> 1.0000000 0.8693819 0.4750000`

## Where next

[`pg_weathering_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)
applies the rate over a time step;
[`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md)
puts it in a whole soil;
[`pg_param_sources()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_sources.md)
says where each default comes from.

## References

- White AF, Blum AE (1995). Effects of climate on chemical weathering in
  watersheds. *Geochimica et Cosmochimica Acta* 59, 1729–1747.
  [doi](https://doi.org/10.1016%2F0016-7037%2895%2900078-E)
- White AF, Blum AE, Bullen TD, et al. (1999). The effect of temperature
  on experimental and natural chemical weathering rates of granitoid
  rocks. *Geochimica et Cosmochimica Acta* 63, 3277–3291.
  [doi](https://doi.org/10.1016%2FS0016-7037%2899%2900250-1)
