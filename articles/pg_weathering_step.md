# pg_weathering_step(): primary minerals into clay

**In one line.** Weathers the primary minerals over a time step, turns a
fixed share of them into clay and sends the rest away in solution.

\
`w`` ``<-`` `[`pg_weathering_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)`(``P``, ``Cl``, ``rate``, ``p``, ``dt``)`\
`w``$``P``; ``w``$``Cl``          ``# minerals and clay after the step, [profiles, layers], kg/m3`\
`w``$``dissolved``        ``# lost in solution during the step`\
`w``$``weathered``        ``# all that weathered: new clay plus dissolved`

## The equations

\\\[ \frac{dP}{dt} = -k\\,P, \qquad \frac{dC}{dt} = y\\,k\\,P, \qquad
\frac{dS}{dt} = (1-y)\\,k\\,P . \\\]

With \\(k\\) constant over the step, the solution is exact:

\\\[ P_1 = P_0\\,e^{-k\Delta t}, \qquad C_1 = C_0 + y\\,(P_0-P_1),
\qquad S_1 = (1-y)\\,(P_0-P_1). \\\]

| Symbol | Meaning | Unit | Default |
|:---|:---|:---|:---|
| \\(y\\) | share of the weathered mass that becomes clay | 0 to 1 | 0.5 |
| \\(k\\) | weathering rate of each layer | yr⁻¹ | from [`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md) |
| \\(P\\), \\(C\\) | primary minerals and clay | kg m⁻³ | state |
| \\(S\\) | mass lost in solution during the step | kg m⁻³ | computed |

Symbols. {.table .table .pedo}

**Two half steps are one step.** Write \\(h=\Delta t/2\\). After the
first half \\(P_h=P_0e^{-kh}\\), and after the second

\\\[ \begin{aligned} P_1 &= P_h\\,e^{-kh} = P_0\\,e^{-2kh} =
P_0\\,e^{-k\Delta t},\\\\ C_1 &= C_0 + y\\,(P_0-P_h) + y\\,(P_h-P_1) =
C_0 + y\\,(P_0-P_1). \end{aligned} \\\]

The same holds for \\(S\\) and, by induction, for any division of the
step. The step length changes nothing in this process.

## What it looks like

![The surface layer at 15 °C: where the minerals go, and one step to get
there.](pg_weathering_step_files/figure-html/figure-1.png)

The surface layer at 15 °C: where the minerals go, and one step to get
there.

## In numbers

What a warmer soil does with 400 kg m⁻³ of primary minerals in its
surface layer:

| Age | Temperature (°C) | Minerals left (%) | New clay (kg m⁻³) | Dissolved (kg m⁻³) |
|:---|---:|---:|---:|---:|
| 10 kyr | 5 | 88.4 | 23.2 | 23.2 |
| 10 kyr | 15 | 73.8 | 52.4 | 52.4 |
| 10 kyr | 25 | 49.5 | 101.0 | 101.0 |
| 100 kyr | 5 | 29.1 | 141.8 | 141.8 |
| 100 kyr | 15 | 4.8 | 190.4 | 190.4 |
| 100 kyr | 25 | 0.1 | 199.8 | 199.8 |
| 1 Myr | 5 | 0.0 | 200.0 | 200.0 |
| 1 Myr | 15 | 0.0 | 200.0 | 200.0 |
| 1 Myr | 25 | 0.0 | 200.0 | 200.0 |

One step to three ages, surface layer. {.table .table .pedo}

## Checked

| Check                                        |    Result |
|:---------------------------------------------|----------:|
| Two half steps against one, minerals         |   4.4e-16 |
| Two half steps against one, clay             |   2.2e-16 |
| Two half steps against one, solution         |   4.4e-16 |
| 500 steps of 100 years against one of 50 000 |   2.6e-14 |
| Mass, \\(P+C+S\\) before and after           |   2.2e-16 |
| Minerals left after \\(\ln 2/k\\) (%)        | 50.000000 |

Numerical checks. {.table .table .pedo}

## Try it

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``1``, ``0.25``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`s`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``400``)`\
`rate`` ``<-`` `[`pg_weathering_rate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)`(``p``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``15``)``, ``g``)`\
`w`` ``<-`` `[`pg_weathering_step`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_step.md)`(``s``$``P``, ``s``$``Cl``, ``rate``, ``p``, dt ``=`` ``50000``)`\
[`round`](https://rdrr.io/r/base/Round.html)`(`[`sapply`](https://rdrr.io/r/base/lapply.html)`(``w``, ``as.numeric``)``, ``1``)``   ``# one row per layer, kg per m3`\
`#>          P    Cl dissolved weathered`\
`#> [1,] 101.3 199.3     149.3     298.7`\
`#> [2,] 137.3 181.4     131.4     262.7`\
`#> [3,] 173.9 163.0     113.0     226.1`\
`#> [4,] 209.1 145.5      95.5     190.9`

## Limits

The layers keep their thickness when mass leaves in solution: there is
no collapse. Brimhall and Dietrich (1987) show how strain enters such a
mass balance. In a whole soil the clay also moves, and taking the two
processes in turn does make the result depend a little on the step.

## Where next

[`pg_weathering_rate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_weathering_rate.md)
gives the rate and
[`pg_illuviation_step()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_illuviation_step.md)
moves the clay formed; see
[`vignette("weathering-clay")`](https://hugomachadorodrigues.github.io/PedoGen/articles/weathering-clay.md).

## References

- Brimhall GH, Dietrich WE (1987). Constitutive mass balance relations
  between chemical composition, volume, density, porosity, and strain in
  metasomatic hydrochemical systems. *Geochimica et Cosmochimica Acta*
  51, 567–587. [doi](https://doi.org/10.1016%2F0016-7037%2887%2990070-6)
