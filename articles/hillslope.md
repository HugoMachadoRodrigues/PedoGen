# Soils on a hillslope: the catena

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`# a tensor as an R vector`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``$``cpu``(``)``)``)`

Functions covered:
[`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md),
[`pg_catena_water()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)
and the opt-in process `"catena"` of
[`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

Soils of one hillslope differ by their position. Water drains from the
summit and the shoulder through the soil to the foot of the slope, and
carries bases with it; soil creeps downslope, thinning the upper
profiles and burying the lower ones. Milne (1935) called such a sequence
a catena. With `processes = "catena"`, the profiles of a batch are no
longer independent: they are chained down a hillslope and exchange
water, bases and soil.

## The hillslope

[`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)
describes the chain. Profile \\(b\\) has a length \\(L_b\\) along the
slope (m), a gradient \\(S_b\\) (m m⁻¹) and a receiver, the profile it
drains to: by default the next one, and none at the foot. Several
profiles may drain to the same receiver, which must lie further down.
The receiver matrix \\(R\\) has \\(R\_{bd} = 1\\) when \\(d\\) drains to
\\(b\\).

\
`ct`` ``<-`` `[`pg_catena`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md)`(``length ``=`` ``20``, slope ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.02``, ``0.15``, ``0.25``, ``0.10``, ``0.02``)``)`\
`ct`\
`#> <pg_catena> 5 profile(s), 1 foot(s)`\
`#>   profile length slope receiver`\
`#> 1       1     20  0.02        2`\
`#> 2       2     20  0.15        3`\
`#> 3       3     20  0.25        4`\
`#> 4       4     20  0.10        5`\
`#> 5       5     20  0.02       NA`

All profiles of a catena have the same age. Three couplings link them,
all conservative and differentiable.

## Lateral water

A share of the water that reaches the base of a profile, its own
percolation \\(q_b\\) (m yr⁻¹) over its length plus what it receives
from upslope, leaves as interflow to its receiver; the rest percolates.
The share rises with the gradient:

\\\[ f_b = f\_\mathrm{lat}\\,\frac{S_b}{S_b + 0.1} . \\\]

The lateral flow per unit contour (m² yr⁻¹) is then

\\\[ Q = \mathrm{diag}(f)\left(q \circ L + R\\,Q\right), \\\]

one lower-triangular solve because receivers lie further down
([`pg_catena_water()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)).
The percolation of each profile becomes

\\\[ q'\_b = \frac{\left(q_b L_b + (RQ)\_b\right)(1 - f_b)}{L_b} \\\]

and replaces `perc` in the forcing of every other process:

\
`w`` ``<-`` `[`pg_catena_water`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)`(``ct``, `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``5``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.25``, B ``=`` ``5``)``)`

| Position  | Gradient (%) | Percolation (mm yr⁻¹) | Lateral flow out (m² yr⁻¹) |
|:----------|-------------:|----------------------:|---------------------------:|
| summit    |            2 |                   238 |                       0.25 |
| shoulder  |           15 |                   215 |                       0.94 |
| backslope |           25 |                   234 |                       1.27 |
| footslope |           10 |                   267 |                       0.94 |
| toeslope  |            2 |                   282 |                       0.30 |

Water down the hillslope. {.table .table .pedo}

![Figure 1. The hillslope and the water that percolates at each
position.](hillslope_files/figure-html/water-figure-1.png)

Figure 1. The hillslope and the water that percolates at each position.

Water leaves the steep backslope and percolates through the flat foot of
the slope, where more than its own 250 mm drains.

## Lateral bases

Interflow carries exchangeable bases at the concentration \\(c_b\\) of
the soil water (the biocycling parameter `cb`, molc m⁻³), from layers
weighted by \\(\ell(z) = e^{-z/z\_\mathrm{lat}}\\) (normalised over the
column). A layer loses bases at the rate (yr⁻¹)

\\\[ a(z) = \frac{Q\\,c_b\\,\ell(z)}{L\\,\mathrm{CEC}(z)} \\\]

and the same layer of its receiver gains them. The step is backward
Euler in each layer, solved over the chain as one batch of triangular
systems; sodium moves `s_na` times faster. The foot of the slope
exports, the budget `bases_lateral` (molc m⁻²).

## Soil creep

Soil moves downslope with a volumetric flux per unit contour (m² yr⁻¹),
linear in the gradient, distributed over depth:

\\\[ q\_{s,b} = k\_\mathrm{creep}\\,S_b, \qquad v_b(z) =
q\_{s,b}\\,\frac{e^{-z/z\_\mathrm{creep}}}{\Delta z\\,\sum_j
e^{-z_j/z\_\mathrm{creep}}} . \\\]

Over a step, each layer of a profile loses a volume \\(v\\,\Delta t /
L\\) and the same layer of its receiver gains it, so layers thin or
thicken; they are then remapped conservatively onto the fixed grid.
Every state variable moves with the soil. A column that thins draws
fresh parent material from below (`soil_produced`), one that thickens
buries material below its base (`soil_buried`), and the foot exports
(`soil_exported`), all in kg m⁻² of primary minerals and clay. Sub-steps
keep the share of a layer moved in one step at most 0.5.

| Parameter | Meaning | Unit | Default |
|:---|:---|:---|---:|
| `k_creep` | Soil creep coefficient: soil flux per unit gradient | m² yr⁻¹ | 0.003 |
| `z_creep` | e-folding depth of the creep velocity | m | 0.2 |
| `f_lat` | Share of the water entering a profile that flows laterally to the one below | – | 0.3 |
| `z_lat` | e-folding depth of the lateral flow | m | 0.5 |

Parameters of the catena. {.table .table .pedo}

## A hillslope over 10 000 years

Five profiles of 20 m, from a 2 % summit to a 25 % backslope and a 2 %
toeslope. The water table rises from 5 m under the summit to 0.4 m under
the toeslope, so the redox and colour processes of
[`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)
gley the foot of the slope. The same five profiles are also run without
the catena.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`B`` ``<-`` ``5`\
`st`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``150``, primary ``=`` ``400``, B ``=`` ``B``)`\
`f64`` ``<-`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)`\
`st``$``Fo`` ``<-`` ``torch``::`[`torch_full`](https://torch.mlverse.org/docs/reference/torch_full.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``B``, ``g``$``n``)``, ``14``, dtype ``=`` ``f64``)`` ``# 1 % Fe`\
`fc`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``12``, perc ``=`` ``0.25``, prec ``=`` ``0.8``, B ``=`` ``B``,`\
`                 wt ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``5``, ``5``, ``3``, ``1``, ``0.4``)``, wt_amp ``=`` ``0.3``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"iron_oxides"``, ``"illuviation"``, ``"leaching"``, ``"redox"``,`\
`          ``"bioturbation"``, ``"colour"``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``B``, cb ``=`` ``0.1``)`\
`hill`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``1e4``, steps ``=`` ``50``, forcing ``=`` ``fc``, state ``=`` ``st``,`\
`                    processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``proc``, ``"catena"``)``, catena ``=`` ``ct``)`\
`flat`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``1e4``, steps ``=`` ``50``, forcing ``=`` ``fc``, state ``=`` ``st``,`\
`                    processes ``=`` ``proc``)`\
`bases`` ``<-`` ``function``(``s``)`` ``num``(``s``$``state``$``Bx``$``sum``(``dim ``=`` ``2``)``)`` ``*`` ``g``$``dz`

| Position | Percolation (mm yr⁻¹) | Soil produced (kg m⁻²) | Soil buried (kg m⁻²) | Bases (molc m⁻²) | Bases, no catena (molc m⁻²) |
|:---|---:|---:|---:|---:|---:|
| summit | 238 | 16 | 0 | 60 | 58 |
| shoulder | 215 | 107 | 0 | 65 | 58 |
| backslope | 234 | 82 | 0 | 62 | 58 |
| footslope | 267 | 0 | 123 | 56 | 58 |
| toeslope | 282 | 0 | 66 | 54 | 58 |

The five profiles after 10 000 years. {.table .table .pedo}

The summit, shoulder and backslope lose soil to creep and draw it from
the parent material below; the footslope and toeslope bury what they
receive.

![Figure 2. Clay, iron in redox concentrations and moist chroma down the
slope.](hillslope_files/figure-html/profiles-1.png)

Figure 2. Clay, iron in redox concentrations and moist chroma down the
slope.

The toeslope, over a shallow water table, has a grey matrix (low chroma)
between about 55 and 100 cm, and holds much of its iron in
concentrations above about 85 cm. In the footslope the concentrations
lie deeper, around its water table at 1 m.

![Figure 3. Exchangeable bases of each profile, in the catena and on its
own.](hillslope_files/figure-html/bases-1.png)

Figure 3. Exchangeable bases of each profile, in the catena and on its
own.

The exchangeable bases follow the water that percolates: the upper
slope, which loses part of its water to interflow, keeps more bases than
the same profile simulated alone, and the foot of the slope, which
percolates more, keeps fewer. What the foot receives laterally does not
make up for it.

The checks of `design/design.md` (section 4.10.4): the mineral balance
of the hillslope closes to 4e-9 kg per metre of contour, and the carbon
stock of each profile changes by at most 2 %.

## Limits

- The hillslope is a one-dimensional chain: flow does not converge or
  diverge in plan.
- Wash erosion and deposition by overland flow are not represented, and
  creep is linear in the gradient.
- The water table of each profile is a forcing, not computed from the
  lateral water.
- There is no check on measured catenas yet. KSSL records the hillslope
  position for about a quarter of its pedons, which makes one possible.

The arguments are in the articles of
[`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_catena.html)
and
[`pg_catena_water()`](https://hugomachadorodrigues.github.io/PedoGen/articles/pg_catena_water.html).

## References

- Milne G (1935). Some suggested units of classification and mapping,
  particularly for East African soils. *Soil Research* 4, 183–198.
