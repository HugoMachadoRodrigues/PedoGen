# Soils on a hillslope: the catena

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``, ``"#56B4E9"``)`

Functions covered:
[`pg_catena()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena.md),
[`pg_catena_water()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)
and the opt-in process `"catena"` of
[`pg_simulate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md).

Soils of one hillslope differ by their position. Water drains from the
summit and the shoulder through the soil to the foot of the slope, and
carries bases with it; soil creeps downslope, thinning the upper
profiles and burying the lower ones. Milne called such a sequence a
catena. With `processes = "catena"`, the profiles of a batch are no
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
percolation \\(q_b\\) over its length plus what it receives from
upslope, leaves as interflow to its receiver; the rest percolates. The
share rises with the gradient:

\\\[ f_b = f\_\mathrm{lat}\\,\frac{S_b}{S_b + 0.1} . \\\]

The lateral flow per unit contour (m² yr⁻¹) is then

\\\[ Q = \mathrm{diag}(f)\left(q \circ L + R\\,Q\right), \\\]

one lower-triangular solve because receivers lie further down
([`pg_catena_water()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)).
The percolation of each profile becomes \\((q_b L_b + (RQ)\_b)(1 -
f_b)/L_b\\) and replaces `perc` in the forcing of every other process:

\
`w`` ``<-`` `[`pg_catena_water`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_catena_water.md)`(``ct``, `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``5``)``, `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``perc ``=`` ``0.25``, B ``=`` ``5``)``)`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``slope ``=`` ``ct``$``slope``, percolation_mm ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``1000`` ``*`` ``num``(``w``$``perc``)``)``,`\
`           lateral_m2_yr ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``num``(``w``$``lateral``)``, ``2``)``)`\
`#>   slope percolation_mm lateral_m2_yr`\
`#> 1  0.02            238          0.25`\
`#> 2  0.15            215          0.94`\
`#> 3  0.25            234          1.27`\
`#> 4  0.10            267          0.94`\
`#> 5  0.02            282          0.30`

Water leaves the steep backslope and percolates through the flat foot of
the slope, which receives more than the 250 mm of its own rain.

## Lateral bases

Interflow carries exchangeable bases at the concentration \\(c_b\\) of
the soil water (the biocycling parameter `cb`), from layers weighted by
\\(\ell(z) = e^{-z/z\_\mathrm{lat}}\\) (normalised over the column). A
layer loses bases at the rate

\\\[ a(z) = \frac{Q\\,c_b\\,\ell(z)}{L\\,\mathrm{CEC}(z)} \\\]

and the same layer of its receiver gains them. The step is backward
Euler in each layer, solved over the chain as one batch of triangular
systems; sodium moves `s_na` times faster. The foot of the slope
exports, the budget `bases_lateral` (molc m⁻²).

## Soil creep

Soil moves downslope with a volumetric flux per unit contour
\\(k\_\mathrm{creep}\\,S\\) (m² yr⁻¹), linear in the gradient,
distributed over depth as \\(e^{-z/z\_\mathrm{creep}}\\). Over a step,
each layer of a profile loses a volume \\(v\\,\Delta t / L\\) and the
same layer of its receiver gains it, so layers thin or thicken; they are
then remapped conservatively onto the fixed grid. Every state variable
moves with the soil. A column that thins draws fresh parent material
from below (`soil_produced`), one that thickens buries material below
its base (`soil_buried`), and the foot exports (`soil_exported`), all in
kg m⁻² of primary minerals and clay. Sub-steps keep the share of a layer
moved in one step at most 0.5.

## A hillslope over 10 000 years

Five profiles of 20 m, from a 2 % summit to a 25 % backslope and a 2 %
toeslope. The water table rises from 5 m under the summit to 0.4 m under
the toeslope, so the redox and colour processes of
[`vignette("iron-colour")`](https://hugomachadorodrigues.github.io/PedoGen/articles/iron-colour.md)
gley the foot of the slope.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`B`` ``<-`` ``5`\
`st`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``150``, primary ``=`` ``400``, B ``=`` ``B``)`\
`st``$``Fo`` ``<-`` ``torch``::`[`torch_full`](https://torch.mlverse.org/docs/reference/torch_full.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``B``, ``g``$``n``)``, ``14``, dtype ``=`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)``)`` ``# 1 % Fe`\
`fc`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``12``, perc ``=`` ``0.25``, prec ``=`` ``0.8``, B ``=`` ``B``, wt ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``5``, ``5``, ``3``, ``1``, ``0.4``)``, wt_amp ``=`` ``0.3``)`\
`proc`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"iron_oxides"``, ``"illuviation"``, ``"leaching"``, ``"redox"``,`\
`          ``"bioturbation"``, ``"colour"``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``B``, cb ``=`` ``0.1``)`\
`hill`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``1e4``, steps ``=`` ``50``, forcing ``=`` ``fc``, state ``=`` ``st``,`\
`                    processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``proc``, ``"catena"``)``, catena ``=`` ``ct``)`\
`flat`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(``p``, ``g``, years ``=`` ``1e4``, steps ``=`` ``50``, forcing ``=`` ``fc``, state ``=`` ``st``, processes ``=`` ``proc``)`\
`bases`` ``<-`` ``function``(``s``)`` ``num``(``s``$``state``$``Bx``$``sum``(``dim ``=`` ``2``)``)`` ``*`` ``g``$``dz`\
[`data.frame`](https://rdrr.io/r/base/data.frame.html)`(``position ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"summit"``, ``"shoulder"``, ``"backslope"``, ``"footslope"``, ``"toeslope"``)``,`\
`           percolation_mm ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``1000`` ``*`` ``num``(``hill``$``forcing``$``perc``)``)``,`\
`           produced_kg_m2 ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``num``(``hill``$``soil_produced``)``)``,`\
`           buried_kg_m2 ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``num``(``hill``$``soil_buried``)``)``,`\
`           bases_molc_m2 ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``bases``(``hill``)``)``, bases_alone_molc_m2 ``=`` `[`round`](https://rdrr.io/r/base/Round.html)`(``bases``(``flat``)``)``)`\
`#>    position percolation_mm produced_kg_m2 buried_kg_m2 bases_molc_m2`\
`#> 1    summit            238             16            0            60`\
`#> 2  shoulder            215            107            0            65`\
`#> 3 backslope            234             82            0            62`\
`#> 4 footslope            267              0          123            56`\
`#> 5  toeslope            282              0           66            54`\
`#>   bases_alone_molc_m2`\
`#> 1                  58`\
`#> 2                  58`\
`#> 3                  58`\
`#> 4                  58`\
`#> 5                  58`

The summit, shoulder and backslope lose soil to creep and draw it from
the parent material below; the footslope and toeslope bury what they
receive. The exchangeable bases follow the water that percolates: the
upper slope, which loses part of its water to interflow, keeps more
bases than the same profile simulated alone, and the foot of the slope,
which percolates more, keeps fewer. What the foot receives laterally
does not make up for it.

\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``hill``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"clay_pct"``, ``"redox_conc_pct"``, ``"chroma_moist"``)``,`\
`     labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"summit"``, ``"shoulder"``, ``"backslope"``, ``"footslope"``, ``"toeslope"``)``)`

![Figure 1. Clay, iron oxides in redox concentrations and moist chroma
down the hillslope. The toeslope, over a shallow water table, has a grey
matrix with its iron in
concentrations.](hillslope_files/figure-html/profiles-1.png)

Figure 1. Clay, iron oxides in redox concentrations and moist chroma
down the hillslope. The toeslope, over a shallow water table, has a grey
matrix with its iron in concentrations.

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

## Parameters of this vignette

| name | default | unit | description |
|:---|---:|:---|:---|
| k_creep | 0.003 | m2 yr-1 | Soil creep coefficient: soil flux per unit gradient |
| z_creep | 0.200 | m | e-folding depth of the creep velocity |
| f_lat | 0.300 | \- | Share of the water entering a profile that flows laterally to the one below |
| z_lat | 0.500 | m | e-folding depth of the lateral flow |

## References

Milne, G. (1935). Some suggested units of classification and mapping,
particularly for East African soils. Soil Research 4, 183-198.
