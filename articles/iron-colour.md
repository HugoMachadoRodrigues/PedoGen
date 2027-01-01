# Iron oxides and soil colour

Old soils redden. Weathering frees the iron of primary minerals, which
precipitates as oxides: goethite (yellowish brown) and hematite (red).
Hematite is favoured by warmth and dryness and forms slowly, so the hue
of a soil records its climate and its age.

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`

Processes covered: `"iron_oxides"`, read through
[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
(dithionite Fe, hematite, goethite, redness and Munsell hue), and the
opt-in `"colour"` (Munsell value and chroma,
[`pg_munsell()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md))
and `"redox"` (reduction under a water table and redox concentrations,
[`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md),
[`pg_redox_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_redox_operator.md)).

## Iron from weathering

With `processes = "iron_oxides"`, a mass share \\(y\_\mathrm{fe}\\) of
the weathered primary minerals stays as iron oxides \\(F_o\\) (kg Fe
m⁻³) instead of leaving in solution (default 0.03, the iron of a
granite; up to about 0.08 for a basalt). Two more pools of iron can be
given in the initial state: the iron of resistant minerals (magnetite,
ilmenite) \\(F_p\\), and the iron of fast-weathering ones (volcanic
glass, olivine, pyroxene) \\(F_g\\). Both turn into oxides in proportion
to the weathering rate \\(k_w\\) of the bulk primary minerals, exactly
over a step:

\\\[ F_p^{n+1} = F_p^n\\,e^{-r\_\mathrm{fe}\\,k_w\\,\Delta t}, \qquad
F_g^{n+1} = F_g^n\\,e^{-r\_\mathrm{fg}\\,k_w\\,\Delta t}, \\\]

\\\[ \frac{dF_o}{dt} = y\_\mathrm{fe}\\,k_w P + r\_\mathrm{fe}\\,k_w
F_p + r\_\mathrm{fg}\\,k_w F_g . \\\]

Iron oxides coat clay, so illuviation carries them, but they also coat
silt and sand and cement aggregates: only a share \\(f\_\mathrm{mo}\\)
(default 0.35) moves with the mobilised clay. Bioturbation mixes all
three pools. Dithionite-extractable iron is \\(\mathrm{Fe_d} =
100\\,F_o/\rho\\) (%).

## Hematite or goethite

Hematite is favoured by warmth and dryness (Schwertmann 1985). Its share
of the oxides at temperature \\(T\\) and percolation \\(q\\) is
logistic, and it ripens with the soil age \\(t\\), because hematite
forms slowly from ferrihydrite and at the expense of goethite:

\\\[ f\_\mathrm{hm} = \frac{1 - e^{-t/\tau\_\mathrm{hm}}}{1 +
\exp\\!\left\[-\left(\dfrac{T - T\_\mathrm{hm}}{3} - h_q
\ln\dfrac{q}{q\_\mathrm{ref}}\right)\right\]} . \\\]

The defaults, calibrated on the observed hue and dithionite Fe of the
USGS chronosequences, are \\(T\_\mathrm{hm}\\) = 14 °C,
\\(\tau\_\mathrm{hm}\\) = 300 kyr and \\(h_q\\) = 0 (these western US
sites do not support a dryness effect: their warm sites are also their
dry ones).

![Figure 1. Hematite needs warmth, and then
time.](iron-colour_files/figure-html/fhm-1.png)

Figure 1. Hematite needs warmth, and then time.

## From oxides to hue

A few per mille of hematite redden a soil (Torrent et al. 1983);
goethite reddens far less. The redness is hematite plus
\\(w\_\mathrm{gt}\\) = 0.08 times goethite, as % Fe₂O₃ of the fine
earth, and the moist Munsell hue follows:

\\\[ R = \mathrm{Fe_2O_3}\\,\left\[f\_\mathrm{hm} +
w\_\mathrm{gt}\\,(1 - f\_\mathrm{hm})\right\], \qquad \mathrm{Fe_2O_3} =
1.43\\,\mathrm{Fe_d} . \\\]

| Redness (% Fe₂O₃) | Hue   |
|:------------------|:------|
| below 0.3         | 10YR  |
| 0.3 to 0.7        | 7.5YR |
| 0.7 to 1.5        | 5YR   |
| 1.5 to 5          | 2.5YR |
| 5 and above       | 10R   |

From redness to Munsell hue. {.table .table .pedo}

Value and chroma come from the opt-in process `"colour"` (see [Value and
chroma](#value-and-chroma)).

## Hue across climate and age

Twenty-five profiles in one batch: five temperatures by five ages, a
parent material rich in weatherable minerals.

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`temps`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``5``, ``10``, ``15``, ``20``, ``25``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e3``, ``1e4``, ``1e5``, ``3e5``, ``1e6``)`\
`B`` ``<-`` `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)`` ``*`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`\
`sim`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``yfe ``=`` ``0.04``, kd ``=`` ``5e-5``, phi ``=`` ``5``, B ``=`` ``B``)``, ``g``,`\
`                   years ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``ages``, `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)``)``, steps ``=`` ``150``,`\
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``temps``, each ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)``)``,`\
`                                        perc ``=`` ``0.4``, B ``=`` ``B``)``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``800``, B ``=`` ``B``)``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"iron_oxides"``,`\
`                                 ``"illuviation"``, ``"bioturbation"``)``)`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`reddest`` ``<-`` `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`split`](https://rdrr.io/r/base/split.html)`(``h``, ``h``$``id``)``, ``function``(``d``)`` ``d``[`[`which.max`](https://rdrr.io/r/base/which.min.html)`(``d``$``redness_pct``)``, ``]``)`\
`reddest`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, ``reddest``)`

![Figure 2. Red soils are warm and old: hue of the reddest layer of 25
profiles.](iron-colour_files/figure-html/chart-plot-1.png)

Figure 2. Red soils are warm and old: hue of the reddest layer of 25
profiles.

The coldest profiles stay yellowish brown (10YR to 7.5YR): their oxides
are mostly goethite. The warm ones redden once enough iron has been
freed and the hematite has ripened, which takes hundreds of thousands of
years. Within a profile of the 20 °C row, iron accumulates where
weathering is fastest, near the surface, and illuviation carries a share
of it into the Bt:

![Figure 3. The 20 °C profiles: iron, redness and clay with
age.](iron-colour_files/figure-html/profiles-1.png)

Figure 3. The 20 °C profiles: iron, redness and clay with age.

## Measured colours of the USGS chronosequences

The calibration data ship with the package (Rogness et al. 2024). Each
measured horizon below is drawn in its own moist Munsell colour:

\
`hz`` ``<-`` `[`merge`](https://rdrr.io/r/base/merge.html)`(``usgs1590_horizons``,`\
`            ``usgs1590_profiles``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"profile_id"``, ``"chronosequence"``, ``"age"``)``]``)`\
`hz`` ``<-`` ``hz``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``hz``$``fe_dith``)`` ``&`` ``hz``$``fe_dith`` ``>`` ``0`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``hz``$``hue_moist``)`` ``&`\
`           ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``hz``$``value_moist``)`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``hz``$``chroma_moist``)``, ``]`\
`hz``$``colour`` ``<-`` ``aqp``::`[`munsell2rgb`](https://ncss-tech.github.io/aqp/reference/munsell2rgb.html)`(``hz``$``hue_moist``, ``hz``$``value_moist``, ``hz``$``chroma_moist``)`

![Figure 4. The oldest soil of each site holds the most
iron.](iron-colour_files/figure-html/observed-plot-1.png)

Figure 4. The oldest soil of each site holds the most iron.

Calibrating \\(T\_\mathrm{hm}\\), \\(\tau\_\mathrm{hm}\\) and
\\(w\_\mathrm{gt}\\) on these horizons brought the hue error, on
measured Fe, from 1.69 hue steps (hematite alone, no ripening) to 0.85
over 362 horizons:

| Site | Hematite alone, no ripening | Goethite weight and ripening | Held out |
|:---|---:|---:|---:|
| Honcut | 2.00 | 0.64 | 0.79 |
| Merced | 1.63 | 0.99 | 1.27 |
| Cowlitz River | 2.73 | 1.69 | 1.69 |
| Ventura | 0.38 | 0.49 |  |
| Colorado alpine | 0.73 | 0.73 |  |
| All 362 horizons | 1.69 | 0.85 |  |

Hue error by site (hue steps). {.table .table .pedo}

The goethite weight alone brings the error of all horizons to 1.51; the
ripening of hematite does the rest. Source:
`design/m6-calibration-results.md` in the repository.

## Value and chroma

With `processes = "colour"`, the moist Munsell value and chroma are
computed from the simulated organic carbon \\(OC\\) (% of the fine
earth) and iron oxides \\(Fe\\) (% Fe₂O₃). Organic matter darkens a soil
and masks the colour of its oxides; the oxides darken it a little and
give it its chroma, hematite more than goethite:

\\\[ V = v\_\mathrm{dark} + (v\_\mathrm{light} -
v\_\mathrm{dark})\\,e^{-OC/oc_v}\\,e^{-Fe/fe_v}, \\\]

\\\[ C = c\_\mathrm{dark} + \left\[c\_\mathrm{grey} +
c\_\mathrm{fe}\left(1 - e^{-Fe/fe_c}\right)(1 +
a\_\mathrm{red}\\,\rho) - c\_\mathrm{dark}\right\] e^{-OC/oc_c} . \\\]

The form of the oxides \\(\rho\\) (0 at 10YR, 1 at 10R) comes from the
redness \\(R\\) of the hue relation, \\(\rho = \min(1, \max(0,
\ln(R/0.3) / \ln(5/0.3)))\\). A matrix with neither oxides nor organic
matter has chroma \\(c\_\mathrm{grey}\\) = 1: it is gleyed. Value and
chroma are diagnostic, like the hue: no state, a differentiable function
of the state
([`pg_munsell()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md)).
[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
reports them as `value_moist` and `chroma_moist`, and rounded to the
chips of the charts as `munsell_value_moist` and `munsell_chroma_moist`.

The nine coefficients were fitted on the 306 non-calcareous horizons of
five USGS chronosequences with measured moist colour, organic carbon and
dithionite iron. The value error is 0.60 units (sd of the data 0.75) and
the chroma error 0.92 (sd 1.41). On the simulated chronosequences, from
simulated carbon and iron, they are 0.67 and 0.94: most of the error is
the relation’s. Calcite, sand grains and bleaching lighten a soil, which
the relation does not represent.

![Figure 5. Organic matter darkens a soil and masks the colour of its
oxides.](iron-colour_files/figure-html/munsell-1.png)

Figure 5. Organic matter darkens a soil and masks the colour of its
oxides.

All three are for goethite (10YR, \\(\rho\\) = 0).

## Redox and iron redistribution

Under a water table, microbes respiring fresh organic matter reduce the
iron oxides. The Fe(II) they free is mobile: it moves with the water and
precipitates again where the soil is aerated, as mottles and nodules, or
leaves with the groundwater. The matrix is depleted of its iron and
turns grey, the redoximorphic features of hydric soils.

The opt-in process `"redox"` needs `"iron_oxides"` and a water table in
the forcing: `pg_forcing(wt = , wt_amp = )` gives its mean depth
\\(z_w\\) and the half-range \\(a\\) of its yearly oscillation (m). A
layer at depth \\(z\\) is saturated for the share of the year

\\\[ s(z) = \frac{1}{2} +
\frac{1}{\pi}\\,\arcsin\\!\left(\min\\!\left(1, \max\\!\left(-1,
\frac{z - z_w}{a}\right)\right)\right) \\\]

([`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md));
a perched water table stands on a slowly permeable layer at `wt_base`,
below which \\(s = 0\\). In the saturated part of the year the oxides
are reduced at the rate

\\\[ r = k\_\mathrm{red}\\,A(T)\\,s\\,\frac{I}{I + oc\_\mathrm{red}},
\\\]

with \\(A(T)\\) the Arrhenius factor of weathering and \\(I\\) the
carbon input of the layer (kg C m⁻³ yr⁻¹). Fe(II) moves down with the
percolating water (velocity \\(q/r\_\mathrm{fe}\\)), spreads by
dispersion (\\(d\_\mathrm{fe}\\)), is oxidised where the soil is aerated
(rate \\(k\_\mathrm{ox}(1 - s)\\)) and leaves with flowing groundwater
(\\(k\_\mathrm{lat}\\,s\\)) or through the base. It lives days to
months, so within a step its transport is at steady state: a source
\\(M\\) gives \\(K c = M\\), with \\(K\\) the tridiagonal
transport-reaction operator. The oxides then follow a linear system,

\\\[ \frac{dF_o}{dt} = Q\\,F_o, \qquad Q =
\left(\mathrm{diag}\\!\left(k\_\mathrm{ox}(1 - s)\right) K^{-1} -
I\right) \mathrm{diag}(r), \\\]

integrated exactly over a step, \\(F_o(t + \Delta t) = e^{Q \Delta t}
F_o(t)\\)
([`pg_redox_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_redox_operator.md)).
\\(Q\\) has non-negative entries off the diagonal and columns summing to
at most 0, so the oxides stay non-negative and the result does not
depend on the step. The redeposited oxides are a new state \\(F_m\\), a
part of \\(F_o\\): the matrix oxides (\\(F_o - F_m\\)) are only reduced,
and everything redeposited goes to \\(F_m\\).
[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
reports `iron_conc` (Fe in concentrations) and `redox_conc_pct` (its
share of the oxides), and the hue, value and chroma are those of the
matrix. The iron that leaves is the budget `iron_lost`.

A hydrosequence of four profiles, 10 kyr old, with an inherited 1 % of
iron oxides and the mean water table at 0.3, 0.6, 1 and 5 m:

\
`g`` ``<-`` `[`pg_grid`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_grid.md)`(``2``, ``0.05``)`\
`wt`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.3``, ``0.6``, ``1``, ``5``)`\
`start`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``150``, primary ``=`` ``400``, B ``=`` ``4``)`\
`start``$``Fo`` ``<-`` ``torch``::`[`torch_full`](https://torch.mlverse.org/docs/reference/torch_full.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``g``$``n``)``, ``14``, dtype ``=`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)``)`\
`climate`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``12``, perc ``=`` ``0.25``, prec ``=`` ``0.8``, wt ``=`` ``wt``, wt_amp ``=`` ``0.4``,`\
`                      B ``=`` ``4``)`\
`sim_r`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` ``4``)``, ``g``, years ``=`` ``1e4``, steps ``=`` ``50``, forcing ``=`` ``climate``,`\
`                     state ``=`` ``start``,`\
`                     processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"iron_oxides"``,`\
`                                   ``"illuviation"``, ``"redox"``, ``"bioturbation"``,`\
`                                   ``"colour"``)``)`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim_r``, spc ``=`` ``FALSE``)`\
`saturated`` ``<-`` `[`pg_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)`(``climate``, ``g``)`

![Figure 6. The shallower the water table, the more of the matrix turns
grey.](iron-colour_files/figure-html/redox-plot-1.png)

Figure 6. The shallower the water table, the more of the matrix turns
grey.

A matrix chroma of 2 or less (dashed) reads as grey. With the water
table at 0.3 and 0.6 m, the matrix is grey where the soil is both
saturated and rooted, and nearly all its oxides are in concentrations.
At 1 m the concentrations form in the zone where the water table moves,
and the matrix keeps some colour. At 5 m nothing changes. The defaults
are chosen, not fitted: none of the calibration chronosequences is
gleyed. Two limits: the electron donor is the fresh carbon input only,
so a subsoil saturated all year but without roots keeps its oxides; and
the water table is a forcing, not computed from the water balance.

## Parameters of this vignette

| Name | Meaning | Process | Default | Unit |
|:---|:---|:---|---:|:---|
| `yfe` | Iron (as Fe) released per kg of weathered primary minerals, kept as oxides | iron oxides | 0.03 | – |
| `rfe` | Weathering rate of the resistant iron minerals (Fp), relative to the bulk primary minerals | iron oxides | 1 | – |
| `rfg` | Weathering rate of the fast iron minerals (Fg: volcanic glass, olivine, pyroxene), relative to the bulk primary minerals | iron oxides | 10 | – |
| `fmo` | Share of the iron oxides that moves with the mobilised clay (relative to the clay’s mobile fraction) | iron oxides | 0.35 | – |
| `t_hm` | Temperature at which hematite and goethite are equally likely at reference percolation | iron oxides | 14 | °C |
| `hm_perc` | Weight of log(percolation / reference) against hematite (drier soils redder) | iron oxides | 0 | – |
| `w_gt` | Reddening power of goethite relative to hematite (per unit Fe₂O₃), for the Munsell hue | iron oxides | 0.08 | – |
| `tau_hm` | Time scale over which the iron oxides ripen to hematite (ferrihydrite and goethite give way to it) | iron oxides | 300000 | yr |
| `v_dark` | Munsell value (moist) of a horizon rich in organic matter | colour | 2.36 | – |
| `v_light` | Munsell value (moist) of the mineral matrix without organic matter or iron oxides | colour | 4.42 | – |
| `oc_v` | Organic carbon (% of the fine earth) that darkens the value by a factor e towards v_dark | colour | 1.78 | % |
| `fe_v` | Iron oxides (% Fe₂O₃ of the fine earth) that darken the value by a factor e | colour | 7.95 | % |
| `c_grey` | Munsell chroma (moist) of a matrix without iron oxides or organic matter (gleyed) | colour | 1 | – |
| `c_dark` | Munsell chroma (moist) of a horizon rich in organic matter | colour | 2.21 | – |
| `c_fe` | Chroma given by abundant yellow-brown (goethitic) iron oxides | colour | 2.98 | – |
| `fe_c` | Iron oxides (% Fe₂O₃ of the fine earth) at which their chroma is reached to 1 - 1/e | colour | 0.332 | % |
| `oc_c` | Organic carbon (% of the fine earth) that masks the chroma of the oxides by a factor e | colour | 1.04 | % |
| `a_red` | Extra chroma of red (hematitic, 10R) oxides relative to yellow-brown ones | colour | 1.01 | – |
| `k_red` | Reduction rate of iron oxides in a saturated layer with ample fresh carbon, at 10 °C | redox | 0.001 | yr⁻¹ |
| `oc_red` | Carbon input at which iron reduction is half its maximum | redox | 0.01 | kg C m⁻³ yr⁻¹ |
| `k_ox` | Oxidation rate of ferrous iron in aerated soil | redox | 10 | yr⁻¹ |
| `d_fe` | Dispersion of ferrous iron in the soil water | redox | 0.01 | m² yr⁻¹ |
| `r_fe` | Retardation of ferrous iron relative to the percolating water (water content times sorption) | redox | 30 | – |
| `k_lat` | Export of ferrous iron by flowing groundwater from a saturated layer | redox | 0.01 | yr⁻¹ |

Defaults and units. {.table .table .pedo}

## References

- Rogness NP, Creamer CA, Harden JW, et al. (2024). Soil data release of
  U.S. Geological Survey Bulletin 1590, collected across the Western
  United States between 1975 and 1983. *U.S. Geological Survey data
  release*. [doi](https://doi.org/10.5066%2FP1LNNTHH)
- Schwertmann U (1985). The effect of pedogenic environments on iron
  oxide minerals. *Advances in Soil Science* 1, 171–200.
  [doi](https://doi.org/10.1007%2F978-1-4612-5046-3_5)
- Torrent J, Schwertmann U, Fechter H, Alférez F (1983). Quantitative
  relationships between soil color and hematite content. *Soil Science*
  136, 354–358.
  [doi](https://doi.org/10.1097%2F00010694-198312000-00004)
