# Iron oxides and soil colour

\
[`library`](https://rdrr.io/r/base/library.html)`(`[`PedoGen`](https://github.com/HugoMachadoRodrigues/PedoGen)`)`\
`num`` ``<-`` ``function``(``x``)`` `[`as.numeric`](https://rdrr.io/r/base/numeric.html)`(``torch``::`[`as_array`](https://torch.mlverse.org/docs/reference/as_array.html)`(``x``$``detach``(``)``)``)`\
`pal`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"#0072B2"``, ``"#D55E00"``, ``"#009E73"``, ``"#CC79A7"``, ``"#E69F00"``, ``"#56B4E9"``)`

Processes covered: `"iron_oxides"`, read through
[`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)
(dithionite Fe, hematite, goethite, redness and Munsell hue), and the
opt-in `"colour"` (Munsell value and chroma,
[`pg_munsell()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_munsell.md))
and `"redox"` (reduction under a water table and redox concentrations,
[`pg_saturation()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md),
[`pg_redox_operator()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_redox_operator.md)).

Old soils redden. Weathering frees the iron of primary minerals, which
precipitates as oxides: goethite (yellowish brown) and hematite (red).
Hematite is favoured by warmth and dryness and forms slowly, so the hue
of a soil records its climate and its age.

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

Hematite is favoured by warmth and dryness (Schwertmann). Its share of
the oxides at temperature \\(T\\) and percolation \\(q\\) is logistic,
and it ripens with the soil age \\(t\\), because hematite forms slowly
from ferrihydrite and at the expense of goethite:

\\\[ f\_\mathrm{hm} = \frac{1 - e^{-t/\tau\_\mathrm{hm}}}{1 +
\exp\\!\left\[-\left(\dfrac{T - T\_\mathrm{hm}}{3} - h_q
\ln\dfrac{q}{q\_\mathrm{ref}}\right)\right\]} . \\\]

The defaults, calibrated on the observed hue and dithionite Fe of the
USGS chronosequences, are \\(T\_\mathrm{hm}\\) = 14 °C,
\\(\tau\_\mathrm{hm}\\) = 300 kyr and \\(h_q\\) = 0 (these western US
sites do not support a dryness effect: their warm sites are also their
dry ones).

\
`temps`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``-``5``, ``30``, by ``=`` ``0.5``)`\
`ages`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``1e4``, ``1e5``, ``3e5``, ``1e6``)`\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`t_hm`` ``<-`` ``num``(``p``$``t_hm``)``; ``tau`` ``<-`` ``num``(``p``$``tau_hm``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`range`](https://rdrr.io/r/base/range.html)`(``temps``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``1``)``, xlab ``=`` ``"Mean annual temperature (°C)"``,`\
`     ylab ``=`` ``"Hematite share of the oxides"``)`\
`for`` ``(``k`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``ages``)``)`` ``{`\
`  `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``temps``, ``(``1`` ``-`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``ages``[``k``]`` ``/`` ``tau``)``)`` ``/`` ``(``1`` ``+`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``(``temps`` ``-`` ``t_hm``)`` ``/`` ``3``)``)``, lwd ``=`` ``2``, col ``=`` ``pal``[``k``]``)`\
`}`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topleft"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``ages`` ``/`` ``1000``, ``"kyr"``)``, col ``=`` ``pal``[``1``:``4``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`

![Figure 1. Hematite share of the iron oxides against temperature, for
four soil ages.](iron-colour_files/figure-html/fhm-1.png)

Figure 1. Hematite share of the iron oxides against temperature, for
four soil ages.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

## From oxides to hue

A few per mille of hematite redden a soil (Torrent et al. 1983);
goethite reddens far less. The redness is hematite plus
\\(w\_\mathrm{gt}\\) = 0.08 times goethite, as % Fe₂O₃ of the fine
earth, and the moist Munsell hue follows:

| Redness (% Fe₂O₃) | Hue   |
|-------------------|-------|
| \< 0.3            | 10YR  |
| 0.3 - 0.7         | 7.5YR |
| 0.7 - 1.5         | 5YR   |
| 1.5 - 5           | 2.5YR |
| ≥ 5               | 10R   |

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
`                   forcing ``=`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``temps``, each ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)``)``, perc ``=`` ``0.4``, B ``=`` ``B``)``,`\
`                   state ``=`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``50``, primary ``=`` ``800``, B ``=`` ``B``)``,`\
`                   processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"iron_oxides"``, ``"illuviation"``, ``"bioturbation"``)``)`\
`h`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim``, spc ``=`` ``FALSE``)`\
`b`` ``<-`` `[`do.call`](https://rdrr.io/r/base/do.call.html)`(``rbind``, `[`lapply`](https://rdrr.io/r/base/lapply.html)`(`[`split`](https://rdrr.io/r/base/split.html)`(``h``, ``h``$``id``)``, ``function``(``d``)`` ``d``[`[`which.max`](https://rdrr.io/r/base/which.min.html)`(``d``$``redness_pct``)``, ``]``)``)`\
`b``$``temp`` ``<-`` `[`rep`](https://rdrr.io/r/base/rep.html)`(``temps``, each ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)``)`\
`hues`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"10YR"``, ``"7.5YR"``, ``"5YR"``, ``"2.5YR"``, ``"10R"``)`\
`hex`` ``<-`` ``if`` ``(``has_aqp``)`` ``{`\
`  ``aqp``::`[`munsell2rgb`](https://ncss-tech.github.io/aqp/reference/munsell2rgb.html)`(``hues``, `[`rep`](https://rdrr.io/r/base/rep.html)`(``4``, ``5``)``, `[`rep`](https://rdrr.io/r/base/rep.html)`(``8``, ``5``)``)`\
`}`` ``else`` ``{`\
`  `[`c`](https://rdrr.io/r/base/c.html)`(``"#855700"``, ``"#8B530F"``, ``"#91501B"``, ``"#964C26"``, ``"#9A4832"``)`\
`}`\
[`names`](https://rdrr.io/r/base/names.html)`(``hex``)`` ``<-`` ``hues`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)`` ``+`` ``0.5``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.5``, `[`length`](https://rdrr.io/r/base/length.html)`(``temps``)`` ``+`` ``0.5``)``, axes ``=`` ``FALSE``,`\
`     xlab ``=`` ``"Age"``, ylab ``=`` ``"Mean annual temperature (°C)"``)`\
`for`` ``(``i`` ``in`` `[`seq_len`](https://rdrr.io/r/base/seq.html)`(`[`nrow`](https://rdrr.io/r/base/nrow.html)`(``b``)``)``)`` ``{`\
`  ``x`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``b``$``age``[``i``]``, ``ages``)``; ``y`` ``<-`` `[`match`](https://rdrr.io/r/base/match.html)`(``b``$``temp``[``i``]``, ``temps``)`\
`  `[`rect`](https://rdrr.io/r/graphics/rect.html)`(``x`` ``-`` ``0.48``, ``y`` ``-`` ``0.48``, ``x`` ``+`` ``0.48``, ``y`` ``+`` ``0.48``, col ``=`` ``hex``[``b``$``munsell_hue_moist``[``i``]``]``, border ``=`` ``"white"``)`\
`  `[`text`](https://rdrr.io/r/graphics/text.html)`(``x``, ``y``, `[`sprintf`](https://rdrr.io/r/base/sprintf.html)`(``"%s\n%.1f %% Fe"``, ``b``$``munsell_hue_moist``[``i``]``, ``b``$``fe_dcb_pct``[``i``]``)``, col ``=`` ``"white"``, cex ``=`` ``0.8``)`\
`}`\
[`axis`](https://rdrr.io/r/graphics/axis.html)`(``1``, at ``=`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``ages``)``, labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"1 kyr"``, ``"10 kyr"``, ``"100 kyr"``, ``"300 kyr"``, ``"1 Myr"``)``, tick ``=`` ``FALSE``)`\
[`axis`](https://rdrr.io/r/graphics/axis.html)`(``2``, at ``=`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``temps``)``, labels ``=`` ``temps``, tick ``=`` ``FALSE``)`

![Figure 2. Simulated moist hue of the reddest layer of each profile,
with its dithionite Fe. Tiles are drawn at value 4 and chroma 8, to show
the hue alone.](iron-colour_files/figure-html/chart-1.png)

Figure 2. Simulated moist hue of the reddest layer of each profile, with
its dithionite Fe. Tiles are drawn at value 4 and chroma 8, to show the
hue alone.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

The cold profiles stay yellowish brown (10YR to 7.5YR): their oxides are
mostly goethite. The warm ones redden once enough iron has been freed
and the hematite has ripened, which takes hundreds of thousands of
years.

\
`idx`` ``<-`` `[`which`](https://rdrr.io/r/base/which.html)`(`[`rep`](https://rdrr.io/r/base/rep.html)`(``temps``, each ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``ages``)``)`` ``==`` ``20``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``sim``, vars ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"fe_dcb_pct"``, ``"redness_pct"``, ``"clay_pct"``)``, profiles ``=`` ``idx``)`

![Figure 3. Dithionite Fe and redness of the 20 °C profiles. Iron
accumulates where weathering is fastest, near the surface; illuviation
carries a share of it into the
Bt.](iron-colour_files/figure-html/profiles-1.png)

Figure 3. Dithionite Fe and redness of the 20 °C profiles. Iron
accumulates where weathering is fastest, near the surface; illuviation
carries a share of it into the Bt.

## Measured colours of the USGS chronosequences

The calibration data ship with the package. Each measured horizon below
is drawn in its own moist Munsell colour:

\
`hz`` ``<-`` `[`merge`](https://rdrr.io/r/base/merge.html)`(``usgs1590_horizons``, ``usgs1590_profiles``[``, `[`c`](https://rdrr.io/r/base/c.html)`(``"profile_id"``, ``"chronosequence"``, ``"age"``)``]``)`\
`hz`` ``<-`` ``hz``[``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``hz``$``fe_dith``)`` ``&`` ``hz``$``fe_dith`` ``>`` ``0`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``hz``$``hue_moist``)`` ``&`\
`           ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``hz``$``value_moist``)`` ``&`` ``!`[`is.na`](https://rdrr.io/r/base/NA.html)`(``hz``$``chroma_moist``)``, ``]`\
`hz``$``col`` ``<-`` ``aqp``::`[`munsell2rgb`](https://ncss-tech.github.io/aqp/reference/munsell2rgb.html)`(``hz``$``hue_moist``, ``hz``$``value_moist``, ``hz``$``chroma_moist``)`\
`#> Warning: non-standard notation in Munsell value, snapping to the nearest available value`\
`#>  consider using getClosestMunsellChip()`\
`#> Warning: non-standard notation in Munsell chroma, snapping to the nearest available chroma`\
`#>  consider using getClosestMunsellChip()`\
`sites`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``"Cowlitz River"``, ``"Honcut"``, ``"Merced"``, ``"Ventura"``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``4``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``0.5``, ``2``, ``0.5``)``, oma ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``3.8``, ``0``, ``0``)``, las ``=`` ``1``)`\
`for`` ``(``s`` ``in`` ``sites``)`` ``{`\
`  ``d`` ``<-`` ``hz``[``hz``$``chronosequence`` ``==`` ``s``, ``]`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``d``$``age`` ``/`` ``1000``, ``d``$``fe_dith``, log ``=`` ``"x"``, pch ``=`` ``21``, bg ``=`` ``d``$``col``, col ``=`` ``"grey30"``, cex ``=`` ``1.5``,`\
`       xlab ``=`` ``"Age (kyr)"``, ylab ``=`` ``""``, main ``=`` ``s``, cex.main ``=`` ``0.95``, font.main ``=`` ``1``, xaxt ``=`` ``"n"``,`\
`       ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, `[`max`](https://rdrr.io/r/base/Extremes.html)`(``hz``$``fe_dith``)``)``, yaxt ``=`` ``if`` ``(``s`` ``==`` ``sites``[``1``]``)`` ``"s"`` ``else`` ``"n"``)`\
`  `[`axis`](https://rdrr.io/r/graphics/axis.html)`(``1``, at ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``1``, ``10``, ``100``, ``1000``)``, labels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"0.1"``, ``"1"``, ``"10"``, ``"100"``, ``"1000"``)``)`\
`}`\
[`mtext`](https://rdrr.io/r/graphics/mtext.html)`(``"Dithionite Fe (g/kg)"``, side ``=`` ``2``, outer ``=`` ``TRUE``, line ``=`` ``2.5``, las ``=`` ``0``)`

![Figure 4. Dithionite Fe of measured horizons against profile age, each
point in its own moist Munsell colour (USGS Bulletin 1590
data).](iron-colour_files/figure-html/observed-1.png)

Figure 4. Dithionite Fe of measured horizons against profile age, each
point in its own moist Munsell colour (USGS Bulletin 1590 data).

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

Calibrating \\(T\_\mathrm{hm}\\), \\(\tau\_\mathrm{hm}\\) and
\\(w\_\mathrm{gt}\\) on these horizons brought the hue error, on
measured Fe, from 1.69 hue steps (hematite alone, no ripening) to 0.85
over 362 horizons:

| Site | Hematite alone, no ripening | Goethite weight and ripening | Held out |
|----|----|----|----|
| Honcut | 2.00 | 0.64 | 0.79 |
| Merced | 1.63 | 0.99 | 1.27 |
| Cowlitz River | 2.73 | 1.69 | 1.69 |
| Ventura | 0.38 | 0.49 |  |
| Colorado alpine | 0.73 | 0.73 |  |
| All 362 horizons | 1.69 | 0.85 |  |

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

\
`p`` ``<-`` `[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``)`\
`k`` ``<-`` ``function``(``nm``)`` ``num``(``p``[[``nm``]``]``)`\
`oc`` ``<-`` `[`seq`](https://rdrr.io/r/base/seq.html)`(``0``, ``6``, by ``=`` ``0.05``)`\
`fe`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``0.1``, ``0.5``, ``3``)`\
`val`` ``<-`` ``function``(``oc``, ``fe``)`` ``k``(``"v_dark"``)`` ``+`` ``(``k``(``"v_light"``)`` ``-`` ``k``(``"v_dark"``)``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``oc`` ``/`` ``k``(``"oc_v"``)``)`` ``*`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``fe`` ``/`` ``k``(``"fe_v"``)``)`\
`chr`` ``<-`` ``function``(``oc``, ``fe``)`` ``k``(``"c_dark"``)`` ``+`` ``(``k``(``"c_grey"``)`` ``+`` ``k``(``"c_fe"``)`` ``*`` ``(``1`` ``-`` `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``fe`` ``/`` ``k``(``"fe_c"``)``)``)`` ``-`` ``k``(``"c_dark"``)``)`` ``*`\
`  `[`exp`](https://rdrr.io/r/base/Log.html)`(``-``oc`` ``/`` ``k``(``"oc_c"``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``2``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``4.2``, ``1``, ``1``)``, las ``=`` ``1``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`range`](https://rdrr.io/r/base/range.html)`(``oc``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``2``, ``4.5``)``, xlab ``=`` ``"Organic carbon (%)"``, ylab ``=`` ``"Moist value"``)`\
`for`` ``(``j`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``fe``)``)`` `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``oc``, ``val``(``oc``, ``fe``[``j``]``)``, lwd ``=`` ``2``, col ``=`` ``pal``[``j``]``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"topright"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``fe``, ``"% Fe2O3"``)``, col ``=`` ``pal``[``1``:``3``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`\
[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` `[`range`](https://rdrr.io/r/base/range.html)`(``oc``)``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``5``)``, xlab ``=`` ``"Organic carbon (%)"``, ylab ``=`` ``"Moist chroma"``)`\
`for`` ``(``j`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``fe``)``)`` `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``oc``, ``chr``(``oc``, ``fe``[``j``]``)``, lwd ``=`` ``2``, col ``=`` ``pal``[``j``]``)`

![Figure 5. Moist value and chroma against organic carbon, for three
iron oxide contents of goethite
(10YR).](iron-colour_files/figure-html/munsell-1.png)

Figure 5. Moist value and chroma against organic carbon, for three iron
oxide contents of goethite (10YR).

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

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
`st`` ``<-`` `[`pg_initial_state`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_initial_state.md)`(``g``, clay ``=`` ``150``, primary ``=`` ``400``, B ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``wt``)``)`\
`st``$``Fo`` ``<-`` ``torch``::`[`torch_full`](https://torch.mlverse.org/docs/reference/torch_full.html)`(`[`c`](https://rdrr.io/r/base/c.html)`(`[`length`](https://rdrr.io/r/base/length.html)`(``wt``)``, ``g``$``n``)``, ``14``, dtype ``=`` ``torch``::`[`torch_float64`](https://torch.mlverse.org/docs/reference/torch_dtype.html)`(``)``)`\
`fw`` ``<-`` `[`pg_forcing`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_forcing.md)`(``temp ``=`` ``12``, perc ``=`` ``0.25``, prec ``=`` ``0.8``, B ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``wt``)``, wt ``=`` ``wt``, wt_amp ``=`` ``0.4``)`\
`sim_r`` ``<-`` `[`pg_simulate`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_simulate.md)`(`[`pg_params`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)`(``B ``=`` `[`length`](https://rdrr.io/r/base/length.html)`(``wt``)``)``, ``g``, years ``=`` ``1e4``, steps ``=`` ``50``, forcing ``=`` ``fw``, state ``=`` ``st``,`\
`                     processes ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``"carbon"``, ``"weathering"``, ``"iron_oxides"``, ``"illuviation"``, ``"redox"``,`\
`                                   ``"bioturbation"``, ``"colour"``)``)`\
`hr`` ``<-`` `[`pg_as_horizons`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md)`(``sim_r``, spc ``=`` ``FALSE``)`\
`hr``$``saturation`` ``<-`` `[`as.vector`](https://rdrr.io/r/base/vector.html)`(`[`t`](https://rdrr.io/r/base/t.html)`(`[`matrix`](https://rdrr.io/r/base/matrix.html)`(``num``(`[`pg_saturation`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_saturation.md)`(``fw``, ``g``)``)``, `[`length`](https://rdrr.io/r/base/length.html)`(``wt``)``)``)``)`\
`op`` ``<-`` `[`par`](https://rdrr.io/r/graphics/par.html)`(``mfrow ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``1``, ``3``)``, mar ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``4``, ``0.5``, ``1``, ``0.5``)``, oma ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``4``, ``0``, ``0``)``, las ``=`` ``1``)`\
`panel`` ``<-`` ``function``(``v``, ``xlab``, ``xlim``, ``first`` ``=`` ``FALSE``)`` ``{`\
`  `[`plot`](https://rdrr.io/r/graphics/plot.default.html)`(``NA``, xlim ``=`` ``xlim``, ylim ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(``200``, ``0``)``, xlab ``=`` ``xlab``, ylab ``=`` ``""``, yaxt ``=`` ``if`` ``(``first``)`` ``"s"`` ``else`` ``"n"``)`\
`  ``for`` ``(``b`` ``in`` `[`seq_along`](https://rdrr.io/r/base/seq.html)`(``wt``)``)`` ``{`\
`    ``d`` ``<-`` ``hr``[``hr``$``id`` ``==`` `[`unique`](https://rdrr.io/r/base/unique.html)`(``hr``$``id``)``[``b``]``, ``]`\
`    `[`lines`](https://rdrr.io/r/graphics/lines.html)`(``d``[[``v``]``]``, ``(``d``$``top`` ``+`` ``d``$``bottom``)`` ``/`` ``2``, lwd ``=`` ``2``, col ``=`` ``pal``[``b``]``)`\
`  ``}`\
`}`\
`panel``(``"saturation"``, ``"Saturated share of the year"``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``1``)``, first ``=`` ``TRUE``)`\
[`legend`](https://rdrr.io/r/graphics/legend.html)`(``"bottomleft"``, `[`paste`](https://rdrr.io/r/base/paste.html)`(``"water table"``, ``wt``, ``"m"``)``, col ``=`` ``pal``[`[`seq_along`](https://rdrr.io/r/base/seq.html)`(``wt``)``]``, lwd ``=`` ``2``, bty ``=`` ``"n"``)`\
`panel``(``"redox_conc_pct"``, ``"Oxides in concentrations (%)"``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``100``)``)`\
`panel``(``"chroma_moist"``, ``"Moist chroma of the matrix"``, `[`c`](https://rdrr.io/r/base/c.html)`(``0``, ``5``)``)`\
[`mtext`](https://rdrr.io/r/graphics/mtext.html)`(``"Depth (cm)"``, side ``=`` ``2``, outer ``=`` ``TRUE``, line ``=`` ``2.5``, las ``=`` ``0``)`

![Figure 6. Saturated share of the year, iron in redox concentrations
and moist chroma of a hydrosequence. The shallower the water table, the
deeper the grey (chroma 2 or less)
matrix.](iron-colour_files/figure-html/redox-1.png)

Figure 6. Saturated share of the year, iron in redox concentrations and
moist chroma of a hydrosequence. The shallower the water table, the
deeper the grey (chroma 2 or less) matrix.

\
[`par`](https://rdrr.io/r/graphics/par.html)`(``op``)`

With the water table at 0.3 and 0.6 m, the matrix is grey through the
saturated zone and nearly all the oxides are in concentrations. At 1 m
the concentrations form in the zone where the water table moves, and the
matrix keeps some colour. At 5 m nothing changes. The defaults are
chosen, not fitted: none of the calibration chronosequences is gleyed.
Two limits: the electron donor is the fresh carbon input only, so a
subsoil saturated all year but without roots keeps its oxides; and the
water table is a forcing, not computed from the water balance.

## Parameters of this vignette

| name | process | default | unit | description |
|:---|:---|---:|:---|:---|
| yfe | iron_oxides | 3.00e-02 | \- | Iron (as Fe) released per kg of weathered primary minerals, kept as oxides |
| rfe | iron_oxides | 1.00e+00 | \- | Weathering rate of the resistant iron minerals (Fp), relative to the bulk primary minerals |
| rfg | iron_oxides | 1.00e+01 | \- | Weathering rate of the fast iron minerals (Fg: volcanic glass, olivine, pyroxene), relative to the bulk primary minerals |
| fmo | iron_oxides | 3.50e-01 | \- | Share of the iron oxides that moves with the mobilised clay (relative to the clay’s mobile fraction) |
| t_hm | iron_oxides | 1.40e+01 | degC | Temperature at which hematite and goethite are equally likely at reference percolation |
| hm_perc | iron_oxides | 0.00e+00 | \- | Weight of log(percolation / reference) against hematite (drier soils redder) |
| w_gt | iron_oxides | 8.00e-02 | \- | Reddening power of goethite relative to hematite (per unit Fe2O3), for the Munsell hue |
| tau_hm | iron_oxides | 3.00e+05 | yr | Time scale over which the iron oxides ripen to hematite (ferrihydrite and goethite give way to it) |
| v_dark | colour | 2.36e+00 | \- | Munsell value (moist) of a horizon rich in organic matter |
| v_light | colour | 4.42e+00 | \- | Munsell value (moist) of the mineral matrix without organic matter or iron oxides |
| oc_v | colour | 1.78e+00 | % | Organic carbon (% of the fine earth) that darkens the value by a factor e towards v_dark |
| fe_v | colour | 7.95e+00 | % | Iron oxides (% Fe2O3 of the fine earth) that darken the value by a factor e |
| c_grey | colour | 1.00e+00 | \- | Munsell chroma (moist) of a matrix without iron oxides or organic matter (gleyed) |
| c_dark | colour | 2.21e+00 | \- | Munsell chroma (moist) of a horizon rich in organic matter |
| c_fe | colour | 2.98e+00 | \- | Chroma given by abundant yellow-brown (goethitic) iron oxides |
| fe_c | colour | 3.32e-01 | % | Iron oxides (% Fe2O3 of the fine earth) at which their chroma is reached to 1 - 1/e |
| oc_c | colour | 1.04e+00 | % | Organic carbon (% of the fine earth) that masks the chroma of the oxides by a factor e |
| a_red | colour | 1.01e+00 | \- | Extra chroma of red (hematitic, 10R) oxides relative to yellow-brown ones |
| k_red | redox | 1.00e-03 | yr-1 | Reduction rate of iron oxides in a saturated layer with ample fresh carbon, at 10 degC |
| oc_red | redox | 1.00e-02 | kg C m-3 yr-1 | Carbon input at which iron reduction is half its maximum |
| k_ox | redox | 1.00e+01 | yr-1 | Oxidation rate of ferrous iron in aerated soil |
| d_fe | redox | 1.00e-02 | m2 yr-1 | Dispersion of ferrous iron in the soil water |
| r_fe | redox | 3.00e+01 | \- | Retardation of ferrous iron relative to the percolating water (water content times sorption) |
| k_lat | redox | 1.00e-02 | yr-1 | Export of ferrous iron by flowing groundwater from a saturated layer |

## References

Schwertmann, U. (1985). The effect of pedogenic environments on iron
oxide minerals. Advances in Soil Science 1, 171-200.

Torrent, J., Schwertmann, U., Fechter, H., Alférez, F. (1983).
Quantitative relationships between soil color and hematite content. Soil
Science 136, 354-358.
