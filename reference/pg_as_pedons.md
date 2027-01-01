# Simulated profiles as soilKey pedons

Converts simulated profiles, described as genetic horizons by
[`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md),
into
[`soilKey::PedonRecord`](https://hugomachadorodrigues.github.io/soilKey/reference/PedonRecord.html)
objects ready for the WRB, SiBCS and USDA keys. Clay and organic carbon
come from the simulation and are recorded with provenance
`inferred_prior`, and so do, when the simulation has exchangeable bases
(leaching or biocycling), the CEC, base saturation, pH (H2O),
exchangeable Al and the sum of exchangeable bases, reported as `ca_cmol`
with Mg, K and Na set to 0; with clay minerals and iron oxides,
`kaolinite_pct` (of the clay), `gibbsite_pct`, `sio2_al2o3_clay` (Ki),
`fe_dcb_pct` and `munsell_hue_moist` (unless `static` gives them). The
model does not simulate the other attributes that the keys read (colour,
structure...): give them in `static`; they are recorded as
`user_assumed`, so that the evidence grade of every classification says
that they were assumed.

## Usage

``` r
pg_as_pedons(
  x,
  static = list(),
  site = list(),
  k = 5L,
  min_thickness = 10,
  time = NULL
)
```

## Arguments

- x:

  A `pg_sim` object, a horizon table from
  [`pg_as_horizons()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_as_horizons.md),
  or the result of
  [`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md)
  (used as is).

- static:

  Named list of soilKey horizon attributes (see
  [`soilKey::horizon_column_spec()`](https://hugomachadorodrigues.github.io/soilKey/reference/horizon_column_spec.html)),
  each a single value, a vector with one value per horizon, or a
  function of the horizon table (columns of
  [`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md))
  returning one. When `silt_pct` is given and `sand_pct` is not, sand is
  the remainder to 100 %.

- site:

  Named list of soilKey site attributes added to every pedon, e.g.
  `soil_moisture_regime` and `soil_temperature_regime`, which the USDA
  key reads.

- k, min_thickness, time:

  Passed to
  [`pg_horizonate()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_horizonate.md).

## Value

A list of
[`soilKey::PedonRecord`](https://hugomachadorodrigues.github.io/soilKey/reference/PedonRecord.html),
one per profile, named by profile id. The site of each records its `age`
(yr).

## Details

Some keys need morphology as evidence: the USDA argillic horizon of a
profile without horizon designations needs clay films, for instance. A
function in `static` can tie such an attribute to the simulation, e.g.
`clay_films_amount = function(h) ifelse(h$clay_pct > 1.2 * h$clay_pct[1], "common", NA)`;
it is still an assumption and is recorded as one.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_as_pedons.html>

## Examples

``` r
g <- pg_grid(1.5, 0.05)
sim <- pg_simulate(pg_params(), g, years = 2e4, steps = 100, forcing = pg_forcing(perc = 0.5))
peds <- pg_as_pedons(sim, static = list(silt_pct = 30), k = 4)
peds[[1]]
#> 
#> ── PedonRecord ──
#> 
#> Site: id=p001
#> Horizons (4):
#> 1) - 0-40 cm clay=4.2 silt=30.0 sand=65.8 CEC=NA pH=NA OC=2.0
#> 2) - 40-65 cm clay=8.2 silt=30.0 sand=61.8 CEC=NA pH=NA OC=0.2
#> 3) - 65-110 cm clay=13.6 silt=30.0 sand=56.4 CEC=NA pH=NA OC=0.0
#> 4) - 110-150 cm clay=11.5 silt=30.0 sand=58.5 CEC=NA pH=NA OC=0.0
#> Provenance entries: 16
```
