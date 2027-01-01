# Land use of a counterfactual

Describes a land use by how it changes the processes relative to the
native vegetation the soil formed under. The presets take published
values, listed with their ranges and sources by
[`pg_land_use_ranges()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_land_use_ranges.md)
(`design/design.md`, section 6.5); any of them can be overridden.

## Usage

``` r
pg_land_use(
  use = c("native", "cropland", "pasture"),
  input = NULL,
  input_depth = NULL,
  decay = NULL,
  fauna = NULL,
  perc = NULL,
  till = NULL,
  export = NULL,
  lime = NULL,
  fertiliser = NULL,
  nitrate = NULL,
  erosion = NULL,
  name = use
)
```

## Arguments

- use:

  Preset: `"native"` (no change), `"cropland"` (annual crops, ploughed)
  or `"pasture"` (grazed grassland).

- input:

  Multiplier of the carbon input (`I_tot`). The clay keeps the capacity
  for carbon the soil formed with (`n_min`).

- input_depth:

  Multiplier of the depth of the carbon input (`lambda`).

- decay:

  Multiplier of the decay rates of both carbon pools (`kf`, `ks`).

- fauna:

  Multiplier of the bioturbation diffusivity (`D0`).

- perc:

  Multiplier of the percolation (forcing): annual crops and grasses
  transpire less than trees.

- till:

  Depth of the ploughed layer (m), mixed every step (`z_till`; 0: no
  tillage).

- export:

  Base cations (Ca, Mg, K) removed with the harvest (molc m-2 yr-1,
  `h_exp`), taken from the root zone; needs `"leaching"`.

- lime:

  Liming (molc m-2 yr-1), added to the base deposition (`bdep`); needs
  `"leaching"`.

- fertiliser:

  Base cations added with fertiliser, potassium mostly (molc m-2 yr-1),
  added to the base deposition (`bdep`); needs `"leaching"`.

- nitrate:

  Nitrate leached where the drainage allows it (molc m-2 yr-1): mobile
  anions that leave with the percolating water and carry bases out
  (`adep`, section 4.5 of `design/design.md`). The flux is at most the
  percolation times the nitrate concentration of the drainage of
  fertilised maize (15.2 mg N L-1, 1.09 molc m-3; Tan et al. 2002), so
  it falls where little water drains; needs `"leaching"`.

- erosion:

  Erosion rate (mm yr-1): the surface is lowered, the column moves up
  and parent material enters at its base (`e_rate`, process
  `"erosion"`).

- name:

  Label of the land use; defaults to `use`.

## Value

A list of class `pg_land_use`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use.html>

## Examples

``` r
pg_land_use("cropland")
#> <pg_land_use> cropland
#>   carbon input x0.8 (depth x1), decay x1.21, fauna x0.4, percolation x1.3
#>   tillage 0.25 m, erosion 0 mm yr-1
#>   harvest export 0.19, lime 0, fertiliser 0.12 and nitrate leached 0.41 molc m-2 yr-1
pg_land_use("cropland", lime = 0.5, name = "limed cropland")
#> <pg_land_use> limed cropland
#>   carbon input x0.8 (depth x1), decay x1.21, fauna x0.4, percolation x1.3
#>   tillage 0.25 m, erosion 0 mm yr-1
#>   harvest export 0.19, lime 0.5, fertiliser 0.12 and nitrate leached 0.41 molc m-2 yr-1
```
