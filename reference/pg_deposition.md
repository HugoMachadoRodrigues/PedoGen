# Atmospheric deposition from the rainfall and the distance to the coast

Wet deposition of base cations (Ca, Mg and K: `bdep`) and of sodium
(`ndep`), molc m-2 yr-1: the annual precipitation times the
concentration of the rain, which falls with the distance to the coast
for the sea salt (Na, Mg) and is a regional background for Ca and K. The
concentrations were fitted on the volume-weighted means of 17 NADP/NTN
stations of Oregon, Washington and California, 36 to 520 km from the
Pacific (stations in a rain shadow or in the desert left out): Na
`1.74 + 36.7 exp(-d / 71)` and Mg `0.63 + 7.6 exp(-d / 71)` ueq L-1, Ca
1.81 and K 0.51 ueq L-1 (the station medians). See `design/design.md`,
section 4.5, and `design/m6-science-fixes-results.md`.

## Usage

``` r
pg_deposition(prec, coast_km, dust = 0, dry = 0, dry_na = dry)
```

## Arguments

- prec:

  Mean annual precipitation (mm).

- coast_km:

  Distance to the open coast (km).

- dust:

  Base cations deposited with dust (molc m-2 yr-1), added to `bdep`.

- dry:

  Dry deposition of the base cations of the rain, as a share of their
  wet deposition.

- dry_na:

  Dry deposition of sodium, as a share of its wet deposition.

## Value

A data frame with `bdep` and `ndep` (molc m-2 yr-1), one row per value
of `prec` and `coast_km` (recycled).

## Details

No station lies within 35 km of the coast, where sea-salt deposition
rises far more steeply (dry deposition of sea spray), and wet deposition
leaves out the dry deposition of dust and aerosols: give it with `dry`
(share of the wet deposition) and `dust` (base cations, molc m-2 yr-1),
which apply to `bdep`, and `dry_na` for the sodium.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_deposition.html>

## Examples

``` r
# 1375 mm of rain 100 km from the coast (Cowlitz River)
pg_deposition(1375, 100)
#>          bdep       ndep
#> 1 0.006611503 0.01473168
# semi-arid and inland
pg_deposition(300, 136)
#>          bdep        ndep
#> 1 0.001220774 0.002143434
```
