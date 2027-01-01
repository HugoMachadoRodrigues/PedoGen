# Sources of the parameter defaults

Where the default value of each parameter of
[`pg_param_table()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_param_table.md)
comes from, and for which soils it is appropriate: published values,
relations fitted on measured horizons, settings chosen by simulating the
USGS chronosequences (some at one site), generic orders of magnitude,
and options that are off by default. Several defaults differ from the
values the chronosequence scenarios use (`kb`, `cb`, the deposition);
`source` says so. See `design/design.md`.

## Usage

``` r
pg_param_sources(basis = NULL)
```

## Arguments

- basis:

  Optional: keep only these kinds of source, among `"literature"`,
  `"measured"`, `"calibrated"`, `"fitted at one site"`,
  `"order of magnitude"` and `"off"`.

## Value

A data frame: `name`, `process`, `default`, `unit`, `basis`, `source`
and `valid_for`.

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_param_sources.html>

## Examples

``` r
s <- pg_param_sources()
table(s$basis)
#> 
#>         calibrated fitted at one site         literature           measured 
#>                  2                  2                 13                 20 
#>                off order of magnitude 
#>                 19                 45 
pg_param_sources("fitted at one site")[, c("name", "source")]
#>   name
#> 1 s_na
#> 2 c_na
#>                                                                                                                                          source
#> 1 Scanned on the non-sodic horizons of Merced (45-500), refitted with variable precipitation from 300 (design.md 4.9; decision log 2026-12-14).
#> 2         Chosen so the Ventura sea salt leaves the calcite in its calcic horizons, refitted from 1.5 (design.md 4.9; decision log 2026-12-14).
```
