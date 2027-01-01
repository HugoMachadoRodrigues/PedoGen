# Summarise land-use counterfactuals

Soil properties of each profile under each land use at the end of the
horizon (or at another recorded time), with the change relative to the
soil at conversion and, when a `native` land use is included, relative
to the soil left under native vegetation.

## Usage

``` r
# S3 method for class 'pg_counterfactual'
summary(
  object,
  time = nrow(object$sim$times),
  top = 0.3,
  reference = "native",
  ...
)
```

## Arguments

- object:

  A
  [`pg_counterfactual()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_counterfactual.md)
  result.

- time:

  Recorded time after conversion (row of `object$sim$times`); defaults
  to the last.

- top:

  Depth of the topsoil (m) for the carbon stock, base saturation and pH.

- reference:

  Land use the changes are measured against.

- ...:

  Unused.

## Value

A data frame, one row per profile and land use: `profile`, `use`, `age`
(yr), `soc_top` and `soc_total` (kg C m-2), with bases `bs_top` (%, the
bases over the exchange capacity of the topsoil) and `ph_top` (mean of
the layers), `soc_top_change` (% of the stock at conversion), with bases
`bs_top_change` and `ph_top_change` (differences from conversion) and,
with a reference, `soc_top_vs_ref` (%) and `bs_top_vs_ref`,
`ph_top_vs_ref` (differences).

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/summary.pg_counterfactual.html>

## Examples

``` r
g <- pg_grid(1, 0.05)
p <- pg_params(I_tot = 0.4, kf = 0.3, ks = 0.002)
cf <- pg_counterfactual(p, g, age = 2000, horizon = 50,
                        land_use = list(native = pg_land_use("native"),
                                        cropland = pg_land_use("cropland")),
                        processes = c("carbon", "weathering", "illuviation", "biocycling",
                                      "leaching", "bioturbation", "tillage"),
                        steps = 50, dt = 5)
summary(cf)[, c("use", "soc_top", "soc_top_change", "soc_top_vs_ref")]
#>        use  soc_top soc_top_change soc_top_vs_ref
#> 1   native 25.02707      0.1409187        0.00000
#> 2 cropland 17.45805    -30.1450521      -30.24335
```
