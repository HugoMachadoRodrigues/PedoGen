# Climatic forcing of simulated profiles

Forcings drive the processes but are not estimated: mean annual
temperature controls weathering (Arrhenius) and annual percolation
controls clay mobilisation. In the parameter-learning setting (dPL) they
are inputs.

## Usage

``` r
pg_forcing(
  temp = 15,
  perc = 0.3,
  B = 1L,
  prec = NULL,
  prec_cv = NULL,
  wt = NULL,
  wt_amp = 0,
  wt_base = NULL,
  wt_months = NULL,
  year = NULL,
  zone = "NH",
  dtype = torch::torch_float64(),
  device = "cpu"
)
```

## Arguments

- temp:

  Mean annual temperature (degC), length 1 or `B`.

- perc:

  Annual percolation below the root zone (m yr-1), length 1 or `B`.

- B:

  Number of profiles in the batch.

- prec:

  Annual precipitation (m yr-1), length 1 or `B`; needed by the
  `"carbonates"` process (water entering the soil, taken up by roots
  with depth down to the percolation).

- prec_cv:

  Coefficient of variation of the annual precipitation between years,
  length 1 or `B`, or `NULL` (no variability). Used by the
  `"carbonates"` process: a wet year wets the soil deeper and carries
  the calcite further down.

- wt:

  Mean depth of the water table (m), length 1 or `B`, or `NULL` (no
  water table). Needed by the `"redox"` process.

- wt_amp:

  Half-range of the seasonal fluctuation of the water table (m), length
  1 or `B`.

- wt_base:

  Depth of the slowly permeable layer on which the water is perched (m),
  length 1 or `B`: no saturation below it. `NULL` or `Inf` for
  groundwater.

- wt_months:

  Depth of the water table (m) through the year, in periods of equal
  length (for instance the 12 months): a vector, the same for every
  profile, or a matrix with one row per profile, or `NULL`. The
  `"capillary"` process takes the mean of its flux over the periods.
  When `wt` is `NULL`, `wt` and `wt_amp` are set from the shallowest and
  the deepest period (for the `"redox"` process).

- year:

  Calendar year at the end of the run (AD, the year of sampling), length
  1 or `B`, or `NULL`: the `"radiocarbon"` process then adds the 14C of
  the atmosphere since 1850, the bomb carbon
  ([`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)).
  `NULL`: a pre-industrial atmosphere throughout.

- zone:

  Zone of the atmospheric 14C record, `"NH"`, `"tropics"` or `"SH"` (see
  [`pg_atm14c()`](https://hugomachadorodrigues.github.io/PedoGen/reference/pg_atm14c.md)),
  length 1 or `B`.

- dtype, device:

  Torch dtype and device.

## Value

A named list of tensors of class `pg_forcing`.

## Examples

``` r
pg_forcing(temp = c(10, 25), perc = c(0.2, 0.6), B = 2)
#> $temp
#> torch_tensor
#>  10
#>  25
#> [ CPUDoubleType{2} ]
#> 
#> $perc
#> torch_tensor
#>  0.2000
#>  0.6000
#> [ CPUDoubleType{2} ]
#> 
#> attr(,"class")
#> [1] "pg_forcing"
pg_forcing(wt = 0.6, wt_amp = 0.4) # a seasonal water table
#> $temp
#> torch_tensor
#>  15
#> [ CPUDoubleType{1} ]
#> 
#> $perc
#> torch_tensor
#>  0.3000
#> [ CPUDoubleType{1} ]
#> 
#> $wt
#> torch_tensor
#>  0.6000
#> [ CPUDoubleType{1} ]
#> 
#> $wt_amp
#> torch_tensor
#>  0.4000
#> [ CPUDoubleType{1} ]
#> 
#> attr(,"class")
#> [1] "pg_forcing"
# month by month: at 0.2 m in winter, 2.5 m in summer
pg_forcing(wt_months = c(0.2, 0.2, 0.3, 0.6, 1.2, 2.5, 2.5, 2.5, 2.5, 1.5, 0.6, 0.3))$wt
#> Error in pg_forcing(wt_months = c(0.2, 0.2, 0.3, 0.6, 1.2, 2.5, 2.5, 2.5,     2.5, 1.5, 0.6, 0.3)): unused argument (wt_months = c(0.2, 0.2, 0.3, 0.6, 1.2, 2.5, 2.5, 2.5, 2.5, 1.5, 0.6, 0.3))
```
