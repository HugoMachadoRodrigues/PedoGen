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
```
