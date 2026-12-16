# Parameters of the soil formation model

`pg_param_table()` lists every parameter with its unit and default.
`pg_params()` builds a batch of parameter sets on the physical scale:
each element is a tensor of length `B`, one value per simulated profile.

## Usage

``` r
pg_param_table()

pg_params(..., B = 1L, dtype = torch::torch_float64(), device = "cpu")
```

## Arguments

- ...:

  Named physical values overriding the defaults. Each may be a scalar or
  a vector of length `B`.

- B:

  Number of profiles in the batch.

- dtype, device:

  Torch dtype and device.

## Value

`pg_param_table()`: a data frame. `pg_params()`: a named list of tensors
of class `pg_params`.

## Examples

``` r
pg_param_table()
#>        name       process transform  default          unit
#> 1     I_tot        carbon       log 3.00e-01 kg C m-2 yr-1
#> 2    lambda        carbon       log 1.50e-01             m
#> 3        kf        carbon       log 5.00e-01          yr-1
#> 4        ks        carbon       log 4.00e-03          yr-1
#> 5         h        carbon     logit 1.50e-01             -
#> 6        D0  bioturbation       log 1.00e-04       m2 yr-1
#> 7        zb  bioturbation       log 1.50e-01             m
#> 8        kw    weathering       log 2.00e-05          yr-1
#> 9        Ea    weathering       log 6.00e+01      kJ mol-1
#> 10       zw    weathering       log 1.00e+00             m
#> 11        y    weathering     logit 5.00e-01             -
#> 12       kd   illuviation       log 3.00e-04          yr-1
#> 13       zd   illuviation       log 2.50e-01             m
#> 14      phi   illuviation       log 3.00e+00           m-1
#> 15       yb      leaching       log 2.00e+00     molc kg-1
#> 16       cb      leaching       log 1.00e-01      molc m-3
#> 17   a_clay      leaching       log 4.00e+01    cmolc kg-1
#> 18     a_om      leaching       log 3.00e+02    cmolc kg-1
#> 19       kb    biocycling       log 1.00e-02          yr-1
#> 20       zr    biocycling       log 3.00e-01             m
#> 21     ph50       acidity       log 5.55e+00             -
#> 22 ph_slope       acidity       log 5.00e-01             -
#> 23    ph_al       acidity       log 5.00e+00             -
#> 24       kk kaolinisation       log 1.00e-06          yr-1
#> 25   a_kaol kaolinisation       log 8.00e+00    cmolc kg-1
#> 26      kgb      gibbsite       log 2.00e-07          yr-1
#> 27    a_gib      gibbsite       log 1.00e+00    cmolc kg-1
#> 28      yfe   iron_oxides     logit 3.00e-02             -
#> 29      rfe   iron_oxides       log 1.00e+00             -
#> 30      rfg   iron_oxides       log 1.00e+01             -
#> 31      fmo   iron_oxides     logit 3.50e-01             -
#> 32     t_hm   iron_oxides       log 1.40e+01          degC
#> 33  hm_perc   iron_oxides  identity 0.00e+00             -
#> 34     bdep      leaching  identity 0.00e+00 molc m-2 yr-1
#> 35     w_gt   iron_oxides     logit 8.00e-02             -
#> 36   tau_hm   iron_oxides       log 3.00e+05            yr
#> 37    c_cal    carbonates       log 3.00e+00      molc m-3
#> 38   ph_cal    carbonates  identity 8.05e+00             -
#> 39     f_na        sodium     logit 2.00e-01             -
#> 40     s_na        sodium       log 1.00e+02             -
#> 41     ndep        sodium  identity 0.00e+00 molc m-2 yr-1
#> 42     c_na        sodium       log 1.00e+00      molc m-3
#> 43    ph_na        sodium  identity 1.00e+01             -
#> 44     e_na        sodium     logit 3.50e-01             -
#> 45   z_till       tillage  identity 0.00e+00             m
#> 46    f_exp    biocycling  identity 0.00e+00             -
#>                                                                                                                 description
#> 1                                                                                          Total carbon input to the column
#> 2                                                                               e-folding depth of the carbon input profile
#> 3                                                                                           Decay rate of the fast SOC pool
#> 4                                                                                           Decay rate of the slow SOC pool
#> 5                                                              Fraction of decayed fast carbon transferred to the slow pool
#> 6                                                                                   Bioturbation diffusivity at the surface
#> 7                                                                                           e-folding depth of bioturbation
#> 8                                                         Weathering rate of primary minerals at the surface and at 10 degC
#> 9                                                                                  Apparent activation energy of weathering
#> 10                                                                                  e-folding depth of weathering intensity
#> 11                                                                    Clay yield: weathered mass fraction that becomes clay
#> 12                                                       Clay mobilisation rate at the surface and at reference percolation
#> 13                                                                                     e-folding depth of clay mobilisation
#> 14                                                                                    Filter coefficient for suspended clay
#> 15                                                               Base cations released per kg of weathered primary minerals
#> 16                                                   Base-cation concentration of percolating water at full base saturation
#> 17                                                                                                Exchange capacity of clay
#> 18                                                                                      Exchange capacity of organic carbon
#> 19                                                                    Root uptake rate of exchangeable bases at the surface
#> 20                                                                                           e-folding depth of root uptake
#> 21                                                                                         pH (H2O) at 50 % base saturation
#> 22                                                                            Change of pH per unit of log10(BS / (1 - BS))
#> 23                                                                pH at which half of the exchangeable acidity is aluminium
#> 24                                         Kaolinisation rate of 2:1 clay at the surface, 10 degC and reference percolation
#> 25                                                                                           Exchange capacity of kaolinite
#> 26                             Desilication rate of kaolinite to gibbsite at the surface, 10 degC and reference percolation
#> 27                                                                                            Exchange capacity of gibbsite
#> 28                                               Iron (as Fe) released per kg of weathered primary minerals, kept as oxides
#> 29                               Weathering rate of the resistant iron minerals (Fp), relative to the bulk primary minerals
#> 30 Weathering rate of the fast iron minerals (Fg: volcanic glass, olivine, pyroxene), relative to the bulk primary minerals
#> 31                     Share of the iron oxides that moves with the mobilised clay (relative to the clay's mobile fraction)
#> 32                                   Temperature at which hematite and goethite are equally likely at reference percolation
#> 33                                             Weight of log(percolation / reference) against hematite (drier soils redder)
#> 34                                           Atmospheric deposition of base cations (dust, sea salt) onto the surface layer
#> 35                                   Reddening power of goethite relative to hematite (per unit Fe2O3), for the Munsell hue
#> 36                       Time scale over which the iron oxides ripen to hematite (ferrihydrite and goethite give way to it)
#> 37                               Calcite solubility in the soil water (Ca, at soil CO2): what the percolating water carries
#> 38                                                                                         pH (water) of a calcareous layer
#> 39                                                                      Share of sodium in the bases released by weathering
#> 40                                                  Mobility of sodium relative to the other bases in the percolating water
#> 41                                                       Atmospheric deposition of sodium (sea salt) onto the surface layer
#> 42                  Sodium concentration the percolating water carries at most (sodium salts, apart from the calcite limit)
#> 43                                                      pH (water) of a sodic layer (sodium carbonate in the soil solution)
#> 44                                               Exchangeable sodium (share of the CEC) at which the pH is halfway to ph_na
#> 45                                                            Depth of the ploughed layer, mixed every step (0: no tillage)
#> 46                  Share of the bases taken up by plants that leaves with the harvest instead of returning with the litter
p <- pg_params(kf = c(0.4, 0.6), B = 2)
```
