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

## See also

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_param_table.html>

The article with its equations, figures and checks:
<https://hugomachadorodrigues.github.io/PedoGen/articles/pg_params.html>

## Examples

``` r
pg_param_table()
#>           name         process transform  default          unit
#> 1        I_tot          carbon       log 3.00e-01 kg C m-2 yr-1
#> 2       lambda          carbon       log 1.50e-01             m
#> 3           kf          carbon       log 5.00e-01          yr-1
#> 4           ks          carbon       log 4.00e-03          yr-1
#> 5            h          carbon     logit 1.50e-01             -
#> 6           D0    bioturbation       log 1.00e-04       m2 yr-1
#> 7           zb    bioturbation       log 1.50e-01             m
#> 8           kw      weathering       log 2.00e-05          yr-1
#> 9           Ea      weathering       log 6.00e+01      kJ mol-1
#> 10          zw      weathering       log 1.00e+00             m
#> 11           y      weathering     logit 5.00e-01             -
#> 12          kd     illuviation       log 3.00e-04          yr-1
#> 13          zd     illuviation       log 2.50e-01             m
#> 14         phi     illuviation       log 3.00e+00           m-1
#> 15          yb        leaching       log 2.00e+00     molc kg-1
#> 16          cb        leaching       log 1.00e-01      molc m-3
#> 17      a_clay        leaching       log 4.00e+01    cmolc kg-1
#> 18        a_om        leaching       log 3.00e+02    cmolc kg-1
#> 19          kb      biocycling       log 1.00e-02          yr-1
#> 20          zr      biocycling       log 3.00e-01             m
#> 21        ph50         acidity       log 5.55e+00             -
#> 22    ph_slope         acidity       log 5.00e-01             -
#> 23       ph_al         acidity       log 5.00e+00             -
#> 24          kk   kaolinisation       log 1.00e-06          yr-1
#> 25      a_kaol   kaolinisation       log 8.00e+00    cmolc kg-1
#> 26         kgb        gibbsite       log 2.00e-07          yr-1
#> 27       a_gib        gibbsite       log 1.00e+00    cmolc kg-1
#> 28         yfe     iron_oxides     logit 3.00e-02             -
#> 29         rfe     iron_oxides       log 1.00e+00             -
#> 30         rfg     iron_oxides       log 1.00e+01             -
#> 31         fmo     iron_oxides     logit 3.50e-01             -
#> 32        t_hm     iron_oxides       log 1.40e+01          degC
#> 33     hm_perc     iron_oxides  identity 0.00e+00             -
#> 34        bdep        leaching  identity 0.00e+00 molc m-2 yr-1
#> 35        w_gt     iron_oxides     logit 8.00e-02             -
#> 36      tau_hm     iron_oxides       log 3.00e+05            yr
#> 37       c_cal      carbonates       log 3.00e+00      molc m-3
#> 38      ph_cal      carbonates  identity 8.05e+00             -
#> 39        f_na          sodium     logit 2.00e-01             -
#> 40        s_na          sodium       log 1.00e+02             -
#> 41        ndep          sodium  identity 0.00e+00 molc m-2 yr-1
#> 42        c_na          sodium       log 1.00e+00      molc m-3
#> 43       ph_na          sodium  identity 1.00e+01             -
#> 44        e_na          sodium     logit 3.50e-01             -
#> 45      z_till         tillage  identity 0.00e+00             m
#> 46       f_exp      biocycling  identity 0.00e+00             -
#> 47          fw        leaching  identity 0.00e+00             -
#> 48       ph_om         acidity  identity 0.00e+00             -
#> 49        g_na          sodium  identity 5.00e-01             -
#> 50       h_exp        leaching  identity 0.00e+00 molc m-2 yr-1
#> 51      v_dark          colour       log 2.36e+00             -
#> 52     v_light          colour       log 4.42e+00             -
#> 53        oc_v          colour       log 1.78e+00             %
#> 54        fe_v          colour       log 7.95e+00             %
#> 55      c_grey          colour       log 1.00e+00             -
#> 56      c_dark          colour       log 2.21e+00             -
#> 57        c_fe          colour       log 2.98e+00             -
#> 58        fe_c          colour       log 3.32e-01             %
#> 59        oc_c          colour       log 1.04e+00             %
#> 60       a_red          colour       log 1.01e+00             -
#> 61       k_red           redox       log 1.00e-03          yr-1
#> 62      oc_red           redox       log 1.00e-02 kg C m-3 yr-1
#> 63        k_ox           redox       log 1.00e+01          yr-1
#> 64        d_fe           redox       log 1.00e-02       m2 yr-1
#> 65        r_fe           redox       log 3.00e+01             -
#> 66       k_lat           redox       log 1.00e-02          yr-1
#> 67       d_co2 decalcification       log 3.00e+01       m2 yr-1
#> 68      f_root decalcification       log 1.00e+00             -
#> 69     k_creep          catena       log 3.00e-03       m2 yr-1
#> 70     z_creep          catena       log 2.00e-01             m
#> 71       f_lat          catena     logit 3.00e-01             -
#> 72       z_lat          catena       log 5.00e-01             m
#> 73        f_ag          carbon     logit 3.50e-01             -
#> 74        k_ag         tillage       log 1.20e-01          yr-1
#> 75       zb_zr      biocycling       log 1.00e+00             -
#> 76      e_rate         erosion  identity 0.00e+00        m yr-1
#> 77        adep        leaching  identity 0.00e+00 molc m-2 yr-1
#> 78       f_lit          carbon     logit 0.00e+00             -
#> 79          kz          carbon       log 0.00e+00           m-1
#> 80      b_clay          carbon       log 0.00e+00             -
#> 81       q_cap       capillary       log 1.00e+00        m yr-1
#> 82       z_cap       capillary       log 5.00e-01             m
#> 83        c_gw       capillary       log 2.00e+01      molc m-3
#> 84        f_gw       capillary     logit 5.00e-01             -
#> 85       f_doc          carbon       log 0.00e+00             -
#> 86  lambda_doc          carbon       log 3.00e-01             m
#> 87       k_doc          carbon       log 1.00e-03          yr-1
#> 88       c_inh          carbon       log 0.00e+00      kg C m-3
#> 89       k_inh          carbon       log 1.00e-04          yr-1
#> 90     f14_inh          carbon     logit 5.00e-01             -
#> 91       f_min          carbon     logit 0.00e+00             -
#> 92       q_min          carbon       log 5.00e-02     kg C kg-1
#> 93       k_min          carbon       log 1.00e-05          yr-1
#> 94       x_min          carbon     logit 0.00e+00             -
#> 95       n_min          carbon       log 0.00e+00             -
#> 96       I_ref          carbon       log 3.00e-01 kg C m-2 yr-1
#> 97      fi_par       fine_clay     logit 3.50e-01             -
#> 98      fi_new       fine_clay     logit 3.50e-01             -
#> 99        r_kd       fine_clay     logit 2.50e-01             -
#> 100     p_slow   slow_minerals       log 6.50e+02        kg m-3
#> 101    kw_slow   slow_minerals       log 1.00e-06          yr-1
#>                                                                                                                                                                                                                             description
#> 1                                                                                                                                                                                                      Total carbon input to the column
#> 2                                                                                                                                                                                           e-folding depth of the carbon input profile
#> 3                                                                                                                                                                                                       Decay rate of the fast SOC pool
#> 4                                                                                                                                                                                                       Decay rate of the slow SOC pool
#> 5                                                                                                                                                                          Fraction of decayed fast carbon transferred to the slow pool
#> 6                                                                                                                                                                                               Bioturbation diffusivity at the surface
#> 7                                                                                                                                                                                                       e-folding depth of bioturbation
#> 8                                                                                                                                                                     Weathering rate of primary minerals at the surface and at 10 degC
#> 9                                                                                                                                                                                              Apparent activation energy of weathering
#> 10                                                                                                                                                                                              e-folding depth of weathering intensity
#> 11                                                                                                                                                                                Clay yield: weathered mass fraction that becomes clay
#> 12                                                                                                                                                                   Clay mobilisation rate at the surface and at reference percolation
#> 13                                                                                                                                                                                                 e-folding depth of clay mobilisation
#> 14                                                                                                                                                                                                Filter coefficient for suspended clay
#> 15                                                                                                                                                                           Base cations released per kg of weathered primary minerals
#> 16                                                                                                                                                               Base-cation concentration of percolating water at full base saturation
#> 17                                                                                                                                                                                                            Exchange capacity of clay
#> 18                                                                                                                                                                                                  Exchange capacity of organic carbon
#> 19                                                                                                                                                                                Root uptake rate of exchangeable bases at the surface
#> 20                                                                                                                                                                                                       e-folding depth of root uptake
#> 21                                                                                                                                                                                                     pH (H2O) at 50 % base saturation
#> 22                                                                                                                                                                                        Change of pH per unit of log10(BS / (1 - BS))
#> 23                                                                                                                                                                            pH at which half of the exchangeable acidity is aluminium
#> 24                                                                                                                                                     Kaolinisation rate of 2:1 clay at the surface, 10 degC and reference percolation
#> 25                                                                                                                                                                                                       Exchange capacity of kaolinite
#> 26                                                                                                                                         Desilication rate of kaolinite to gibbsite at the surface, 10 degC and reference percolation
#> 27                                                                                                                                                                                                        Exchange capacity of gibbsite
#> 28                                                                                                                                                           Iron (as Fe) released per kg of weathered primary minerals, kept as oxides
#> 29                                                                                                                                           Weathering rate of the resistant iron minerals (Fp), relative to the bulk primary minerals
#> 30                                                                                                             Weathering rate of the fast iron minerals (Fg: volcanic glass, olivine, pyroxene), relative to the bulk primary minerals
#> 31                                                                                                                                 Share of the iron oxides that moves with the mobilised clay (relative to the clay's mobile fraction)
#> 32                                                                                                                                               Temperature at which hematite and goethite are equally likely at reference percolation
#> 33                                                                                                                                                         Weight of log(percolation / reference) against hematite (drier soils redder)
#> 34                                                                                                                                                       Atmospheric deposition of base cations (dust, sea salt) onto the surface layer
#> 35                                                                                                                                               Reddening power of goethite relative to hematite (per unit Fe2O3), for the Munsell hue
#> 36                                                                                                                                   Time scale over which the iron oxides ripen to hematite (ferrihydrite and goethite give way to it)
#> 37                                                                                                                                           Calcite solubility in the soil water (Ca, at soil CO2): what the percolating water carries
#> 38                                                                                                                                                                                                     pH (water) of a calcareous layer
#> 39                                                                                                                                                                                  Share of sodium in the bases released by weathering
#> 40                                                                                                                                                              Mobility of sodium relative to the other bases in the percolating water
#> 41                                                                                                                                                                   Atmospheric deposition of sodium (sea salt) onto the surface layer
#> 42                                                                                                                              Sodium concentration the percolating water carries at most (sodium salts, apart from the calcite limit)
#> 43                                                                                                                                                                  pH (water) of a sodic layer (sodium carbonate in the soil solution)
#> 44                                                                                                                                                           Exchangeable sodium (share of the CEC) at which the pH is halfway to ph_na
#> 45                                                                                                                                                                        Depth of the ploughed layer, mixed every step (0: no tillage)
#> 46                                                                                                                              Share of the bases taken up by plants that leaves with the harvest instead of returning with the litter
#> 47                                                                                                      Share of the water taken up by roots that first carries bases down (0: the percolation below the root zone leaches every layer)
#> 48                                                                                                    Shift of ph50 for the organic exchange sites (weak acids counted in the CEC by sum of cations), per unit organic share of the CEC
#> 49                                                          Exponent of the fall of sodium mobility with the salt concentration of the water carrying the excess bases (Gapon exchange, the default: 0.5; 0: s_na at any concentration)
#> 50                                                                                                                                                          Base cations (Ca, Mg, K) removed with the harvest, taken from the root zone
#> 51                                                                                                                                                                            Munsell value (moist) of a horizon rich in organic matter
#> 52                                                                                                                                                    Munsell value (moist) of the mineral matrix without organic matter or iron oxides
#> 53                                                                                                                                             Organic carbon (% of the fine earth) that darkens the value by a factor e towards v_dark
#> 54                                                                                                                                                          Iron oxides (% Fe2O3 of the fine earth) that darken the value by a factor e
#> 55                                                                                                                                                    Munsell chroma (moist) of a matrix without iron oxides or organic matter (gleyed)
#> 56                                                                                                                                                                           Munsell chroma (moist) of a horizon rich in organic matter
#> 57                                                                                                                                                                        Chroma given by abundant yellow-brown (goethitic) iron oxides
#> 58                                                                                                                                                  Iron oxides (% Fe2O3 of the fine earth) at which their chroma is reached to 1 - 1/e
#> 59                                                                                                                                               Organic carbon (% of the fine earth) that masks the chroma of the oxides by a factor e
#> 60                                                                                                                                                            Extra chroma of red (hematitic, 10R) oxides relative to yellow-brown ones
#> 61                                                                                                                                               Reduction rate of iron oxides in a saturated layer with ample fresh carbon, at 10 degC
#> 62                                                                                                                                                                             Carbon input at which iron reduction is half its maximum
#> 63                                                                                                                                                                                       Oxidation rate of ferrous iron in aerated soil
#> 64                                                                                                                                                                                         Dispersion of ferrous iron in the soil water
#> 65                                                                                                                                         Retardation of ferrous iron relative to the percolating water (water content times sorption)
#> 66                                                                                                                                                                 Export of ferrous iron by flowing groundwater from a saturated layer
#> 67                                                                                                                                                                                             Effective diffusivity of CO2 in the soil
#> 68                                                                                                                                                                  Root respiration relative to the carbon input (distributed like it)
#> 69                                                                                                                                                                                  Soil creep coefficient: soil flux per unit gradient
#> 70                                                                                                                                                                                                e-folding depth of the creep velocity
#> 71                                                                                                                                                          Share of the water entering a profile that flows laterally to the one below
#> 72                                                                                                                                                                                                  e-folding depth of the lateral flow
#> 73                                                                                                                 Share of the slow carbon occluded in aggregates (particulate carbon; a part of the slow pool, exposed by the plough)
#> 74                                                                                                                                                 Release rate of the aggregate-occluded carbon of the ploughed layer to the fast pool
#> 75                                                                                                                                        e-folding depth of the uptake of bases by roots relative to zr, the depth of the water uptake
#> 76                                                                                                                            Erosion rate: lowering of the soil surface, the column moving up and parent material entering at the base
#> 77                                                                                            Deposition of mobile anions (chloride, sulphate, nitrate of the rain) that leave with the percolating water and carry bases out with them
#> 78                                                                                          Share of the carbon input that enters the surface layer as aboveground litter (the rest follows the roots, e-folding depth lambda); 0: none
#> 79                                                                                                                                                          Decrease of the decay rates with depth: kf and ks times exp(-kz z); 0: none
#> 80                                                                                                                                  Mineral protection: the slow decay rate ks times (clay / 200 kg m-3)^-b_clay in each layer; 0: none
#> 81                                                                                                                     Capillary rise from a water table at the surface; it falls as exp(-wt / z_cap) with the depth of the water table
#> 82                                                                                                                                                              e-folding depth of the capillary rise with the depth of the water table
#> 83                                                                                                                                        Cations carried by the groundwater that rises (salts left where it is taken up or evaporates)
#> 84                                                                                                                                                                                    Share of sodium in the cations of the groundwater
#> 85                                                                                       Share of the decay of the fast pool leached as dissolved organic carbon and sorbed deeper, in the deep pool Cd; at most 1 - h; 0: no deep pool
#> 86                                                                                                     Distance over which the dissolved organic carbon is sorbed as it moves down: the share left falls as exp(-distance / lambda_doc)
#> 87                                                                                                                                                   Decay rate of the deep pool Cd of sorbed dissolved carbon (mean residence 1000 yr)
#> 88                                                                       Organic carbon inherited from the parent material (sediment): in every layer at the start and in the parent material that enters the column, state Ci; 0: none
#> 89                                                                                                                                                                     Decay rate of the inherited carbon Ci (mean residence 10 000 yr)
#> 90                                                                                                                          Fraction modern of the inherited carbon when the sediment was deposited (0.5: a radiocarbon age of 5700 yr)
#> 91                                                                                      Share of the carbon decomposed in the slow and deep pools that is sorbed on the clay as mineral-associated carbon, state Cm; 0: no mineral pool
#> 92                                                                          Capacity of the clay for mineral-associated carbon: the share of the supply that meets occupied sites displaces what is held or, with x_min, is turned away
#> 93                                                                                                                                                           Decay rate of the mineral-associated carbon Cm (mean residence 100 000 yr)
#> 94  Share of the carbon meeting occupied sites of the clay that is turned away instead of displacing what is held (sorption hysteresis): the same stocks, older held carbon; 0: full exchange; 1: what is held leaves only by its decay
#> 95                                                             Power of the carbon input on the capacity of the clay, q_min (I_tot / I_ref)^n_min; 1: the held carbon is in proportion to the input; 0: one capacity whatever the input
#> 96                                                                                                                                                                 Carbon input at which the capacity of the clay is q_min (with n_min)
#> 97                                                                                                                                                        Share of fine clay (below 0.2 micrometres) in the clay of the parent material
#> 98                                                                                                                                                                                  Share of fine clay in the clay formed by weathering
#> 99                                                                                                                                                                   Mobility of the coarse clay relative to that of the fine clay (kd)
#> 100                                                                                             Slow primary minerals of the parent material (feldspars and the like that outlast the bulk ones), state Ps, in every layer at the start
#> 101                                                                                                                                                          Weathering rate of the slow primary minerals at the surface and at 10 degC
p <- pg_params(kf = c(0.4, 0.6), B = 2)
```
