# v2 processes: calibration and checks

Written by `dev/v2_run.R` (design.md, section 4.10). Munsell value and chroma
are moist; organic carbon (OC) and iron oxides (Fe, as Fe2O3) in % of the fine
earth.

## 1. Munsell value and chroma: calibration

Measured horizons of the USGS Bulletin 1590 chronosequences with moist value and
chroma, organic carbon and dithionite iron, calcareous horizons (designation `ca`
or `k`) left out. The form of the oxides (`red`, 0 at 10YR and yellower, 1 at
10R) is that of the observed hue: `oxide_redness()` at the geometric centre of
the redness range each hue stands for in the hue relation (section 4.4.5),
interpolated between hue pages. `c_grey` is fixed at 1 (the chroma of a matrix
with neither oxides nor organic matter: a gleyed matrix); the other parameters
are least squares (`nls`, port algorithm). All horizons:

```
      relation   n  rmse sd_observed
         value 306 0.599       0.751
      value_oc 306 0.643       0.751
        chroma 306 0.922       1.414
 chroma_noform 306 1.012       1.414
```

Fitted parameters (the package defaults, `pg_param_table()`):

```
 parameter value
    v_dark 2.360
   v_light 4.420
      oc_v 1.780
      fe_v 7.950
    c_dark 2.210
      c_fe 2.980
      fe_c 0.332
      oc_c 1.040
     a_red 1.010
```

Leave one chronosequence out (RMSE on the held-out one; `mean`: the mean of the
training horizons; `value_oc_only`: value from organic carbon alone;
`chroma_no_form`: chroma without the form of the oxides):

```
               held_out   n value value_oc_only value_mean chroma
 Colorado alpine gneiss  24 0.598         0.683      0.922  1.233
          Cowlitz River  21 0.671         0.650      0.727  1.333
                 Honcut 145 0.565         0.661      0.643  0.871
                 Merced  82 0.756         0.718      0.822  1.202
                Ventura  34 0.730         0.760      0.924  1.295
 chroma_no_form chroma_mean
          1.151       1.378
          1.385       1.542
          0.807       1.648
          1.314       1.291
          1.398       1.918
```

Calcareous horizons (designation `ca` or `k`, n = 137, Basin, Kane fan, Transition, Ventura; iron taken as 0 where not measured): observed minus predicted value 1.24. Calcite lightens a soil, which the relation does not represent.

## 2. Munsell value and chroma: simulated chronosequences

The four chronosequences of M4 and M6 with the M4 rates, the parent iron of
`dev/m6_iron.R` and the processes carbon, weathering, iron oxides,
kaolinisation, gibbsite, illuviation, bioturbation and colour; each observed
non-calcareous horizon against the thickness-weighted mean of the simulated
layers within its limits. `measured_inputs`: the relation applied to the
measured organic carbon and iron and the observed hue (the error of the
relation alone); `mean`: the mean of all the observed horizons.

```
          site   n obs_value sim_value rmse_value rmse_value_measured_inputs
 Cowlitz River  45      3.73      3.26       0.79                       0.62
        Honcut 147      3.47      3.40       0.58                       0.53
        Merced 128      3.66      3.83       0.69                       0.68
       Ventura  34      3.57      3.53       0.80                       0.70
           all 354      3.58      3.55       0.67                       0.61
 rmse_value_mean obs_chroma sim_chroma rmse_chroma rmse_chroma_measured_inputs
            0.79       3.94       3.50        1.32                        1.27
            0.68       4.21       4.08        0.68                        0.69
            0.71       3.95       3.85        0.92                        0.87
            0.92       2.41       3.13        1.31                        1.19
            0.73       3.91       3.83        0.94                        0.87
 rmse_chroma_mean
             1.59
             1.30
             1.40
             1.96
             1.45
```

Error of the simulated inputs of the relation on the same horizons:

```
               quantity rmse  bias
     organic carbon (%) 0.64 -0.15
 dithionite Fe (g kg-1) 3.38  0.29
```

Mean by depth (observed and simulated):

```
            layer value_moist sim_value_moist chroma_moist sim_chroma_moist
          0-20 cm        3.12            3.35         2.97             3.15
         20-50 cm        3.54            3.48         3.53             3.56
 50 cm and deeper        3.84            3.69         4.55             4.30
```

![Colour](figures/v2_colour.png)

## 3. Decalcification

**Kane fan** (Bighorn Basin, MAT 7.2 C, MAP 165 mm; calcareous alluvium of
sedimentary rocks, 5 to 585 kyr). The data have no measured CaCO3: the check is
the top of the first horizon designated `ca` against the simulated top of the
calcareous material (first layer with at least 0.5 % CaCO3). Parent CaCO3 5, 10
and 20 %; Turc percolation with year-to-year rainfall variability (`prec_cv` =
0.35, 4.6 mm yr-1), no dust. Observed mean by age and simulated front (cm), with
the CO2-dependent solubility (`decalcification`):

```
    age first_ca_cm caco3_5% caco3_10% caco3_20%
   5000         6.0       35         0         0
  65000         7.5      115        85        50
 100000        10.5      130       105        70
 315000        12.0      230       165       125
 410000         8.0      280       190       140
 505000         5.0       NA       215       155
 585000         6.0       NA       235       165
```

The same with a constant solubility `c_cal` (process `carbonates` alone):

```
    age first_ca_cm caco3_5% caco3_10% caco3_20%
   5000         6.0       40        10         0
  65000         7.5      120        90        60
 100000        10.5      140       110        75
 315000        12.0      250       175       130
 410000         8.0       NA       200       150
 505000         5.0       NA       230       165
 585000         6.0       NA       255       175
```

With calcareous dust (`bdep`, molc m-2 yr-1; 10 % CaCO3 in the parent material): the
front and the depth of the largest calcite content (`peak`, cm):

```
    age first_ca_cm front_dust_0 front_dust_0.003 front_dust_0.01
   5000         6.0            0                0               0
  65000         7.5           85               85              75
 100000        10.5          105              100              90
 315000        12.0          165              155             130
 410000         8.0          190              170             140
 505000         5.0          215              190             150
 585000         6.0          235              205             155
 front_dust_0.03 peak_dust_0 peak_dust_0.003 peak_dust_0.01 peak_dust_0.03
               0          60              60             60             55
              50         100             100             95             90
              60         110             110            105             95
              75         170             155            135            110
              75         195             175            145            115
              75         220             195            155            120
              75         240             210            160            120
```

**Humid case** (MAT 10 C, MAP 800 mm, 10 kyr). Soil CO2 and calcite solubility
with the default carbon inputs (no respiration term), and the front after 10 kyr
against the mass balance `c_cal q t / Cc0` of a front that all the percolating
water reaches at saturation (constant solubility):

```
 depth_cm pco2_atm solubility_molc_m3
      2.5 0.000869               1.33
     12.5 0.002080               1.78
     22.5 0.002690               1.94
     47.5 0.003230               2.06
     97.5 0.003340               2.08
    197.5 0.003350               2.08
```

```
 caco3_pct perc_m_yr front_10kyr_constant front_10kyr_co2 mass_balance_constant
        10     0.311                   NA             290                   300
        15     0.311                  225             190                   222
        20     0.311                  170             145                   167
        30     0.311                  115             100                   111
```

![Decalcification](figures/v2_decalcification.png)

## 4. Redox and catena

**Hydrosequence.** Five profiles 10 kyr old (MAT 12 C, percolation 0.25 m yr-1,
10 g kg-1 inherited Fe oxides), mean water table at 0.3 to 5 m with a
seasonal amplitude of 0.4 m, processes carbon, weathering, iron oxides,
illuviation, redox, bioturbation and colour. Field rules: a gleyed (depleted)
matrix has chroma 2 or less and value 4 or more; redox concentrations are
counted where they hold at least 2 % of the oxides (a proxy of their area).

```
 water_table_m saturated_half_year_cm gleyed_matrix_cm redox_concentrations_cm
           0.3                 30-200           35-105                    0-90
           0.6                 60-200           35-105                   0-110
           1.0                100-200            NA-NA                   0-140
           2.0                  NA-NA            NA-NA                   NA-NA
           5.0                  NA-NA            NA-NA                   NA-NA
 max_redox_conc_pct min_matrix_fe_pct iron_lost_kg_m2
               98.9              0.01           4.689
               96.7              0.04           1.606
               77.9              0.25           0.143
                0.6              0.98           0.000
                0.0              0.98           0.000
```

Iron balance without transport (weathering, iron oxides, redox; 50 steps): largest error 7.1e-15 kg m-2; largest change of Fo between 50 and 400 steps 1.1e-02 kg m-3.

**Catena.** Five profiles of 20 m (summit to toeslope, slopes 2 to 25 %), the
water table rising downslope (5 to 0.4 m), 10 kyr, the processes above with
leaching, with and without the catena (lateral water, bases and soil creep):

```
  position slope water_table_m perc_mm soc_kg_m2 soc_kg_m2_no_catena
    summit  0.02           5.0     238     11.82               11.85
  shoulder  0.15           5.0     215     11.68               11.85
 backslope  0.25           3.0     234     11.72               11.85
 footslope  0.10           1.0     267     12.04               11.85
  toeslope  0.02           0.4     282     11.96               11.85
 bases_molc_m2 bases_molc_m2_no_catena produced_kg_m2 buried_kg_m2
            60                      58             16            0
            65                      58            107            0
            62                      58             83            0
            56                      58              0          123
            53                      58              0           66
 exported_kg_m2 chroma_50cm redox_conc_50cm_pct
              0           4                 0.0
              0           4                 0.0
              0           4                 0.0
              0           4                 1.8
             15           2                96.6
```

Mineral balance of the hillslope (primary minerals and clay, kg per m of contour, the same run without iron oxides and redox): error 4.1e-09.

![Redox and catena](figures/v2_redox_catena.png)

