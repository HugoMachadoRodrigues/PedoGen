# Reproducing the results

The scripts in this folder produce every result reported in `design/`:
the fits to the USGS chronosequences (M4), the rates learned across sites
(M5), the regional fits to the KSSL pedons, the validation of the soil
chemistry, colour and mineralogy (M6), the land-use scenarios and the
science tests of December 2026. They are not part of the package and are
not installed with it; they run from a clone of the repository.

Every script starts with a comment that says what it does, what it reads,
what it writes and how to run it. All are run from the package root with
`Rscript dev/<script>.R`, and all write to `dev/output/` (not under version
control) and, for the reports, to `design/`.

## Set-up

```r
# from a clone of https://github.com/HugoMachadoRodrigues/PedoGen
install.packages(c("devtools", "aqp", "ranger", "terra", "covr"))
install.packages("soilKey", repos = "https://hugomachadorodrigues.r-universe.dev")
devtools::install_deps(dependencies = TRUE)
torch::install_torch()
```

The scripts load the package with `devtools::load_all()`, so they use the
code of the clone. `PG_THREADS` sets the torch threads of a run (default 2).

## Data

| Data | Used by | How to get it | Size |
|---|---|---|---|
| USGS Bulletin 1590 chronosequences (Rogness et al. 2024) | M4, M5, M6, `sci_*` | shipped with the package (`usgs1590_profiles`, `usgs1590_horizons`, `usgs1590_clay_minerals`); rebuilt by `data-raw/usgs_bulletin_1590.R` | none to download |
| KSSL laboratory and morphology snapshots, release 2026.07 | `m5r_*` | `install.packages("labtaxa")`, then `labtaxa::load_labtaxa()` and `labtaxa::load_labmorph()` download and cache them | about 80 MB |
| WorldClim 2.1, 10 arc-minutes: the 19 bioclimatic variables and elevation | `m5r_*` | `geodata::worldclim_global("bio", res = 10, path = "dev/output/worldclim")` and `geodata::elevation_global(res = 10, path = "dev/output/worldclim")`, giving `dev/output/worldclim/climate/wc2.1_10m/` | 53 MB |
| USGS geologic maps of California, Oregon and Washington, OFR 2005-1305 (Ludington et al. 2007), v1.3: `CAgeol_dd.zip`, `ORgeol_dd.zip`, `WAgeol_dd.zip` and the matching `*csv.zip` | `m5r_geol_ages.R` (the `_geo` variant) | from mrdata.usgs.gov/geology/state, unpacked into `dev/output/usgs_geol/` (`CAgeol_dd/`, `ORgeol_dd/`, `WAgeol_dd/` with the shapefiles, and the csv tables) | 54 MB |
| USGS Water Data OGC API: the latest depth to water of the wells (parameter 72019, `latest-field-measurements`) and their depth (`monitoring-locations`), California, Oregon and Washington | `m5r_groundwater.R` (the `_chemgw` variant) | downloaded by the script into `dev/output/groundwater/` (`usgs_levels_*.csv`, `usgs_wells_*.csv`) | 27 MB |
| Water Quality Portal: specific conductance and sodium of the wells of the three states (Result and Station tables) | `m5r_groundwater.R` | downloaded by the script into `dev/output/groundwater/` (`wqp_*.zip`) | 6 MB |
| Equilibrium water-table depth, North America, 30 arc-seconds (Fan et al. 2017), `NAMERICA_WTD_annualmean.nc` | `m5r_groundwater.R`, where no well is near | downloaded by the script (thredds-gfnl.usc.es) into `dev/output/groundwater/` | 69 MB |
| Cosmogenic exposure ages, expage-202610 (Heyman; expage.github.io, CC0), `expage-202610.txt` | `m5r_dated_ages.R` (the `_dated` variant) | from expage.github.io, into `dev/output/expage/` | 4 MB |
| SSURGO through Soil Data Access (USDA-NRCS, sdmdataaccess.sc.egov.usda.gov): the map unit under each pedon, its components, their monthly soil moisture (`comonth`, `cosoilmoist`) and the map-unit water-table aggregates (`muaggatt`) | `m5r_seasonal_wt.R` (the `_chemwt` variant) | queried by the script into `dev/output/ssurgo/` (csv) | 1 MB |
| International Soil Radiocarbon Database (Lawrence et al. 2020), `ISRaD_extra.rda`; atmospheric 14C `Graven_2017.rda` and `future14C.rda` | `m5r_radiocarbon.R` (the `_cd14` variant), `data-raw/atm14c.R` | from github.com/International-Soil-Radiocarbon-Database/ISRaD, branch main (`ISRaD_data_files/database/`, `Rpkg/data/`), into `dev/output/israd/` | 3 MB |
| Irrigated land of the United States, MIrAD-US version 4 (USGS, doi:10.5066/P9NA3EO8), `mirad250m_02v4.zip`, `_07v4`, `_12v4`, `_17v4` | `sci_sodic_irrigation.R` | from the ScienceBase item 5db08e84e4b0b0c58b56e04f, unzipped into `dev/output/irrigation/m02`, `m07`, `m12` and `m17` | 8 MB |
| Siuslaw River terraces: Table A1 of Hunter et al. (2023, Geoderma 436, 116531; NSF PAR 10493769) and the supplement of Obeidy and Polizzotto (2024, PMC10919350; CC BY-NC-ND), `NIHMS1967015-supplement-1.docx` | `sci_siuslaw.R` | by hand in a browser; the horizons typed into `dev/output/siuslaw/siuslaw.csv` (terrace, age_kyr, elevation, top, bottom, bd, soc_pct, clay_pct), not in the repository | 4 MB |
| NADP/NTN rain chemistry, 17 stations | `m6_deposition_fit.R` | the station means are written in the script (read from nadp.slh.wisc.edu) | none to download |

## Order of the runs

Times are on a laptop with 2 threads per run; runs of the same step are
independent and can go in parallel.

1. **M4, chronosequence fits** (about 10 min per site):
   `m4_run_chrono.R "Cowlitz River"`, `"Honcut"`, `"Merced"` and
   `"Ventura"`; then `m4_summarise.R`
   (`design/m4-results.md`). Every M6 and `sci_*` script reads these fits.
2. **M5, rates from climate across the chronosequences** (the four and
   Colorado alpine gneiss): `m5_run.R all`, then `m5_run.R "<site>" 0.25`
   for each site left out, as its header lists; `m5_summarise.R`.
3. **M5 regional, KSSL pedons:**
   - `m5r_prepare.R` (needs labtaxa and WorldClim), then
     `m5r_chem_prepare.R` (pH, base saturation, dithionite iron, the
     exchangeable sodium percentage and the distance to the sea);
   - `m5r_geol_ages.R` (needs the geologic maps): the age prior of each
     pedon truncated to the age range of its map unit, for `_geo`;
   - `m5r_dated_ages.R` (after `m5r_geol_ages.R`, needs expage): the
     cosmogenic ages of dated moraines in place of the prior of the pedons
     on the same glacial units, for `_dated`;
   - `m5r_groundwater.R` (downloads its data): the water-table depth and
     the salinity and sodium of the groundwater near each pedon, for
     `_chemgw`;
   - `m5r_seasonal_wt.R` (after `m5r_groundwater.R`; queries SSURGO): the
     depth of free water in each month of the soil survey component of
     each pedon, for `_chemwt`;
   - `m5r_radiocarbon.R` (needs ISRaD and WorldClim): the radiocarbon
     profiles of the region with their soil-forming factors, for `_cd14`,
     `_cdz14`, `_ci14`, `_ci14f`, `_ci14d`, `_cj14`, `_cm14`, `_cm14k`,
     `_cm14x`, `_cm14h` and `_cm14xh`;
   - `m5r_chrono_training.R` (after `m5r_radiocarbon.R`): the USGS
     chronosequences as training profiles, and the radiocarbon profiles
     that lie on them or repeat others, for `_cm14xs` and `_cm14xt`;
   - `m5r_run.R <fold> <model>` for folds 1 to 5 and each model of its
     header (about 7-10 min per fit with `_cz` and `_cl`; 15-25 min with
     `_czs`, `_clf`, `_geo`, `_dated`, `_cd`, `_chem`, `_chemdep`,
     `_chemph`, `_chemfe`, `_chemna` and `_chemnal`; about 40 min with
     `_cd14` and `_cdz14`; about 1 h with `_chemcap`, `_chemgw` and
     `_chemwt`; 1.5 h with `_full`, `_ci14`, `_ci14f` and `_ci14d`; about
     3 h with `_cj14`, `_cm14` and `_cm14k`, 20 fits at a time; about
     70 min with `_cm14x`, `_cm14h` and `_cm14xh`, 10 at a time; 75 to
     100 min with `_cm14xs`, `_cm14xt`, `_cm14xsg` and `_cm14xtg`, 10 at
     a time; about 1 h with `_cm14xtc` and `_cm14xtgc`, and 75 min with
     `_cm14xtgu` and `_cm14xtgl`, 5 at a time);
   - `m5r_baselines.R`, `m5r_predict.R`, `m5r_chrono.R`,
     `m5r_chrono_baselines.R`;
   - `m5r_summarise.R` (`design/m5-regional-results.md`).
   - `m5r_compare.R`: the variants `_itot`, `_lam`, `_chem`, `_chemdep`,
     `_chemph`, `_chemfe`, `_cz`, `_czs`, `_full`, `_geo`, `_dated`,
     `_cl`, `_clf`, `_cd`, `_cd14`, `_cdz14`, `_ci14`, `_ci14f`,
     `_ci14d`, `_cj14`, `_cm14`, `_cm14k`, `_cm14x`, `_cm14h`, `_cm14xh`,
     `_cm14xs`, `_cm14xt`, `_cm14xsg`, `_cm14xtg`, `_cm14xtc`,
     `_cm14xtgc`, `_cm14xtgu`, `_cm14xtgl`, `_chemna`, `_chemnal`,
     `_chemcap`, `_chemgw` and `_chemwt` against
     the regressions, for SOC, clay, pH, base saturation, iron and the
     exchangeable sodium percentage.
   - `m5r_radiocarbon_eval.R` (after the `_cd`, `_cd14`, `_cdz14`,
     `_ci14`, `_ci14f`, `_ci14d`, `_cj14`, `_cm14`, `_cm14k`, `_cm14x`,
     `_cm14h`, `_cm14xh`, `_cm14xs`, `_cm14xt`, `_cm14xsg`,
     `_cm14xtg`, `_cm14xtc`, `_cm14xtgc`, `_cm14xtgu` and `_cm14xtgl`
     fits): the Delta-14C of
     the ISRaD profiles by depth, the fitted deep pool, the inherited
     carbon and the carbon held by the clay.
   - `sci_age_prior.R <models>` (comma-separated, after the fits): the
     predictions of the held-out pedons averaged over their age prior
     (Gauss-Hermite, 7 nodes) instead of taken at its median.
   - `sci_geol_ages.R` (after `m5r_geol_ages.R`): the held-out pedons
     predicted with the geologic age priors, without a refit.
   - `sci_radiocarbon_ridge.R` (after fold 1 of `_cd14`): the deep pool
     along its ridge of equal stocks, and `kz`, without a refit; prints
     the likelihood of the stocks and of the radiocarbon.
   - `sci_radiocarbon_age.R` (after `m5r_radiocarbon_eval.R`): the
     Delta-14C error by soil age and depth, the inherited carbon fitted
     for each parent material, and the shared carbon parameters of the
     `_cj14`, `_cm14`, `_cm14k`, `_cm14x`, `_cm14h` and `_cm14xh` fits.
   - `sci_split_step.R` (after `m5r_compare.R`, `m5r_chrono.R` and
     `m5r_radiocarbon_eval.R`): the fits with the decay and the mixing of
     the carbon in one step against the same fits before 2026-12-21, kept
     with their evaluations in `dev/output/split_step/`.
   - `sci_split_ages.R <fold> [package folder]`: how far the latent ages
     of `linear` had fitted the error of the split step.
   - `sci_mineral_exchange.R <part>`: why the subsoil carbon of old
     soils is too young under the carbon held by the clay. `minerals`
     (needs labtaxa): the subsoil carbon of the KSSL pedons against clay,
     dithionite iron and the oxalate extracts, and these minerals on the
     Merced terraces; `pools` (after fold 1 of `_cm14`): how full the clay
     of the dated profiles is and the radiocarbon of each pool; `scan
     <set>`: fold 1 of `_cm14` with the capacity, bioturbation, slow decay
     or sorption hysteresis changed, without a refit; `compare` (after
     `m5r_compare.R`, `m5r_chrono.R` and `m5r_radiocarbon_eval.R`): the
     `_cm14x` fits against `_cm14`.
   - `sci_held_ages.R <part>`: the latent ages and the radiocarbon.
     `ages`: how far the fitted ages of the latent-age models lie from
     their prior, for the KSSL pedons and the dated and undated
     radiocarbon profiles; `compare` (after `m5r_compare.R`,
     `m5r_chrono.R` and `m5r_radiocarbon_eval.R`): the `_cm14h` and
     `_cm14xh` fits, which hold the ages of the radiocarbon profiles,
     against those with all ages latent and with fixed ages.
   - `sci_chrono_training.R` (after `m5r_compare.R`, `m5r_chrono.R`,
     `m5r_chrono_baselines.R` and `m5r_radiocarbon_eval.R`): the
     `_cm14xt` fits, with the chronosequences in training, against
     `_cm14xs`, each chronosequence scored by the fold that leaves it out.
     The other variants with radiocarbon had soils of Cowlitz River and
     Merced in training.
   - `sci_tied_ages.R <part>`: the latent ages tied by landform. `twin
     <seed>`: synthetic soils with a prior three times too old, with one
     age per profile and with one shift for the group; `shift <model>`:
     the held-out pedons of a fit with one age per pedon predicted at the
     mean shift of their group, without a refit; `compare` (after `shift`
     for `linear_cm14xs` and `linear_cm14xt`, `m5r_compare.R`,
     `m5r_chrono.R` and `m5r_radiocarbon_eval.R`): the `_cm14xsg` and
     `_cm14xtg` fits against those with one age per pedon and with fixed
     ages.
   - `sci_group_ages.R <part>` (after the `linear_cm14xtg` fits): why the
     old landforms look young, without new fits. `data` and `trend`: the
     clay of the KSSL pedons and of the dated soils against age and
     against the clay they start from; `scan <fold> <model>`, then `ages
     <model>` and `shape <model>`: the ages at the fitted rates;
     `response <fold> <model>`: the clay of the model against age; `twin
     <fold> <model>`, then `twin_table <model>`: synthetic pedons of known
     age; `matched <fold> <model>`, then `matched_ages <model>`: the start
     solved for each age. The parts by fold take 1 to 2 minutes each, five
     at a time on one thread each. `start <seed>`: a synthetic region with
     the start of the clay taken from the deepest horizon, estimated or
     known. `refit` (after `m5r_run.R` for `linear_cm14xtgc` and
     `known_cm14xtc`, `m5r_chrono.R` and `m5r_radiocarbon_eval.R`): the
     regional fits with the start estimated against those before. `trust
     <fold> <model>`, then `trust_table`: how closely the start of a new
     pedon should follow its deepest horizon.
   - `sci_parent_texture.R <part>` (after the `linear_cm14xtgc` and
     `known_cm14xtc` fits): the silt-to-sand ratio as a witness of the
     parent material, without new fits. `data` first (sand and silt from
     the labtaxa snapshot); then `stability`, `origin` and `layers`, some
     seconds each; `predict <fold> <model>`, some minutes each on one
     thread, then `table`. `refit` (after `m5r_run.R` for
     `linear_cm14xtgu` and `linear_cm14xtgl`, which need `data`, and
     `m5r_radiocarbon_eval.R`): the rates learned on the most uniform and
     on the most layered profiles against the reference, about a minute.
     `chorizon`, half a minute, and `endages <fold>`, 20 s each in
     parallel, then `endages_table` (after `sci_group_ages.R scan <fold>
     linear_cm14xtg`): the pedons that end in a C horizon against those
     that end in a B.
   - `sci_esp_groups.R` (after the `_chemnal`, `_chemgw` and `_chemwt`
     fits): the sodium error by water table and groundwater salinity.
   - `sci_esp_drainage.R` (after the `_chemgw` and `_chemwt` fits): what
     drainage and gypsum tell of the sodic soils, and the spread of the
     simulated sodium, without new fits; under a minute on five cores.
   - `sci_esp_uncertainty.R <part>` (after `m5r_groundwater.R` and the
     `linear_chemgw` and `linear_chemwt` fits): the sodium of the held-out
     pedons averaged over the uncertainty of their inputs, without new
     fits. `errors` measures the errors of the inputs; then `predict`,
     `scatter` and `shrink <fold> <model>`, the folds in parallel (a few
     minutes each), and `table`, `scatter_table` and `shrink_table`.
   - `sci_layered_parent.R <part>` (after `sci_parent_texture.R data` and
     the `linear_cm14xtg` fits): the clay each layer starts from by its
     silt-to-sand ratio. `slope`, then `predict <fold> <model>`, the folds
     in parallel (one to two minutes each), and `table <model>`; `refit`
     after the `linear_cm14xtgr` fits and `predict` for them.
   - `sci_carbon_error.R <part>` (after `m5r_baselines.R` and the
     `linear_cm14xtg` fits): what the error of the held-out carbon follows.
     `data`, then `error`, `causes`, `method` and `response`, in parallel
     (under a minute each); `folds`, `sample` and `input` for the advantage
     of the forest in folds 3 and 5 (up to a minute and a half).
   - `sci_clay_rates.R <part>` (after `sci_layered_parent.R`): why the rates
     learned with the start by layer lose at Honcut. `sites`, `swap` and
     `stock <fold>` in parallel (about a minute each), then `table`. After
     the `linear_cm14xtgrp` and `linear_cm14xtgrpf` fits, `held <fold>` in
     parallel, then `confirm`.
   - `sci_fine_clay.R <part>` (after the fits of `sci_clay_rates.R`): the
     fine clay as a witness of the clay that moved. `data`, then `signal`;
     `predict <fold>` in parallel, then `table` and `classes`; `site <name>`
     in parallel, then `dated` (all under a minute).
   - `sci_two_clays.R <part>` (after the `linear_cm14xtg2` fits, which need
     `sci_fine_clay.R data`, and `sci_fine_clay.R site`): fine and coarse
     clay in the fits against the reference. `site <name>` in parallel, then
     `table`; `swap <name>` in parallel (all under a minute).
   - `sci_siuslaw.R` (after the fold 3 fits of `linear_cm14xtg` and
     `linear_cm14xtg2`): the test on dated soils that no fit has seen (under
     a minute).
   - `sci_clay_ceiling.R <part>` (after the `linear_cm14xtg` fits): the most
     clay the model can form, and a second stock of primary minerals set by
     the total elements. `minerals` and `budget`; `predict <fold>` in
     parallel, then `table` and `siuslaw` (each a minute or less).
   - `sci_slow_minerals.R <part>` (after `sci_clay_ceiling.R minerals`, the
     `linear_cm14xtgs` fits of folds 1 to 5 and the `linear_cm14xtgm` fits of
     folds 3 and 4): the slow stock of primary minerals in the fits, tested
     on the marine terraces of Santa Cruz and Mattole. `predict <fold>` in
     parallel, then `table`; `why <fold>` (1, 3 and 4), then `whytable`, for what the
     new fits changed.
   - `m5r_minerals_download.R` (needs the network), then
     `sci_parent_minerals.R <part>` (after the `linear_cm14xtg`,
     `linear_cm14xtgc` and `linear_cm14xtgs` fits and the geologic maps):
     whether the minerals of the parent material set the clay formed.
     `formed <fold>` in parallel, then `rock`, `counts` and `minerals`;
     `left <fold>` in parallel, then `loss` (each a minute or less);
     `grains` for the fits `linear_cm14xtgw`.
   - `sci_grains_fit.R <part>` (after the `linear_cm14xtgw` fits): the grains
     as a witness of the weathering in the fits. `predict <fold>` in
     parallel, then `table`; `slower <fold>` in parallel, then `slowertable`;
     with `PG_GRAINS=wh`, `predict` and `table` for the `linear_cm14xtgwh`
     fits; `where` after both (each a minute or less).
   - `sci_carbon_input.R <part>`: does the carbon input differ between
     pedons? `data`, then `response`, `factor` and `witness` in parallel,
     then `carry` (each a minute or less); `topsoil <fold>` in parallel (five
     minutes), then `topsoiltable`; `package <fold>` in parallel (four
     minutes), then `packagetable`, for `pg_topsoil_input()`.
   - `sci_deep_input.R <part>` (after `sci_carbon_error.R data` and
     `sci_carbon_input.R response`): why a larger carbon input stays shallow.
     `slope`; `pools <fold>` in parallel, then `poolstable`, `laws` and
     `radiocarbon` (each a minute or less); `refit <fold> <same|own|own50>`
     in parallel (15 minutes each), then `refittable`; `package <fold>` in
     parallel (two minutes), then `packagetable`, for `n_min`.
   - `sci_told_forest.R <part>` (after the parts `pools` and `package` of
     `sci_deep_input.R`): what the random forest does better with the same
     topsoil. `who`, `linear`, `gradient` and `near`; `shape <fold>` in
     parallel, then `model`; `package <fold>` in parallel, then
     `packagetable`; `default <fold>` in parallel, then `defaulttable` (each
     a minute or two).
   - `sci_deep_rest.R <part>` (after the part `default` of
     `sci_told_forest.R`): what is left to the random forest below 60 cm.
     `where`, `causes` and `ladder` (under a minute each); `space <50|100|200>`
     in parallel (three minutes), then `spacetable`.
   - `sci_sodic_pairs.R <pairs|model|correct|scale>` (after
     `sci_esp_uncertainty.R`): what tells a sodic soil from its neighbour
     under the same rain (in parallel, under a minute each).
   - `sci_texture_water.R` (after `sci_esp_uncertainty.R`): percolation and
     capillary rise that depend on the texture, and the sodic soils.
     `water`; `run <fold> <model>` in parallel, for both models (a minute in
     all); `table` and `why`.
   - `sci_inherited_depth.R` (after `sci_deep_input.R pools` and
     `sci_told_forest.R default`): inherited carbon by depth, clay, parent
     material and buried horizon. `where`, `laws` and `known` (seconds each).
   - `sci_clay_filling.R` (after `sci_deep_input.R pools`): a capacity of the
     clay that opens with time. `where`; `run <fold>` in parallel (6 minutes);
     `table`.
   - `sci_subsoil_rain.R` (after `sci_deep_input.R pools`): the error of the
     subsoil radiocarbon and the rain. `lead`; `run <fold>` in parallel (3
     minutes); `table`.
   - `sci_sodic_irrigation.R` (after `sci_esp_uncertainty.R`, with the
     irrigation maps): irrigation and the sodic soils. `maps` and `test`
     (under a minute each).

   Since 2026-12-21 the carbon decays and is mixed in one step
   (`design/design.md`, section 4.4.1). The models `known`, `linear`,
   `_cd`, `_cd14`, `_cj14` and `_cm14` were fitted again with it. The
   others keep the rates and the predictions of the step before, and
   `m5r_chrono.R` predicts again with the step of the package, so give it
   the refitted models only: `PG_MODELS=known,linear,known_cd14,...`. The
   `_cm14x`, `_cm14h` and `_cm14xh` fits (2026-12-21) and the `_cm14xs`,
   `_cm14xt`, `_cm14xsg`, `_cm14xtg`, `_cm14xtc` and `_cm14xtgc` ones
   (2026-12-22) and the `_cm14xtgu` and `_cm14xtgl` ones (2026-12-23)
   were made with the same step.
4. **M6, soil chemistry, colour and mineralogy:**
   - `m6_calibrate.R` and `m6_deposition_fit.R` (relations fitted on
     measured horizons and rain);
   - `m6_bases.R <site> [kb] [kk]` and `m6_kb.R` (the choice of `cb` and
     `kb`), then `m6_summarise_bases.R`;
   - `m6_validate.R 0.0562`, `m6_validate.R 0.0562 3e-5` and
     `m6_validate.R 0.0562 3e-5 1e-6`, then `m6_summarise_validation.R`
     (`design/m6-validation-results.md`);
   - `m6_holdout.R`, `m6_trajectories.R`, `m6_summarise.R`;
   - `m6_land_use.R`, `PG_SPINUP=0 PG_DRAWS=2 Rscript dev/m6_land_use.R`
     and `m6_summarise_land_use.R` (`design/m6-land-use-results.md`).
5. **Science tests** (`sci_*.R`, a few minutes to an hour each): each tests
   one open limit and writes `dev/output/sci_<name>.rds`; `design/design.md`
   reports what each found. The ones dated before 2027-01-01 were run with
   the exchange capacities and the biocycling of that time: set
   `PG_CEC=40/300` and `PG_KB=1e-4` to repeat them. `sci_cec.R` is the
   study that changed them; its `lab` step reads the local copy of the national laboratory
   data that the package labtaxa keeps.
6. **Package:** `coverage.R` (coverage and README badge), `readme_figures.R`,
   `benchmark_m1.R`, `m3_identifiability.R`.

## Settings through the environment

Several scripts read settings from environment variables, so that a scan
does not need a copy of the script: `PG_ITER` (iterations of a regional
fit, for a quick try), `PG_CV` (damping of the rain variability),
`PG_SNA`, `PG_NDEP`, `PG_NDEP_VENTURA`, `PG_DUST_VENTURA`, `PG_ZB_HONCUT`,
`PG_BDEP_LIT`, `PG_SPINUP`, `PG_DRAWS`, `PG_BTAG`. The header of
`dev/m6_deposition.R` documents those of the deposition. Without them, the
scripts reproduce the reported results.
