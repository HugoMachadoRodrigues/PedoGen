# M5 regional: pH and base saturation of the KSSL horizons (2026-12-16),
# added to dev/output/m5r_data.rds as `ph` (pH in water) and `bs` (base
# saturation by sum of cations at pH 8.2, %, as in the USGS chronosequences;
# NH4OAc at pH 7 where it is missing), matched by pedon and horizon top.
# Base saturation is capped at 100 % and pH at 8.2: the regional model has no
# calcite or sodium (calcareous and sodic horizons are left out of both).
# Also the dithionite-citrate iron (`iron`, Fe of the oxides, kg m-3, from
# its % of the fine earth with the density and coarse fragments of the clay)
# and the distance of each pedon to the sea (see also the sodium columns
# below) (`coast_km`, km), for the
# atmospheric deposition of bases (pg_deposition()): from the sea cells of
# WorldClim 2.1 at 10 arc-minutes (cells of 18 km); it gives 115, 183, 140
# and 15 km for Cowlitz River, Honcut, Merced and Ventura, measured on the
# map as 104, 190, 136 and 8 (dev/m6_deposition.R).
# Usage (from the package root, after dev/m5r_prepare.R):
#   Rscript dev/m5r_chem_prepare.R
d <- readRDS("dev/output/m5r_data.rds")
lab <- labtaxa::load_labtaxa()
h <- aqp::horizons(lab)
h <- h[h$pedon_key %in% d$pedons$pedon_key, ]
key <- paste(d$pedons$pedon_key[d$obs$profile], d$obs$top)
hk <- paste(h$pedon_key, h$hzn_top)
m <- match(key, hk)
bs <- h$base_sat_sum_of_cations_ph_8_2[m]
bs[is.na(bs)] <- h$base_sat_nh4oac_ph_7[m][is.na(bs)]
ph <- h$ph_h2o[m]
calc <- !is.na(ph) & ph > 8.2
d$obs$bs <- ifelse(calc | is.na(bs), NA, pmin(bs, 100))
d$obs$ph <- ifelse(calc, NA, ph)
d$obs$bs[!is.na(d$obs$bs) & d$obs$bs <= 0] <- NA
# For the sodium variant (_chemna): all horizons, calcareous and sodic ones
# included (`ph_all`, `bs_all`), and the exchangeable sodium percentage
# (`esp`, KSSL exchangeable_sodium, %)
d$obs$ph_all <- ph
d$obs$bs_all <- ifelse(is.na(bs) | bs <= 0, NA, pmin(bs, 100))
esp <- h$exchangeable_sodium[m]
d$obs$esp <- ifelse(!is.na(esp) & esp > 0 & esp <= 100, esp, NA)
cat("with ESP", sum(!is.na(d$obs$esp)), "of which above 15:", sum(d$obs$esp > 15, na.rm = TRUE),
    "; with pH, all horizons:", sum(!is.na(d$obs$ph_all)), "\n")
fe_pct <- h$fe_dithionite_citrate_extractable[m]
d$obs$iron <- ifelse(!is.na(fe_pct) & fe_pct > 0, fe_pct * d$obs$clay / d$obs$clay_total, NA)
cat("horizons with dithionite iron", sum(!is.na(d$obs$iron)), "in", length(unique(d$obs$profile[!is.na(d$obs$iron)])),
    "pedons; median", round(stats::median(d$obs$iron, na.rm = TRUE), 2), "kg m-3\n")
cat("horizons", nrow(d$obs), "with pH", sum(!is.na(d$obs$ph)), "with base saturation", sum(!is.na(d$obs$bs)),
    "calcareous or sodic left out", sum(calc), "\n")
elev <- terra::rast("dev/output/worldclim/climate/wc2.1_10m/wc2.1_10m_elev.tif")
elev <- terra::crop(elev, terra::ext(-128, -112, 31, 50))
sea_km <- terra::distance(terra::ifel(is.na(elev), 1, NA)) / 1000
d$pedons$coast_km <- terra::extract(sea_km, cbind(d$pedons$lon, d$pedons$lat))[, 1]
cat("distance to the sea (km):", round(stats::quantile(d$pedons$coast_km, c(0, 0.25, 0.5, 0.75, 1))), "\n")
tmp <- tempfile(tmpdir = "dev/output", fileext = ".rds")
saveRDS(d, tmp)
file.rename(tmp, "dev/output/m5r_data.rds")
