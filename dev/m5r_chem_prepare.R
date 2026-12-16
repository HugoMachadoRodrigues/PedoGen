# M5 regional: pH and base saturation of the KSSL horizons (2026-12-16),
# added to dev/output/m5r_data.rds as `ph` (pH in water) and `bs` (base
# saturation by sum of cations at pH 8.2, %, as in the USGS chronosequences;
# NH4OAc at pH 7 where it is missing), matched by pedon and horizon top.
# Base saturation is capped at 100 % and pH at 8.2: the regional model has no
# calcite or sodium (calcareous and sodic horizons are left out of both).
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
cat("horizons", nrow(d$obs), "with pH", sum(!is.na(d$obs$ph)), "with base saturation", sum(!is.na(d$obs$bs)),
    "calcareous or sodic left out", sum(calc), "\n")
saveRDS(d, "dev/output/m5r_data.rds")
