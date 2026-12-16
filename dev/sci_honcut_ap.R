# Topsoil pH of Honcut: native vegetation against cultivation (2026-12-16).
# With bases taken up to 1 m (dev/sci_zb_honcut.R) the simulated topsoil of
# Honcut is too alkaline (+0.41 at 0-30 cm) while its subsoil is close.
# 13 of its 19 profiles (10 to 250 kyr) have a ploughed horizon (Ap); the
# simulation is of the native soil. Here the measured 0-30 cm pH of each
# profile is compared with the native fork and with the cropland forks
# drawn within the published ranges, 100 years after conversion, of the
# land-use run (dev/m6_land_use.R, dev/output/m6_land_use.rds; no new
# simulation).
# Usage (from the package root, after dev/m6_land_use.R):
#   Rscript dev/sci_honcut_ap.R
# Writes dev/output/sci_honcut_ap.rds.
devtools::load_all(quiet = TRUE)
lu <- readRDS("dev/output/m6_land_use.rds")
at <- function(d) d[d$chronosequence == "Honcut" & d$years == 100, ]
native <- at(lu$path)
native <- native[native$use == "native", ]
native$age0 <- native$age - 100
draws <- at(lu$spread)
draws$age0 <- draws$age - 100
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "age")])
h <- h[h$chronosequence == "Honcut" & h$top < 30 & !is.na(h$ph_h2o), ]
h$w <- pmin(h$bottom, 30) - h$top
obs <- do.call(rbind, lapply(split(h, h$profile_id), function(y) {
  data.frame(profile_id = y$profile_id[1], age = y$age[1], ploughed = any(grepl("^A[pP]", y$hzn)),
             ph_0_30 = sum(y$ph_h2o * y$w) / sum(y$w))
}))
obs$native <- native$ph_top[match(obs$age, native$age0)]
q <- function(p) vapply(obs$age, function(a) stats::quantile(draws$ph_top[draws$age0 == a], p), numeric(1))
obs$crop_p10 <- q(0.1)
obs$crop_p50 <- q(0.5)
obs$crop_p90 <- q(0.9)
obs <- obs[order(obs$age), ]
print(obs, digits = 3, row.names = FALSE)
summ <- do.call(rbind, lapply(split(obs, obs$ploughed), function(x) {
  data.frame(ploughed = x$ploughed[1], profiles = nrow(x), measured = mean(x$ph_0_30),
             bias_native = mean(x$native - x$ph_0_30), bias_cropland = mean(x$crop_p50 - x$ph_0_30),
             within_draws = sum(x$ph_0_30 >= x$crop_p10 & x$ph_0_30 <= x$crop_p90))
}))
print(summ, digits = 3, row.names = FALSE)
saveRDS(list(profiles = obs, summary = summ), "dev/output/sci_honcut_ap.rds")
