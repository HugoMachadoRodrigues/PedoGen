# Depth of the calcite at Ventura (2026-12-16): with the inherited calcite
# and the dust at the dust-trap bound (dev/sci_ventura.R) the simulated
# calcite sits in the Bt, the calcite estimated from total Ca against Zr
# deeper, in the C horizons. Where the water stops depends on the depth of
# the water uptake by roots (zr, pg_water_flux()) and on the variability of
# the yearly rain (prec_cv: wet years wet the soil deeper). Scenarios: zr
# with the uptake of bases kept at 0.3 m (zb_zr = 0.3 / zr), and prec_cv.
# Scored on the calcite-weighted mean depth of the simulated and the
# estimated calcite, the "ca" horizons, the pH and the CaCO3 RMSE.
# Writes dev/output/sci_ventura_depth.rds.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/sci_ventura_depth.R
source("dev/sci_common.R")
zr0 <- pg_param_table()$default[pg_param_table()$name == "zr"]
cv0 <- PREC_CV[["Ventura"]]
scen <- list()
for (zr in c(zr0, 0.5, 0.8, 1.2)) for (cvf in c(1, 1.5))
  scen[[length(scen) + 1]] <- list(label = sprintf("zr %g m, rain cv x %g", zr, cvf), zr = zr, cvf = cvf,
                                   p = list(zr = zr, zb_zr = zr0 / zr))
# the rain variability is a forcing: one batch per value
run <- function(cvf) {
  PREC_CV[["Ventura"]] <<- cv0 * cvf
  k <- vapply(scen, function(s) s$cvf == cvf, logical(1))
  r <- sim_site("Ventura", scen[k])
  r$val$scen <- which(k)[r$val$scen]
  r$val
}
val <- rbind(run(1), run(1.5))
PREC_CV[["Ventura"]] <- cv0
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "age")])
v <- h[h$chronosequence == "Ventura" & !is.na(h$ca_total) & !is.na(h$zr_pct), ]
sil <- stats::median((v$ca_total / v$zr_pct)[v$ph_h2o < 7.3 & v$age <= 40000])
val <- merge(val, usgs1590_horizons[, c("profile_id", "top", "ca_total", "zr_pct")], by = c("profile_id", "top"))
val$obs_caco3 <- pmax(0, (val$ca_total - val$zr_pct * sil) * 100.09 / 40.08)
val$mid <- (val$top + val$bottom) / 2
val$ca <- grepl("ca", val$hzn)
wdepth <- function(d, w) if (sum(w) > 0) sum(d * w) / sum(w) else NA
sc <- do.call(rbind, lapply(seq_along(scen), function(k) {
  y <- val[val$scen == k, ]
  q <- !is.na(y$obs_caco3)
  # calcite-weighted depth, profiles older than 2 kyr with calcite in both
  old <- y[q & y$age > 2000, ]
  dd <- vapply(split(old, old$profile_id), function(z)
    wdepth(z$mid, z$sim_caco3_pct) - wdepth(z$mid, z$obs_caco3), numeric(1))
  data.frame(label = scen[[k]]$label, zr = scen[[k]]$zr, cv_factor = scen[[k]]$cvf,
             depth_sim_minus_obs_cm = mean(dd, na.rm = TRUE),
             ca_calcareous = sum(y$ca & y$sim_caco3_pct >= 0.5), ca_n = sum(y$ca),
             other_calcareous = sum(!y$ca & y$sim_caco3_pct >= 0.5),
             ph_bias = mean(y$sim_ph_h2o - y$ph_h2o, na.rm = TRUE),
             ph_rmse = sqrt(mean((y$sim_ph_h2o - y$ph_h2o)^2, na.rm = TRUE)),
             caco3_rmse = sqrt(mean((y$sim_caco3_pct - y$obs_caco3)[q]^2)),
             esp_rmse = sqrt(mean((y$sim_esp_pct - y$esp_pct)^2, na.rm = TRUE)))
}))
print(sc[, -1], digits = 3, row.names = FALSE)
saveRDS(list(scores = sc, val = val), "dev/output/sci_ventura_depth.rds")
