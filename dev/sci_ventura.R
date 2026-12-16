# Calcite at Ventura (2026-12-16): calcite inherited from the marine
# sandstone (parent_calcite(), dev/m6_deposition.R) and calcium dust, scored
# on the horizons designated "ca", the pH and the amount of calcite
# estimated from total Ca against Zr. Writes dev/output/sci_ventura.rds.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/sci_ventura.R
source("dev/sci_common.R")
rain <- RAIN_DEP["Ventura", "bdep"]
cc_est <- parent_calcite("Ventura")
scen <- list()
for (cc in c(0, cc_est)) for (d in c(0, 0.02, 0.063, 0.15))
  scen[[length(scen) + 1]] <- list(label = sprintf("inherited calcite %.0f molc m-3, dust %g", cc, d), p = list(),
                                   site = list(Ventura = list(bdep = rain + d)), cc0 = cc)
# sim_site() takes the inherited calcite from parent_calcite(); one batch per value
run <- function(cc) {
  Sys.setenv(PG_CC0_VENTURA = cc)
  k <- vapply(scen, function(s) s$cc0 == cc, logical(1))
  r <- sim_site("Ventura", scen[k])
  r$val$scen <- which(k)[r$val$scen]
  r$val
}
val <- rbind(run(0), run(cc_est))
Sys.unsetenv("PG_CC0_VENTURA")
# calcite (% CaCO3) from total Ca: the excess of Ca/Zr over the leached horizons
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "age")])
v <- h[h$chronosequence == "Ventura" & !is.na(h$ca_total) & !is.na(h$zr_pct), ]
sil <- stats::median((v$ca_total / v$zr_pct)[v$ph_h2o < 7.3 & v$age <= 40000])
val <- merge(val, usgs1590_horizons[, c("profile_id", "top", "ca_total", "zr_pct")], by = c("profile_id", "top"))
val$obs_caco3 <- pmax(0, (val$ca_total - val$zr_pct * sil) * 100.09 / 40.08)
val$max_caco3 <- val$ca_total * 100.09 / 40.08 # all the calcium as calcite
val$ca <- grepl("ca", val$hzn)
sc <- do.call(rbind, lapply(seq_along(scen), function(k) {
  y <- val[val$scen == k, ]
  q <- !is.na(y$obs_caco3)
  data.frame(label = scen[[k]]$label,
             ca_calcareous = sum(y$ca & y$sim_caco3_pct >= 0.5), ca_n = sum(y$ca),
             other_calcareous = sum(!y$ca & y$sim_caco3_pct >= 0.5),
             ph_bias = mean(y$sim_ph_h2o - y$ph_h2o, na.rm = TRUE),
             ph_rmse = sqrt(mean((y$sim_ph_h2o - y$ph_h2o)^2, na.rm = TRUE)),
             caco3_rmse = sqrt(mean((y$sim_caco3_pct - y$obs_caco3)[q]^2)),
             above_total_ca = sum(y$sim_caco3_pct[q] > y$max_caco3[q]), n_ca_total = sum(q),
             esp_rmse = sqrt(mean((y$sim_esp_pct - y$esp_pct)^2, na.rm = TRUE)))
}))
print(sc, digits = 3)
saveRDS(list(scen = scen, score = sc, val = val, silicate_ca_zr = sil, parent_calcite = cc_est),
        "dev/output/sci_ventura.rds")
