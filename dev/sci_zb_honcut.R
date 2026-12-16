# Depth of the uptake of bases at Honcut, fitted on its pH (2026-12-16).
# The M6 scenarios take bases up to 1 m there (zb_zr = 1 / 0.3, oak
# savanna, dev/m6_deposition.R), a choice. Here zb_zr is scanned at Honcut
# and scored on the pH (bias, RMSE, correlation, by depth) and the published
# orders; Merced, under grassland, is the control (zb_zr = 1).
# Writes dev/output/sci_zb_honcut.rds.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/sci_zb_honcut.R
source("dev/sci_common.R")
ZB <- c(1, 1.67, 2.5, 3.33, 5, 6.67)
scen <- lapply(ZB, function(z) list(label = sprintf("zb_zr %g (%g m)", z, round(0.3 * z, 2)), zb = z,
                                    p = list(), site = list(Honcut = list(zb_zr = z))))
r <- sim_site("Honcut", scen)
v <- r$val[!is.na(r$val$ph_h2o) & !is.na(r$val$sim_ph_h2o), ]
v$layer <- cut((v$top + v$bottom) / 2, c(0, 30, 100, 300), right = FALSE)
res <- do.call(rbind, lapply(seq_along(scen), function(k) {
  x <- v[v$scen == k, ]
  by <- tapply(x$sim_ph_h2o - x$ph_h2o, x$layer, mean)
  o <- r$orders[r$orders$scen == k, ]
  data.frame(zb_zr = ZB[k], depth_m = 0.3 * ZB[k], ph_bias = mean(x$sim_ph_h2o - x$ph_h2o),
             ph_rmse = sqrt(mean((x$sim_ph_h2o - x$ph_h2o)^2)), ph_r = stats::cor(x$sim_ph_h2o, x$ph_h2o),
             ph_within_r = within_r(x$ph_h2o, x$sim_ph_h2o, x$profile),
             bias_0_30 = by[[1]], bias_30_100 = by[[2]], bias_100_300 = by[[3]],
             orders = o$correct, orders_n = o$n, detail = o$detail)
}))
print(res, digits = 3, row.names = FALSE)
saveRDS(list(score = res, val = v), "dev/output/sci_zb_honcut.rds")
