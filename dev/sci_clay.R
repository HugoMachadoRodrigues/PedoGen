# Clay mineralogy (2026-12-16): the X-ray classes of kaolinite (0-3) in the
# silt+clay of the USGS profiles are high already in the youngest profiles
# (Cowlitz River 2 at 250 yr, Merced 2.5 at 3 kyr, Ventura 1 at every age),
# while the model starts with no kaolinite and makes it slowly (kk = 1e-6).
# Scenarios: kaolinite inherited from the parent material (a share k0 of the
# clay) and the rate of kaolinisation; scored on the rank correlation with
# the classes (pooled and within each chronosequence), and on what the
# kaolinite does to the CEC, base saturation and pH.
# Writes dev/output/sci_clay.rds.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/sci_clay.R
source("dev/sci_common.R")
scen <- list()
for (k0 in c(0, 0.2, 0.4)) for (kk in c(1e-6, 1e-5, 1e-4))
  scen[[length(scen) + 1]] <- list(label = sprintf("inherited %g, kk %g", k0, kk), k0 = k0, kk = kk,
                                   p = list(kk = kk))
mn <- usgs1590_clay_minerals
mn <- stats::aggregate(cbind(kaolinite, smectite, vermiculite) ~ profile_id + top, mn, mean)
sites <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
val <- do.call(rbind, lapply(sites, function(s) sim_site(s, scen)$val))
val <- merge(val, mn, by = c("profile_id", "top"), all.x = TRUE)
spear <- function(x, y) if (sum(!is.na(x) & !is.na(y)) > 3 && stats::sd(x, na.rm = TRUE) > 0)
  stats::cor(x, y, method = "spearman", use = "complete.obs") else NA
sc <- do.call(rbind, lapply(seq_along(scen), function(k) {
  y <- val[val$scen == k, ]
  m <- y[!is.na(y$kaolinite), ]
  within <- vapply(split(m, m$chronosequence), function(z) spear(z$kaolinite, z$sim_kaolinite_frac), numeric(1))
  c2 <- !is.na(y$cec_sum)
  data.frame(label = scen[[k]]$label, k0 = scen[[k]]$k0, kk = scen[[k]]$kk, n_minerals = nrow(m),
             rho_kaolinite = spear(m$kaolinite, m$sim_kaolinite_frac),
             rho_kaolinite_within = mean(within, na.rm = TRUE),
             rho_2to1 = spear(m$smectite + m$vermiculite, 1 - m$sim_kaolinite_frac),
             cec_bias = mean((y$sim_cec_cmol - y$cec_sum)[c2]),
             cec_rmse = sqrt(mean((y$sim_cec_cmol - y$cec_sum)[c2]^2)),
             bs_rmse = sqrt(mean((y$sim_bs_pct - y$bs_sum_pct)^2, na.rm = TRUE)),
             ph_rmse = sqrt(mean((y$sim_ph_h2o - y$ph_h2o)^2, na.rm = TRUE)))
}))
print(sc[, -1], digits = 3, row.names = FALSE)
saveRDS(list(scores = sc, val = val), "dev/output/sci_clay.rds")
