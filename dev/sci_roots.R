# Base saturation with depth and the Honcut pH (2026-12-16): roots that take
# up bases deeper than they take up water (zb_zr), on the four
# chronosequences (dev/sci_common.R). Writes dev/output/sci_roots.rds.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/sci_roots.R
source("dev/sci_common.R")

# Where the Honcut pH bias is: the 1.6 Myr profiles by depth, reference
ref <- sim_site("Honcut", list(list(label = "reference", p = list())))
honcut_old <- ref$val[ref$val$age == max(ref$val$age), c("profile_id", "hzn", "top", "ph_h2o", "sim_ph_h2o", "sim_bs_pct")]

# Mass transfer of the base cations against Zr (tau), by depth and age: is
# the weathering of the primary minerals slower at depth?
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "age")])
tau <- do.call(rbind, lapply(c("Cowlitz River", "Merced"), function(s) {
  x <- h[h$chronosequence == s & !is.na(h$zr_pct) & !is.na(h$ca_total), ]
  y <- x[x$age == min(x$age), ]
  cols <- c("ca_total", "mg_total", "na_total", "k_total")
  par <- colMeans(y[, c("zr_pct", cols)], na.rm = TRUE)
  x$tau <- rowSums(x[, cols]) / sum(par[cols]) * par[["zr_pct"]] / x$zr_pct - 1
  x$depth <- cut((x$top + x$bottom) / 2, c(-1, 30, 60, 100, 150, 400))
  a <- stats::aggregate(tau ~ age + depth, x, mean)
  cbind(chronosequence = s, a)
}))

scen <- list(list(label = "reference", p = list()),
             list(label = "deeper roots for water and bases (zr = 1, kb = 1e-4)", p = list(zr = 1, kb = 1e-4)))
for (f in c(2, 3.3, 6.7)) for (kb in c(3e-5, 1e-4, 3e-4))
  scen[[length(scen) + 1]] <- list(label = sprintf("base uptake deeper (zb = %.1f m, kb = %g)", 0.3 * f, kb),
                                   p = list(zb_zr = f, kb = kb))
scen[[length(scen) + 1]] <- list(label = "base uptake deeper at Honcut only (zb = 1.0 m, kb = 1e-4)", p = list(),
                                 site = list(Honcut = list(zb_zr = 3.3, kb = 1e-4)))
t0 <- Sys.time()
res <- lapply(SITES, function(s) { message(s); sim_site(s, scen) })
val <- do.call(rbind, lapply(res, `[[`, "val"))
orders <- do.call(rbind, lapply(res, `[[`, "orders"))
sc <- score(val, orders, scen)
message(format(Sys.time() - t0))
options(width = 200)
print(sc, digits = 3)
saveRDS(list(honcut_old = honcut_old, tau = tau, scen = scen, score = sc, val = val, orders = orders),
        "dev/output/sci_roots.rds")
