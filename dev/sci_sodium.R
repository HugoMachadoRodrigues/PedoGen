# Exchangeable sodium at Merced (2026-12-16): the non-sodic horizons hold
# more sodium simulated than measured (6.8 against 4.6 %). s_na was scanned
# with the routing before the through-flow (section 4.9); refitted here with
# the current routing and Gapon, against the sodium of the rain (a factor
# about 1.4 of uncertainty for one station), and checked at Ventura.
# Writes dev/output/sci_sodium.rds.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/sci_sodium.R
source("dev/sci_common.R")
scen <- list()
for (s in c(50, 100, 150, 200, 300)) for (f in c(1, 0.7))
  scen[[length(scen) + 1]] <- list(label = sprintf("s_na %g, rain sodium x %g", s, f), s_na = s, f = f,
                                   p = list(s_na = s),
                                   site = list(Merced = list(ndep = sodium_deposition("Merced") * f),
                                               Ventura = list(ndep = sodium_deposition("Ventura"))))
score <- function(val) {
  do.call(rbind, lapply(seq_along(scen), function(k) {
    y <- val[val$scen == k & !is.na(val$esp_pct), ]
    ns <- !y$sodic
    data.frame(label = scen[[k]]$label, s_na = scen[[k]]$s_na, rain_factor = scen[[k]]$f,
               n = nrow(y),
               esp_nonsodic_obs = mean(y$esp_pct[ns]), esp_nonsodic_sim = mean(y$sim_esp_pct[ns]),
               esp_nonsodic_rmse = sqrt(mean((y$sim_esp_pct - y$esp_pct)[ns]^2)),
               esp_rmse = sqrt(mean((y$sim_esp_pct - y$esp_pct)^2)),
               esp_r = stats::cor(y$sim_esp_pct, y$esp_pct),
               sodic_obs = sum(y$sodic), sodic_sim = sum(y$sim_esp_pct >= 15),
               ph_rmse = sqrt(mean((y$sim_ph_h2o - y$ph_h2o)^2, na.rm = TRUE)))
  }))
}
out <- list()
for (site in c("Merced", "Ventura")) {
  r <- sim_site(site, scen)
  out[[site]] <- score(r$val)
  cat("\n", site, "\n")
  print(out[[site]][, -1], digits = 3, row.names = FALSE)
}
saveRDS(out, "dev/output/sci_sodium.rds")
