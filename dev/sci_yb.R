# Bases released by weathering, from the parent material (2026-12-16). The
# default yb = 2 molc kg-1 is below an average granite (3.1) and basalt
# (7-11). The total Ca, Mg, Na and K of the youngest profile of each
# chronosequence (USGS Bulletin 1590), per kg of the primary minerals and
# clay of the M4 fit, give 4.7 (Cowlitz River), 5.6 (Merced) and 4.0
# (Ventura); Honcut has no total chemistry and takes their mean. cb was
# chosen on the published orders with yb = 2, so it is scanned with them.
# Writes dev/output/sci_yb.rds.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/sci_yb.R
source("dev/sci_common.R")
parent_bases <- function(name) {
  x <- h[h$chronosequence == name & !is.na(h$ca_total), ]
  if (!nrow(x)) return(NA)
  y <- x[x$age == min(x$age), ]
  b <- mean(10 * (2 * y$ca_total / 40.08 + 2 * y$mg_total / 24.305 + y$na_total / 22.99 + y$k_total / 39.10))
  bd <- mean(y$bd, na.rm = TRUE)
  if (!is.finite(bd)) bd <- 1.5
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  b * bd * 1000 / (fit$initial$primary[1] + fit$initial$clay[1])
}
YB <- vapply(SITES, parent_bases, numeric(1))
YB[is.na(YB)] <- mean(YB, na.rm = TRUE)
print(round(YB, 2))
scen <- list()
for (yb in c("default", "rock")) for (f in c(1, 1.5, 2, 3)) {
  site <- if (yb == "rock") lapply(stats::setNames(SITES, SITES), function(s) list(yb = YB[[s]])) else NULL
  scen[[length(scen) + 1]] <- list(label = sprintf("yb %s, cb x %g", yb, f), p = list(cb = CB_CHOSEN * f), site = site)
}
vals <- list()
ords <- list()
for (s in SITES) {
  r <- sim_site(s, scen)
  vals[[s]] <- r$val
  ords[[s]] <- r$orders
  message(s, " done")
}
val <- do.call(rbind, vals)
orders <- do.call(rbind, ords)
res <- score(val, orders, scen)
print(res[, setdiff(names(res), "orders_detail")], digits = 3, row.names = FALSE)
saveRDS(list(yb = YB, scen = scen, score = res, val = val, orders = orders), "dev/output/sci_yb.rds")
