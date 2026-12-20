# The exchangeable sodium of the held-out horizons by water table and
# groundwater salinity (design.md 6.3 item 11; design/m5-regional-results.md
# section 14): RMSLE and bias (log) pooled over the horizons of the five
# folds, for the sodium variants with the drainage-class, measured and
# seasonal water tables. Groups: wet in some month in the soil survey
# (dev/m5r_seasonal_wt.R), saline wells within 10 km (c_gw 10 molc m-3 or
# more, 1000 uS cm-1; dev/m5r_groundwater.R), sodic pedons (largest ESP 15
# or more). Prints the errors by group and the fitted q_cap and z_cap.
# Usage (after the fits): Rscript dev/sci_esp_groups.R
d <- readRDS("dev/output/m5r_data.rds")
pd <- d$pedons
GW <- readRDS("dev/output/m5r_groundwater.rds")
SW <- readRDS("dev/output/m5r_seasonal_wt.rds")
MODELS <- c("known_chemnal", "known_chemgw", "known_chemwt", "linear_chemnal", "linear_chemgw", "linear_chemwt")
rows <- list()
pars <- list()
for (m in MODELS) for (k in 1:5) {
  f <- sprintf("dev/output/m5r_%d_%s.rds", k, m)
  if (!file.exists(f)) next
  o <- readRDS(f)
  test_i <- which(pd$fold == k)
  pr <- o$pred
  rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, key = pd$pedon_key[test_i[pr$profile]],
                                         esp = pr$esp, pred = pr$pred_esp)
  e <- o$fit$estimates
  pars[[length(pars) + 1]] <- data.frame(model = m, fold = k,
                                         q_cap = if (is.null(e$q_cap)) NA else e$q_cap[1],
                                         z_cap = if (is.null(e$z_cap)) NA else e$z_cap[1])
}
x <- do.call(rbind, rows)
x <- x[is.finite(x$esp) & x$esp > 0, ]
x$wet <- SW$wet_months[match(x$key, SW$pedon_key)] > 0
cg <- GW$c_gw[match(x$key, GW$pedon_key)]
x$saline <- !is.na(cg) & cg >= 10
largest <- tapply(x$esp, x$key, max)
x$sodic <- largest[x$key] >= 15
x$group <- ifelse(x$wet & x$saline, "wet, saline", ifelse(x$saline, "saline only",
                  ifelse(x$wet, "wet only", "neither")))
x$r <- log(x$pred) - log(x$esp)
errors <- function(z) c(n = nrow(z), rmsle = sqrt(mean(z$r^2)), bias = mean(z$r))
for (g in c("all", "wet, saline", "saline only", "wet only", "neither", "sodic pedons", "sodic and wet")) {
  z <- switch(g, all = x, "sodic pedons" = x[x$sodic, ], "sodic and wet" = x[x$sodic & x$wet, ],
              x[x$group == g, ])
  cat("\n==", g, "\n")
  print(round(do.call(rbind, lapply(split(z, z$model), errors)), 3))
}
print(do.call(rbind, pars), digits = 3, row.names = FALSE)
