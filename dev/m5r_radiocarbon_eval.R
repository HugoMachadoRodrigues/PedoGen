# The radiocarbon of the ISRaD profiles of the region (dev/m5r_radiocarbon.R)
# under the regional fits of the carbon with depth (dev/m5r_run.R), fitted
# on the carbon stocks of the pedons only, `_cd` (the deep pool of dissolved
# carbon), and fitted with the Delta-14C of these profiles too, `_cd14` and
# `_cdz14` (the deep pool, and the deep pool with decay slowed with depth)
# and `_ci14` (the deep pool and the carbon inherited from the parent
# material; `_ci14f` with the radiocarbon of that carbon learned for each
# pedon, `_ci14d` with the deep pool held at its `_cd14` values), `_cj14`
# (the deep pool and the inherited carbon fitted together on the log scale)
# and `_cm14` (`_cj14` with the carbon held by the clay; `_cm14k` with
# `k_inh` held at its default; `_cm14x` with sorption hysteresis;
# `_cm14h` and `_cm14xh` with the ages of the radiocarbon profiles held).
# The fit on the stocks is run again with the radiocarbon process (the
# atmosphere up to the year of sampling) at the ages of the profiles (dated,
# else the parent-material prior); the others carry their own predictions
# (at the fitted ages).
# Writes dev/output/m5r_radiocarbon_eval.rds and prints the errors of
# Delta-14C (per mil) by depth and the deep-pool parameters of each fold
# (the median over the pedons of a parameter learned for each).
# Usage (after the fits): Rscript dev/m5r_radiocarbon_eval.R
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
RC <- readRDS("dev/output/m5r_radiocarbon.rds")
forcing_rc <- function(p) {
  pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), B = nrow(p), year = p$year)
}
BANDS <- c(-1, 10, 30, 60, 100, 200)
rows <- list()
pars <- list()
MODELS <- c("known_cd", "linear_cd", "known_cd14", "linear_cd14", "known_cdz14", "linear_cdz14",
            "known_ci14", "linear_ci14", "known_ci14f", "linear_ci14f",
            "known_ci14d", "linear_ci14d", "known_cj14", "linear_cj14", "known_cm14", "linear_cm14",
            "known_cm14k", "linear_cm14k", "known_cm14x", "linear_cm14x", "linear_cm14h", "linear_cm14xh",
            "known_cm14xs", "linear_cm14xs", "known_cm14xt", "linear_cm14xt", "linear_cm14xsg", "linear_cm14xtg", "known_cm14xtc", "linear_cm14xtgc",
            "linear_cm14xtgu", "linear_cm14xtgl", "linear_cm14xtgr", "linear_cm14xtgrp", "linear_cm14xtgrpf", "linear_cm14xtg2")
for (m in MODELS) for (k in 1:5) {
  f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
  if (!file.exists(f)) next
  o <- readRDS(f)
  fit <- o$fit
  pr <- o$radiocarbon
  if (is.null(pr)) {
    fit$processes <- union(fit$processes, "radiocarbon")
    pr <- pg_predict_dpl(fit, RC$obs[, c("profile", "top", "bottom", "soc", "d14c")], GRID,
                         age = RC$pedons$age_prior, covariates = factors(RC$pedons),
                         initial_clay = RC$pedons$clay0, forcing = forcing_rc(RC$pedons),
                         vars = c("soc", "d14c"))
  }
  pr$band <- cut(pr$top, BANDS, labels = c("0-10", "10-30", "30-60", "60-100", "100-200"))
  pr$dated <- RC$pedons$dated[pr$profile]
  rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, pr)
  e <- fit$estimates
  sh <- function(nm) {
    v <- if (is.null(e[[nm]])) fit$start[[nm]] else e[[nm]]
    if (is.null(v)) NA_real_ else stats::median(as.numeric(v))
  }
  pars[[length(pars) + 1]] <- data.frame(model = m, fold = k, f_doc = sh("f_doc"), lambda_doc = sh("lambda_doc"),
                                         k_doc = sh("k_doc"), kz = sh("kz"), lambda = sh("lambda"),
                                         k_inh = sh("k_inh"), f14_inh = sh("f14_inh"),
                                         f_min = sh("f_min"), q_min = sh("q_min"), k_min = sh("k_min"), x_min = sh("x_min"),
                                         c_inh = if (is.null(e$c_inh)) NA_real_ else stats::median(e$c_inh))
}
pred <- do.call(rbind, rows)
pars <- do.call(rbind, pars)
err <- function(x) {
  ok <- is.finite(x$d14c) & is.finite(x$pred_d14c)
  r <- x$pred_d14c[ok] - x$d14c[ok]
  s <- is.finite(x$soc) & x$soc > 0 & is.finite(x$pred_soc)
  data.frame(n = sum(ok), rmse = sqrt(mean(r^2)), bias = mean(r),
             soc_rmsle = sqrt(mean((log(x$pred_soc[s]) - log(x$soc[s]))^2)))
}
by_band <- do.call(rbind, lapply(split(pred, list(pred$model, pred$band), drop = TRUE), function(x) {
  data.frame(model = x$model[1], band = x$band[1], err(x))
}))
overall <- do.call(rbind, lapply(split(pred, pred$model), function(x) {
  data.frame(model = x$model[1], err(x), dated_rmse = err(x[x$dated, ])$rmse)
}))
saveRDS(list(pred = pred, by_band = by_band, overall = overall, params = pars), "dev/output/m5r_radiocarbon_eval.rds")
print(overall, digits = 3, row.names = FALSE)
print(by_band[order(by_band$model, by_band$band), ], digits = 3, row.names = FALSE)
print(pars, digits = 3, row.names = FALSE)
