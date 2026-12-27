# M5 regional: the variants of 2026-12-16 against the models of the report
# and the statistical baselines, on the held-out spatial folds.
#   _itot  the carbon input I_tot learned from the factors too
#   _chem  pH and base saturation fitted too, with leaching and cb learned
# For pH and base saturation the regression and the random forest of
# dev/m5r_baselines.R are trained on the same folds. Prints the tables and
# writes dev/output/m5r_compare.rds.
# Usage (from the package root, after dev/m5r_run.R for the variants and
# dev/m5r_baselines.R):
#   Rscript dev/m5r_compare.R
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
set.seed(1)
d <- readRDS("dev/output/m5r_data.rds")
models <- c("known", "linear", "known_itot", "linear_itot", "known_lam", "known_chem", "linear_chem",
            "known_chemdep", "linear_chemdep", "known_chemfe", "linear_chemfe", "known_chemph", "linear_chemph", "known_cz", "linear_cz", "known_czs", "linear_czs", "known_full", "known_geo", "linear_geo", "known_cl", "linear_cl", "known_clf", "linear_clf", "known_cd", "linear_cd", "known_cd14", "linear_cd14", "known_cdz14", "linear_cdz14", "known_ci14", "linear_ci14", "known_ci14f", "linear_ci14f", "known_ci14d", "linear_ci14d", "known_cj14", "linear_cj14", "known_cm14", "linear_cm14", "known_cm14k", "linear_cm14k", "known_cm14x", "linear_cm14x", "linear_cm14h", "linear_cm14xh",
            "known_cm14xs", "linear_cm14xs", "known_cm14xt", "linear_cm14xt", "linear_cm14xsg", "linear_cm14xtg", "known_cm14xtc", "linear_cm14xtgc", "linear_cm14xtgu", "linear_cm14xtgl", "linear_cm14xtgr", "linear_cm14xtgrp", "linear_cm14xtgrpf", "linear_cm14xtg2", "known_dated", "linear_dated", "known_chemgw", "linear_chemgw", "known_chemwt", "linear_chemwt", "known_chemna", "linear_chemna", "known_chemnal", "linear_chemnal", "known_chemcap", "linear_chemcap")
metric <- function(o, p, log_scale = TRUE) {
  ok <- !is.na(o) & !is.na(p) & o > 0 & p > 0
  r <- if (log_scale) log(p[ok]) - log(o[ok]) else p[ok] - o[ok]
  c(n = sum(ok), rmse = sqrt(mean(r^2)), bias = mean(r))
}
rows <- list()
add <- function(model, fold, var, m) {
  rows[[length(rows) + 1]] <<- data.frame(model = model, fold = fold, var = var, n = m[["n"]],
                                          rmse = m[["rmse"]], bias = m[["bias"]])
}
for (m in models) for (k in 1:5) {
  f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
  if (!file.exists(f)) next
  pr <- readRDS(f)$pred
  key <- paste(pr$profile, pr$top)
  te <- subset_pedons(d, which(d$pedons$fold == k))
  ob <- te$obs[match(key, paste(te$obs$profile, te$obs$top)), ]
  for (v in c("soc", "clay")) add(m, k, v, metric(ob[[v]], pr[[paste0("pred_", v)]]))
  if (!is.null(pr$pred_iron)) add(m, k, "iron", metric(ob$iron, pr$pred_iron))
  if (!is.null(pr$pred_esp)) add(m, k, "esp", metric(ob$esp, pr$pred_esp))
  if (!is.null(pr$pred_bs)) {
    add(m, k, "bs", metric(ob$bs, pr$pred_bs, FALSE))
    add(m, k, "ph", metric(ob$ph, pr$pred_ph, FALSE))
    # the sodium variant also on all horizons, calcareous and sodic included
    if (!is.null(pr$pred_esp)) {
      add(m, k, "bs_all", metric(ob$bs_all, pr$pred_bs, FALSE))
      add(m, k, "ph_all", metric(ob$ph_all, pr$pred_ph, FALSE))
    }
  }
}
# baselines for SOC and clay from dev/m5r_baselines.R
b <- readRDS("dev/output/m5r_baselines.rds")
for (k in 1:5) for (m in c("lm", "forest")) for (v in c("soc", "clay")) {
  x <- b[b$fold == k, ]
  add(m, k, v, metric(x[[v]], x[[paste0("pred_", m, "_", v)]]))
}
# baselines for pH and base saturation (absolute errors, as for the models)
horizon_table <- function(s) {
  o <- s$obs
  p <- s$pedons[o$profile, ]
  data.frame(mid = (o$top + o$bottom) / 2, factors(p), log_clay0 = log(p$clay0), log_age = log(p$age_prior))
}
for (k in 1:5) {
  tr <- subset_pedons(d, which(d$pedons$fold != k))
  te <- subset_pedons(d, which(d$pedons$fold == k))
  xtr <- horizon_table(tr)
  xte <- horizon_table(te)
  for (v in c("bs", "ph", "iron", "esp", "bs_all", "ph_all")) {
    # iron and sodium on the log scale, as the process models are scored
    lg <- v %in% c("iron", "esp")
    y <- if (lg) log(tr$obs[[v]]) else tr$obs[[v]]
    back <- if (lg) exp else identity
    ok <- !is.na(y)
    f <- stats::as.formula(paste("y ~ splines::ns(mid, 4) * (", paste(c(FACTORS, "log_clay0", "log_age"), collapse = " + "), ")"))
    lmf <- stats::lm(f, data = cbind(y = y, xtr)[ok, ])
    rf <- ranger::ranger(y ~ ., data = cbind(y = y, xtr)[ok, ], num.trees = 500, seed = 1)
    add("lm", k, v, metric(te$obs[[v]], back(stats::predict(lmf, xte)), lg))
    add("forest", k, v, metric(te$obs[[v]], back(stats::predict(rf, xte)$predictions), lg))
  }
}
# the iron of the process models starts from the inherited iron of each
# pedon (its deepest horizon, dev/m5r_run.R): the forest gets it too
iron0 <- vapply(seq_len(nrow(d$pedons)), function(j) {
  x <- d$obs[d$obs$profile == j & !is.na(d$obs$iron), ]
  if (nrow(x)) x$iron[which.max(x$top)] else NA_real_
}, numeric(1))
d$pedons$iron0 <- ifelse(is.na(iron0), stats::median(iron0, na.rm = TRUE), iron0)
for (k in 1:5) {
  tr <- subset_pedons(d, which(d$pedons$fold != k))
  te <- subset_pedons(d, which(d$pedons$fold == k))
  xtr <- cbind(horizon_table(tr), log_iron0 = log(tr$pedons$iron0[tr$obs$profile]))
  xte <- cbind(horizon_table(te), log_iron0 = log(te$pedons$iron0[te$obs$profile]))
  y <- log(tr$obs$iron)
  ok <- !is.na(y)
  rf <- ranger::ranger(y ~ ., data = cbind(y = y, xtr)[ok, ], num.trees = 500, seed = 1)
  add("forest_iron0", k, "iron", metric(te$obs$iron, exp(stats::predict(rf, xte)$predictions)))
}
all <- do.call(rbind, rows)
tab <- stats::aggregate(cbind(rmse, bias) ~ model + var, all, mean)
tab$folds <- stats::aggregate(rmse ~ model + var, all, length)$rmse
wide <- stats::reshape(tab[, c("model", "var", "rmse")], idvar = "model", timevar = "var", direction = "wide")
names(wide) <- sub("rmse.", "", names(wide))
cat("Mean over folds: RMSLE for soc, clay, iron and esp, RMSE for bs (%) and ph\n")
print(wide[order(wide$soc), ], digits = 3, row.names = FALSE)
saveRDS(list(metrics = all, table = tab), "dev/output/m5r_compare.rds")
