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
models <- c("known", "linear", "known_itot", "linear_itot", "known_lam", "known_chem", "linear_chem")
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
  if (!is.null(pr$pred_bs)) {
    add(m, k, "bs", metric(ob$bs, pr$pred_bs, FALSE))
    add(m, k, "ph", metric(ob$ph, pr$pred_ph, FALSE))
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
  for (v in c("bs", "ph")) {
    ok <- !is.na(tr$obs[[v]])
    f <- stats::as.formula(paste("y ~ splines::ns(mid, 4) * (", paste(c(FACTORS, "log_clay0", "log_age"), collapse = " + "), ")"))
    lmf <- stats::lm(f, data = cbind(y = tr$obs[[v]], xtr)[ok, ])
    rf <- ranger::ranger(y ~ ., data = cbind(y = tr$obs[[v]], xtr)[ok, ], num.trees = 500, seed = 1)
    add("lm", k, v, metric(te$obs[[v]], stats::predict(lmf, xte), FALSE))
    add("forest", k, v, metric(te$obs[[v]], stats::predict(rf, xte)$predictions, FALSE))
  }
}
all <- do.call(rbind, rows)
tab <- stats::aggregate(cbind(rmse, bias) ~ model + var, all, mean)
tab$folds <- stats::aggregate(rmse ~ model + var, all, length)$rmse
wide <- stats::reshape(tab[, c("model", "var", "rmse")], idvar = "model", timevar = "var", direction = "wide")
names(wide) <- sub("rmse.", "", names(wide))
cat("Mean over folds: RMSLE for soc and clay, RMSE for bs (%) and ph\n")
print(wide[order(wide$soc), ], digits = 3, row.names = FALSE)
saveRDS(list(metrics = all, table = tab), "dev/output/m5r_compare.rds")
