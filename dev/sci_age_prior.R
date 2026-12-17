# Predicting a new pedon over its age prior instead of at its median
# (2026-12-16). A KSSL pedon has no measured age: dev/m5r_run.R predicts it
# at the median of the prior of its landform or parent-material group. Here
# the prediction is averaged over the prior instead, a log-normal with the
# group's log sd: Gauss-Hermite nodes in log age, the mean of the log
# predictions (which minimises the expected squared log error) and the
# mean of the predictions themselves. Fits of dev/m5r_run.R, no new fit.
# Usage (from the package root, after dev/m5r_run.R):
#   Rscript dev/sci_age_prior.R [models, comma-separated; default known,linear]
# (iron variants not handled: they need the inherited iron)
# Writes dev/output/sci_age_prior.rds.
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
args <- commandArgs(trailingOnly = TRUE)
models <- if (length(args)) strsplit(args[1], ",")[[1]] else c("known", "linear")
d <- readRDS("dev/output/m5r_data.rds")
# probabilists' Gauss-Hermite nodes and weights (7 points): E f(Z), Z ~ N(0, 1)
gh <- list(x = c(-3.7504397, -2.3667594, -1.1544054, 0, 1.1544054, 2.3667594, 3.7504397),
           w = c(0.000548268858, 0.0307571240, 0.240123178, 0.457142857, 0.240123178, 0.0307571240, 0.000548268858))
metric <- function(o, p) {
  ok <- !is.na(o) & !is.na(p) & o > 0 & p > 0
  r <- log(p[ok]) - log(o[ok])
  c(rmsle = sqrt(mean(r^2)), bias = mean(r))
}
rows <- list()
for (m in models) for (k in 1:5) {
  f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
  if (!file.exists(f)) next
  fit <- readRDS(f)$fit
  te <- subset_pedons(d, which(d$pedons$fold == k))
  p <- te$pedons
  # the chemistry variants with deposition take it per pedon, as in m5r_run.R
  fx <- if (grepl("_chem(dep|ph)$", m)) list(bdep = pg_deposition(p$map, p$coast_km)$bdep)
  preds <- lapply(gh$x, function(z) {
    pg_predict_dpl(fit, te$obs, GRID, age = p$age_prior * exp(z * p$age_sd_log), covariates = factors(p),
                   initial_clay = p$clay0, forcing = forcing_of(p), vars = c("soc", "clay"), fixed = fx)
  })
  base <- pg_predict_dpl(fit, te$obs, GRID, age = p$age_prior, covariates = factors(p),
                         initial_clay = p$clay0, forcing = forcing_of(p), vars = c("soc", "clay"), fixed = fx)
  for (v in c("soc", "clay")) {
    P <- sapply(preds, function(x) x[[paste0("pred_", v)]])
    geo <- exp(drop(log(P) %*% gh$w))
    ari <- drop(P %*% gh$w)
    o <- base[[v]]
    rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, var = v,
                                           rbind(median = metric(o, base[[paste0("pred_", v)]]),
                                                 log_mean = metric(o, geo), mean = metric(o, ari)),
                                           how = c("median", "log_mean", "mean"))
  }
  message(m, " fold ", k)
}
all <- do.call(rbind, rows)
tab <- stats::aggregate(cbind(rmsle, bias) ~ model + var + how, all, mean)
print(tab[order(tab$model, tab$var, tab$rmsle), ], digits = 3, row.names = FALSE)
out <- "dev/output/sci_age_prior.rds"
if (file.exists(out)) {
  old <- readRDS(out)$metrics
  all <- rbind(old[!old$model %in% models, ], all)
  tab <- stats::aggregate(cbind(rmsle, bias) ~ model + var + how, all, mean)
}
saveRDS(list(metrics = all, table = tab), out)
