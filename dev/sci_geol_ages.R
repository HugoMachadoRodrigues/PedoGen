# Do the age bounds of the geologic map improve the predictions?
# (2026-12-17). The held-out pedons of the fits of dev/m5r_run.R are
# predicted with the landform prior (as fitted) and with the prior truncated
# by the age range of the Quaternary unit each pedon lies on
# (dev/m5r_geol_ages.R): at the median and averaged over the prior
# (Gauss-Hermite, as dev/sci_age_prior.R). No new fit. Scored on all
# held-out pedons and on those whose prior changed.
# Usage (from the package root, after dev/m5r_run.R and dev/m5r_geol_ages.R):
#   Rscript dev/sci_geol_ages.R [models, comma-separated; default known,linear,linear_chemph]
# Writes dev/output/sci_geol_ages.rds.
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
args <- commandArgs(trailingOnly = TRUE)
models <- if (length(args)) strsplit(args[1], ",")[[1]] else c("known", "linear", "linear_chemph")
d <- readRDS("dev/output/m5r_data.rds")
geo <- readRDS("dev/output/m5r_geol_ages.rds")
stopifnot(identical(geo$pedon_key, d$pedons$pedon_key))
gh <- list(x = c(-3.7504397, -2.3667594, -1.1544054, 0, 1.1544054, 2.3667594, 3.7504397),
           w = c(0.000548268858, 0.0307571240, 0.240123178, 0.457142857, 0.240123178, 0.0307571240, 0.000548268858))
metric <- function(o, p) {
  ok <- !is.na(o) & !is.na(p) & o > 0 & p > 0
  r <- log(p[ok]) - log(o[ok])
  c(rmsle = sqrt(mean(r^2)), bias = mean(r), n = sum(ok))
}
rows <- list()
for (m in models) for (k in 1:5) {
  f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
  if (!file.exists(f)) next
  fit <- readRDS(f)$fit
  idx <- which(d$pedons$fold == k)
  te <- subset_pedons(d, idx)
  p <- te$pedons
  fx <- if (grepl("_chem(dep|ph)$", m)) list(bdep = pg_deposition(p$map, p$coast_km)$bdep)
  priors <- list(landform = list(med = p$age_prior, sd = p$age_sd_log),
                 geologic = list(med = geo$age_prior_geol[idx], sd = geo$age_sd_log_geol[idx]))
  changed <- geo$changed[idx][te$obs$profile]
  for (pr in names(priors)) {
    a <- priors[[pr]]
    run <- function(age) pg_predict_dpl(fit, te$obs, GRID, age = age, covariates = factors(p),
                                        initial_clay = p$clay0, forcing = forcing_of(p),
                                        vars = c("soc", "clay"), fixed = fx)
    base <- run(a$med)
    nodes <- lapply(gh$x, function(z) run(a$med * exp(z * a$sd)))
    for (v in c("soc", "clay")) {
      P <- sapply(nodes, function(x) x[[paste0("pred_", v)]])
      lm_ <- exp(drop(log(P) %*% gh$w))
      o <- base[[v]]
      for (sub in c("all", "changed")) {
        s <- if (sub == "all") rep(TRUE, length(o)) else changed
        rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, var = v, prior = pr, pedons = sub,
                                               how = c("median", "log_mean"),
                                               rbind(metric(o[s], base[[paste0("pred_", v)]][s]),
                                                     metric(o[s], lm_[s])))
      }
    }
  }
  message(m, " fold ", k)
}
all <- do.call(rbind, rows)
tab <- stats::aggregate(cbind(rmsle, bias) ~ model + var + pedons + how + prior, all, mean)
tab <- tab[order(tab$model, tab$var, tab$pedons, tab$how, tab$prior), ]
print(tab, digits = 3, row.names = FALSE)
saveRDS(list(metrics = all, table = tab), "dev/output/sci_geol_ages.rds")
