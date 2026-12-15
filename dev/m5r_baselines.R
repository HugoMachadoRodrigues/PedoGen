# M5 regional: baselines for the held-out spatial folds (design.md, section
# 6.3). Writes dev/output/m5r_baselines.rds.
# Usage (from the package root, after dev/m5r_prepare.R and dev/m5_run.R all 0.25):
#   Rscript dev/m5r_baselines.R
# For each fold, every held-out horizon is predicted by
#   default    the process model with the package defaults (no learning);
#   chrono     the M5 dPL learned on the five USGS chronosequences
#              (climate only, weight prior sd 0.25), transferred;
#   lm         a regression of the log property on depth (natural spline)
#              crossed with the factors, the parent clay and the log prior age;
#   forest     a random forest (ranger) on the same predictors.
# The process models get each held-out pedon at the median of its age prior,
# the regressions get that median as a predictor.
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
source("dev/m5r_common.R")
set.seed(1)
d <- readRDS("dev/output/m5r_data.rds")
m5 <- readRDS("dev/output/m5_all_w0.25.rds")$dpl

horizon_table <- function(s) {
  o <- s$obs
  p <- s$pedons[o$profile, ]
  data.frame(mid = (o$top + o$bottom) / 2, factors(p), log_clay0 = log(p$clay0), log_age = log(p$age_prior))
}

out <- list()
for (k in 1:5) {
  tr <- subset_pedons(d, which(d$pedons$fold != k))
  te <- subset_pedons(d, which(d$pedons$fold == k))
  pr <- te$obs
  # process model with the default parameters
  B <- nrow(te$pedons)
  sim <- pg_simulate(pg_params(B = B), GRID, years = te$pedons$age_prior, steps = SETTINGS$steps,
                     forcing = forcing_of(te$pedons),
                     state = list(Cf = torch::torch_zeros(B, GRID$n, dtype = torch::torch_float64()),
                                  Cs = torch::torch_zeros(B, GRID$n, dtype = torch::torch_float64()),
                                  P = torch::torch_full(c(B, GRID$n), 300, dtype = torch::torch_float64()),
                                  Cl = new_tensor(te$pedons$clay0)$unsqueeze(2)$expand(c(B, GRID$n))$clone()))
  probe <- te$obs[, c("profile", "top", "bottom")]
  probe$soc <- 1
  probe$clay <- 1
  ob <- pg_observe(sim, pg_obs_design(probe, GRID))
  pr$pred_default_soc <- as.numeric(torch::as_array(ob$soc))
  pr$pred_default_clay <- as.numeric(torch::as_array(ob$clay))
  # M5 chronosequence dPL, transferred
  ch <- pg_predict_dpl(m5, te$obs[, c("profile", "top", "bottom")], GRID, age = te$pedons$age_prior,
                       covariates = data.frame(mat = te$pedons$mat, log_map = log(te$pedons$map)),
                       initial_clay = te$pedons$clay0, forcing = forcing_of(te$pedons))
  pr$pred_chrono_soc <- ch$pred_soc
  pr$pred_chrono_clay <- ch$pred_clay
  # regressions on the factors
  xtr <- horizon_table(tr)
  xte <- horizon_table(te)
  for (v in c("soc", "clay")) {
    ytr <- log(tr$obs[[v]])
    f <- stats::as.formula(paste("y ~ splines::ns(mid, 4) * (", paste(c(FACTORS, "log_clay0", "log_age"), collapse = " + "), ")"))
    lmf <- stats::lm(f, data = cbind(y = ytr, xtr))
    pr[[paste0("pred_lm_", v)]] <- exp(stats::predict(lmf, xte))
    rf <- ranger::ranger(y ~ ., data = cbind(y = ytr, xtr), num.trees = 500, seed = 1)
    pr[[paste0("pred_forest_", v)]] <- exp(stats::predict(rf, xte)$predictions)
  }
  pr$fold <- k
  pr$pedon_key <- te$pedons$pedon_key[pr$profile]
  out[[k]] <- pr
  message("fold ", k, " done")
}
saveRDS(do.call(rbind, out), "dev/output/m5r_baselines.rds")
