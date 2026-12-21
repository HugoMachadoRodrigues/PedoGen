# Why the radiocarbon does not move the deep carbon pool (design.md 6.3
# item 11; design/m5-regional-results.md section 14). On fold 1 of
# known_cd14, without refitting:
# - the ridge of equal stocks: f_doc and k_doc times a common scale (the
#   steady deep pool, f_doc / k_doc, unchanged);
# - the decay slowed with depth: kz from 0 to 4 m-1.
# For each, the negative log-likelihood of the training carbon of the KSSL
# pedons (sd 0.15 in log) and of the ISRaD profiles, of their Delta-14C (sd
# 0.1 on the log of the fraction modern), and the median Delta-14C and the
# carbon bias (log) of the ISRaD horizons by depth.
# Usage (after dev/m5r_run.R 1 known_cd14): Rscript dev/sci_radiocarbon_ridge.R
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
RC <- readRDS("dev/output/m5r_radiocarbon.rds")
fit <- readRDS("dev/output/m5r_1_known_cd14.rds")$fit
d <- readRDS("dev/output/m5r_data.rds")
# the training pedons of fold 1, as dev/m5r_run.R draws them
pd <- d$pedons
train_i <- which(pd$fold != 1L)
set.seed(1L)
train_i <- sort(sample(train_i, N_TRAIN))
tr <- subset_pedons(d, train_i)
forcing_year <- function(p, year) {
  pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), B = nrow(p), year = year)
}
predict_with <- function(f, P, obs, year, vars) {
  pg_predict_dpl(f, obs, GRID, age = P$age_prior, covariates = factors(P), initial_clay = P$clay0,
                 forcing = forcing_year(P, year), vars = vars)
}
nll <- function(o, p, s) {
  ok <- is.finite(o) & is.finite(p) & o > 0 & p > 0
  sum((log(p[ok]) - log(o[ok]))^2) / (2 * s^2)
}
score <- function(f, label) {
  a <- predict_with(f, tr$pedons, tr$obs[, c("profile", "top", "bottom", "soc")], 1850, "soc")
  b <- predict_with(f, RC$pedons, RC$obs[, c("profile", "top", "bottom", "soc", "d14c")], RC$pedons$year,
                    c("soc", "d14c"))
  cat(sprintf("%-16s KSSL soc %7.0f  ISRaD soc %6.0f  ISRaD d14c %6.0f\n", label,
              nll(a$soc, a$pred_soc, 0.15), nll(b$soc, b$pred_soc, 0.15),
              nll(1 + b$d14c / 1000, 1 + b$pred_d14c / 1000, 0.1)))
  b$band <- cut(b$top, c(-1, 10, 30, 60, 100, 200), labels = c("0-10", "10-30", "30-60", "60-100", "100-200"))
  print(round(sapply(split(b, b$band), function(x) {
    c(d14c = stats::median(x$pred_d14c, na.rm = TRUE),
      soc_bias = mean(log(x$pred_soc / x$soc)[x$soc > 0], na.rm = TRUE))
  }), 2))
}
i_fdoc <- match("f_doc", fit$shared)
i_kdoc <- match("k_doc", fit$shared)
# k_doc is stored as its log; f_doc as it is in fits made before 2026-12-20,
# as its log since
fdoc_log <- identical(fit_transforms("f_doc", fit$transform, legacy = TRUE)[["f_doc"]], "log")
for (s in c(1, 0.3, 0.1, 0.03, 0.01)) {
  f <- fit
  f$net$shared[i_fdoc] <- if (fdoc_log) fit$net$shared[i_fdoc] + log(s) else fit$net$shared[i_fdoc] * s
  f$net$shared[i_kdoc] <- fit$net$shared[i_kdoc] + log(s)
  score(f, sprintf("scale %.2f", s))
}
for (kz in c(0.5, 1, 2, 4)) {
  f <- fit
  f$start$kz <- kz
  score(f, sprintf("kz %.1f m-1", kz))
}
