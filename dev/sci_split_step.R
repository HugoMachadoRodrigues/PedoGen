# The regional fits with the decay and the mixing of the carbon in one step
# (since 2026-12-21, design.md, section 4.4.1) against the same fits with
# one after the other: errors in space (held-out folds), in time (the four
# chronosequences) and of the Delta-14C of the ISRaD profiles, the
# impossible Delta-14C values and the fitted rates.
# The fits before, with the outputs of the three evaluation scripts at that
# time, are kept in dev/output/split_step/.
# Usage (after dev/m5r_compare.R, dev/m5r_chrono.R and
# dev/m5r_radiocarbon_eval.R): Rscript dev/sci_split_step.R
now <- "dev/output"
before <- "dev/output/split_step"
models <- sub("^m5r_1_(.*)\\.rds$", "\\1", list.files(before, "^m5r_1_.*\\.rds$"))
models <- models[file.exists(file.path(now, sprintf("m5r_1_%s.rds", models)))]
read <- function(dir, f) readRDS(file.path(dir, f))
side <- function(b, n, by, cols) {
  x <- merge(b[, c(by, cols)], n[, c(by, cols)], by = by, suffixes = c("_before", "_now"))
  x[, c(by, as.vector(rbind(paste0(cols, "_before"), paste0(cols, "_now"))))]
}
show <- function(x) print(x, digits = 3, row.names = FALSE)

cat("Space, mean over the folds (RMSLE and bias, log scale)\n")
space <- function(dir) {
  t <- read(dir, "m5r_compare.rds")$table
  t[t$model %in% c(models, "forest") & t$var %in% c("soc", "clay"), ]
}
show(side(space(before), space(now), c("var", "model"), c("rmse", "bias")))

cat("\nTime, mean over the folds, then the chronosequences (RMSLE and bias)\n")
time <- function(dir) {
  t <- read(dir, "m5r_chrono.rds")
  t <- t[t$model %in% models & t$var %in% c("soc", "clay"), ]
  t <- stats::aggregate(cbind(rmsle, bias) ~ model + var + site, t, mean)
  stats::aggregate(cbind(rmsle, bias) ~ model + var, t, mean)
}
show(side(time(before), time(now), c("var", "model"), c("rmsle", "bias")))

cat("\nDelta-14C (per mil)\n")
rc <- list(read(before, "m5r_radiocarbon_eval.rds"), read(now, "m5r_radiocarbon_eval.rds"))
pick <- function(x) x[x$model %in% models, ]
show(side(pick(rc[[1]]$overall), pick(rc[[2]]$overall), "model", c("rmse", "bias", "dated_rmse", "soc_rmsle")))
cat("\nBy depth (cm)\n")
show(side(pick(rc[[1]]$by_band), pick(rc[[2]]$by_band), c("model", "band"), c("rmse", "bias")))
cat("\nPredictions above +500 per mil and the highest\n")
high <- function(x) {
  p <- x$pred[x$pred$model %in% models, ]
  data.frame(model = sort(unique(p$model)),
             above_500 = as.vector(tapply(p$pred_d14c > 500, p$model, sum, na.rm = TRUE)),
             highest = as.vector(tapply(p$pred_d14c, p$model, max, na.rm = TRUE)))
}
show(side(high(rc[[1]]), high(rc[[2]]), "model", c("above_500", "highest")))

cat("\nFitted rates (medians over the folds; a learned rate at its median over the pedons)\n")
rates <- function(dir) do.call(rbind, lapply(models, function(m) {
  v <- do.call(rbind, lapply(1:5, function(k) {
    o <- read(dir, sprintf("m5r_%d_%s.rds", k, m))
    e <- o$fit$estimates
    nm <- c("ks", "kw", "kd", "D0", "zb", "lambda", "phi", "f_doc", "lambda_doc", "k_doc", "c_inh",
            "k_inh", "f_min", "q_min", "k_min")
    x <- vapply(nm, function(n) if (is.null(e[[n]])) NA_real_ else stats::median(as.numeric(e[[n]])), 1)
    n <- length(o$age_prior)
    c(x, age_ratio = stats::median(o$fit$age[seq_len(n)] / o$age_prior))
  }))
  v <- apply(v, 2, stats::median)
  data.frame(model = m, rate = names(v), value = v, row.names = NULL)
}))
r <- side(rates(before), rates(now), c("model", "rate"), "value")
show(r[is.finite(r$value_before) | is.finite(r$value_now), ])
