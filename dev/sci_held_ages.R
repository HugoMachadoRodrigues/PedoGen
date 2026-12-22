# The latent ages and the radiocarbon (design.md, section 6.3 item 16;
# design/m5-regional-results.md section 19). With latent ages the ISRaD
# profiles that are not dated (age prior sd 1.5 in log) took ages of their
# own from their Delta-14C, and the carbon held by the clay, with or without
# sorption hysteresis, was fitted with them. `_cm14h` and `_cm14xh` hold the
# ages of all radiocarbon profiles (the dated ones at their date, the others
# at the median of their prior) and leave the ages of the KSSL pedons latent.
# Parts, by the first argument:
# - ages: how far the fitted ages of each latent-age model lie from their
#   prior, for the KSSL pedons (by the class of their prior) and for the
#   dated and undated radiocarbon profiles.
# - compare: the held-age fits against those with all ages latent and with
#   fixed ages: errors in space and in time, Delta-14C by soil age and
#   depth, and the fitted parameters of each fold. Run after
#   dev/m5r_compare.R, dev/m5r_chrono.R and dev/m5r_radiocarbon_eval.R.
# Usage: Rscript dev/sci_held_ages.R ages
#        Rscript dev/sci_held_ages.R compare
args <- commandArgs(TRUE)
part <- args[1]
RC <- readRDS("dev/output/m5r_radiocarbon.rds")
nr <- nrow(RC$pedons)
show <- function(x) print(x, digits = 3, row.names = FALSE)
fit_of <- function(m, k) {
  f <- sprintf("dev/output/m5r_%d_%s.rds", k, m)
  if (file.exists(f)) readRDS(f)
}

if (part == "ages") {
  models <- c("linear", "linear_cd", "linear_cd14", "linear_cj14", "linear_cm14", "linear_cm14x",
              "linear_cm14h", "linear_cm14xh")
  rows <- list()
  for (m in models) for (k in 1:5) {
    o <- fit_of(m, k)
    if (is.null(o)) next
    n <- length(o$fit$age)
    n0 <- if (grepl("14", m)) n - nr else n
    r <- o$fit$age / o$age_prior
    pk <- o$age_prior[seq_len(n0)]
    ks <- r[seq_len(n0)]
    rr <- if (n0 < n) r[n0 + seq_len(nr)] else rep(NA_real_, nr)
    rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, kssl = stats::median(ks),
      kssl_young = stats::median(ks[pk < 2e4]), kssl_old = stats::median(ks[pk >= 2e4]),
      rc_dated = stats::median(rr[RC$pedons$dated]), rc_undated = stats::median(rr[!RC$pedons$dated]))
  }
  cat("Median fitted / prior age: the KSSL training pedons (all, prior < 20 kyr, prior >= 20 kyr)\n")
  cat("and the radiocarbon profiles (dated, undated)\n")
  show(do.call(rbind, rows))
}

if (part == "compare") {
  models <- c("known_cm14x", "linear_cm14", "linear_cm14x", "linear_cm14h", "linear_cm14xh")
  t <- readRDS("dev/output/m5r_compare.rds")$table
  cat("Space, mean over the folds (RMSLE and bias, log scale)\n")
  show(t[t$model %in% c(models, "forest") & t$var %in% c("soc", "clay"), c("var", "model", "rmse", "bias")])
  ch <- readRDS("dev/output/m5r_chrono.rds")
  ch <- ch[ch$model %in% models & ch$var %in% c("soc", "clay"), ]
  ch <- stats::aggregate(rmsle ~ model + var + site, ch, mean)
  cat("\nTime, the four chronosequences at their dated ages (RMSLE, mean over the folds)\n")
  show(stats::reshape(ch, idvar = c("model", "var"), timevar = "site", direction = "wide"))
  show(stats::aggregate(rmsle ~ model + var, ch, mean))
  rc <- readRDS("dev/output/m5r_radiocarbon_eval.rds")
  cat("\nDelta-14C of the ISRaD profiles (per mil)\n")
  show(rc$overall[rc$overall$model %in% models, ])
  p <- rc$pred[rc$pred$model %in% models & is.finite(rc$pred$d14c) & is.finite(rc$pred$pred_d14c), ]
  p$age <- cut(RC$pedons$age_prior[p$profile], c(0, 3e4, 1e5, Inf), labels = c("<30 kyr", "30-100 kyr", ">100 kyr"))
  p$depth <- cut(p$top, c(-1, 30, 60, 200), labels = c("0-30", "30-60", "60-200"))
  p$dated <- ifelse(RC$pedons$dated[p$profile], "dated", "undated")
  p$e <- p$pred_d14c - p$d14c
  agg <- function(f) do.call(data.frame, stats::aggregate(f, p, function(v) c(bias = mean(v), rmse = sqrt(mean(v^2)), n = length(v))))
  cat("\nDelta-14C bias and RMSE by soil age and depth (cm), per mil\n")
  show(agg(e ~ model + age + depth))
  cat("\nDelta-14C bias and RMSE of the dated and undated profiles, per mil\n")
  show(agg(e ~ model + dated))
  cat("\nFitted parameters of each fold (age ratio: median fitted / prior age of the KSSL training pedons)\n")
  rows <- list()
  for (m in models) for (k in 1:5) {
    o <- fit_of(m, k)
    if (is.null(o)) next
    e <- o$fit$estimates
    v <- function(nm) if (is.null(e[[nm]])) NA_real_ else stats::median(as.numeric(e[[nm]]))
    n0 <- length(o$fit$age) - nr
    rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, f_min = v("f_min"), q_min = v("q_min"),
      k_min = v("k_min"), x_min = v("x_min"), k_inh = v("k_inh"), f_doc = v("f_doc"), D0 = v("D0"),
      loss = utils::tail(o$fit$loss, 1),
      age_ratio = stats::median(o$fit$age[seq_len(n0)] / o$age_prior[seq_len(n0)]))
  }
  show(do.call(rbind, rows))
}
