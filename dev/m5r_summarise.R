# M5 regional: tables and figures of design/m5-regional-results.md.
# Usage (from the package root, after dev/m5r_run.R for the five folds and
# seven models, dev/m5r_baselines.R, dev/m5r_predict.R and dev/m5r_chrono.R):
#   Rscript dev/m5r_summarise.R
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
d <- readRDS("dev/output/m5r_data.rds")
pd <- d$pedons
MODELS <- c(physics = "global physics", linear = "dPL, linear", network = "dPL, network",
            flat = "dPL, linear, flat age prior", physics_known = "global physics, ages fixed",
            known = "dPL, linear, ages fixed", network_known = "dPL, network, ages fixed")
# the same fits, held-out pedons at the ages learned for their group (dev/m5r_predict.R)
GROUP_AGE <- c(physics_g = "global physics, group ages", linear_g = "dPL, linear, group ages",
               network_g = "dPL, network, group ages", flat_g = "dPL, linear, flat prior, group ages")
BASELINES <- c(default = "default parameters", chrono = "M5 chronosequence dPL",
               lm = "regression (lm)", forest = "random forest")
LABEL <- c(MODELS, GROUP_AGE, BASELINES)
FOLD_COL <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac")
INK <- "#1f1f1f"
MUTED <- "#8a8a8a"

# ---- predictions on the held-out folds, one row per horizon and model ------
runs <- list()
for (m in names(MODELS)) for (k in 1:5) {
  f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
  if (file.exists(f)) runs[[paste(k, m)]] <- readRDS(f)
}
long <- function(x, model, fold, keys) {
  data.frame(model = model, fold = fold, pedon_key = keys[x$profile], top = x$top, bottom = x$bottom,
             soc = x$soc, clay = x$clay, pred_soc = x$pred_soc, pred_clay = x$pred_clay)
}
pred <- do.call(rbind, lapply(runs, function(r) long(r$pred, r$model, as.integer(r$fold), r$test)))
b <- readRDS("dev/output/m5r_baselines.rds")
for (m in names(BASELINES)) {
  x <- b
  x$pred_soc <- b[[paste0("pred_", m, "_soc")]]
  x$pred_clay <- b[[paste0("pred_", m, "_clay")]]
  pred <- rbind(pred, data.frame(model = m, fold = b$fold, pedon_key = b$pedon_key, top = b$top,
                                 bottom = b$bottom, soc = b$soc, clay = b$clay,
                                 pred_soc = x$pred_soc, pred_clay = x$pred_clay))
}
if (file.exists("dev/output/m5r_predict.rds")) {
  g <- readRDS("dev/output/m5r_predict.rds")
  g$model <- paste0(g$model, "_g")
  pred <- rbind(pred, g[, names(pred)])
}
pred$mid <- (pred$top + pred$bottom) / 2
models_run <- intersect(names(LABEL), unique(pred$model))

metric_table <- function(p) {
  do.call(rbind, lapply(models_run, function(m) {
    x <- p[p$model == m, ]
    if (!nrow(x)) return(NULL)
    s <- log_metrics(x$soc, x$pred_soc)
    c_ <- log_metrics(x$clay, x$pred_clay)
    fs <- vapply(1:5, function(k) log_metrics(x$soc[x$fold == k], x$pred_soc[x$fold == k])[["rmsle"]], numeric(1))
    fc <- vapply(1:5, function(k) log_metrics(x$clay[x$fold == k], x$pred_clay[x$fold == k])[["rmsle"]], numeric(1))
    data.frame(model = LABEL[[m]], horizons = s[["n"]],
               soc_rmsle = round(s[["rmsle"]], 3), soc_bias = round(s[["bias"]], 3),
               soc_fold_sd = round(stats::sd(fs), 3),
               clay_rmsle = round(c_[["rmsle"]], 3), clay_bias = round(c_[["bias"]], 3),
               clay_fold_sd = round(stats::sd(fc), 3))
  }))
}
overall <- metric_table(pred)
by_fold <- do.call(rbind, lapply(models_run, function(m) {
  x <- pred[pred$model == m, ]
  r <- vapply(1:5, function(k) {
    c(log_metrics(x$soc[x$fold == k], x$pred_soc[x$fold == k])[["rmsle"]],
      log_metrics(x$clay[x$fold == k], x$pred_clay[x$fold == k])[["rmsle"]])
  }, numeric(2))
  data.frame(model = LABEL[[m]],
             t(stats::setNames(round(c(r[1, ], r[2, ]), 3), c(paste0("soc_", 1:5), paste0("clay_", 1:5)))))
}))
DEPTHS <- c(0, 30, 100, 200)
pred$depth <- cut(pred$mid, DEPTHS, labels = c("0-30 cm", "30-100 cm", "100-200 cm"), include.lowest = TRUE)
by_depth <- do.call(rbind, lapply(models_run, function(m) {
  x <- pred[pred$model == m, ]
  do.call(cbind, c(list(data.frame(model = LABEL[[m]])), lapply(levels(pred$depth), function(z) {
    y <- x[x$depth == z, ]
    stats::setNames(data.frame(round(log_metrics(y$soc, y$pred_soc)[["rmsle"]], 3),
                               round(log_metrics(y$clay, y$pred_clay)[["rmsle"]], 3)),
                    paste(c("soc", "clay"), sub(" cm", "", z)))
  })))
}))

# ---- latent ages -----------------------------------------------------------
age_rows <- do.call(rbind, lapply(runs[grepl("linear$|network$", names(runs))], function(r) {
  p <- pd[match(r$train, pd$pedon_key), ]
  data.frame(model = r$model, fold = r$fold, age_group = p$age_group, prior = r$age_prior,
             sd_log = p$age_sd_log, fitted = r$fit$age)
}))
age_rows$z <- log(age_rows$fitted / age_rows$prior) / age_rows$sd_log
age_table <- do.call(rbind, lapply(split(age_rows[age_rows$model == "linear", ], ~age_group), function(x) {
  data.frame(age_group = x$age_group[1], pedon_fits = nrow(x), prior_median_kyr = x$prior[1] / 1000,
             prior_sd_log = x$sd_log[1],
             fitted_median_kyr = signif(stats::median(x$fitted) / 1000, 3),
             fitted_p10_kyr = signif(stats::quantile(x$fitted, 0.1) / 1000, 3),
             fitted_p90_kyr = signif(stats::quantile(x$fitted, 0.9) / 1000, 3),
             mean_shift_sd = round(mean(x$z), 2), beyond_1sd_pct = round(100 * mean(abs(x$z) > 1)))
}))
age_table <- age_table[order(age_table$prior_median_kyr), ]
# do the fitted ages keep the order of the landform groups?
gm <- tapply(log(age_rows$fitted[age_rows$model == "linear"]), age_rows$age_group[age_rows$model == "linear"], mean)
pm <- tapply(log(age_rows$prior[age_rows$model == "linear"]), age_rows$age_group[age_rows$model == "linear"], mean)
age_rank_cor <- stats::cor(gm, pm[names(gm)], method = "spearman")

# ---- learned rates -----------------------------------------------------------
weights_of <- function(model) {
  lin <- runs[vapply(runs, function(r) r$model == model, logical(1))]
  if (!length(lin)) return(NULL)
  W <- lapply(lin, function(r) {
    w <- r$fit$net$W
    dimnames(w) <- list(names(r$fit$centre), r$fit$learn)
    w
  })
  Wm <- Reduce(`+`, W) / length(W)
  Ws <- sqrt(Reduce(`+`, lapply(W, function(w) (w - Wm)^2)) / max(1, length(W) - 1))
  out <- as.data.frame(matrix(sprintf("%.2f (%.2f)", Wm, Ws), nrow(Wm), dimnames = dimnames(Wm)))
  cbind(factor = rownames(Wm), out)
}
weights <- weights_of("linear")
weights_known <- weights_of("known")
rate_table <- do.call(rbind, lapply(runs, function(r) {
  e <- r$fit$estimates
  data.frame(model = LABEL[[r$model]], fold = r$fold, t(vapply(c(r$fit$learn, r$fit$shared), function(nm) {
    stats::median(e[[nm]])
  }, numeric(1))))
}))
rate_summary <- do.call(rbind, lapply(split(rate_table, rate_table$model), function(x) {
  data.frame(model = x$model[1], lapply(x[, -(1:2)], function(v) signif(stats::median(v), 3)))
}))
rate_spread <- do.call(rbind, lapply(runs[!vapply(runs, function(r) r$model %in% c("physics", "physics_known"), logical(1))], function(r) {
  e <- r$fit$estimates
  data.frame(model = LABEL[[r$model]], fold = r$fold, t(vapply(r$fit$learn, function(nm) {
    unname(diff(log10(stats::quantile(e[[nm]], c(0.1, 0.9)))))
  }, numeric(1))))
}))
rate_spread <- do.call(rbind, lapply(split(rate_spread, rate_spread$model), function(x) {
  data.frame(model = x$model[1], lapply(x[, -(1:2)], function(v) round(stats::median(v), 2)))
}))

# ---- convergence -------------------------------------------------------------
conv <- do.call(rbind, lapply(runs, function(r) {
  l <- r$fit$loss
  n <- length(l)
  data.frame(model = LABEL[[r$model]], fold = r$fold, first = round(l[1]), last = round(l[n]),
             change_last_50_pct = round(100 * (l[n - 50] - l[n]) / l[n], 2))
}))

# ---- chronosequences at known ages ---------------------------------------------
chrono <- if (file.exists("dev/output/m5r_chrono.rds")) readRDS("dev/output/m5r_chrono.rds")
chrono_table <- NULL
if (!is.null(chrono)) {
  cm <- stats::aggregate(rmsle ~ site + model + var, chrono, mean)
  mean_sites <- stats::aggregate(rmsle ~ model + var, cm, mean)
  cm <- rbind(cm, data.frame(site = "mean of the four", mean_sites))
  cm$rmsle <- round(cm$rmsle, 3)
  chrono_table <- stats::reshape(cm, idvar = c("site", "var"), timevar = "model", direction = "wide")
  names(chrono_table) <- sub("^rmsle\\.", "", names(chrono_table))
  chrono_table <- chrono_table[order(chrono_table$var, chrono_table$site == "mean of the four", chrono_table$site), ]
  chrono_table <- chrono_table[, c("site", "var", intersect(c("m5_chrono_dpl", names(MODELS)), names(chrono_table)))]
}

# ---- figures -------------------------------------------------------------------
dir.create("design/figures", showWarnings = FALSE)
png("design/figures/m5r_folds.png", width = 1500, height = 1500, res = 200)
par(mar = c(4, 4, 1, 1), col.axis = INK, fg = MUTED)
plot(pd$lon, pd$lat, type = "n", asp = 1 / cos(42 * pi / 180), xlab = "longitude", ylab = "latitude", las = 1)
grid(col = "#ececec", lty = 1)
points(pd$lon, pd$lat, pch = 21, cex = 0.7, bg = FOLD_COL[pd$fold], col = "white", lwd = 0.5)
legend("bottomleft", legend = sprintf("fold %d (%d pedons)", 1:5, tabulate(pd$fold, 5)), pt.bg = FOLD_COL,
       pch = 21, col = "white", bty = "n", text.col = INK, cex = 0.85)
dev.off()

png("design/figures/m5r_skill.png", width = 2400, height = 1500, res = 200)
par(mfrow = c(1, 2), mar = c(4, 15, 2.5, 1), col.axis = INK, fg = MUTED)
for (v in c("soc", "clay")) {
  x <- overall[rev(seq_len(nrow(overall))), ]
  val <- x[[paste0(v, "_rmsle")]]
  sdv <- x[[paste0(v, "_fold_sd")]]
  y <- seq_along(val)
  plot(val, y, xlim = c(0, max(pmin(val + sdv, 2.5), na.rm = TRUE) * 1.05), yaxt = "n", type = "n",
       xlab = "RMSLE on held-out spatial folds", ylab = "", main = toupper(v), col.main = INK, font.main = 1)
  abline(v = seq(0, 3, 0.25), col = "#ececec")
  axis(2, y, x$model, las = 1, tick = FALSE)
  process <- x$model %in% c(MODELS, GROUP_AGE)
  segments(pmax(val - sdv, 0), y, pmin(val + sdv, 2.5), y, col = MUTED, lwd = 2)
  points(pmin(val, 2.5), y, pch = 21, cex = 1.4, bg = ifelse(process, FOLD_COL[1], FOLD_COL[2]), col = "white", lwd = 1.5)
  text(pmin(val, 2.5), y, sprintf("%.2f", val), pos = 3, cex = 0.7, col = INK, offset = 0.6)
  if (v == "soc") legend("bottomright", legend = c("process model", "baseline"), pt.bg = FOLD_COL[1:2], pch = 21,
                         pt.cex = 1.4, col = "white", bty = "n", text.col = INK, cex = 0.8)
}
dev.off()

png("design/figures/m5r_ages.png", width = 1800, height = 1250, res = 200)
par(mar = c(7, 9, 1, 1), col.axis = INK, fg = MUTED)
a <- age_rows[age_rows$model == "linear", ]
grp <- age_table$age_group
a$age_group <- factor(a$age_group, levels = grp)
boxplot(log10(fitted) ~ age_group, a, horizontal = TRUE, las = 1, ylab = "", xlab = "log10 age (yr)",
        col = "#cce3fd", border = FOLD_COL[1], outline = FALSE, boxwex = 0.6, whisklty = 1, staplelty = 0)
points(log10(age_table$prior_median_kyr * 1000), seq_along(grp), pch = 21, bg = FOLD_COL[2], col = "white", cex = 1.3)
legend("bottom", inset = c(0, -0.25), xpd = TRUE, horiz = TRUE,
       legend = c("fitted ages (linear dPL, training pedons, five folds)", "prior median"),
       pch = c(22, 21), pt.bg = c("#cce3fd", FOLD_COL[2]), col = c(FOLD_COL[1], "white"), pt.cex = 1.4,
       bty = "n", cex = 0.8, text.col = INK)
dev.off()

png("design/figures/m5r_depth.png", width = 2200, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(4, 4.5, 2.5, 1), col.axis = INK, fg = MUTED)
show <- intersect(c("known", "linear", "physics_known", "chrono", "forest"), models_run)
col <- stats::setNames(c(FOLD_COL[1], FOLD_COL[3], FOLD_COL[5], FOLD_COL[4], FOLD_COL[2])[seq_along(show)], show)
mids <- c(15, 65, 150)
for (v in c("soc", "clay")) {
  vals <- sapply(show, function(m) by_depth[by_depth$model == LABEL[[m]], paste(v, c("0-30", "30-100", "100-200"))])
  vals <- matrix(unlist(vals), 3)
  plot(NA, xlim = c(0, max(vals, na.rm = TRUE) * 1.05), ylim = c(200, 0), xlab = "RMSLE", ylab = "depth (cm)",
       main = toupper(v), col.main = INK, font.main = 1, las = 1)
  abline(v = seq(0, 4, 0.25), col = "#ececec")
  for (j in seq_along(show)) {
    lines(vals[, j], mids, col = col[j], lwd = 2)
    points(vals[, j], mids, pch = 21, bg = col[j], col = "white", cex = 1.2)
  }
  if (v == "soc") legend("bottomright", legend = LABEL[show], col = col, lwd = 2, pch = 21, pt.bg = col,
                         bty = "n", cex = 0.75, text.col = INK)
}
dev.off()

# ---- report ----------------------------------------------------------------------
summary_lines <- function() {
  v <- function(m, col) overall[[col]][overall$model == LABEL[[m]]]
  ch <- if (!is.null(chrono_table)) chrono_table[chrono_table$site == "mean of the four", ]
  cv <- function(m, var) if (!is.null(ch) && m %in% names(ch)) ch[[m]][ch$var == var] else NA
  c(sprintf("- Held-out spatial folds, RMSLE of SOC and clay: the linear dPL with ages fixed at the prior median %.3f and %.3f; with latent ages %.3f and %.3f; global physics with fixed ages %.3f and %.3f; the transferred M5 chronosequence dPL %.3f and %.3f; the random forest on the same factors %.3f and %.3f.",
            v("known", "soc_rmsle"), v("known", "clay_rmsle"), v("linear", "soc_rmsle"), v("linear", "clay_rmsle"),
            v("physics_known", "soc_rmsle"), v("physics_known", "clay_rmsle"), v("chrono", "soc_rmsle"),
            v("chrono", "clay_rmsle"), v("forest", "soc_rmsle"), v("forest", "clay_rmsle")),
    sprintf("- The latent ages crowd around 10 kyr whatever the landform prior (Spearman %.2f between group means of fitted and prior log ages); a flat prior predicts as well (%.3f and %.3f).",
            age_rank_cor, v("flat", "soc_rmsle"), v("flat", "clay_rmsle")),
    sprintf("- At the known ages of the four USGS chronosequences of the region (mean RMSLE of clay and SOC): linear dPL with latent ages %.3f and %.3f, with fixed ages %.3f and %.3f; M5 with the chronosequence left out %.3f and %.3f.",
            cv("linear", "clay"), cv("linear", "soc"), cv("known", "clay"), cv("known", "soc"),
            cv("m5_chrono_dpl", "clay"), cv("m5_chrono_dpl", "soc")))
}
fmt <- function(x) paste(utils::capture.output(print(x, row.names = FALSE)), collapse = "\n")
block <- function(x) c("```", fmt(x), "```", "")
counts <- d$counts
counts["with_soc_and_clay"] <- nrow(pd)
data_table <- data.frame(step = names(counts), pedons = as.integer(counts))
ap <- d$age_prior
ap$pedons <- as.integer(table(factor(pd$age_group, levels = ap$group)))
names(ap)[1:2] <- c("age_group", "median_yr")
r1 <- runs[[1]]
s <- r1$settings
txt <- c(
  "# M5 regional: rates from soil-forming factors on KSSL pedons",
  "",
  sprintf("Generated by `dev/m5r_summarise.R` on %s from `dev/m5r_prepare.R`, `dev/m5r_run.R`, `dev/m5r_baselines.R`, `dev/m5r_predict.R` and `dev/m5r_chrono.R` (design.md, section 6.3). Data: %s.",
          format(Sys.Date()), d$source),
  "",
  "## Summary",
  "",
  summary_lines(),
  "",
  "## 1. Data",
  "",
  "KSSL pedons of California, Oregon and Washington with coordinates; Andisols, Histosols, Gelisols and andic subgroups left out (the model has no short-range-order minerals or peat); O, R and Cr horizons dropped and depths counted from the mineral surface; at least four horizons from the top 10 cm to at least 100 cm, truncated at 200 cm; organic carbon (estimated, else Walkley-Black) and clay both measured. Bulk density and coarse fragments from the lab where measured (`pg_harmonize()`).",
  "",
  block(data_table),
  sprintf("%d pedons, %d horizons; %s. Spatial blocks are 1-degree cells, assigned at random to five folds (seed 1): every pedon of a cell is in the same fold.",
          nrow(pd), nrow(d$obs), paste(sprintf("%s %d", names(table(pd$state)), as.integer(table(pd$state))), collapse = ", ")),
  "",
  "![folds](figures/m5r_folds.png)",
  "",
  "**Soil-forming factors.** Climate from WorldClim 2.1 at 10 arc-minutes (mean annual temperature, log mean annual precipitation, precipitation seasonality); relief from the pedon description (elevation, else WorldClim's; log(1 + slope %), the median of the landform group where not recorded; drainage class 1 to 7, well drained where not recorded); parent material as six groups from `pmkind` (glacial, eolian, volcanic, residual, alluvial, unknown as the reference). Vegetation is recorded for about 6 % of the pedons and is left out: it acts through climate. Climate also drives the physics (Arrhenius temperature factor, Turc percolation), as in M5.",
  "",
  sprintf("**Age prior.** No pedon has a measured age. Each gets a log-normal prior from its landform (`landform_string`), else from its parent material (%.0f %% of the pedons): the median and the sd of the log age are expert values, wide on purpose. The prior sets the time scale, which the data alone cannot (rates and time trade off, section 6.1); the latent age of each training pedon moves within it.",
          100 * mean(grepl("^pm: ", pd$age_group))),
  "",
  block(ap[, c("age_group", "median_yr", "sd_log", "pedons")]),
  "## 2. Models",
  "",
  sprintf("All process models simulate carbon, weathering, illuviation and bioturbation on a 2 m grid (5 cm layers, %d steps), with %s learned from the factors, %s shared, the initial clay (deepest horizon times a global factor) and primary minerals fitted, sigma %.2f on the log scale, weight prior sd %.2f, Adam (lr %.2f, %d iterations). Each fit uses %d pedons drawn at random from the four training folds; the held-out fold is predicted whole.",
          s$steps, paste(s$learn, collapse = ", "), paste(s$shared, collapse = ", "), s$sigma, s$weight_sd,
          s$lr, s$iter, N_TRAIN),
  "",
  "- **global physics**: one rate set for all pedons; climate acts only through the forcing.",
  "- **dPL, linear**: log rates linear in the standardised factors; latent ages with the landform prior.",
  sprintf("- **dPL, network**: log rates from a network with one hidden layer of %d tanh units; latent ages.", s$hidden),
  sprintf("- **dPL, linear, flat age prior**: the same as linear, every pedon with the prior median %g yr and sd %g: what the landform prior adds.", FLAT_AGE, FLAT_SD),
  "- **dPL, linear, ages fixed**: the same as linear, ages fixed at the prior median: what the latent age adds.",
  "",
  "Baselines on the same held-out horizons:",
  "",
  "- **default parameters**: the process model with the package defaults.",
  "- **M5 chronosequence dPL**: the M5 linear dPL learned on the five USGS chronosequences from MAT and log MAP (weight prior sd 0.25, `dev/output/m5_all_w0.25.rds`), transferred to the KSSL pedons.",
  "- **regression (lm)**: log property on a natural spline of depth (4 df) crossed with the factors, the log parent clay and the log prior age.",
  "- **random forest**: `ranger`, 500 trees, on the same predictors.",
  "",
  paste("A held-out pedon has no observed age. The process models predict it at the median of its prior; the variants marked `group ages` predict it instead at the median of the latent ages fitted to the training pedons of its group (`dev/m5r_predict.R`; the prior median where the group has fewer than five). The regressions get the prior median as a predictor."),
  "",
  "## 3. Held-out spatial folds",
  "",
  "RMSLE and mean log bias (prediction minus observation) over all held-out horizons of the five folds; `fold_sd`: sd of the RMSLE across folds.",
  "",
  block(overall),
  "![skill](figures/m5r_skill.png)",
  "",
  "By fold (RMSLE):",
  "",
  block(by_fold),
  "By depth of the horizon midpoint (RMSLE):",
  "",
  block(by_depth),
  "![depth](figures/m5r_depth.png)",
  "",
  "## 4. Latent ages",
  "",
  sprintf("Fitted ages of the training pedons (linear dPL, five folds pooled; each pedon appears in up to four fits). `mean_shift_sd`: mean of log(fitted / prior median) in prior sd; `beyond_1sd_pct`: share moved by more than one prior sd. Spearman correlation between the group means of the fitted and the prior log ages: %.2f.", age_rank_cor),
  "",
  block(age_table),
  "![ages](figures/m5r_ages.png)",
  "",
  "## 5. Learned rates",
  "",
  "Linear dPL weights: change of the log rate per sd of the factor, mean (sd) over the five folds. With latent ages:",
  "",
  if (!is.null(weights)) block(weights),
  "With the ages fixed at the prior median:",
  "",
  if (!is.null(weights_known)) block(weights_known),
  "Median over the training pedons of the rates (median over folds):",
  "",
  block(rate_summary),
  "Spread of the learned rates across the training pedons (log10 of the 90th over the 10th percentile, median over folds):",
  "",
  block(rate_spread),
  "## 6. USGS chronosequences at known ages",
  "",
  "The four USGS chronosequences in the region (Colorado alpine gneiss is outside it), predicted at their known ages by the regional models (mean RMSLE of the five fold fits), against the M5 chronosequence dPL with that chronosequence left out (`m5_chrono_dpl`, weight prior sd 0.25). Factors: MAT and MAP of the USGS profiles, WorldClim precipitation seasonality at their median position, their recorded elevation, alluvial parent material, well drained, the median slope of the KSSL terraces. Horizons above 200 cm.",
  "",
  if (!is.null(chrono_table)) block(chrono_table),
  "## 7. Convergence",
  "",
  "Loss at the first and last iteration; `change_last_50_pct`: decrease over the last 50 iterations, in % of the last loss.",
  "",
  block(conv)
)
writeLines(txt, "design/m5-regional-results.md")
message("written design/m5-regional-results.md")
