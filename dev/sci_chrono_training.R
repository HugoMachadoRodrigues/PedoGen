# The chronosequences in the training set (design.md, section 6.3 item 17;
# design/m5-regional-results.md section 20): `_cm14xt` against `_cm14xs`, the
# same fits without them, both tested in time without any soil of the test
# (dev/m5r_chrono_training.R). Each chronosequence is scored by the fits of
# the fold that leaves it out (CHRONO_FOLD), one per model; the earlier
# models are scored by the same fold, so that all have the same KSSL pedons.
# `_cm14x` and `_cm14xh` had the radiocarbon profiles of Cowlitz River and
# Merced in training: against `_cm14xs` they show what that was worth.
# Prints the errors in time (by chronosequence), the paired difference of
# `_cm14xt` and `_cm14xs` with a bootstrap over the profiles, the errors in
# space and in Delta-14C, there on the soils in training and on those left
# out, and the fitted parameters and ages.
# Usage (after dev/m5r_compare.R, dev/m5r_chrono.R and
# dev/m5r_radiocarbon_eval.R; the forest from
# dev/m5r_chrono_baselines.R): Rscript dev/sci_chrono_training.R
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
MODELS <- c("known_cd", "known_cm14x", "known_cm14xs", "known_cm14xt",
            "linear_cd", "linear_cm14x", "linear_cm14xh", "linear_cm14xs", "linear_cm14xt")
NEW <- grep("_cm14x[st]$", MODELS, value = TRUE)
show <- function(x) print(x, digits = 3, row.names = FALSE)
wide <- function(x, value, id, time) {
  w <- stats::reshape(x[, c(id, time, value)], idvar = id, timevar = time, direction = "wide")
  names(w) <- sub(paste0("^", value, "\\."), "", names(w))
  w
}

ch <- readRDS("dev/output/m5r_chrono.rds")
ch <- ch[ch$var %in% c("soc", "clay") & (ch$model == "m5_chrono_dpl" |
           (ch$model %in% MODELS & ch$fold == CHRONO_FOLD[ch$site])), ]
b <- readRDS("dev/output/m5r_chrono_baselines.rds")$metrics
b <- b[b$model == "forest" & b$fold == CHRONO_FOLD[b$site], ]
ch <- rbind(ch[, c("site", "model", "var", "rmsle", "bias")], b[, c("site", "model", "var", "rmsle", "bias")])
for (v in c("rmsle", "bias")) {
  w <- wide(ch, v, c("var", "model"), "site")
  w$mean <- rowMeans(w[, names(CHRONO_FOLD)])
  cat("\nTime, each chronosequence by the fold that leaves it out:", v, "(log scale)\n")
  show(w[order(w$var, match(w$model, c(MODELS, "m5_chrono_dpl", "forest"))), ])
}

# The interval resamples the profiles within each chronosequence: it covers
# the profiles scored, not the choice of the four sites nor the optimiser.
cat("\nTime, _cm14xt minus _cm14xs: difference of the RMSLE (mean of the four chronosequences), 95 %\n")
cat("bootstrap interval over the profiles, and profiles with the smaller error\n")
d <- readRDS("dev/output/m5r_data.rds")
e2 <- list()
for (s in names(CHRONO_FOLD)) {
  site <- prepare_chrono(s, max_depth = 200)
  p <- chrono_pedons(site, d)
  obs <- site$obs[, c("profile", "top", "bottom", "soc", "clay")]
  for (m in NEW) {
    fit <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", CHRONO_FOLD[[s]], m))$fit
    q <- pg_predict_dpl(fit, obs, GRID, age = site$ages, covariates = factors(p),
                        initial_clay = p$clay0, forcing = forcing_of(p), vars = c("soc", "clay"))
    for (v in c("soc", "clay")) {
      e2[[length(e2) + 1]] <- data.frame(site = s, id = paste(s, q$profile), top = q$top, var = v,
        ages = sub("_.*", "", m), arm = sub(".*_cm14", "", m),
        e2 = (log(q[[paste0("pred_", v)]]) - log(q[[v]]))^2)
    }
  }
}
e2 <- do.call(rbind, e2)
e2 <- stats::reshape(e2[is.finite(e2$e2), ], idvar = c("site", "id", "top", "var", "ages"),
                     timevar = "arm", direction = "wide")
rms_diff <- function(z) sqrt(mean(z$e2.xt)) - sqrt(mean(z$e2.xs))
site_mean <- function(x) mean(vapply(split(x, x$site), rms_diff, 0))
set.seed(1)
show(do.call(rbind, lapply(split(e2, list(e2$var, e2$ages)), function(x) {
  l <- split(x, x$id)
  by_site <- split(seq_along(l), vapply(l, function(z) z$site[1], ""))
  boot <- replicate(2000, site_mean(do.call(rbind, l[unlist(lapply(by_site, function(j) {
    j[sample.int(length(j), replace = TRUE)]
  }))])))
  ci <- stats::quantile(boot, c(0.025, 0.975))
  data.frame(ages = x$ages[1], var = x$var[1], difference = site_mean(x), lower = ci[[1]], upper = ci[[2]],
             better = sum(vapply(l, rms_diff, 0) < 0), profiles = length(l))
})))

t <- readRDS("dev/output/m5r_compare.rds")$metrics
t <- t[t$model %in% c(MODELS, "forest") & t$var %in% c("soc", "clay"), ]
cat("\nSpace, RMSLE by held-out fold\n")
w <- wide(t, "rmse", c("var", "model"), "fold")
w$mean <- rowMeans(w[, as.character(1:5)])
show(w[order(w$var, match(w$model, c(MODELS, "forest"))), ])

RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon$pedons
p <- readRDS("dev/output/m5r_radiocarbon_eval.rds")$pred
p <- p[p$model %in% MODELS & is.finite(p$d14c) & is.finite(p$pred_d14c) & !RC$drop[p$profile], ]
p$e <- p$pred_d14c - p$d14c
score <- function(x, by) {
  a <- stats::aggregate(x$e, x[by], function(v) c(rmse = sqrt(mean(v^2)), bias = mean(v), n = length(v)))
  cbind(a[by], a$x)
}
cat("\nDelta-14C (per mil), mean over the folds, all profiles but the repeated ones\n")
show(score(p, "model"))
p$chrono <- RC$chrono[p$profile]
q <- p[!is.na(p$chrono) & p$fold == CHRONO_FOLD[p$chrono], ]
q$depth <- cut(q$top, c(-1, 30, 200), labels = c("0-30", "30-200"))
cat("\nDelta-14C of the soils of Cowlitz River and Merced, by the fold around them: out of the\n")
cat("training set of _cm14xs and _cm14xt (and of _cd, which has no radiocarbon), in that of the others\n")
show(score(q, c("model", "chrono", "depth")))

cat("\nFitted parameters and ages of each fold (KSSL: median fitted / prior age, all and priors of 20 kyr or more)\n")
rows <- list()
nr <- nrow(RC)
for (m in setdiff(MODELS, c("known_cd", "linear_cd"))) for (k in 1:5) {
  f <- sprintf("dev/output/m5r_%d_%s.rds", k, m)
  if (!file.exists(f)) next
  o <- readRDS(f)
  e <- o$fit$estimates
  v <- function(nm) if (is.null(e[[nm]])) NA_real_ else stats::median(as.numeric(e[[nm]]))
  n0 <- if (is.null(o$n_kssl)) length(o$fit$age) - nr else o$n_kssl
  r <- (o$fit$age / o$age_prior)[seq_len(n0)]
  rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, f_min = v("f_min"), q_min = v("q_min"),
    k_min = v("k_min"), x_min = v("x_min"), c_inh = v("c_inh"), k_inh = v("k_inh"), f_doc = v("f_doc"),
    kw = v("kw"), kd = v("kd"), ages = stats::median(r), ages_old = stats::median(r[o$age_prior[seq_len(n0)] >= 2e4]))
}
show(do.call(rbind, rows))
