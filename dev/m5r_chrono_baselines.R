# M5 regional: the statistical baselines on the USGS chronosequences at
# their known ages (2026-12-16; design.md, section 6.3). On held-out spatial
# folds of the KSSL pedons the regression and the random forest beat the
# process models (dev/m5r_baselines.R). Here every model is trained on the
# KSSL pedons of each fold, as in dev/m5r_chrono.R, and predicts the four
# chronosequences of the region at their known ages (200 yr to 3 Myr), with
# the log age as a predictor of the regressions: a test in time, not space.
# Usage (from the package root, after dev/m5r_chrono.R):
#   Rscript dev/m5r_chrono_baselines.R
# pH and base saturation (absolute errors), the dithionite iron and the
# exchangeable sodium percentage (RMSLE,
# in the rmse column) are compared with the _chem process models in the
# same way.
# Writes dev/output/m5r_chrono_baselines.rds and prints the comparison.
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
set.seed(1)
d <- readRDS("dev/output/m5r_data.rds")
sites <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
wc_dir <- "dev/output/worldclim/climate/wc2.1_10m"
wc <- function(v, xy) terra::extract(terra::rast(file.path(wc_dir, sprintf("wc2.1_10m_%s.tif", v))), xy)[, 1]
terrace_slope <- stats::median(d$pedons$slope[d$pedons$age_group == "terrace"])
chrono_pedons <- function(ch) {
  pr <- ch$profiles
  xy <- matrix(c(stats::median(pr$lon, na.rm = TRUE), stats::median(pr$lat, na.rm = TRUE)), 1)
  elev <- stats::median(pr$elevation, na.rm = TRUE)
  if (!is.finite(elev)) elev <- wc("elev", xy)
  data.frame(mat = ch$mat, map = ch$map, prec_seasonality = wc("bio_15", xy), elevation = elev,
             slope = terrace_slope, drainage_class = 3, pm_group = "alluvial",
             clay0 = ch$clay0)[rep(1, length(ch$ages)), ]
}
horizon_table <- function(obs, pedons, age) {
  p <- pedons[obs$profile, ]
  data.frame(mid = (obs$top + obs$bottom) / 2, factors(p), log_clay0 = log(p$clay0), log_age = log(age[obs$profile]))
}

chrono <- lapply(stats::setNames(sites, sites), function(s) {
  ch <- prepare_chrono(s, max_depth = 200)
  list(ch = ch, p = chrono_pedons(ch))
})
for (s in sites) {
  ch <- chrono[[s]]$ch
  hz <- usgs1590_horizons[match(paste(ch$obs$profile_id, ch$obs$top),
                                paste(usgs1590_horizons$profile_id, usgs1590_horizons$top)), ]
  chrono[[s]]$ch$obs$ph <- hz$ph_h2o
  chrono[[s]]$ch$obs$bs <- pmin(hz$bs_sum_pct, 100)
  chrono[[s]]$ch$obs$iron <- hz$fe_dith * ch$obs$clay / (10 * hz$clay_pct)
  esp <- 100 * hz$na_exch / hz$cec_sum
  chrono[[s]]$ch$obs$esp <- ifelse(is.finite(esp) & esp > 0 & esp <= 100, esp, NA)
}
rows <- list()
chem_rows <- list()
pred_all <- list()
for (k in 1:5) {
  tr <- subset_pedons(d, which(d$pedons$fold != k))
  xtr <- horizon_table(tr$obs, tr$pedons, tr$pedons$age_prior)
  for (v in c("soc", "clay")) {
    ytr <- log(tr$obs[[v]])
    f <- stats::as.formula(paste("y ~ splines::ns(mid, 4) * (", paste(c(FACTORS, "log_clay0", "log_age"), collapse = " + "), ")"))
    lmf <- stats::lm(f, data = cbind(y = ytr, xtr))
    rf <- ranger::ranger(y ~ ., data = cbind(y = ytr, xtr), num.trees = 500, seed = 1)
    for (s in sites) {
      ch <- chrono[[s]]$ch
      obs <- ch$obs[, c("profile", "top", "bottom", "soc", "clay")]
      xte <- horizon_table(obs, chrono[[s]]$p, ch$ages)
      for (m in c("lm", "forest")) {
        pred <- if (m == "lm") exp(stats::predict(lmf, xte)) else exp(stats::predict(rf, xte)$predictions)
        rows[[length(rows) + 1]] <- data.frame(site = s, model = m, fold = k, var = v,
                                               as.list(log_metrics(obs[[v]], pred)))
        pred_all[[length(pred_all) + 1]] <- data.frame(site = s, model = m, fold = k, var = v,
                                                       age = ch$ages[obs$profile], mid = xte$mid,
                                                       obs = obs[[v]], pred = pred)
      }
    }
  }
  for (v in c("bs", "ph", "iron", "esp")) {
    lg <- v %in% c("iron", "esp") # iron and sodium on the log scale (RMSLE in the rmse column)
    y <- if (lg) log(tr$obs[[v]]) else tr$obs[[v]]
    ok <- !is.na(y)
    f <- stats::as.formula(paste("y ~ splines::ns(mid, 4) * (", paste(c(FACTORS, "log_clay0", "log_age"), collapse = " + "), ")"))
    lmf <- stats::lm(f, data = cbind(y = y, xtr)[ok, ])
    rf <- ranger::ranger(y ~ ., data = cbind(y = y, xtr)[ok, ], num.trees = 500, seed = 1)
    for (s in sites) {
      ch <- chrono[[s]]$ch
      xte <- horizon_table(ch$obs, chrono[[s]]$p, ch$ages)
      for (m in c("lm", "forest")) {
        pred <- if (m == "lm") stats::predict(lmf, xte) else stats::predict(rf, xte)$predictions
        e <- if (lg) pred - log(ch$obs[[v]]) else pred - ch$obs[[v]]
        e <- e[is.finite(e)]
        chem_rows[[length(chem_rows) + 1]] <- data.frame(site = s, model = m, fold = k, var = v,
                                                         rmse = sqrt(mean(e^2)), abs_bias = mean(e))
      }
    }
  }
  message("fold ", k, " done")
}
# The iron of the process models starts from the inherited iron of each
# profile (its deepest horizon with a value, dev/m5r_run.R and
# dev/m5r_chrono.R): a forest with it too (forest_iron0)
deepest_iron <- function(o, n) {
  x <- vapply(seq_len(n), function(j) {
    y <- o[o$profile == j & !is.na(o$iron), ]
    if (nrow(y)) y$iron[which.max(y$top)] else NA_real_
  }, numeric(1))
  ifelse(is.na(x), stats::median(x, na.rm = TRUE), x)
}
d$pedons$iron0 <- deepest_iron(d$obs, nrow(d$pedons))
for (s in sites) chrono[[s]]$iron0 <- deepest_iron(chrono[[s]]$ch$obs, length(chrono[[s]]$ch$ages))
for (k in 1:5) {
  tr <- subset_pedons(d, which(d$pedons$fold != k))
  xtr <- cbind(horizon_table(tr$obs, tr$pedons, tr$pedons$age_prior), log_iron0 = log(tr$pedons$iron0[tr$obs$profile]))
  y <- log(tr$obs$iron)
  ok <- !is.na(y)
  rf <- ranger::ranger(y ~ ., data = cbind(y = y, xtr)[ok, ], num.trees = 500, seed = 1)
  for (s in sites) {
    ch <- chrono[[s]]$ch
    xte <- cbind(horizon_table(ch$obs, chrono[[s]]$p, ch$ages), log_iron0 = log(chrono[[s]]$iron0[ch$obs$profile]))
    e <- stats::predict(rf, xte)$predictions - log(ch$obs$iron)
    e <- e[is.finite(e)]
    chem_rows[[length(chem_rows) + 1]] <- data.frame(site = s, model = "forest_iron0", fold = k, var = "iron",
                                                     rmse = sqrt(mean(e^2)), abs_bias = mean(e))
  }
}
base <- do.call(rbind, rows)
proc <- readRDS("dev/output/m5r_chrono.rds")
both <- rbind(proc[proc$var %in% c("soc", "clay"), names(base)], base)
mcol <- "rmsle"
tab <- stats::aggregate(both[[mcol]], both[c("model", "var", "site")], mean)
names(tab)[4] <- mcol
wide <- stats::reshape(tab, idvar = c("model", "var"), timevar = "site", direction = "wide")
wide$mean <- rowMeans(wide[, grep(paste0("^", mcol), names(wide))])
print(wide[order(wide$var, wide$mean), ], digits = 3, row.names = FALSE)
fe_rows <- proc[proc$var %in% c("iron", "esp"), ]
fe_rows$rmse <- fe_rows$rmsle
fe_rows$abs_bias <- fe_rows$bias
chem <- rbind(do.call(rbind, chem_rows),
              proc[proc$var %in% c("bs", "ph"), c("site", "model", "fold", "var", "rmse", "abs_bias")],
              fe_rows[, c("site", "model", "fold", "var", "rmse", "abs_bias")])
chem_tab <- stats::aggregate(cbind(rmse, abs_bias) ~ model + var + site, chem, mean)
chem_wide <- stats::reshape(chem_tab[, c("model", "var", "site", "rmse")], idvar = c("model", "var"),
                            timevar = "site", direction = "wide")
chem_wide$mean <- rowMeans(chem_wide[, grep("^rmse", names(chem_wide))], na.rm = TRUE)
print(chem_wide[order(chem_wide$var, chem_wide$mean), ], digits = 3, row.names = FALSE)
saveRDS(list(metrics = both, table = wide, pred = do.call(rbind, pred_all),
             chem = chem, chem_table = chem_wide), "dev/output/m5r_chrono_baselines.rds")
