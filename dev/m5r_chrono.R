# M5 regional: the regional models predict the four USGS chronosequences of
# the region at their known ages (design.md, section 6.3). Compared with the
# M5 chronosequence dPL left out one chronosequence at a time.
# Usage (from the package root, after dev/m5r_run.R for the five folds):
#   Rscript dev/m5r_chrono.R
# The variants of 2026-12-16 (_itot, _lam, _chem) are scored too; the _chem
# models also on the measured pH and base saturation of the chronosequences
# (absolute errors, columns rmse and bias).
# Writes dev/output/m5r_chrono.rds.
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
d <- readRDS("dev/output/m5r_data.rds")
sites <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
models <- c("physics", "linear", "network", "flat", "physics_known", "known", "network_known",
            "known_itot", "linear_itot", "known_lam", "known_chem", "linear_chem")

# Soil-forming factors of a chronosequence, as for the KSSL pedons: climate
# from the USGS profiles (MAT, MAP), precipitation seasonality from WorldClim
# at their median position, their recorded elevation (else WorldClim's, as
# for the KSSL pedons); all four are alluvial terraces,
# well drained, with the median slope of the KSSL terraces.
wc_dir <- "dev/output/worldclim/climate/wc2.1_10m"
wc <- function(v, xy) terra::extract(terra::rast(file.path(wc_dir, sprintf("wc2.1_10m_%s.tif", v))), xy)[, 1]
terrace_slope <- stats::median(d$pedons$slope[d$pedons$age_group == "terrace"])
chrono_pedons <- function(ch) {
  pr <- ch$profiles
  xy <- matrix(c(stats::median(pr$lon, na.rm = TRUE), stats::median(pr$lat, na.rm = TRUE)), 1)
  n <- length(ch$ages)
  elev <- stats::median(pr$elevation, na.rm = TRUE)
  if (!is.finite(elev)) elev <- wc("elev", xy)
  data.frame(mat = ch$mat, map = ch$map, prec_seasonality = wc("bio_15", xy), elevation = elev,
             slope = terrace_slope, drainage_class = 3, pm_group = "alluvial",
             clay0 = ch$clay0)[rep(1, n), ]
}

rows <- list()
for (s in sites) {
  ch <- prepare_chrono(s, max_depth = 200)
  p <- chrono_pedons(ch)
  obs <- ch$obs[, c("profile", "top", "bottom", "soc", "clay")]
  hz <- usgs1590_horizons[match(paste(ch$obs$profile_id, ch$obs$top),
                                paste(usgs1590_horizons$profile_id, usgs1590_horizons$top)), ]
  obs$ph <- hz$ph_h2o
  obs$bs <- pmin(hz$bs_sum_pct, 100)
  add <- function(model, fold, pred) {
    rows[[length(rows) + 1]] <<- data.frame(site = s, model = model, fold = fold,
                                            var = c("soc", "clay"),
                                            rbind(log_metrics(pred$soc, pred$pred_soc),
                                                  log_metrics(pred$clay, pred$pred_clay)))
    if (!is.null(pred$pred_bs)) for (v in c("bs", "ph")) {
      e <- pred[[paste0("pred_", v)]] - pred[[v]]
      e <- e[is.finite(e)]
      rows[[length(rows) + 1]] <<- data.frame(site = s, model = model, fold = fold, var = v,
                                              rmsle = NA, bias = NA, n = length(e),
                                              rmse = sqrt(mean(e^2)), abs_bias = mean(e))
    }
  }
  for (m in models) for (k in 1:5) {
    f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
    if (!file.exists(f)) next
    fit <- readRDS(f)$fit
    vars <- if (grepl("_chem$", m)) c("soc", "clay", "bs", "ph") else c("soc", "clay")
    add(m, k, pg_predict_dpl(fit, obs, GRID, age = ch$ages, covariates = factors(p),
                             initial_clay = p$clay0, forcing = forcing_of(p), vars = vars))
  }
  # M5: the chronosequence dPL (weight prior sd 0.25) with this site left out
  m5 <- readRDS(file.path("dev/output", sprintf("m5_%s_w0.25.rds", gsub("[^A-Za-z]", "_", s))))
  pr5 <- m5$pred_dpl[m5$pred_dpl$top < 200, ]
  add("m5_chrono_dpl", NA, pr5)
  message(s, " done")
}
saveRDS(do.call(rbind, lapply(rows, function(r) {
  for (v in c("rmse", "abs_bias")) if (is.null(r[[v]])) r[[v]] <- NA
  r
})), "dev/output/m5r_chrono.rds")
