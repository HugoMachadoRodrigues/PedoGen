# M5 regional: the regional models predict the four USGS chronosequences of
# the region at their known ages (design.md, section 6.3). Compared with the
# M5 chronosequence dPL left out one chronosequence at a time.
# Usage (from the package root, after dev/m5r_run.R for the five folds):
#   Rscript dev/m5r_chrono.R
# The variants of 2026-12-16 (_itot, _lam, _chem, _chemdep, _chemfe,
# _chemph, _cz, _czs, _full, _cl, _chemna, _chemnal, _chemcap) are scored too; the _chem models also on the measured pH and base saturation
# of the chronosequences (absolute errors, columns rmse and abs_bias), the
# _chemfe ones on the dithionite iron (RMSLE). _chemdep, _chemfe and _chemph take the
# deposition of bases from the precipitation and the distance to the sea of
# each chronosequence (on the WorldClim grid, as for the KSSL pedons),
# _chemfe the inherited iron of each profile from its deepest horizon,
# _chemna also the sodium deposition and the measured exchangeable sodium
# percentage (RMSLE, var esp).
# PG_MODELS (a comma-separated list) scores those models only and keeps the
# rows of the others in dev/output/m5r_chrono.rds: the fits made before the
# carbon and its mixing were one step (2026-12-21, design.md, section 4.4.1)
# must be refitted, not predicted with today's step.
# Writes dev/output/m5r_chrono.rds.
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
d <- readRDS("dev/output/m5r_data.rds")
sites <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
models <- c("physics", "linear", "network", "flat", "physics_known", "known", "network_known",
            "known_itot", "linear_itot", "known_lam", "known_chem", "linear_chem",
            "known_chemdep", "linear_chemdep", "known_chemfe", "linear_chemfe", "known_chemph", "linear_chemph", "known_cz", "linear_cz", "known_czs", "linear_czs", "known_full", "known_geo", "linear_geo", "known_cl", "linear_cl", "known_clf", "linear_clf", "known_cd", "linear_cd", "known_cd14", "linear_cd14", "known_cdz14", "linear_cdz14", "known_ci14", "linear_ci14", "known_ci14f", "linear_ci14f", "known_ci14d", "linear_ci14d", "known_cj14", "linear_cj14", "known_cm14", "linear_cm14", "known_cm14k", "linear_cm14k", "known_cm14x", "linear_cm14x", "linear_cm14h", "linear_cm14xh", "known_dated", "linear_dated", "known_chemgw", "linear_chemgw", "known_chemwt", "linear_chemwt", "known_chemna", "linear_chemna", "known_chemnal", "linear_chemnal", "known_chemcap", "linear_chemcap")
only <- Sys.getenv("PG_MODELS")
if (nzchar(only)) models <- strsplit(only, ",")[[1]]
elev <- terra::crop(terra::rast(file.path("dev/output/worldclim/climate/wc2.1_10m", "wc2.1_10m_elev.tif")),
                    terra::ext(-128, -112, 31, 50))
sea_km <- terra::distance(terra::ifel(is.na(elev), 1, NA)) / 1000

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
  # dithionite iron (mg g-1) to kg m-3 with the density and coarse
  # fragments of the clay conversion
  obs$iron <- hz$fe_dith * ch$obs$clay / (10 * hz$clay_pct)
  iron0 <- vapply(seq_along(ch$ages), function(j) {
    x <- obs[obs$profile == j & !is.na(obs$iron), ]
    if (nrow(x)) x$iron[which.max(x$top)] else NA_real_
  }, numeric(1))
  iron0[is.na(iron0)] <- stats::median(iron0, na.rm = TRUE)
  xy <- cbind(stats::median(ch$profiles$lon, na.rm = TRUE), stats::median(ch$profiles$lat, na.rm = TRUE))
  dp <- pg_deposition(ch$map, terra::extract(sea_km, xy)[, 1])
  bdep <- dp$bdep
  # exchangeable sodium percentage, for the sodium variant
  obs$esp <- 100 * hz$na_exch / hz$cec_sum
  obs$esp[!is.finite(obs$esp) | obs$esp <= 0 | obs$esp > 100] <- NA
  add <- function(model, fold, pred) {
    rows[[length(rows) + 1]] <<- data.frame(site = s, model = model, fold = fold,
                                            var = c("soc", "clay"),
                                            rbind(log_metrics(pred$soc, pred$pred_soc),
                                                  log_metrics(pred$clay, pred$pred_clay)))
    if (!is.null(pred$pred_iron)) {
      rows[[length(rows) + 1]] <<- data.frame(site = s, model = model, fold = fold, var = "iron",
                                              as.list(log_metrics(pred$iron, pred$pred_iron)))
    }
    if (!is.null(pred$pred_esp)) {
      rows[[length(rows) + 1]] <<- data.frame(site = s, model = model, fold = fold, var = "esp",
                                              as.list(log_metrics(pred$esp, pred$pred_esp)))
    }
    if (!is.null(pred$pred_bs)) for (v in c("bs", "ph")) {
      e <- pred[[paste0("pred_", v)]] - pred[[v]]
      e <- e[is.finite(e)]
      rows[[length(rows) + 1]] <<- data.frame(site = s, model = model, fold = fold, var = v,
                                              rmsle = NA, bias = NA, n = length(e),
                                              rmse = sqrt(mean(e^2)), abs_bias = mean(e))
    }
  }
  # the chronosequences have no well data here: drainage-class water table and
# the regional medians of the groundwater salts (variants _chemgw, _chemwt)
gw_fixed <- function(m) {
  if (!grepl("_chem(gw|wt)$", m)) return(NULL)
  g <- readRDS("dev/output/m5r_groundwater.rds")
  list(c_gw = stats::median(g$c_gw, na.rm = TRUE), f_gw = stats::median(g$f_gw, na.rm = TRUE))
}
for (m in models) for (k in 1:5) {
    f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
    if (!file.exists(f)) next
    fit <- readRDS(f)$fit
    na <- grepl("_chem(na|nal|cap|gw|wt)$", m)
    cap <- grepl("_chem(cap|gw|wt)$", m)
    vars <- c("soc", "clay", if (grepl("_chem", m)) c("bs", "ph"), if (grepl("_chemfe$", m)) "iron",
              if (na) "esp")
    # the sodium variant simulates calcite, which needs the precipitation
    fo <- if (na) pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), prec = p$map / 1000,
                             B = nrow(p), wt = if (cap) pg_drainage_water_table(p$drainage_class)) else forcing_of(p)
    fx <- if (na) c(list(bdep = bdep, ndep = dp$ndep), gw_fixed(m))  else if (grepl("_chem(dep|fe|ph)$", m)) list(bdep = bdep)
    add(m, k, pg_predict_dpl(fit, obs, GRID, age = ch$ages, covariates = if (grepl("_clf$", m)) cbind(factors(p), log_clay0 = log(p$clay0)) else factors(p),
                             initial_clay = p$clay0, forcing = fo, vars = vars, fixed = fx,
                             initial_iron = if (grepl("_chemfe$", m)) iron0))
  }
  # M5: the chronosequence dPL (weight prior sd 0.25) with this site left out
  m5 <- readRDS(file.path("dev/output", sprintf("m5_%s_w0.25.rds", gsub("[^A-Za-z]", "_", s))))
  pr5 <- m5$pred_dpl[m5$pred_dpl$top < 200, ]
  add("m5_chrono_dpl", NA, pr5)
  message(s, " done")
}
out <- do.call(rbind, lapply(rows, function(r) {
  for (v in c("rmse", "abs_bias")) if (is.null(r[[v]])) r[[v]] <- NA
  r
}))
path <- "dev/output/m5r_chrono.rds"
if (nzchar(only) && file.exists(path)) {
  before <- readRDS(path)
  out <- rbind(before[!before$model %in% out$model, ], out)
}
saveRDS(out, path)
