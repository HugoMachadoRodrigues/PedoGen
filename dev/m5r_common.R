# M5 regional: settings and helpers shared by the dev/m5r_*.R scripts.
# PG_ITER (environment) overrides the number of iterations, for a quick try.
GRID <- pg_grid(2, 0.05)
SETTINGS <- list(learn = c("ks", "kw", "kd", "D0"), shared = c("lambda", "zb", "phi"),
                 hidden = 8L, steps = 40, sigma = 0.15, weight_sd = 0.25,
                 iter = as.integer(Sys.getenv("PG_ITER", "300")), lr = 0.05)
# training pedons per fit: a random sample of the training folds (the
# held-out fold is predicted whole); a fit simulates all of them every
# iteration
N_TRAIN <- 600
# uninformative age prior ("flat" model): one median and a wide spread
FLAT_AGE <- 2e4
FLAT_SD <- 3
FACTORS <- c("mat", "log_map", "prec_seasonality", "elevation_km", "log_slope", "drainage_class",
             "pm_alluvial", "pm_residual", "pm_eolian", "pm_glacial", "pm_volcanic")

# Soil-forming factors of each pedon: climate (mean annual temperature,
# log precipitation, precipitation seasonality), relief (elevation, slope,
# drainage class) and parent material (group indicators; "unknown" is the
# reference). Vegetation is recorded for too few pedons to enter.
factors <- function(p) {
  data.frame(mat = p$mat, log_map = log(p$map), prec_seasonality = p$prec_seasonality,
             elevation_km = p$elevation / 1000, log_slope = log1p(p$slope),
             drainage_class = p$drainage_class,
             pm_alluvial = as.numeric(p$pm_group == "alluvial"), pm_residual = as.numeric(p$pm_group == "residual"),
             pm_eolian = as.numeric(p$pm_group == "eolian"), pm_glacial = as.numeric(p$pm_group == "glacial"),
             pm_volcanic = as.numeric(p$pm_group == "volcanic"))
}

# Climate enters the physics too: temperature in the Arrhenius factor,
# Turc percolation in illuviation (as in M5).
forcing_of <- function(p) {
  pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), B = nrow(p))
}

# Pedons `i` of the prepared data, with their horizons renumbered 1..length(i).
subset_pedons <- function(d, i) {
  obs <- d$obs[d$obs$profile %in% i, ]
  obs$profile <- match(obs$profile, i)
  list(pedons = d$pedons[i, ], obs = obs[order(obs$profile, obs$top), ])
}

# The deepest horizon with clay of each profile: what informs the clay of its
# parent material (pg_parent_clay()).
deepest_clay <- function(obs) {
  o <- obs[!is.na(obs$clay) & obs$clay > 0, c("profile", "top", "bottom", "clay")]
  o <- o[order(o$profile, -o$top), ]
  o[!duplicated(o$profile), ]
}

# How layered the sediment of each pedon of the prepared data is: the absolute
# difference of the log silt-to-sand ratio (`tex`, dev/sci_parent_texture.R
# data) between the deepest horizon and the mean of 0-100 cm.
texture_change <- function(d, tex = readRDS("dev/output/m5r_texture.rds")) {
  stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
  tex$ratio <- log(pmax(tex$silt, 0.5) / pmax(tex$sand, 0.5))
  vapply(split(tex, factor(tex$profile, seq_len(nrow(d$pedons)))), function(x) {
    up <- x[x$top < 100, ]
    abs(stats::weighted.mean(up$ratio, pmin(up$bottom, 100) - up$top) - x$ratio[which.max(x$top)])
  }, 0)
}

# The chronosequences that test the time, and the spatial fold of the KSSL
# pedons around each: the fits of that fold leave it out when the
# chronosequences are in the training set (`_cm14xs`, `_cm14xt`).
CHRONO_FOLD <- c("Cowlitz River" = 1, "Honcut" = 1, "Merced" = 3, "Ventura" = 4)

# Soil-forming factors of a chronosequence (prepare_chrono()), as for the KSSL
# pedons `d`: climate from the USGS profiles (MAT, MAP), precipitation
# seasonality from WorldClim at their median position, their recorded
# elevation (else WorldClim's, as for the KSSL pedons); all four are alluvial
# terraces, well drained, with the median slope of the KSSL terraces.
chrono_pedons <- function(ch, d) {
  wc <- function(v, xy) {
    terra::extract(terra::rast(file.path("dev/output/worldclim/climate/wc2.1_10m", sprintf("wc2.1_10m_%s.tif", v))), xy)[, 1]
  }
  pr <- ch$profiles
  xy <- matrix(c(stats::median(pr$lon, na.rm = TRUE), stats::median(pr$lat, na.rm = TRUE)), 1)
  elev <- stats::median(pr$elevation, na.rm = TRUE)
  if (!is.finite(elev)) elev <- wc("elev", xy)
  data.frame(mat = ch$mat, map = ch$map, prec_seasonality = wc("bio_15", xy), elevation = elev,
             slope = stats::median(d$pedons$slope[d$pedons$age_group == "terrace"]),
             drainage_class = 3, pm_group = "alluvial",
             clay0 = ch$clay0)[rep(1, length(ch$ages)), ]
}

# Log-scale error of predictions (as in M5): RMSLE and mean log bias.
log_metrics <- function(obs, pred) {
  ok <- !is.na(obs) & !is.na(pred) & obs > 0 & pred > 0
  r <- log(pred[ok]) - log(obs[ok])
  c(n = sum(ok), rmsle = sqrt(mean(r^2)), bias = mean(r))
}
