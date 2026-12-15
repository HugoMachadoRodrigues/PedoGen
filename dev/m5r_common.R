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

# Log-scale error of predictions (as in M5): RMSLE and mean log bias.
log_metrics <- function(obs, pred) {
  ok <- !is.na(obs) & !is.na(pred) & obs > 0 & pred > 0
  r <- log(pred[ok]) - log(obs[ok])
  c(n = sum(ok), rmsle = sqrt(mean(r^2)), bias = mean(r))
}
