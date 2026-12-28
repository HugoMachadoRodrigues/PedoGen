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

# Row of the KSSL snapshot `h` (horizons with clay) of each horizon of `o`
# (`pedon_key`, `top`, `bottom`, `clay_total`). The depths of m5r_data.rds
# start at the mineral soil (the litter above is taken off) and stop at 200
# cm: the offset of a pedon is the one shift that puts all its horizons on
# those of the snapshot.
snapshot_rows <- function(o, h) {
  own <- split(seq_len(nrow(h)), h$pedon_key)
  out <- rep(NA_integer_, nrow(o))
  for (w in split(seq_len(nrow(o)), o$pedon_key)) {
    x <- o[w, ]
    r <- own[[as.character(x$pedon_key[1])]]
    z <- h[r, c("hzn_top", "hzn_bot", "clay_total")]
    at <- function(off) {
      vapply(seq_len(nrow(x)), function(i) {
        j <- which(z$hzn_top == x$top[i] + off & pmin(z$hzn_bot - off, 200) == x$bottom[i] & z$clay_total == x$clay_total[i])
        if (length(j)) j[1] else NA_integer_
      }, 1L)
    }
    for (off in unique(z$hzn_top[z$clay_total == x$clay_total[1]] - x$top[1])) {
      j <- at(off)
      if (!anyNA(j)) break
    }
    out[w] <- r[j]
  }
  out
}

# Log silt-to-sand ratio (% of the fine earth), and the landforms whose soils
# have gained little clay.
log_silt_sand <- function(silt, sand) log(pmax(silt, 0.5) / pmax(sand, 0.5))
YOUNG_LANDFORMS <- c("flood plain", "alluvial fan", "dune")

# Slope of the log clay on the log ratio (`ratio`) within the profiles of `o`,
# at equal depth
within_slope <- function(o) {
  o <- o[is.finite(o$ratio) & is.finite(log(o$clay)), ]
  o$mid <- (o$top + o$bottom) / 200
  o$mid2 <- o$mid^2
  z <- data.frame(y = log(o$clay), o[, c("ratio", "mid", "mid2")])
  z <- as.data.frame(lapply(z, function(v) v - stats::ave(v, o$profile)))
  list(b = stats::coef(stats::lm(y ~ ratio + mid + mid2 - 1, z))[["ratio"]], r = stats::cor(z$y, z$ratio), z = z, profile = o$profile)
}

# The clay each profile starts from, by layer of the grid (profiles x layers):
# `clay0`, that of the deepest horizon, times exp(b (r - r_deep)), with r the
# log silt-to-sand ratio of the horizon at the depth of the layer (`ratio`,
# one value per row of `obs`; the nearest horizon above or below where there
# is none). Without a ratio, or with b = 0, one value for the whole column.
start_by_layer <- function(clay0, obs, ratio, b, grid = GRID, most = 1000) {
  mid <- 100 * grid$mid
  shift <- vapply(split(seq_along(ratio), factor(obs$profile, seq_along(clay0))), function(j) {
    j <- j[is.finite(ratio[j])]
    if (!length(j)) return(numeric(length(mid)))
    j <- j[order(obs$top[j])]
    away <- function(z) pmax(obs$top[j] - z, z - obs$bottom[j], 0)
    ratio[j[vapply(mid, function(z) which.min(away(z)), 1L)]] - ratio[j[length(j)]]
  }, numeric(length(mid)))
  pmin(clay0 * exp(b * t(shift)), pmax(most, clay0))
}

# Fine to total clay (%) of the horizons `x` (dev/sci_fine_clay.R data), where
# it can be compared: below 5 % of clay it is mostly rounding, and at 0 or
# 100 % it has no log odds.
fine_ratio <- function(x) {
  ifelse(x$clay_total >= 5 & x$fine > 0 & x$fine < x$clay_total, 100 * x$fine / x$clay_total, NA)
}

# The share of fine clay of the deepest horizon that has one, for each pedon
# of the prepared data with `fine_clay_pct` (NA without).
deepest_ratio <- function(d) {
  o <- d$obs[!is.na(d$obs$fine_clay_pct), ]
  o <- o[order(o$profile, -o$top), ]
  o <- o[!duplicated(o$profile), ]
  o$fine_clay_pct[match(seq_len(nrow(d$pedons)), o$profile)] / 100
}

# The chronosequences that test the time, and the spatial fold of the KSSL
# pedons around each: the fits of that fold leave it out when the
# chronosequences are in the training set (`_cm14xs`, `_cm14xt`).
CHRONO_FOLD <- c("Cowlitz River" = 1, "Honcut" = 1, "Merced" = 3, "Ventura" = 4)

# The dated marine terraces among the radiocarbon profiles (ISRaD), which the
# fits `_cm14xtgm` and `_cm14xtgs` leave out in the fold of the KSSL pedons
# around them, to test the clay in time on soils no choice was made from.
MARINE_FOLD <- c("Santa Cruz" = 3, "Mattole" = 4)
marine_site <- function(lat, lon) {
  at <- list("Santa Cruz" = c(36.973, -122.085), "Mattole" = c(40.29, -124.35))
  out <- rep(NA_character_, length(lat))
  for (s in names(at)) {
    km <- 111.2 * sqrt((lat - at[[s]][1])^2 + ((lon - at[[s]][2]) * cos(at[[s]][1] * pi / 180))^2)
    out[km < 10] <- s
  }
  out
}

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
