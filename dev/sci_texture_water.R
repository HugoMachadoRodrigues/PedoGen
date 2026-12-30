# Does water that depends on the texture tell the sodic soils from their
# neighbours? (design.md, section 6.3 item 45). The texture of the subsoil is
# what tells them apart (section 47 of m5-regional-results.md), and in the
# model neither the percolation (Turc, from the rain and the temperature) nor
# the capillary rise depends on it. No fit is made: the rates are those of
# linear_chemgw and linear_chemwt.
#
# Written on 2026-12-30 before any of the results was seen.
# The percolation is that of a bucket filled by daily storms and emptied by
# evapotranspiration, 60 years, with the available water of the first metre as
# its size: a coarse soil holds less of the winter rain and lets more through.
# The seasons come from WorldClim (annual means, seasonality, the temperature
# of the wettest quarter), the potential evapotranspiration from Hargreaves,
# the available water from the texture and the carbon (Saxton and Rawls 2006).
# The height of the capillary rise is that of the fit times the ratio of 1 /
# alpha of the soil (van Genuchten, classes of Carsel and Parrish 1988) to the
# median soil. Held-out pedons, single values of the inputs:
#   turc     as fitted
#   same     the bucket, one size (the median) for all: the control, a new
#            climate and no texture
#   own      the bucket of each soil
#   rise     own, with the capillary rise of its texture
# 1. In the pairs of a sodic and another soil (dev/sci_sodic_pairs.R) `own` or
#    `rise` gives the sodic one the larger ESP with a chance of 0.6 or more,
#    its 95 % interval above 0.5, and above `same`.
# 2. On the held-out horizons a curve on the rain with the ESP simulated beside
#    it has a lower RMSLE than the rain alone, by more than 1 % with its 95 %
#    interval below zero.
# If both hold, a texture in the water is worth a place in the package and new
# fits; if one or none, not.
# Usage (from the package root, after dev/sci_esp_uncertainty.R):
#   Rscript dev/sci_texture_water.R water; run <fold> <model> in parallel, for
#   both models; table; why
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
options(width = 150)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
p <- d$pedons
n <- nrow(p)
WATER <- "dev/output/m5r_texture_water.rds"
MODELS <- c("linear_chemgw", "linear_chemwt")
KINDS <- c("turc", "same", "own", "rise")
# After the results of `table` and `why` (the share of sodium released, f_na,
# that the factors give scrambles the pairs): the same waters with one f_na for
# all the pedons of a fold, that of the mean factors. By the same two rules.
EVEN <- c(same_even = "same", own_even = "own", rise_even = "rise")

# mean percolation (m yr-1) of buckets of `size` mm: `rain` and `pet` are
# months x soils (mm), storms are Poisson with exponential depths of mean
# `storm` mm, the rain of a year varies with `cv`
bucket <- function(rain, pet, size, storm = 8, cv = 0.25, years = 60, seed = 1) {
  set.seed(seed)
  days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  s <- size / 2
  out <- numeric(length(size))
  for (y in seq_len(years + 3)) {
    wet <- stats::rgamma(1, 1 / cv^2, 1 / cv^2)
    for (m in 1:12) {
      daily <- rain[m, ] * wet / days[m]
      depth <- pmax(storm, daily)
      for (k in seq_len(days[m])) {
        s <- s + (stats::runif(1) < daily / depth) * depth * stats::rexp(1)
        over <- pmax(s - size, 0)
        s <- s - over
        s <- pmax(s - pet[m, ] / days[m] * pmin(1, s / (0.5 * size)), 0)
        if (y > 3) out <- out + over
      }
    }
  }
  out / years / 1000
}

if (part == "water") {
  bio <- function(k) {
    r <- terra::rast(sprintf("dev/output/worldclim/climate/wc2.1_10m/wc2.1_10m_bio_%d.tif", k))
    v <- terra::extract(r, p[, c("lon", "lat")])[, 2]
    ifelse(is.finite(v), v, stats::median(v, na.rm = TRUE))
  }
  # the year of each place as cosines: the temperature from its mean and its
  # sd between months, the rain from its seasonality and the temperature of
  # its wettest quarter
  amp <- sqrt(2) * bio(4) / 100
  at <- outer((1:12 - 7) * 2 * pi / 12, rep(1, n))
  temp <- rep(p$mat, each = 12) + rep(amp, each = 12) * cos(at)
  shift <- acos(pmin(pmax((bio(8) - bio(1)) / amp, -1), 1))
  rain <- pmax(1 + rep(sqrt(2) * bio(15) / 100, each = 12) * cos(at - rep(shift, each = 12)), 0)
  rain <- rain / rep(colSums(rain), each = 12) * rep(p$map, each = 12)
  # Hargreaves, with the radiation at the top of the atmosphere (mm day-1)
  J <- c(15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349)
  phi <- p$lat * pi / 180
  Ra <- vapply(phi, function(f) {
    dec <- 0.409 * sin(2 * pi * J / 365 - 1.39)
    w <- acos(pmin(pmax(-tan(f) * tan(dec), -1), 1))
    24 * 60 / pi * 0.082 * (1 + 0.033 * cos(2 * pi * J / 365)) * (w * sin(f) * sin(dec) + cos(f) * cos(dec) * sin(w)) * 0.408
  }, numeric(12))
  pet <- pmax(0.0023 * Ra * (temp + 17.8) * sqrt(rep(pmax(bio(2), 1), each = 12)), 0) * 30.4
  # texture of the first metre, by the thickness of the horizons
  h <- aqp::horizons(labtaxa::load_labtaxa())
  h <- h[h$pedon_key %in% p$pedon_key & h$hzn_top < 100 & is.finite(h$sand_total) & is.finite(h$clay_total), ]
  S <- h$sand_total / 100
  C <- h$clay_total / 100
  oc <- d$obs$oc[match(paste(match(h$pedon_key, p$pedon_key), h$hzn_top), paste(d$obs$profile, d$obs$top))]
  OM <- pmin(ifelse(is.finite(oc), oc, 0.5) * 1.72, 8)
  w15 <- -0.024 * S + 0.487 * C + 0.006 * OM + 0.005 * S * OM - 0.013 * C * OM + 0.068 * S * C + 0.031
  w15 <- w15 + 0.14 * w15 - 0.02
  w3 <- -0.251 * S + 0.195 * C + 0.011 * OM + 0.006 * S * OM - 0.027 * C * OM + 0.452 * S * C + 0.299
  w3 <- w3 + 1.283 * w3^2 - 0.374 * w3 - 0.015
  awc <- pmax(w3 - w15, 0.02)
  # height of the rise (cm), 1 / alpha of the twelve classes
  class <- data.frame(sand = c(92, 82, 65, 42, 20, 7, 60, 33, 10, 52, 7, 22), clay = c(3, 6, 10, 18, 15, 5, 28, 34, 34, 42, 47, 58),
                      alpha = c(0.145, 0.124, 0.075, 0.036, 0.02, 0.016, 0.059, 0.019, 0.01, 0.027, 0.005, 0.008))
  line <- stats::lm(log(1 / alpha) ~ sand + clay, class)
  up <- stats::predict(line, data.frame(sand = 100 * S, clay = 100 * C))
  w <- pmin(h$hzn_bot, 100) - h$hzn_top
  i <- factor(match(h$pedon_key, p$pedon_key), seq_len(n))
  mean_of <- function(v) as.numeric(tapply(v * w, i, sum) / tapply(w, i, sum))
  size <- 1000 * mean_of(awc)
  height <- mean_of(up)
  known <- is.finite(size)
  size[!known] <- stats::median(size, na.rm = TRUE)
  height[!known] <- stats::median(height, na.rm = TRUE)
  k <- rep(seq_len(n), 2)
  q <- bucket(rain[, k], pet[, k], c(rep(stats::median(size), n), size))
  out <- data.frame(known, size, sand = 100 * mean_of(S), clay = 100 * mean_of(C), height = exp(height), pet = colSums(pet), turc = pg_percolation(p$map, p$mat),
                    same = q[seq_len(n)], own = q[n + seq_len(n)])
  saveRDS(out, WATER)
  cat("Texture known for", sum(known), "of", n, "pedons\n")
  m <- suppressWarnings(as.numeric(h$water_retention_difference_ws))
  j <- is.finite(m)
  cat("Available water of", sum(j), "horizons, estimated and measured: r", format(stats::cor(awc[j], m[j]), digits = 2), "; medians", round(stats::median(awc[j]), 3), round(stats::median(m[j]), 3), "\n")
  cat("Size of the bucket (mm), 5, 50, 95 %:", round(stats::quantile(size, c(0.05, 0.5, 0.95))), "\n")
  g <- cut(p$map, c(0, 150, 250, 400, 600, 1000, 5000), dig.lab = 4)
  t3 <- cut(size, stats::quantile(size, 0:3 / 3), include.lowest = TRUE, labels = c("small", "middle", "large"))
  cat("Percolation (mm yr-1), medians by rain; the last three by the size of the bucket\n")
  show(data.frame(rain = levels(g), n = as.vector(table(g)), pet = as.vector(tapply(out$pet, g, stats::median)), turc = 1000 * as.vector(tapply(out$turc, g, stats::median)),
                  same = 1000 * as.vector(tapply(out$same, g, stats::median)), round(1000 * tapply(out$own, list(g, t3), stats::median), 1)))
}

if (part == "run") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  fit <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", fold, model))$fit
  W <- readRDS(WATER)
  o <- d$obs[d$obs$profile %in% which(p$fold == fold) & is.finite(d$obs$esp) & d$obs$esp > 0, ]
  i <- sort(unique(o$profile))
  obs <- data.frame(profile = match(o$profile, i), o[, c("top", "bottom", "esp")])
  obs <- obs[order(obs$profile, obs$top), ]
  q <- p[i, ]
  GW <- readRDS("dev/output/m5r_groundwater.rds")
  g <- GW[match(q$pedon_key, GW$pedon_key), ]
  none <- function(v, all) ifelse(is.na(v), stats::median(all, na.rm = TRUE), v)
  months <- if (grepl("_chemwt$", model)) {
    SW <- readRDS("dev/output/m5r_seasonal_wt.rds")
    SW$wt_months[match(q$pedon_key, SW$pedon_key), ]
  }
  dp <- pg_deposition(q$map, q$coast_km)
  z_cap <- fit$net$shared[match("z_cap", fit$shared)]
  stopifnot(is.finite(z_cap))
  # `even`: the rise of the fit for all, which has to give `own` again
  run <- function(kind, even = FALSE, share = TRUE) {
    f <- fit
    if (!share) f$net$W[, f$learn == "f_na"] <- 0
    fixed <- list(bdep = dp$bdep, ndep = dp$ndep, c_gw = none(g$c_gw, GW$c_gw), f_gw = none(g$f_gw, GW$f_gw))
    if (kind == "rise") {
      # the value of the fit for all the pedons, times the ratio of heights
      f$net$intercept <- c(f$net$intercept, z_cap)
      f$net$W <- cbind(f$net$W, 0)
      f$learn <- c(f$learn, "z_cap")
      keep <- f$shared != "z_cap"
      f$net$shared <- f$net$shared[keep]
      f$shared <- f$shared[keep]
      f$net$W <- rbind(f$net$W, as.numeric(f$learn == "z_cap"))
      f$centre <- c(f$centre, 0)
      f$scale <- c(f$scale, 1)
    }
    X <- factors(q)
    if (kind == "rise") X$rise <- if (even) 0 else log(W$height[i] / stats::median(W$height))
    perc <- pmin(W[[if (kind == "rise") "own" else kind]][i], q$map / 1000)
    r <- pg_predict_dpl(f, obs, GRID, age = q$age_prior, covariates = X, initial_clay = q$clay0,
                        forcing = pg_forcing(temp = q$mat, perc = perc, prec = q$map / 1000, B = nrow(q), wt = if (is.null(months)) g$wt, wt_months = months),
                        vars = "esp", fixed = fixed)
    pmax(log(r$pred_esp), log(0.1))
  }
  out <- data.frame(fold = fold, i = i[obs$profile], top = obs$top, bottom = obs$bottom, esp = obs$esp, vapply(KINDS, run, numeric(nrow(obs))),
                    vapply(EVEN, run, numeric(nrow(obs)), share = FALSE))
  if (fold == 3) cat("the rise as a value of each pedon, even: largest difference from `own`", format(max(abs(run("rise", TRUE) - out$own)), digits = 2), "\n")
  was <- readRDS(sprintf("dev/output/m5r_espunc_%d_%s.rds", fold, model))
  cat(fold, model, ": largest difference of `turc` from the single values of dev/sci_esp_uncertainty.R:", format(max(abs(out$turc - pmax(was$draws$single[, 1], log(0.1)))), digits = 2), "\n")
  saveRDS(out, sprintf("dev/output/m5r_texturewater_%d_%s.rds", fold, model))
}

if (part == "table") {
  KINDS <- c(KINDS, names(EVEN))
  esp <- as.numeric(tapply(d$obs$esp, factor(d$obs$profile, seq_len(n)), function(z) if (any(is.finite(z))) max(z, na.rm = TRUE) else NA))
  sodic <- esp >= 15
  rad <- pi / 180
  km <- 2 * 6371 * asin(sqrt(pmin(sin(outer(p$lat, p$lat, "-") * rad / 2)^2 + outer(cos(p$lat * rad), cos(p$lat * rad)) * sin(outer(p$lon, p$lon, "-") * rad / 2)^2, 1)))
  i <- which(outer(sodic %in% TRUE, sodic %in% FALSE) & km <= 25 & abs(outer(log(p$map), log(p$map), "-")) < log(1.25), arr.ind = TRUE)
  W <- readRDS(WATER)
  # a share for each sodic pedon, and its mean over the pairs
  wins <- function(v) {
    j <- is.finite(v[i[, 1]]) & is.finite(v[i[, 2]])
    a <- v[i[j, 1]]
    b <- v[i[j, 2]]
    tapply(ifelse(a > b, 1, ifelse(a == b, 0.5, 0)), i[j, 1], mean)
  }
  resample <- function(id, B = 500) {
    k <- split(seq_along(id), id)
    set.seed(1)
    replicate(B, unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE), simplify = FALSE)
  }
  band <- function(v) stats::quantile(v, c(0.025, 0.975), names = FALSE)
  cat("What the water itself tells in the pairs: chance that the sodic pedon has the larger value\n")
  show(do.call(rbind, lapply(c("size", "same", "own", "height"), function(k) {
    w <- wins(W[[k]])
    ci <- band(vapply(resample(p$block[as.integer(names(w))]), function(j) mean(w[j]), 0))
    data.frame(what = k, chance = mean(w), low = ci[1], high = ci[2])
  })))
  for (a in MODELS) {
    z <- do.call(rbind, lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_texturewater_%d_%s.rds", f, a))))
    z$y <- log(z$esp)
    z$r <- log(p$map[z$i])
    w <- lapply(stats::setNames(KINDS, KINDS), function(k) wins(as.numeric(tapply(z[[k]], factor(z$i, seq_len(n)), max))))
    bt <- resample(p$block[as.integer(names(w$same))])
    cat("\n", a, "\nThe pairs: chance that the sodic pedon is given the larger ESP, and against `same`\n")
    show(do.call(rbind, lapply(KINDS, function(k) {
      ci <- band(vapply(bt, function(j) mean(w[[k]][j]), 0))
      di <- band(vapply(bt, function(j) mean(w[[k]][j]) - mean(w$same[j]), 0))
      data.frame(water = k, sodic = length(w[[k]]), chance = mean(w[[k]]), low = ci[1], high = ci[2], against_same = mean(w[[k]]) - mean(w$same), low2 = di[1], high2 = di[2])
    })))
    out_of <- function(formula) {
      out <- numeric(nrow(z))
      for (f in 1:5) out[z$fold == f] <- z$y[z$fold == f] - stats::predict(stats::lm(formula, z[z$fold != f, ]), z[z$fold == f, ])
      out
    }
    alone <- out_of(y ~ stats::poly(r, 2))
    bt <- resample(p$block[z$i])
    cat("The held-out horizons: RMSLE as simulated, on a line, and beside the rain; the last against the rain alone (", format(rms(alone), digits = 4), ")\n")
    show(do.call(rbind, lapply(KINDS, function(k) {
      z$x <<- z[[k]]
      e <- out_of(y ~ stats::poly(r, 2) + x)
      ci <- band(vapply(bt, function(j) rms(e[j]) - rms(alone[j]), 0))
      data.frame(water = k, rmsle = rms(z$x - z$y), r = stats::cor(z$x, z$y), line = rms(out_of(y ~ x)), with_rain = rms(e), difference = rms(e) - rms(alone), low = ci[1], high = ci[2])
    })))
  }
}

# After the results of `table`: the percolation of the bucket is smaller in the
# sodic soil of the pairs, and the ESP simulated with it hardly larger. What
# moves the simulated ESP within the pairs: a regression of its difference on
# those of the percolation, the clay the soil starts from (its exchange
# capacity: more clay, the same sodium, a lower ESP), the salts brought up and
# the factors that set the share of sodium released.
if (part == "why") {
  W <- readRDS(WATER)
  esp <- as.numeric(tapply(d$obs$esp, factor(d$obs$profile, seq_len(n)), function(z) if (any(is.finite(z))) max(z, na.rm = TRUE) else NA))
  rad <- pi / 180
  km <- 2 * 6371 * asin(sqrt(pmin(sin(outer(p$lat, p$lat, "-") * rad / 2)^2 + outer(cos(p$lat * rad), cos(p$lat * rad)) * sin(outer(p$lon, p$lon, "-") * rad / 2)^2, 1)))
  i <- which(outer((esp >= 15) %in% TRUE, (esp < 15) %in% TRUE) & km <= 25 & abs(outer(log(p$map), log(p$map), "-")) < log(1.25), arr.ind = TRUE)
  SW <- readRDS("dev/output/m5r_seasonal_wt.rds")
  wet <- SW$wet_months[match(p$pedon_key, SW$pedon_key)]
  for (a in MODELS) {
    z <- do.call(rbind, lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_texturewater_%d_%s.rds", f, a))))
    top <- as.numeric(tapply(z$own, factor(z$i, seq_len(n)), max))
    share <- numeric(n)
    for (f in 1:5) {
      fit <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", f, a))$fit
      j <- which(p$fold == f)
      share[j] <- (scale(as.matrix(factors(p[j, ])), fit$centre, fit$scale) %*% fit$net$W)[, match("f_na", fit$learn)]
    }
    V <- data.frame(percolation = log(W$own + 0.001), clay = log(p$clay0), wet_months = wet, share = share)
    D <- as.data.frame(lapply(V, function(v) v[i[, 1]] - v[i[, 2]]))
    s <- vapply(D, stats::sd, 0)
    y <- top[i[, 1]] - top[i[, 2]]
    m <- summary(stats::lm(y ~ ., as.data.frame(scale(D, center = FALSE, scale = s))))
    cat("\n", a, ": difference of the simulated log ESP in", nrow(D), "pairs, for one sd of the difference of each (r2", format(m$r.squared, digits = 2), ")\n")
    show(data.frame(what = names(D), sd = s, slope = m$coefficients[-1, 1], measured = stats::coef(stats::lm(log(esp[i[, 1]]) - log(pmax(esp[i[, 2]], 0.1)) ~ ., as.data.frame(scale(D, center = FALSE, scale = s))))[-1]))
  }
}
