# What tells a sodic soil from its neighbour under the same rain?
# (design.md, section 6.3 item 44). The simulated ESP of the held-out pedons
# ranks them over the region and hardly within a class of rain (sections 27
# and 28 of m5-regional-results.md). Each sodic pedon (largest ESP 15 or more)
# is set beside the non-sodic ones closer than 25 km whose rain is within
# 25 % of its own. No fit is made.
#
# Written on 2026-12-30 before any of the results was seen, but for the number
# of pairs (414, of 132 sodic and 177 other pedons):
# 1. `pairs`: for each candidate, the chance that the sodic pedon of a pair has
#    the larger value (0.5: no information), each sodic pedon counting one.
#    The candidates are what could make a soil sodic: the relief (elevation
#    against the neighbour, slope, a landform of the bottoms, concave,
#    ponded or flooded), the water (drainage class, wet months, water table,
#    salts of the wells and their share of sodium), the texture (clay of the
#    parent material, clay and clay + silt at 50-100 cm), the climate left
#    within the pairs, the distance to the sea and the age. One tells them
#    apart if the chance is 0.6 or more, or 0.4 or less, with its 99 %
#    interval (bootstrap over the blocks; 17 candidates) on the same side of
#    0.5, and it points the same way in the pairs closer than 10 km.
#    Controls: the depth of the deepest ESP and the year of sampling, which
#    should tell nothing. What comes with the sodium (pH, salts of the paste,
#    carbonate, clay of the subsoil over that of the surface) is given for the
#    description and is no candidate.
# 2. `model`: the same chance for the ESP the model simulates, at single values
#    and averaged over the uncertainty of its inputs, and for a forest learned
#    on the other folds, with the factors the model has and with the
#    candidates added: what could be reached.
# 3. `correct`: the error of the ESP averaged, on the line learned on the other
#    folds, corrected by a regression on one candidate at a time. It goes to
#    the model if it lowers the RMSLE by more than 1 % with its 95 % interval
#    below zero, and is one that tells them apart in 1.
# 4. `scale`: how alike the largest ESP of two pedons is by the distance
#    between them, once the rain and the temperature are taken out. What
#    differs within a kilometre no climate, well or map unit of the inputs
#    can tell.
# Irrigation is not in the files used here.
# Usage (from the package root, after dev/sci_esp_uncertainty.R):
#   Rscript dev/sci_sodic_pairs.R <pairs|model|correct|scale> (in parallel,
#   under a minute each)
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
suppressMessages(library(aqp))
source("dev/m5r_common.R")
options(width = 150)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
p <- d$pedons
n <- nrow(p)
of <- function(v, f, by = d$obs$profile) {
  as.numeric(tapply(v, factor(by, seq_len(n)), function(z) if (any(is.finite(z))) f(z[is.finite(z)]) else NA))
}
esp <- of(d$obs$esp, max)
sodic <- esp >= 15
sw <- readRDS("dev/output/m5r_seasonal_wt.rds")
gw <- readRDS("dev/output/m5r_groundwater.rds")
sw <- sw[match(p$pedon_key, sw$pedon_key), ]
gw <- gw[match(p$pedon_key, gw$pedon_key), ]
lab <- labtaxa::load_labtaxa()
h <- aqp::horizons(lab)
h <- h[h$pedon_key %in% p$pedon_key & h$hzn_top < 200, ]
hi <- match(h$pedon_key, p$pedon_key)
m <- aqp::site(labtaxa::load_labmorph())
m <- m[match(p$peiid, m$peiid), ]
taken <- aqp::site(lab)
taken <- as.numeric(substr(taken$site_obsdate[match(p$pedon_key, taken$pedon_key)], 1, 4))
said <- function(v, none) ifelse(is.na(v) | v == "", NA, as.numeric(!tolower(as.character(v)) %in% none))
mid <- (h$hzn_top + h$hzn_bot) / 2
sub <- ifelse(mid >= 50 & mid <= 100, 1, NA)
top <- ifelse(mid <= 25, 1, NA)
BOTTOM <- "flood plain|basin|playa|alluvial flat|barrier flat|depression|marsh|lake plain|slough|swale|channel"
CAND <- data.frame(
  elevation = p$elevation, slope = p$slope, bottoms = ifelse(is.na(p$landform), NA, as.numeric(grepl(BOTTOM, p$landform))),
  concave = ifelse(is.na(m$shapeacross) & is.na(m$shapedown), NA, as.numeric(grepl("concave", tolower(paste(m$shapeacross, m$shapedown))))),
  wetted = pmax(said(m$flodfreqcl, "none"), said(m$pondfreqcl, "none"), na.rm = TRUE),
  drainage = p$drainage_class, wet_months = sw$wet_months, water_table = pmin(sw$wt_min, 10), salts = log(gw$c_gw), sodium_share = gw$f_gw,
  clay_parent = p$clay0, clay_50_100 = of(h$clay_total * sub, mean, hi), fine_50_100 = of((h$clay_total + h$silt_total) * sub, mean, hi),
  rain = p$map, temperature = p$mat, coast = p$coast_km, age = p$age_prior)
# after the first run: the shape of the ground was recorded for none of the pedons
CAND <- CAND[colSums(!is.na(CAND)) > 0]
CONTROL <- data.frame(deepest_esp = of(ifelse(is.finite(d$obs$esp), d$obs$bottom, NA), max), year = taken)
WITH <- data.frame(ph = of(d$obs$ph_all, max), paste_ec = of(h$electrical_conductivity_satx, max, hi), carbonate = of(h$caco3_lt_2_mm, max, hi),
                   clay_contrast = CAND$clay_50_100 / pmax(of(h$clay_total * top, mean, hi), 1))

rad <- pi / 180
km <- 2 * 6371 * asin(sqrt(pmin(sin(outer(p$lat, p$lat, "-") * rad / 2)^2 + outer(cos(p$lat * rad), cos(p$lat * rad)) * sin(outer(p$lon, p$lon, "-") * rad / 2)^2, 1)))
near <- function(k) {
  i <- which(outer(sodic %in% TRUE, sodic %in% FALSE) & km <= k & abs(outer(log(p$map), log(p$map), "-")) < log(1.25), arr.ind = TRUE)
  data.frame(s = i[, 1], o = i[, 2])
}
# After the results of 1: the clay moves in the soil and a sodic one moves more
# of it, the sand and the silt do not. `silt_of_sand` (silt over silt and sand,
# 50-100 cm) is the texture the soil was given.
CAND$silt_of_sand <- of(h$silt_total / pmax(h$silt_total + h$sand_total, 1) * sub, mean, hi)
PAIRS <- list("25" = near(25), "10" = near(10))
# chance that the sodic pedon has the larger value, one weight per sodic pedon
chance <- function(v, q, level = 0.99, B = 1000) {
  q <- q[is.finite(v[q$s]) & is.finite(v[q$o]), ]
  if (nrow(q) < 5) return(data.frame(sodic = length(unique(q$s)), pairs = nrow(q), chance = NA, low = NA, high = NA))
  w <- tapply(ifelse(v[q$s] > v[q$o], 1, ifelse(v[q$s] == v[q$o], 0.5, 0)), q$s, mean)
  b <- split(seq_along(w), p$block[as.integer(names(w))])
  set.seed(1)
  bt <- replicate(B, mean(w[unlist(b[sample.int(length(b), replace = TRUE)])]))
  ci <- stats::quantile(bt, c((1 - level) / 2, (1 + level) / 2), names = FALSE)
  data.frame(sodic = length(w), pairs = nrow(q), chance = mean(w), low = ci[1], high = ci[2])
}

if (part == "pairs") {
  one <- function(X, q) do.call(rbind, lapply(names(X), function(a) data.frame(what = a, chance(X[[a]], q))))
  for (X in list(CAND, CONTROL, WITH)) {
    a <- one(X, PAIRS[["25"]])
    b <- one(X, PAIRS[["10"]])
    v <- vapply(names(X), function(k) {
      q <- PAIRS[["25"]]
      c(stats::median(X[[k]][unique(q$s)], na.rm = TRUE), stats::median(X[[k]][unique(q$o)], na.rm = TRUE))
    }, numeric(2))
    a$chance_10km <- b$chance
    a$pairs_10km <- b$pairs
    a$median_sodic <- v[1, ]
    a$median_other <- v[2, ]
    a$tells <- ifelse((a$chance >= 0.6 & a$low > 0.5 & b$chance > 0.5) | (a$chance <= 0.4 & a$high < 0.5 & b$chance < 0.5), "yes", "")
    show(a)
    cat("\n")
  }
}

# the held-out ESP averaged over the uncertainty of the inputs (log), as in
# dev/sci_esp_uncertainty.R
read <- function(model) {
  r <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_espunc_%d_%s.rds", f, model)))
  o <- do.call(rbind, lapply(r, `[[`, "obs"))
  k <- function(a) unlist(lapply(r, function(z) rowMeans(pmax(z$draws[[a]], log(0.1)))))
  data.frame(o, single = k("single"), averaged = k("all"))
}
MODELS <- c("linear_chemgw", "linear_chemwt")
HAS <- data.frame(factors(p), salts = CAND$salts, sodium_share = CAND$sodium_share, wet_months = CAND$wet_months, water_table = CAND$water_table,
                  clay_parent = log(p$clay0), age = log(p$age_prior))
# the medians where a value is missing, and a column that says so
filled <- function(X) {
  miss <- X[vapply(X, anyNA, NA)]
  names(miss) <- paste0(names(miss), "_missing")
  X[] <- lapply(X, function(v) ifelse(is.finite(v), v, stats::median(v, na.rm = TRUE)))
  cbind(X, lapply(miss, function(v) as.numeric(is.na(v))))
}

if (part == "model") {
  Y <- list()
  for (a in MODELS) {
    z <- read(a)
    Y[[paste(a, "single")]] <- of(z$single, max, z$i)
    Y[[paste(a, "averaged")]] <- of(z$averaged, max, z$i)
  }
  j <- which(!is.na(sodic))
  tree <- function(X) {
    X <- filled(X)
    out <- rep(NA_real_, n)
    for (f in 1:5) {
      tr <- j[p$fold[j] != f]
      te <- j[p$fold[j] == f]
      out[te] <- rowMeans(vapply(1:3, function(s) {
        g <- ranger::ranger(x = X[tr, ], y = log(pmax(esp[tr], 0.1)), num.trees = 500, min.node.size = 5, seed = s, num.threads = 1)
        stats::predict(g, X[te, ], num.threads = 1)$predictions
      }, numeric(length(te))))
    }
    out
  }
  extra <- CAND[setdiff(names(CAND), c(names(HAS), "elevation", "slope", "drainage", "rain", "temperature"))]
  Y[["forest, what the model has"]] <- tree(HAS)
  Y[["forest, and the other candidates"]] <- tree(cbind(HAS, extra))
  cat("Chance that the sodic pedon of a pair is given the larger ESP, and over all the pedons (all: any sodic against any other)\n")
  show(do.call(rbind, lapply(names(Y), function(a) {
    v <- Y[[a]]
    k <- which(is.finite(v) & !is.na(sodic))
    r <- rank(v[k])
    s <- sodic[k]
    data.frame(by = a, chance(v, PAIRS[["25"]], 0.95), chance_10km = chance(v, PAIRS[["10"]])$chance, all = (sum(r[s]) - sum(s) * (sum(s) + 1) / 2) / (sum(s) * sum(!s)),
               r_all = stats::cor(v[k], log(pmax(esp[k], 0.1))))
  })))
}

if (part == "correct") {
  for (a in MODELS) {
    z <- read(a)
    z$y <- log(z$esp)
    z$rain_of <- log(p$map[z$i])
    b <- p$block[z$i]
    X <- filled(CAND)
    X$rain <- log(X$rain)
    X$age <- log(X$age)
    X <- as.data.frame(lapply(X, function(v) (v - mean(v)) / stats::sd(v)))
    err <- function(use) {
      M <- data.frame(y = z$y, x = z$averaged, r = z$rain_of)
      for (u in use) {
        M[[u]] <- X[[u]][z$i]
        M[[paste0(u, "_by_rain")]] <- M[[u]] * (z$rain_of - mean(z$rain_of))
      }
      if (!length(use)) M$r <- NULL
      out <- numeric(nrow(z))
      for (f in 1:5) {
        tr <- z$fold != f
        out[!tr] <- z$y[!tr] - stats::predict(stats::lm(y ~ ., M[tr, ]), M[!tr, ])
      }
      out
    }
    line <- err(character(0))
    k <- split(seq_along(b), b)
    set.seed(1)
    bt <- replicate(500, unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE), simplify = FALSE)
    E <- c(lapply(stats::setNames(names(CAND), names(CAND)), function(u) err(grep(paste0("^", u, "(_missing)?$"), names(X), value = TRUE))), list(all = err(names(X))))
    # what the model adds to the rain alone (written after the rain was seen to
    # correct the line)
    fit_of <- function(formula) {
      M <- data.frame(y = z$y, x = z$averaged, r = z$rain_of, silt = X$silt_of_sand[z$i])
      out <- numeric(nrow(z))
      for (f in 1:5) {
        tr <- z$fold != f
        out[!tr] <- z$y[!tr] - stats::predict(stats::lm(formula, M[tr, ]), M[!tr, ])
      }
      out
    }
    R <- list("rain alone" = fit_of(y ~ stats::poly(r, 2)), "rain and model" = fit_of(y ~ stats::poly(r, 2) + x),
              "rain and texture" = fit_of(y ~ stats::poly(r, 2) + silt), "rain, model and texture" = fit_of(y ~ stats::poly(r, 2) + x + silt))
    cat("\n", a, ": regressions learned on the other folds, against the rain alone\n")
    show(do.call(rbind, lapply(names(R), function(u) {
      ci <- stats::quantile(vapply(bt, function(j) rms(R[[u]][j]) - rms(R[[1]][j]), 0), c(0.025, 0.975), names = FALSE)
      data.frame(on = u, rmsle = rms(R[[u]]), difference = rms(R[[u]]) - rms(R[[1]]), low = ci[1], high = ci[2])
    })))
    # the rain enters each correction: it is taken out of the comparison
    base <- E$rain
    # (seen in the first run: the rain does much, though the model has it. Its
    # interval, and where on the scale of the rain the line is off)
    ci <- stats::quantile(vapply(bt, function(j) rms(base[j]) - rms(line[j]), 0), c(0.025, 0.975), names = FALSE)
    cat("\n", a, ": the rain added to the line", format(rms(base) - rms(line), digits = 2), "(", format(ci, digits = 2), ")\n")
    g <- cut(p$map[z$i], c(0, 150, 250, 400, 600, 1000, 5000), dig.lab = 4)
    show(data.frame(rain = levels(g), pedons = as.vector(tapply(z$i, g, function(v) length(unique(v)))), measured = as.vector(tapply(z$y, g, mean)),
                    averaged = as.vector(tapply(z$averaged, g, mean)), line = as.vector(tapply(z$y - line, g, mean)), with_rain = as.vector(tapply(z$y - base, g, mean)),
                    r_within = vapply(split(seq_along(g), g), function(j) stats::cor(z$y[j], z$averaged[j]), 0),
                    rmsle_line = as.vector(tapply(line, g, rms)), rmsle_rain = as.vector(tapply(base, g, rms))))
    cat("\n", a, ": RMSLE of the averaged ESP", format(rms(z$averaged - z$y), digits = 3), ", on the line", format(rms(line), digits = 3), ", line and rain",
        format(rms(base), digits = 3), "; one candidate more, against the last\n")
    show(do.call(rbind, lapply(setdiff(names(E), "rain"), function(u) {
      ci <- stats::quantile(vapply(bt, function(j) rms(E[[u]][j]) - rms(base[j]), 0), c(0.025, 0.975), names = FALSE)
      data.frame(what = u, rmsle = rms(E[[u]]), difference = rms(E[[u]]) - rms(base), low = ci[1], high = ci[2])
    })))
  }
}

if (part == "scale") {
  z <- read("linear_chemwt")
  j <- which(!is.na(sodic))
  y <- log(pmax(esp[j], 0.1))
  W <- data.frame(y = y, r = log(p$map[j]), t = p$mat[j])
  left <- stats::residuals(stats::lm(y ~ splines::ns(r, 4) + splines::ns(t, 3), W))
  sim <- of(z$averaged, max, z$i)[j]
  err <- y - sim
  err <- err - mean(err, na.rm = TRUE)
  D <- km[j, j]
  two <- which(upper.tri(D) & D < 400, arr.ind = TRUE)
  g <- cut(D[two], c(-1, 0.5, 1, 2, 5, 10, 25, 50, 100, 200, 400))
  cor_of <- function(v) as.vector(tapply(v[two[, 1]] * v[two[, 2]], g, mean, na.rm = TRUE)) / mean(v^2, na.rm = TRUE)
  cat("Largest ESP (log) of", length(j), "pedons: sd", format(stats::sd(y), digits = 3), ", without the rain and the temperature", format(stats::sd(left), digits = 3), "\n")
  cat("alike: correlation between two pedons by the distance, of what is left, and of the error of the averaged model; sodic: of the pairs with one sodic\n")
  cat("or more, those with both\n")
  s <- sodic[j]
  both <- as.vector(tapply(s[two[, 1]] & s[two[, 2]], g, sum))
  any1 <- as.vector(tapply(s[two[, 1]] | s[two[, 2]], g, sum))
  show(data.frame(km = levels(g), pairs = as.vector(table(g)), left = cor_of(left), error = cor_of(err), with_a_sodic = any1, sodic = both / any1))
}
