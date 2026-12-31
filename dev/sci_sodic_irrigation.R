# Does irrigation tell a sodic soil from its neighbour under the same rain?
# (design.md, section 6.3 item 49). It was the one candidate missing in
# dev/sci_sodic_pairs.R (section 47 of m5-regional-results.md). The maps are
# those of the USGS (MIrAD-US version 4, 250 m, 2002, 2007, 2012 and 2017;
# doi:10.5066/P9NA3EO8), in dev/output/irrigation/m02, m07, m12 and m17. No fit
# is made.
#
# Written on 2026-12-31 before the maps were set beside the sodium.
# The candidates are the share of the four maps with the pedon irrigated
# (`here`), and the share of the land irrigated within 1 km and 5 km (the older
# coordinates are rough). Irrigation can bring sodium, with its water and a
# risen water table, or take it away, with gypsum and leaching: either side
# counts.
# 1. `test`, the pairs: as in section 47, it tells them apart if the chance
#    that the sodic pedon has the larger value is 0.6 or more, or 0.4 or less,
#    with its 99 % interval on the same side of 0.5 and the same side in the
#    pairs closer than 10 km.
# 2. The prediction: a curve on the rain with the irrigation beside it, learned
#    on the other folds, has a lower RMSLE of the ESP than the rain alone, by
#    more than 1 % with its 95 % interval below zero.
# 3. If 1 holds, is it the water or the place? The maps are of 2002-2017 and
#    half of the sodic pedons were sampled before 1993, and what is irrigated is
#    flat and low land. The chance is given for the pairs sampled from 1990 and
#    before, and in a regression within the pairs with the texture, the
#    elevation and the slope beside it.
# It goes to the model only if 1 and 2 hold and 3 does not take it away.
# Usage (from the package root, after dev/sci_esp_uncertainty.R and with the
# maps): Rscript dev/sci_sodic_irrigation.R <maps|test>
source("dev/sci_sodic_pairs.R") # the pedons, the pairs and their functions
MAPS <- sprintf("dev/output/irrigation/m%s/mirad250_%sv4.tif", c("02", "07", "12", "17"), c("02", "07", "12", "17"))
R <- terra::rast(MAPS)
at <- terra::project(terra::vect(p[, c("lon", "lat")], geom = c("lon", "lat"), crs = "EPSG:4326"), terra::crs(R))
box <- terra::ext(at) + 1e4
R <- terra::crop(R, box)
ONE <- terra::app(R, function(v) rowMeans(v > 0 & !is.na(v)))
within <- function(m) terra::extract(ONE, terra::buffer(at, m), fun = mean, na.rm = TRUE)[, 2]
IRR <- data.frame(here = terra::extract(ONE, at)[, 2], km1 = within(1000), km5 = within(5000))

if (part == "maps") {
  for (k in seq_along(MAPS)) cat(basename(MAPS[k]), ": values", paste(utils::head(sort(unique(terra::values(R[[k]]))), 6), collapse = " "), "\n")
  cat("missing:", colSums(is.na(IRR)), "\n")
  cat("Pedons in irrigated land by rain (mean of each)\n")
  g <- cut(p$map, c(0, 150, 250, 400, 600, 1000, 5000), dig.lab = 4)
  show(data.frame(rain = levels(g), pedons = as.vector(table(g)), apply(IRR, 2, function(v) tapply(v, g, mean))))
  # places known: the middle of the San Joaquin Valley, the Mojave, the Cascades
  known <- terra::project(terra::vect(data.frame(lon = c(-120.2, -116.5, -121.8), lat = c(36.5, 35.2, 44.3)), geom = c("lon", "lat"), crs = "EPSG:4326"), terra::crs(R))
  cat("Share irrigated within 5 km of Five Points (San Joaquin Valley), the Mojave and the Cascades:", format(terra::extract(ONE, terra::buffer(known, 5000), fun = mean, na.rm = TRUE)[, 2], digits = 2), "\n")
}

if (part == "test") {
  row <- function(v, q, k) data.frame(what = k, chance(v, q))
  out <- do.call(rbind, lapply(names(IRR), function(k) {
    a <- row(IRR[[k]], PAIRS[["25"]], k)
    b <- chance(IRR[[k]], PAIRS[["10"]])
    q <- PAIRS[["25"]]
    a$chance_10km <- b$chance
    a$alike <- mean(IRR[[k]][q$s] == IRR[[k]][q$o])
    a$mean_sodic <- mean(IRR[[k]][unique(q$s)])
    a$mean_other <- mean(IRR[[k]][unique(q$o)])
    a$tells <- ifelse((a$chance >= 0.6 & a$low > 0.5 & b$chance > 0.5) | (a$chance <= 0.4 & a$high < 0.5 & b$chance < 0.5), "yes", "")
    a
  }))
  cat("1. The pairs (alike: share of the pairs with the same value in both)\n")
  show(out)
  cat("\n2. The held-out horizons, against the rain alone\n")
  z <- read("linear_chemwt")
  z$y <- log(z$esp)
  z$r <- log(p$map[z$i])
  z <- cbind(z, IRR[z$i, ])
  b <- p$block[z$i]
  k <- split(seq_along(b), b)
  set.seed(1)
  bt <- replicate(500, unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE), simplify = FALSE)
  err <- function(formula) {
    e <- numeric(nrow(z))
    for (f in 1:5) e[z$fold == f] <- z$y[z$fold == f] - stats::predict(stats::lm(formula, z[z$fold != f, ]), z[z$fold == f, ])
    e
  }
  M <- list("rain alone" = y ~ poly(r, 2), "and here" = y ~ poly(r, 2) + here, "and 1 km" = y ~ poly(r, 2) + km1, "and 5 km" = y ~ poly(r, 2) + km5, "5 km by the rain" = y ~ poly(r, 2) + km5 * r,
            "model and 5 km by the rain" = y ~ poly(r, 2) + averaged + km5 * r)
  E <- lapply(M, err)
  show(do.call(rbind, lapply(names(E), function(u) {
    ci <- stats::quantile(vapply(bt, function(j) rms(E[[u]][j]) - rms(E[[1]][j]), 0), c(0.025, 0.975), names = FALSE)
    data.frame(on = u, rmsle = rms(E[[u]]), difference = rms(E[[u]]) - rms(E[[1]]), low = ci[1], high = ci[2])
  })))
  cat("\n3. By the year of sampling of the sodic pedon\n")
  q <- PAIRS[["25"]]
  show(do.call(rbind, lapply(names(IRR), function(k) rbind(cbind(sampled = "before 1990", row(IRR[[k]], q[which(taken[q$s] < 1990), ], k)), cbind(sampled = "from 1990", row(IRR[[k]], q[which(taken[q$s] >= 1990), ], k))))))
  cat("\nWithin the pairs: the difference of the log ESP for one sd of the difference of each, together (95 % interval over the blocks)\n")
  V <- data.frame(irrigated = IRR$km1, silt_of_sand = CAND$silt_of_sand, elevation = p$elevation, slope = log1p(p$slope))
  D <- as.data.frame(lapply(V, function(v) v[q$s] - v[q$o]))
  D <- as.data.frame(lapply(D, function(v) v / stats::sd(v, na.rm = TRUE)))
  D$y <- log(esp[q$s]) - log(pmax(esp[q$o], 0.1))
  D$b <- p$block[q$s]
  D <- D[stats::complete.cases(D), ]
  fit_of <- function(j) stats::coef(stats::lm(y ~ irrigated + silt_of_sand + elevation + slope, D[j, ]))[-1]
  k <- split(seq_len(nrow(D)), D$b)
  set.seed(1)
  B <- replicate(500, fit_of(unlist(k[sample.int(length(k), replace = TRUE)])))
  show(data.frame(what = rownames(B), pairs = nrow(D), slope = fit_of(seq_len(nrow(D))), low = apply(B, 1, stats::quantile, 0.025), high = apply(B, 1, stats::quantile, 0.975)))
}
