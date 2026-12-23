# What the carbon model does not know (design.md, section 6.3 item 27).
# In space the SOC of the reference (linear_cm14xtg) stays behind the random
# forest, and most of its error is between pedons. Which measured property
# of the soil explains that error? The short-range-order minerals (oxalate Al
# + Fe / 2) explain much of the amount of the subsoil carbon
# (dev/sci_mineral_exchange.R minerals), but oxalate also extracts the Al
# held by organic matter: here they are taken from the deepest horizon of the
# pedon too, where there is little of it.
# Usage (from the package root, after dev/m5r_baselines.R and the
# linear_cm14xtg fits): Rscript dev/sci_carbon_error.R <part>
#   data: extracts of the horizons of dev/output/m5r_data.rds from the cached
#     KSSL snapshot (labtaxa), and the organic carbon of all its horizons by
#     the two methods. Writes dev/output/m5r_extracts.rds and
#     dev/output/m5r_oc_methods.rds.
#   error: the error of the model and of the forest by depth, by fold and
#     between pedons, and how it varies with the distance between them.
#   causes: the error of the held-out horizons corrected by a regression on
#     each property, learned on the other folds.
#   method: Walkley-Black against total carbon in the horizons with both, and
#     the scores with the two on one basis.
#   response: the error corrected by a random forest on the factors of the
#     model, learned on the other folds: is it the shape of the response?
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
options(width = 150)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
EXTRACTS <- "dev/output/m5r_extracts.rds"
METHODS <- "dev/output/m5r_oc_methods.rds"

if (part == "data") {
  h <- aqp::horizons(labtaxa::load_labtaxa())
  all <- function(v) suppressWarnings(as.numeric(h[[v]]))
  saveRDS(data.frame(pedon_key = h$pedon_key, top = h$hzn_top, wb = all("organic_carbon_walkley_black"), tc = all("total_carbon_ncs"),
                     caco3 = all("caco3_lt_2_mm"), ph = all("ph_h2o")), METHODS)
  h <- h[h$pedon_key %in% d$pedons$pedon_key & !is.na(h$clay_total), ]
  o <- d$obs[, c("profile", "top", "bottom", "clay_total")]
  o$pedon_key <- d$pedons$pedon_key[o$profile]
  m <- snapshot_rows(o, h)
  # some extracts are stored as text
  num <- function(v) suppressWarnings(as.numeric(h[[v]][m]))
  out <- data.frame(o[, c("profile", "top", "bottom")], al_ox = num("aluminum_ammonium_oxalate"), fe_ox = num("fe_ammoniumoxalate_extractable"),
                    fe_dith = num("fe_dithionite_citrate_extractable"), al_dith = num("aluminum_dithionite_citrate"),
                    al_pyr = num("aluminum_na_pyro_phosphate"), p_ret = num("new_zealand_phosphorus_retent"),
                    silt = num("silt_total"), sand = num("sand_total"), caco3 = num("caco3_lt_2_mm"),
                    ph = num("ph_h2o"), oc_est = num("estimated_organic_carbon"), oc_wb = num("organic_carbon_walkley_black"),
                    tc = num("total_carbon_ncs"))
  saveRDS(out, EXTRACTS)
  print(colSums(is.finite(as.matrix(out[, -(1:3)]))))
  quit(save = "no")
}

x <- readRDS(EXTRACTS)
base <- readRDS("dev/output/m5r_baselines.rds")
# horizons of d$obs in the order of the held-out predictions
rows <- lapply(1:5, function(f) {
  j <- which(d$pedons$fold[d$obs$profile] == f)
  j[order(d$obs$profile[j], d$obs$top[j])]
})
e <- do.call(rbind, lapply(1:5, function(f) {
  q <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$pred
  b <- base[base$fold == f, ]
  j <- rows[[f]]
  stopifnot(identical(q$soc, d$obs$soc[j]), identical(b$soc, d$obs$soc[j]))
  data.frame(fold = f, row = j, i = d$obs$profile[j], mid = (d$obs$top[j] + d$obs$bottom[j]) / 2, y = log(d$obs$soc[j]),
             model = log(q$pred_soc), forest = log(b$pred_forest_soc))
}))
e <- e[is.finite(e$y), ]
e$block <- d$pedons$block[e$i]
# m5r_prepare.R takes the estimated organic carbon (total less carbonate
# carbon) where there is one, and Walkley-Black elsewhere
e$wb <- is.na(x$oc_est[e$row])
IDS <- sort(unique(e$i))
by_pedon <- function(v) as.numeric(tapply(v, factor(e$i, IDS), mean))
km <- function() {
  la <- d$pedons$lat[IDS] * pi / 180
  lo <- d$pedons$lon[IDS] * pi / 180
  chord <- as.matrix(stats::dist(cbind(cos(la) * cos(lo), cos(la) * sin(lo), sin(la))))
  6371 * 2 * asin(pmin(chord / 2, 1))
}
# 95 % bootstrap over the blocks of a difference in RMSLE
interval <- function(e1, e0, block) {
  k <- split(seq_along(e0), block)
  set.seed(1)
  bt <- replicate(500, {
    j <- unlist(k[sample.int(length(k), replace = TRUE)])
    rms(e1[j]) - rms(e0[j])
  })
  stats::quantile(bt, c(0.025, 0.975), names = FALSE)
}
BANDS <- cut(e$mid, c(0, 10, 30, 60, 100, 200))

if (part == "error") {
  cat("SOC of the held-out horizons (log): RMSLE and bias (measured - predicted) by depth (cm)\n")
  show(do.call(rbind, lapply(split(e, BANDS), function(z) {
    data.frame(depth = format(BANDS[match(z$row[1], e$row)]), n = nrow(z), sd = stats::sd(z$y), model = rms(z$y - z$model), forest = rms(z$y - z$forest),
               bias_model = mean(z$y - z$model), bias_forest = mean(z$y - z$forest))
  })))
  share <- function(r) sum(stats::ave(r, e$i)^2) / sum(r^2)
  a <- tapply(e$y - e$model, e$i, mean)
  b <- tapply(e$y - e$forest, e$i, mean)
  cat("\nShare of the squared error between pedons: model", format(share(e$y - e$model), digits = 2), " forest", format(share(e$y - e$forest), digits = 2),
      "; correlation of the mean error of a pedon in the two:", format(stats::cor(a, b), digits = 2))
  cat("\n\nBy fold\n")
  show(do.call(rbind, lapply(split(e, e$fold), function(z) {
    data.frame(fold = z$fold[1], n = nrow(z), model = rms(z$y - z$model), forest = rms(z$y - z$forest), average = rms(z$y - (z$model + z$forest) / 2),
               bias_model = mean(z$y - z$model), bias_forest = mean(z$y - z$forest))
  })))
  D <- km()
  up <- upper.tri(D)
  g <- cut(D[up], c(-1, 0.1, 1, 3, 10, 30, 100, 300, 2000), labels = c("< 0.1", "0.1-1", "1-3", "3-10", "10-30", "30-100", "100-300", "> 300"))
  semi <- function(v) as.numeric(tapply((outer(v, v, "-")^2 / 2)[up], g, mean))
  cat("\nSemivariance of the pedon means by the distance between the pedons (km)\n")
  show(data.frame(km = levels(g), pairs = as.integer(table(g)), measured = semi(by_pedon(e$y)), model = semi(a), forest = semi(b)))
}

if (part == "causes") {
  z <- cbind(e, x[e$row, -(1:3)], clay = d$obs$clay[e$row])
  z$sro <- z$al_ox + z$fe_ox / 2
  # oxalate Al that pyrophosphate, which takes the organic complexes, leaves
  z$al_inorg <- z$al_ox - z$al_pyr
  deep <- function(v) {
    ok <- is.finite(v)
    top <- d$obs$top[e$row]
    j <- vapply(split(which(ok), factor(e$i[ok], unique(e$i))), function(k) if (length(k)) k[which.max(top[k])] else NA_integer_, 1L)
    list(value = v[j][match(e$i, unique(e$i))], own = seq_along(v) %in% j)
  }
  s <- deep(z$sro)
  z$sro_deep <- ifelse(s$own, NA, s$value) # not the horizon it comes from
  z$ratio <- log_silt_sand(z$silt, z$sand)
  l <- function(v) log(pmax(v, 0.01))
  CAUSES <- list("clay" = l(z$clay), "silt / sand" = z$ratio, "dithionite Fe" = l(z$fe_dith), "dithionite Al" = l(z$al_dith),
                 "oxalate Al + Fe / 2" = l(z$sro), "the same, deepest horizon" = l(z$sro_deep), "oxalate - pyrophosphate Al" = l(z$al_inorg),
                 "P retention" = l(z$p_ret))
  correct <- function(r, v, ok) {
    out <- rep(NA_real_, length(r))
    for (f in 1:5) {
      a <- ok & z$fold != f
      w <- data.frame(r, v, m = z$mid / 100)
      m <- stats::lm(r ~ v * m, w[a, ])
      b <- ok & z$fold == f
      if (any(b)) out[b] <- r[b] - stats::predict(m, w[b, ])
    }
    out
  }
  cat("Error of the held-out SOC (RMSLE) before and after a regression on the log of the property and depth, learned on the\n")
  cat("other folds; against one on the depth alone, with the 95 % bootstrap over the blocks. slope: of the error at 50 cm\n")
  show(do.call(rbind, lapply(names(CAUSES), function(a) do.call(rbind, lapply(c("model", "forest"), function(p) {
    v <- CAUSES[[a]]
    r <- z$y - z[[p]]
    ok <- is.finite(v)
    e0 <- correct(r, rep(0, length(r)), ok)[ok]
    e1 <- correct(r, v, ok)[ok]
    ci <- interval(e1, e0, z$block[ok])
    m <- stats::lm(r ~ v + mid, data.frame(r, v, mid = z$mid)[ok, ])
    data.frame(property = a, of = p, pedons = length(unique(z$i[ok])), horizons = sum(ok), before = rms(e0), after = rms(e1),
               difference = rms(e1) - rms(e0), low = ci[1], high = ci[2], slope = stats::coef(m)[["v"]], r = stats::cor(r[ok], v[ok]))
  })))))
}

if (part == "method") {
  o <- readRDS(METHODS)
  # horizons with both, free of carbonate: total carbon is organic there
  o <- o[which(o$wb > 0 & o$tc > 0 & (is.na(o$caco3) | o$caco3 == 0) & (is.na(o$ph) | o$ph < 7)), ]
  o$r <- log(o$tc / o$wb)
  cuts <- c(-1, 10, 30, 60, 100, 1000)
  names <- c("0-10", "10-30", "30-60", "60-100", "> 100")
  o$depth <- cut(o$top, cuts, names)
  cat("Horizons of the whole snapshot with both and no carbonate: log(total C / Walkley-Black) by the depth of the top (cm)\n")
  off <- do.call(rbind, lapply(split(o, o$depth), function(z) {
    q <- tapply(z$r, z$pedon_key, mean)
    data.frame(depth = z$depth[1], horizons = nrow(z), pedons = length(q), median = stats::median(z$r), mean = mean(z$r), se = stats::sd(q) / sqrt(length(q)))
  }))
  show(off)

  oc <- d$obs$oc[e$row]
  top <- d$obs$top[e$row]
  cat("\nOrganic carbon of the data: horizons, and share below 0.1 %, by method and depth\n")
  show(stats::aggregate(list(oc = oc), list(walkley_black = e$wb, depth = BANDS), function(v) c(n = length(v), below_0.1 = mean(v < 0.1))))
  est <- x$tc[e$row]
  free <- !e$wb & is.finite(est) & est > 0 & !(is.finite(x$caco3[e$row]) & x$caco3[e$row] > 0)
  fine <- e$y + ifelse(free, log(est / oc), 0)
  cat("\nThe estimated organic carbon is rounded to 0.1 %. RMSLE as it is and from the total carbon where there is no carbonate (",
      sum(free), "horizons ): model", format(rms(e$y - e$model), digits = 4), format(rms(fine - e$model), digits = 4),
      " forest", format(rms(e$y - e$forest), digits = 4), format(rms(fine - e$forest), digits = 4))

  cat("\n")
  o$z <- pmin(o$top, 150) / 100
  line <- stats::lm(log(tc) ~ log(wb) * z, o)
  own <- as.integer(cut(top, cuts))
  targets <- list("as measured" = e$y, "offset by depth, median" = e$y + e$wb * off$median[own], "offset by depth, mean" = e$y + e$wb * off$mean[own],
                  "regression on log(WB) and depth" = e$y + ifelse(e$wb, stats::predict(line, data.frame(wb = oc, z = pmin(top, 150) / 100)) - log(oc), 0))
  # a constant learned on the other folds, as the fits saw the other basis
  centred <- function(r) {
    out <- r
    for (f in 1:5) out[e$fold == f] <- r[e$fold == f] - mean(r[e$fold != f])
    out
  }
  wb <- by_pedon(e$wb) > 0.5
  near <- which(km() < 30, arr.ind = TRUE)
  near <- near[wb[near[, 1]] & !wb[near[, 2]], ]
  gap <- function(r) {
    a <- by_pedon(r)
    mean(a[near[, 1]] - a[near[, 2]])
  }
  cat("\nWalkley-Black on the basis of the total carbon. neighbours: mean error of the Walkley-Black pedons less that of the others\n")
  cat("within 30 km (", nrow(near), "pairs ). The regression narrows the range of the target (sd), which alone lowers the RMSLE\n")
  show(do.call(rbind, lapply(names(targets), function(n) {
    y <- targets[[n]]
    m <- rms(centred(y - e$model))
    f <- rms(centred(y - e$forest))
    data.frame(target = n, sd = stats::sd(y), model = m, forest = f, R2_model = 1 - m^2 / stats::var(y), R2_forest = 1 - f^2 / stats::var(y),
               neighbours_model = gap(y - e$model), neighbours_forest = gap(y - e$forest))
  })))
}

if (part == "response") {
  w <- cbind(factors(d$pedons)[e$i, ], age = log(d$pedons$age_prior[e$i]), depth = e$mid)
  r <- e$y - e$model
  out <- list(model = r, forest = e$y - e$forest, average = e$y - (e$model + e$forest) / 2, corrected = r)
  for (f in 1:5) {
    a <- e$fold != f
    rf <- ranger::ranger(x = w[a, ], y = r[a], num.trees = 300, min.node.size = 20, seed = 1, num.threads = 2)
    out$corrected[!a] <- r[!a] - stats::predict(rf, w[!a, ], num.threads = 2)$predictions
  }
  cat("RMSLE of the held-out SOC: the model, the forest, the mean of their log predictions, and the model corrected by a forest\n")
  cat("on its own factors, learned on its error in the other folds; difference from the model with the 95 % bootstrap over the blocks\n")
  show(do.call(rbind, lapply(names(out), function(n) {
    ci <- if (n == "model") c(NA, NA) else interval(out[[n]], r, e$block)
    data.frame(of = n, rmsle = rms(out[[n]]), difference = rms(out[[n]]) - rms(r), low = ci[1], high = ci[2])
  })))
}
