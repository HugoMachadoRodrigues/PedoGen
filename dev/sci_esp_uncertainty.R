# The exchangeable sodium of a new pedon averaged over the uncertainty of
# its inputs (design.md, section 6.3 item 25). The water table, the salts of
# the groundwater, the rain and the age of a pedon are read from wells,
# maps and landforms around it and enter dev/m5r_run.R as single values; the
# simulated ESP is spread too wide (dev/sci_esp_drainage.R). Here each
# held-out pedon is run at draws of its inputs and the logs of the
# predictions are averaged, the mean that minimises the expected squared
# log error. Fits of dev/m5r_run.R, no new fit; the single values are run
# again with the same step of the package.
# Usage (from the package root):
#   Rscript dev/sci_esp_uncertainty.R errors
#     (after dev/m5r_groundwater.R) the error of a value read from the wells
#     nearby: each well against the median of the others around it, as a
#     pedon takes them; that of the water-table map, against the wells; and
#     that of the rain, from the neighbouring cells of WorldClim. Writes
#     dev/output/m5r_input_errors.rds.
#   Rscript dev/sci_esp_uncertainty.R predict <fold> <model>
#     for linear_chemgw and linear_chemwt; the folds in parallel. Writes
#     dev/output/m5r_espunc_<fold>_<model>.rds.
#   Rscript dev/sci_esp_uncertainty.R table
#   Rscript dev/sci_esp_uncertainty.R scatter <fold> <model>, then
#     scatter_table: the same averages, with the share of sodium kept
#     (`f_na`) of each pedon scattered around the value its factors give, by
#     an sd chosen on the training pedons. Writes
#     dev/output/m5r_espscatter_<fold>_<model>.rds.
#   Rscript dev/sci_esp_uncertainty.R shrink <fold> <model>, then
#     shrink_table: the held-out pedons at single values, with the weights of
#     the factors on `f_na` shrunk, to see if the fit follows the factors too
#     closely; and with the percolation averaged over years whose rain has
#     the coefficient of variation `cv` (the fits take the mean rain, which
#     leaves no water below the root zone of the dry soils). Writes
#     dev/output/m5r_espshrink_<fold>_<model>.rds.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
options(width = 140)
show <- function(x) print(x, digits = 3, row.names = FALSE)
d <- readRDS("dev/output/m5r_data.rds")
GW <- readRDS("dev/output/m5r_groundwater.rds")
ERRORS <- "dev/output/m5r_input_errors.rds"
SCATTER <- c(0, 1, 2, 4)
SHRINK <- c(1, 0.75, 0.5, 0.25, 0)
CV <- c(0.2, 0.3, 0.4, 0.5)

if (part == "errors") {
  w <- readRDS("dev/output/m5r_wells.rds")
  # log depths from 10 cm: a water table at the surface has no log
  w$levels$v <- log(pmax(w$levels$depth_m, 0.1))
  w$quality$c <- log(w$quality$sc / 100)
  w$quality$f <- stats::qlogis(pmin(pmax((w$quality$na / 22.99) / (w$quality$sc / 100), 0.01), 0.99))
  # 1500 wells near the pedons (within 25 km), against the median of the
  # others within `km`
  pts <- sf::st_transform(sf::st_as_sf(d$pedons, coords = c("lon", "lat"), crs = 4326), 5070)
  against <- function(df, x, y, km, vars) {
    s <- sf::st_transform(sf::st_as_sf(df, coords = c(x, y), crs = 4326), 5070)
    s <- s[lengths(sf::st_is_within_distance(s, pts, dist = 25000)) > 0, ]
    set.seed(1)
    i <- sort(sample.int(nrow(s), min(1500, nrow(s))))
    xy <- sf::st_coordinates(s)
    # not the same place: nested wells and repeated coordinates
    near <- lapply(sf::st_is_within_distance(s[i, ], s, dist = km * 1000), identity)
    do.call(rbind, lapply(vars, function(v) {
      z <- s[[v]]
      e <- vapply(seq_along(i), function(q) {
        j <- near[[q]]
        j <- j[sqrt((xy[j, 1] - xy[i[q], 1])^2 + (xy[j, 2] - xy[i[q], 2])^2) > 100]
        z[i[q]] - stats::median(z[j], na.rm = TRUE)
      }, 0)
      e <- e[is.finite(e)]
      data.frame(var = v, wells = length(e), bias = mean(e), sd = stats::sd(e), mad = stats::mad(e))
    }))
  }
  a <- rbind(against(w$levels, "x", "y", 3, "v"), against(w$quality, "lon", "lat", 10, c("c", "f")))
  a$var <- c("water table, wells within 3 km (log)", "cations, wells within 10 km (log)", "share of sodium, wells within 10 km (logit)")
  g <- log(pmax(GW$wt_fan, 0.1)) - log(pmax(GW$wt_obs, 0.1))
  g <- g[is.finite(g)]
  between <- function(x) data.frame(wells = sum(is.finite(x)), bias = NA, sd = stats::sd(x, na.rm = TRUE), mad = stats::mad(x, na.rm = TRUE))
  r <- terra::crop(terra::rast("dev/output/worldclim/climate/wc2.1_10m/wc2.1_10m_bio_12.tif"), terra::ext(-126, -112, 31, 50))
  local <- terra::focal(log(r), 3, "sd", na.rm = TRUE)
  rain <- terra::extract(local, d$pedons[, c("lon", "lat")])[, 2]
  a <- rbind(a, data.frame(var = "water table, map against wells (log)", wells = length(g), bias = mean(g), sd = stats::sd(g), mad = stats::mad(g)),
             cbind(var = "cations, no well (log, between pedons)", between(log(GW$c_gw))),
             cbind(var = "share of sodium, no well (logit, between pedons)", between(stats::qlogis(GW$f_gw))))
  cat("Error of the inputs of a pedon\n")
  show(a)
  cat("\nRain: sd of the log over the 3 x 3 cells around each pedon, quantiles\n")
  print(round(stats::quantile(rain, c(0.05, 0.25, 0.5, 0.75, 0.95), na.rm = TRUE), 3))
  rain[!is.finite(rain)] <- stats::median(rain, na.rm = TRUE)
  saveRDS(list(table = a, sd = stats::setNames(a$sd, c("wt", "c", "f", "wt_map", "c_none", "f_none")), rain = rain), ERRORS)
}

# The pedons `i` under a fit: their horizons with ESP, `one()` draws their
# inputs and `run()` predicts the log ESP of each horizon (rows) at each draw.
sampler <- function(i, fit, seasonal, cv = 0) {
  s <- d$obs[d$obs$profile %in% i & is.finite(d$obs$esp) & d$obs$esp > 0, ]
  i <- sort(unique(s$profile))
  p <- d$pedons[i, ]
  n <- length(i)
  obs <- data.frame(profile = match(s$profile, i), s[, c("top", "bottom", "esp")])
  obs <- obs[order(obs$profile, obs$top), ]
  E <- readRDS(ERRORS)
  g <- GW[match(p$pedon_key, GW$pedon_key), ]
  base <- list(wt = g$wt, c = ifelse(is.na(g$c_gw), stats::median(GW$c_gw, na.rm = TRUE), g$c_gw),
               f = ifelse(is.na(g$f_gw), stats::median(GW$f_gw, na.rm = TRUE), g$f_gw), rain = p$map, age = p$age_prior)
  sds <- list(wt = ifelse(is.na(g$wt_obs), E$sd[["wt_map"]], E$sd[["wt"]]), c = ifelse(is.na(g$c_gw), E$sd[["c_none"]], E$sd[["c"]]),
              f = ifelse(is.na(g$f_gw), E$sd[["f_none"]], E$sd[["f"]]), rain = E$rain[i], age = p$age_sd_log)
  if (seasonal) {
    # the wet months of every component (as in dev/m5r_seasonal_wt.R): a pedon
    # whose series is not in its map unit is any of its components, by share
    SW <- readRDS("dev/output/m5r_seasonal_wt.rds")
    SW <- SW[match(p$pedon_key, SW$pedon_key), ]
    comp <- utils::read.csv("dev/output/ssurgo/component.csv", stringsAsFactors = FALSE)
    m <- utils::read.csv("dev/output/ssurgo/cosoilmoist.csv", stringsAsFactors = FALSE)
    m <- m[m$soimoiststat == "Wet" & is.finite(m$soimoistdept_r), ]
    top <- tapply(m$soimoistdept_r / 100, list(factor(m$cokey, unique(comp$cokey)), factor(m$month, month.name)), min)
    pick <- function(u) {
      vapply(seq_len(n), function(j) {
        k <- which(comp$mukey == SW$mukey[j] & comp$comppct_r > 0)
        if (SW$component_match[j] || !length(k)) return(as.character(SW$cokey[j]))
        as.character(comp$cokey[k[1 + sum(u[j] > cumsum(comp$comppct_r[k]) / sum(comp$comppct_r[k]))]])
      }, "")
    }
    months <- function(cokey, wt) {
      out <- matrix(pmax(ifelse(is.na(wt), 2, wt), 2), n, 12)
      w <- top[match(cokey, rownames(top)), ]
      ifelse(is.finite(w), pmin(w, out), out)
    }
    stopifnot(isTRUE(all.equal(months(as.character(SW$cokey), g$wt), unname(SW$wt_months), check.attributes = FALSE)))
  }
  SOURCES <- c("water table", if (seasonal) "component", "salts", "rain", "age")
  # stratified draws, one per 1/S of the probability, shuffled for each pedon
  draw <- function(S) t(vapply(seq_len(n), function(j) (sample.int(S) - stats::runif(S)) / S, numeric(S)))
  # `scatter`: sd (logit) of the share of sodium kept, `f_na`, of a pedon
  # around the value its factors give, which the fit takes as exact
  one <- function(what, S, scatter = 0) {
    u <- lapply(stats::setNames(nm = c("wt", "component", "c", "f", "rain", "age")), function(x) draw(S))
    use <- function(v, k) if (v %in% what) stats::qnorm(u[[k]]) else matrix(0, n, S)
    list(wt = pmax(base$wt, 0.1) * exp(sds$wt * use("water table", "wt")), c = base$c * exp(sds$c * use("salts", "c")),
         f = stats::plogis(stats::qlogis(base$f) + sds$f * use("salts", "f")), rain = base$rain * exp(sds$rain * use("rain", "rain")),
         age = base$age * exp(sds$age * use("age", "age")), u = if ("component" %in% what) u$component,
         rate = if (scatter > 0) scatter * stats::qnorm(draw(S)))
  }
  run <- function(x) {
    S <- ncol(x$wt)
    q <- p[rep(seq_len(n), S), ]
    q$map <- as.vector(x$rain)
    dp <- pg_deposition(q$map, q$coast_km)
    wt_months <- if (seasonal) do.call(rbind, lapply(seq_len(S), function(j) {
      months(if (is.null(x$u)) as.character(SW$cokey) else pick(x$u[, j]), x$wt[, j])
    }))
    fo <- pg_forcing(temp = q$mat, perc = pg_percolation(q$map, q$mat, cv = cv), prec = q$map / 1000, B = n * S,
                     wt = if (!seasonal) as.vector(x$wt), wt_months = wt_months)
    o <- obs[rep(seq_len(nrow(obs)), S), ]
    o$profile <- o$profile + n * rep(seq_len(S) - 1L, each = nrow(obs))
    X <- factors(q)
    if (!is.null(x$rate)) {
      # one more covariate, which moves f_na alone, by its own value
      X$rate <- as.vector(x$rate)
      fit$net$W <- rbind(fit$net$W, as.numeric(fit$learn == "f_na"))
      fit$centre <- c(fit$centre, 0)
      fit$scale <- c(fit$scale, 1)
    }
    r <- pg_predict_dpl(fit, o, GRID, age = as.vector(x$age), covariates = X, initial_clay = q$clay0, forcing = fo, vars = "esp",
                        fixed = list(bdep = dp$bdep, ndep = dp$ndep, c_gw = as.vector(x$c), f_gw = as.vector(x$f)))
    stopifnot(isTRUE(all.equal(r$esp, o$esp)))
    matrix(log(r$pred_esp), nrow(obs), S)
  }
  list(one = one, run = run, sources = SOURCES, obs = data.frame(i = i[obs$profile], esp = obs$esp))
}

if (part %in% c("predict", "scatter", "shrink")) {
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  stopifnot(grepl("^linear_chem(gw|wt)$", model))
  o <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", fold, model))
  held_out <- sampler(which(d$pedons$fold == fold), o$fit, grepl("_chemwt$", model))
  set.seed(fold)
}

if (part == "predict") {
  SOURCES <- held_out$sources
  sets <- c(list(single = NULL), stats::setNames(as.list(SOURCES), SOURCES), list(all = SOURCES))
  out <- lapply(names(sets), function(a) held_out$run(held_out$one(sets[[a]], switch(a, single = 1L, all = 16L, 8L))))
  names(out) <- names(sets)
  saveRDS(list(obs = data.frame(fold = fold, held_out$obs), draws = out),
          sprintf("dev/output/m5r_espunc_%d_%s.rds", fold, model))
}

if (part == "shrink") {
  x <- vapply(stats::setNames(SHRINK, paste0("times_", SHRINK)), function(a) {
    fit <- o$fit
    j <- fit$learn == "f_na"
    fit$net$W[, j] <- a * fit$net$W[, j]
    h <- sampler(which(d$pedons$fold == fold), fit, grepl("_chemwt$", model))
    pmax(h$run(h$one(character(0), 1L))[, 1], log(0.1))
  }, numeric(nrow(held_out$obs)))
  wet <- vapply(stats::setNames(CV, paste0("cv_", CV)), function(a) {
    h <- sampler(which(d$pedons$fold == fold), o$fit, grepl("_chemwt$", model), cv = a)
    pmax(h$run(h$one(character(0), 1L))[, 1], log(0.1))
  }, numeric(nrow(held_out$obs)))
  saveRDS(list(obs = data.frame(fold = fold, held_out$obs), x = cbind(x, wet), W = o$fit$net$W[, o$fit$learn == "f_na"]),
          sprintf("dev/output/m5r_espshrink_%d_%s.rds", fold, model))
}

if (part == "scatter") {
  # the scatter that predicts the training pedons best, at the age of their
  # group as for a new pedon, is the one to use on the held-out ones
  i <- match(o$train, d$pedons$pedon_key)
  i <- i[i %in% d$obs$profile[is.finite(d$obs$esp) & d$obs$esp > 0]]
  train <- sampler(sort(sample(i, min(200, length(i)))), o$fit, grepl("_chemwt$", model))
  mean_log <- function(x, tau) rowMeans(pmax(x$run(x$one(x$sources, 12L, tau)), log(0.1)))
  sets <- lapply(list(train = train, held_out = held_out), function(x) {
    data.frame(fold = fold, x$obs, vapply(stats::setNames(SCATTER, paste0("tau_", SCATTER)), function(tau) mean_log(x, tau), numeric(nrow(x$obs))))
  })
  saveRDS(sets, sprintf("dev/output/m5r_espscatter_%d_%s.rds", fold, model))
}

files <- list.files("dev/output", "^m5r_espunc_[1-5]_.*[.]rds$")
models <- unique(sub("^m5r_espunc_[1-5]_(.*)[.]rds$", "\\1", files))
out_of_fold <- function(z, f) unlist(lapply(1:5, function(k) {
  stats::predict(stats::lm(f, z[z$fold != k, ]), z[z$fold == k, ]) - z$y[z$fold == k]
}))
rms <- function(e) sqrt(mean(e^2))

if (part == "table") {
  for (m in models) {
    r <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_espunc_%d_%s.rds", f, m)))
    o <- do.call(rbind, lapply(r, `[[`, "obs"))
    y <- log(o$esp)
    # a floor of 0.1 %, below what the laboratory reports: a draw can lose all its sodium
    r <- lapply(r, function(z) { z$draws <- lapply(z$draws, pmax, log(0.1)); z })
    x <- vapply(names(r[[1]]$draws), function(a) unlist(lapply(r, function(z) rowMeans(z$draws[[a]]))), numeric(nrow(o)))
    within <- vapply(names(r[[1]]$draws), function(a) unlist(lapply(r, function(z) apply(z$draws[[a]], 1, function(v) if (length(v) > 1) stats::sd(v) else 0))), numeric(nrow(o)))
    b <- split(seq_along(y), d$pedons$block[o$i])
    set.seed(1)
    boot <- replicate(1000, {
      j <- unlist(b[sample.int(length(b), replace = TRUE)])
      apply(x[j, ], 2, function(v) rms(v - y[j])) - rms(x[j, "single"] - y[j])
    })
    ci <- apply(boot, 1, stats::quantile, c(0.025, 0.975))
    cat("\n", m, ": ESP of ", length(y), " held-out horizons, log; mean of the other folds: ",
        format(rms(out_of_fold(data.frame(y, fold = o$fold), y ~ 1)), digits = 3), "\n", sep = "")
    show(data.frame(averaged_over = colnames(x), rmsle = apply(x, 2, function(v) rms(v - y)), difference = apply(x, 2, function(v) rms(v - y)) - rms(x[, "single"] - y),
                    low = ci[1, ], high = ci[2, ], bias = colMeans(x - y), r = stats::cor(x, y)[, 1], sd_simulated = apply(x, 2, stats::sd), sd_draws = sqrt(colMeans(within^2)),
                    line = apply(x, 2, function(v) rms(out_of_fold(data.frame(y, x = v, fold = o$fold), y ~ x)))))
  }
}

if (part == "scatter_table") {
  taus <- paste0("tau_", SCATTER)
  for (m in models) {
    r <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_espscatter_%d_%s.rds", f, m)))
    fits <- vapply(r, function(z) vapply(taus, function(a) rms(z$train[[a]] - log(z$train$esp)), 0), numeric(length(taus)))
    chosen <- taus[apply(fits, 2, which.min)]
    cat("\n", m, ": RMSLE of the training pedons (200 of each fold) at the age of their group, by the sd (logit) of f_na\n", sep = "")
    show(data.frame(scatter = SCATTER, round(fits, 3)))
    o <- do.call(rbind, lapply(r, `[[`, "held_out"))
    y <- log(o$esp)
    u <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_espunc_%d_%s.rds", f, m)))
    stopifnot(all(do.call(rbind, lapply(u, `[[`, "obs"))$i == o$i))
    x <- cbind(single = pmax(unlist(lapply(u, function(z) z$draws$single[, 1])), log(0.1)), as.matrix(o[, taus]))
    x <- cbind(x, chosen = unlist(lapply(1:5, function(f) o[o$fold == f, chosen[f]])))
    b <- split(seq_along(y), d$pedons$block[o$i])
    set.seed(1)
    boot <- replicate(1000, {
      j <- unlist(b[sample.int(length(b), replace = TRUE)])
      apply(x[j, ], 2, function(v) rms(v - y[j])) - rms(x[j, "single"] - y[j])
    })
    ci <- apply(boot, 1, stats::quantile, c(0.025, 0.975))
    score <- apply(x, 2, function(v) rms(v - y))
    cat("Held-out horizons: averaged over all the inputs and the scatter (chosen: the best of the training pedons, by fold);\n")
    cat("mean of the other folds: ", format(rms(out_of_fold(data.frame(y, fold = o$fold), y ~ 1)), digits = 3), "\n", sep = "")
    show(data.frame(prediction = colnames(x), rmsle = score, difference = score - score[["single"]], low = ci[1, ], high = ci[2, ], bias = colMeans(x - y),
                    r = stats::cor(x, y)[, 1], sd_simulated = apply(x, 2, stats::sd),
                    line = apply(x, 2, function(v) rms(out_of_fold(data.frame(y, x = v, fold = o$fold), y ~ x))),
                    t(vapply(colnames(x), function(a) as.numeric(tapply(x[, a] - y, o$fold, rms)), numeric(5)))))
    # against the mean of the other folds, and what the scatter adds
    e <- cbind(x - y, mean = out_of_fold(data.frame(y, fold = o$fold), y ~ 1))
    set.seed(1)
    pairs <- replicate(1000, {
      v <- apply(e[unlist(b[sample.int(length(b), replace = TRUE)]), ], 2, rms)
      c(v[["tau_0"]] - v[["mean"]], v[["chosen"]] - v[["mean"]], v[["chosen"]] - v[["tau_0"]])
    })
    v <- apply(e, 2, rms)
    ci <- apply(pairs, 1, stats::quantile, c(0.025, 0.975))
    show(data.frame(comparison = c("inputs only - mean of the other folds", "chosen - mean of the other folds", "chosen - inputs only"),
                    difference = c(v[["tau_0"]] - v[["mean"]], v[["chosen"]] - v[["mean"]], v[["chosen"]] - v[["tau_0"]]), low = ci[1, ], high = ci[2, ]))
    rain <- cut(d$pedons$map[o$i], c(0, 250, 400, 600, Inf), c("< 250 mm", "250-400", "400-600", "> 600"))
    cat("By rain: mean log ESP measured and simulated, RMSLE, correlation\n")
    show(do.call(rbind, lapply(levels(rain), function(a) {
      w <- rain == a
      data.frame(rain = a, pedons = length(unique(o$i[w])), measured = mean(y[w]), sd_measured = stats::sd(y[w]), single = mean(x[w, "single"]),
                 chosen = mean(x[w, "chosen"]), rmsle_single = rms(x[w, "single"] - y[w]), rmsle_chosen = rms(x[w, "chosen"] - y[w]),
                 r_single = stats::cor(x[w, "single"], y[w]), r_chosen = stats::cor(x[w, "chosen"], y[w]))
    })))
  }
}

if (part == "shrink_table") {
  for (m in models) {
    r <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_espshrink_%d_%s.rds", f, m)))
    o <- do.call(rbind, lapply(r, `[[`, "obs"))
    x <- do.call(rbind, lapply(r, `[[`, "x"))
    y <- log(o$esp)
    cat("\n", m, ": weights of the standardised factors on f_na (logit), root mean square by fold: ",
        paste(format(vapply(r, function(z) rms(z$W), 0), digits = 2), collapse = " "), " (sd of their prior ", SETTINGS$weight_sd, ")\n", sep = "")
    cat("Held-out horizons at single values, with these weights times a factor, and with rain that varies between years (cv)\n")
    show(data.frame(change = colnames(x), rmsle = apply(x, 2, function(v) rms(v - y)), bias = colMeans(x - y), r = stats::cor(x, y)[, 1],
                    sd_simulated = apply(x, 2, stats::sd), t(vapply(colnames(x), function(a) as.numeric(tapply(x[, a] - y, o$fold, rms)), numeric(5)))))
    dry <- d$pedons$map[o$i] < 250
    cat("Pedons with less than 250 mm: mean log ESP measured ", format(mean(y[dry]), digits = 3), "; simulated and RMSLE\n", sep = "")
    show(data.frame(change = colnames(x), simulated = colMeans(x[dry, ]), rmsle = apply(x[dry, ], 2, function(v) rms(v - y[dry]))))
  }
}
