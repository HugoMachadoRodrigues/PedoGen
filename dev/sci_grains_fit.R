# The grains counted as a witness of the weathering in the fits
# (design/m5-regional-results.md, section 41).
# Usage (from the package root, after dev/sci_parent_minerals.R grains and
# left, and the fits linear_cm14xtgw of dev/m5r_run.R, folds 1 to 5):
#   Rscript dev/sci_grains_fit.R predict <fold>   (the folds in parallel)
#   Rscript dev/sci_grains_fit.R table
#   Rscript dev/sci_grains_fit.R slower <fold>    (after the test)
#   PG_GRAINS=wh Rscript dev/sci_grains_fit.R predict <fold>, then table
#     the same for the fits linear_cm14xtgwh (section 42).
#   Rscript dev/sci_grains_fit.R where            (after both tests)
#   Rscript dev/sci_grains_fit.R slowertable
#
# The test, set on 2026-12-29 before the fits were started. `reference` is
# linear_cm14xtg, `with grains` is linear_cm14xtgw: the same training pedons
# and dated soils, with the grains of the pedons of uniform sediment of the
# training folds. The elevations of 16 pedons are in metres now (they were in
# feet in the reference), and both are predicted with these.
#   1. Do the grains hold the weathering? On the pedons of uniform sediment left
#      out: the log of weatherable over resistant grains of the shallowest
#      horizon counted less the deepest, 40 cm or more apart. Held: the mean
#      loss of the fit is inside the 95 % bootstrap interval of the measured
#      one, and its error (RMSE) is smaller than that of the reference
#      (interval of the difference below zero).
#   2. The new fit becomes the reference if 1 holds and nothing is lost: clay
#      and SOC of the held-out pedons (bootstrap over the blocks) and of the
#      four dated sites (over the profiles). Lost: the interval of the
#      difference above zero and the difference over 1 % of the error of the
#      reference, as in section 39.
#
# The test of linear_cm14xtgwh, set on 2026-12-29 after that of
# linear_cm14xtgw was read and before these fits were started: the same two
# points. The grains weigh ten times more. The weight comes from the grains
# alone: at the first weight the loss went 0.09 of the 0.28 between the
# reference and the measured one; if the pull grows as weight / (weight + c),
# ten times the weight takes it 0.83 of the way. The stock is free (prior sd 2
# in log). Read beside the test: whether the loss falls by a slower weathering
# (kw) or by more mixing (D0), and the yield the stock counted in the grains
# (428 kg m-3) would need for the clay the fit can form.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
options(width = 160)
d <- readRDS("dev/output/m5r_data.rds")
SITES <- names(CHRONO_FOLD)
VARIANT <- Sys.getenv("PG_GRAINS", "w")
MODELS <- c(reference = "linear_cm14xtg", `with grains` = paste0("linear_cm14xtg", VARIANT))
result <- function(k) sprintf("dev/output/m5r_grainsfit_%d%s.rds", k, if (VARIANT == "w") "" else paste0("_", VARIANT))
rms <- function(e) sqrt(mean(e[is.finite(e)]^2))

if (part == "predict") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  runs <- lapply(MODELS, function(m) readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, m)))
  predict_all <- function(o, age, p, clay0, layered = NULL) {
    for (m in names(MODELS)) {
      fit <- runs[[m]]$fit
      q <- fit$age_factor[p$age_group]
      t <- if (is.null(p$age_group)) age else age * ifelse(is.na(q), 1, q)
      z <- pg_predict_dpl(fit, o[, c("profile", "top", "bottom")], GRID, age = t, covariates = factors(p), initial_clay = clay0, forcing = forcing_of(p))
      o[[paste("soc", m)]] <- z$pred_soc
      o[[paste("clay", m)]] <- z$pred_clay
      if (!is.null(layered)) {
        o[[paste("clay by layer", m)]] <- pg_predict_dpl(fit, o[, c("profile", "top", "bottom")], GRID, age = t, covariates = factors(p), initial_clay = layered,
                                                         forcing = forcing_of(p), vars = "clay")$pred_clay
      }
    }
    o
  }
  dated <- do.call(rbind, lapply(SITES[CHRONO_FOLD == k], function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    p <- chrono_pedons(ch, d)
    data.frame(site = s, age = ch$ages[ch$obs$profile], predict_all(ch$obs[, c("profile", "top", "bottom", "soc", "clay")], ch$ages, p, p$clay0), check.names = FALSE)
  }))
  tex <- readRDS("dev/output/m5r_texture.rds")
  stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
  d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
  i <- which(d$pedons$fold == k)
  s <- subset_pedons(d, i)
  space <- predict_all(s$obs[, c("profile", "top", "bottom", "soc", "clay")], s$pedons$age_prior, s$pedons, s$pedons$clay0,
                       start_by_layer(s$pedons$clay0, s$obs, s$obs$ratio, 0.4))
  space$i <- i[space$profile]
  # the primary minerals of the horizons counted, up to a factor
  g <- readRDS("dev/output/m5r_grains.rds")$obs
  g <- g[g$i %in% i, ]
  g$profile <- match(g$i, i)
  for (m in names(MODELS)) {
    q <- runs[[m]]$fit$age_factor[s$pedons$age_group]
    g[[m]] <- pg_predict_dpl(runs[[m]]$fit, g[, c("profile", "top", "bottom")], GRID, age = s$pedons$age_prior * ifelse(is.na(q), 1, q),
                             covariates = factors(s$pedons), initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons), vars = "weatherable")$pred_weatherable
  }
  rates <- do.call(rbind, lapply(names(MODELS), function(m) {
    x <- runs[[m]]
    e <- x$fit$estimates[seq_len(x$n_kssl), ]
    rc <- x$radiocarbon
    ok <- is.finite(rc$d14c)
    data.frame(fold = k, model = m, loss = utils::tail(x$fit$loss, 1), ks = stats::median(e$ks), kw = stats::median(e$kw), kd = stats::median(e$kd), D0 = stats::median(e$D0),
               phi = e$phi[1], primary = x$fit$initial$primary, start = x$fit$initial$clay_factor, age_kyr = stats::median(x$fit$age[seq_len(x$n_kssl)]) / 1000,
               d14c = rms((rc$pred_d14c - rc$d14c)[ok]))
  }))
  saveRDS(list(dated = dated, space = space, grains = g, rates = rates), result(k))
}

if (part == "table") {
  r <- lapply(1:5, function(k) readRDS(result(k)))
  bind <- function(x) do.call(rbind, lapply(r, `[[`, x))
  cat("Fitted values, median of the KSSL training pedons (primary and start: of the region), and the Delta-14C of all the profiles (RMSE, per mil)\n")
  rates <- bind("rates")
  print(rates, digits = 3, row.names = FALSE)
  cat("Yield that the 428 kg m-3 counted would need for the clay of the stock, by fold:", round(0.5 * rates$primary[rates$model == "with grains"] / 428, 2), "\n")

  g <- bind("grains")
  g <- g[order(g$i, g$top), ]
  up <- g[!duplicated(g$i), ]
  lo <- g[!duplicated(g$i, fromLast = TRUE), ]
  far <- lo$top - up$top >= 40
  l <- data.frame(measured = log(up$weatherable / lo$weatherable), vapply(names(MODELS), function(m) log(up[[m]] / lo[[m]]), numeric(nrow(up))), check.names = FALSE)[far, ]
  set.seed(1)
  b <- replicate(2000, {
    j <- sample.int(nrow(l), replace = TRUE)
    c(mean(l$measured[j]), rms(l[j, 3] - l$measured[j]) - rms(l[j, 2] - l$measured[j]))
  })
  q <- apply(b, 1, stats::quantile, c(0.025, 0.975))
  cat(sprintf("\nThe grains of the %d pedons left out (log, shallowest less deepest): measured %.3f (%.3f to %.3f)\n", nrow(l), mean(l$measured), q[1, 1], q[2, 1]))
  for (m in names(MODELS)) cat(sprintf("  %s: %.3f, RMSE %.3f\n", m, mean(l[[m]]), rms(l[[m]] - l$measured)))
  cat(sprintf("  RMSE with grains less reference: %.3f (%.3f to %.3f)\n", rms(l[[3]] - l$measured) - rms(l[[2]] - l$measured), q[1, 2], q[2, 2]))
  held <- mean(l[[3]]) > q[1, 1] && mean(l[[3]]) < q[2, 1] && q[2, 2] < 0
  cat("  1. the grains hold the weathering:", held, "\n")

  compare <- function(what, z, v, by, unit, pre = v) {
    use <- which(is.finite(z[[v]]) & z[[v]] > 0)
    z <- z[use, ]
    by <- by[use]
    e <- sapply(names(MODELS), function(m) log(z[[paste(pre, m)]] / z[[v]]))
    score <- function(j) rowMeans(vapply(split(j, by[j]), function(q) apply(e[q, , drop = FALSE], 2, rms), numeric(2)))
    rows <- split(seq_along(use), paste(by, unit[use]))
    at <- by[vapply(rows, `[`, 1L, 1)]
    set.seed(1)
    b <- replicate(1000, score(unlist(lapply(split(seq_along(rows), at), function(u) unlist(rows[u[sample.int(length(u), replace = TRUE)]])))))
    s <- score(seq_along(use))
    q <- stats::quantile(b[2, ] - b[1, ], c(0.025, 0.975))
    lost <- q[[1]] > 0 && s[[2]] - s[[1]] > 0.01 * s[[1]]
    data.frame(what = what, var = pre, horizons = length(use), units = length(rows), reference = s[[1]], `with grains` = s[[2]], difference = s[[2]] - s[[1]],
               low = q[[1]], high = q[[2]], verdict = if (q[[2]] < 0) "better" else if (lost) "lost" else "level", check.names = FALSE)
  }
  dated <- bind("dated")
  space <- bind("space")
  all <- rep("all", nrow(space))
  block <- d$pedons$block[space$i]
  out <- rbind(compare("held-out pedons", space, "clay", all, block), compare("held-out pedons", space, "soc", all, block),
               compare("four sites", dated, "clay", dated$site, dated$profile), compare("four sites", dated, "soc", dated$site, dated$profile))
  cat("\n2. RMSLE (the pedons all together; mean of the sites), difference with its 95 % bootstrap interval\n")
  print(out, digits = 3, row.names = FALSE)
  cat("The new fit becomes the reference:", held && !any(out$verdict == "lost"), "\n\nNot part of the test: the held-out pedons started by layer, and the clay by site\n")
  print(rbind(compare("held-out pedons", space, "clay", all, block, "clay by layer"),
              do.call(rbind, lapply(SITES, function(s) compare(s, dated[dated$site == s, ], "clay", dated$site[dated$site == s], dated$profile[dated$site == s])))), digits = 3, row.names = FALSE)
}

# After the result, not part of the test and with nothing fitted again: the new
# fits with the weathering slowed and the stock of minerals raised. The clay is
# linear in the stock; the grains tell the rate alone.
RATE <- c(1, 0.7, 0.5, 0.35, 0.25)
STOCK <- c(1, 1.5, 2, 3)
if (part == "slower") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtgw.rds", k))$fit
  tex <- readRDS("dev/output/m5r_texture.rds")
  d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
  i <- which(d$pedons$fold == k)
  s <- subset_pedons(d, i)
  q <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(q), 1, q)
  g <- readRDS("dev/output/m5r_grains.rds")$obs
  g <- g[g$i %in% i, ]
  g$profile <- match(g$i, i)
  sites <- lapply(stats::setNames(nm = SITES[CHRONO_FOLD == k]), function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    list(ch = ch, p = chrono_pedons(ch, d))
  })
  at <- function(rate) {
    f <- fit
    j <- match("kw", f$learn)
    f$net$intercept[j] <- f$net$intercept[j] + log(rate)
    say <- function(f, o, age, p, clay0, v = "clay") {
      pg_predict_dpl(f, o[, c("profile", "top", "bottom")], GRID, age = age, covariates = factors(p), initial_clay = clay0, forcing = forcing_of(p), vars = v)[[paste0("pred_", v)]]
    }
    parts <- function(o, age, p, clay0) {
      all <- say(f, o, age, p, clay0)
      formed <- say(f, o, age, p, rep(1e-9, length(age)))
      cbind(start = all - formed, formed = formed)
    }
    list(space = data.frame(i = i[s$obs$profile], clay = s$obs$clay, parts(s$obs, age, s$pedons, start_by_layer(s$pedons$clay0, s$obs, s$obs$ratio, 0.4))),
         time = do.call(rbind, lapply(names(sites), function(n) {
           x <- sites[[n]]
           data.frame(site = n, profile = x$ch$obs$profile, clay = x$ch$obs$clay, parts(x$ch$obs, x$ch$ages, x$p, x$p$clay0))
         })),
         grains = data.frame(i = g$i, top = g$top, weatherable = g$weatherable, left = say(f, g, age, s$pedons, s$pedons$clay0, "weatherable")))
  }
  saveRDS(list(primary = exp(fit$net$log_primary), at = lapply(RATE, at)), sprintf("dev/output/m5r_slower_%d.rds", k))
}
if (part == "slowertable") {
  r <- lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_slower_%d.rds", k)))
  cat("Stock of the new fits (kg m-3):", round(vapply(r, `[[`, 0, "primary")), "\n")
  bind <- function(a, x) do.call(rbind, lapply(r, function(z) z$at[[a]][[x]]))
  out <- do.call(rbind, lapply(seq_along(RATE), function(a) {
    g <- bind(a, "grains")
    g <- g[order(g$i, g$top), ]
    up <- g[!duplicated(g$i), ]
    lo <- g[!duplicated(g$i, fromLast = TRUE), ]
    loss <- mean(log(up$left / lo$left)[lo$top - up$top >= 40])
    s <- bind(a, "space")
    t <- bind(a, "time")
    do.call(rbind, lapply(STOCK, function(m) {
      e <- log((t$start + m * t$formed) / t$clay)
      data.frame(rate = RATE[a], stock = m, `loss of the grains` = loss, `held-out pedons` = rms(log((s$start + m * s$formed) / s$clay)),
                 `four sites` = mean(tapply(e, t$site, rms)), t(tapply(e, t$site, rms)), check.names = FALSE)
    }))
  }))
  cat("RMSLE of the clay (the pedons started by layer); measured loss of the grains -0.046 (-0.155 to 0.067)\n")
  print(out, digits = 3, row.names = FALSE)
}

# After the tests: the loss of the grains in the training pedons and in those
# left out, and what is behind it on the latter
if (part == "where") {
  g <- readRDS("dev/output/m5r_grains.rds")$obs
  g <- g[order(g$i, g$top), ]
  ends <- g[!duplicated(g$i) | !duplicated(g$i, fromLast = TRUE), ]
  ends <- ends[stats::ave(ends$top, ends$i, FUN = function(x) diff(range(x))) >= 40, ]
  id <- unique(ends$i)
  p <- d$pedons[id, ]
  ends$profile <- match(ends$i, id)
  odd <- function(x) x[c(TRUE, FALSE)] - x[c(FALSE, TRUE)]
  measured <- odd(log(ends$weatherable))
  all <- c(reference = "linear_cm14xtg", `grains, weight 1` = "linear_cm14xtgw", `grains, weight 10` = "linear_cm14xtgwh")
  say <- function(fit, age) {
    odd(log(pg_predict_dpl(fit, ends[, c("profile", "top", "bottom")], GRID, age = age, covariates = factors(p), initial_clay = p$clay0,
                           forcing = forcing_of(p), vars = "weatherable")$pred_weatherable))
  }
  out <- do.call(rbind, lapply(names(all), function(m) {
    x <- lapply(1:5, function(k) {
      fit <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, all[[m]]))$fit
      q <- fit$age_factor[p$age_group]
      age <- p$age_prior * ifelse(is.na(q), 1, q)
      z <- (as.matrix(factors(p)) - rep(fit$centre, each = nrow(p))) / rep(fit$scale, each = nrow(p))
      j <- match("kw", fit$learn)
      kw <- exp(fit$net$intercept[j] + drop(z %*% fit$net$W[, j]))
      data.frame(l = say(fit, age), kw = kw, age = age, held = p$fold == k)
    })
    own <- do.call(rbind, lapply(x, function(z) cbind(z[z$held, ], measured = measured[z$held])))
    data.frame(model = m, `training, mean` = mean(vapply(x, function(z) mean(z$l[!z$held]), 0)), `left out, mean` = mean(own$l), `left out, median` = stats::median(own$l),
               `most, 10 %` = stats::quantile(own$l, 0.1), rmse = rms(own$l - own$measured), rank = stats::cor(own$l, own$measured, method = "spearman"),
               kw = stats::median(own$kw), age_kyr = stats::median(own$age) / 1000, check.names = FALSE)
  }))
  cat("Loss of the grains (log) in", length(id), "pedons; measured mean", round(mean(measured), 3), ", median", round(stats::median(measured), 3),
      "; RMSE of no loss at all", round(rms(measured), 3), "\n")
  print(out, digits = 3, row.names = FALSE)
}
