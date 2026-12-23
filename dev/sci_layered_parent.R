# A parent material that changes with depth (design.md, section 6.3 item 26).
# Every fit starts a pedon from one clay for the whole column, that of its
# deepest horizon, and predicts the layered sediments worst
# (dev/sci_parent_texture.R layers). Silt and sand change slowly, so the
# silt-to-sand ratio of each horizon tells how its sediment differs from the
# deepest one: the clay of a layer starts from that of the deepest horizon
# times exp(b (r - r_deep)), r the log ratio (start_by_layer()).
# Usage (from the package root, after dev/sci_parent_texture.R data):
#   Rscript dev/sci_layered_parent.R slope
#     how the clay follows the ratio within the profiles, by landform and by
#     how layered they are.
#   Rscript dev/sci_layered_parent.R predict <fold> <model>
#     the held-out pedons, the training pedons and the dated soils at the
#     fitted rates for several b; the folds in parallel. Writes
#     dev/output/m5r_layered_<fold>_<model>.rds.
#   Rscript dev/sci_layered_parent.R table <model>
#   Rscript dev/sci_layered_parent.R refit
#     (after predict for linear_cm14xtg and linear_cm14xtgr) what the start by
#     layer gains at the same rates, and what the rates learned with it add.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
options(width = 140)
show <- function(x) print(x, digits = 3, row.names = FALSE)
d <- readRDS("dev/output/m5r_data.rds")
tex <- readRDS("dev/output/m5r_texture.rds")
stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
B <- c(0, 0.2, 0.4, 0.6, 0.8)
change <- texture_change(d, tex)
third <- cut(change, stats::quantile(change, 0:3 / 3), c("uniform", "middle", "layered"), include.lowest = TRUE)
rms <- function(e) sqrt(mean(e^2))
# Predictions of the horizons `te` (rows of d$obs) by the random forest of
# dev/m5r_baselines.R learned on the horizons `tr`; `with`: also given the
# ratio of each horizon and its difference from the deepest one.
deep_ratio <- vapply(split(d$obs, factor(d$obs$profile, seq_len(nrow(d$pedons)))), function(z) z$ratio[which.max(z$top)], 0)
forest <- function(tr, te, v, with) {
  tab <- function(j) {
    z <- d$obs[j, ]
    q <- d$pedons[z$profile, ]
    x <- data.frame(mid = (z$top + z$bottom) / 2, factors(q), log_clay0 = log(q$clay0), log_age = log(q$age_prior))
    if (with) {
      known <- function(r) ifelse(is.finite(r), r, 0)
      x$ratio <- known(z$ratio)
      x$from_deep <- known(z$ratio - deep_ratio[z$profile])
    }
    x
  }
  x <- tab(tr)
  y <- log(d$obs[[v]][tr])
  ok <- stats::complete.cases(x) & is.finite(y)
  rf <- ranger::ranger(x = x[ok, ], y = y[ok], num.trees = 500, seed = 1, num.threads = 1)
  exp(stats::predict(rf, tab(te), num.threads = 1)$predictions)
}

if (part == "slope") {
  row <- function(label, i) {
    o <- d$obs[d$obs$profile %in% i, ]
    w <- within_slope(o)
    q <- lapply(split(seq_along(w$profile), w$profile), identity)
    block <- split(names(q), d$pedons$block[as.integer(names(q))])
    X <- as.matrix(w$z[, c("ratio", "mid", "mid2")])
    # cross-products by block: a bootstrap over the blocks sums them
    cp <- lapply(block, function(v) { j <- unlist(q[v]); list(A = crossprod(X[j, , drop = FALSE]), b = crossprod(X[j, , drop = FALSE], w$z$y[j])) })
    set.seed(1)
    bt <- replicate(1000, {
      s <- sample.int(length(cp), replace = TRUE)
      solve(Reduce(`+`, lapply(cp[s], `[[`, "A")), Reduce(`+`, lapply(cp[s], `[[`, "b")))[1]
    })
    ci <- stats::quantile(bt, c(0.025, 0.975))
    data.frame(pedons = label, n = length(q), horizons = length(w$profile), slope = w$b, low = ci[[1]], high = ci[[2]], r = w$r)
  }
  g <- d$pedons$age_group
  all <- seq_along(g)
  cat("Log clay (kg m-3) on the log silt-to-sand ratio within the profiles, at equal depth; 95 % bootstrap over the blocks\n")
  show(rbind(row("all", all), row("flood plain, fan, dune", which(g %in% YOUNG_LANDFORMS)), row("flood plain", which(g == "flood plain")),
             row("prior of 50 kyr or more", which(d$pedons$age_prior >= 5e4)),
             do.call(rbind, lapply(levels(third), function(a) row(a, which(third == a))))))
  cat("\nDated chronosequences, all soils of a site\n")
  show(do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    h <- usgs1590_horizons
    j <- match(paste(ch$obs$profile_id, ch$obs$top), paste(h$profile_id, h$top))
    ch$obs$ratio <- log_silt_sand(h$silt_pct[j], h$sand_pct[j])
    w <- within_slope(ch$obs)
    data.frame(site = s, soils = length(ch$ages), horizons = length(w$profile), slope = w$b, r = w$r)
  })))
}

if (part == "predict") {
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  o <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", fold, model))
  fit <- o$fit
  stopifnot(is.null(fit$clay0), !is.null(fit$age_factor))
  train <- match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
  # at the age of the group, as a new pedon
  run <- function(i, set) {
    s <- subset_pedons(d, i)
    f <- fit$age_factor[s$pedons$age_group]
    age <- s$pedons$age_prior * ifelse(is.na(f), 1, f)
    deep <- deepest_clay(s$obs)
    out <- data.frame(set = set, fold = fold, i = i[s$obs$profile], s$obs[, c("top", "bottom", "soc", "clay", "ratio")],
                      last = paste(s$obs$profile, s$obs$top) %in% paste(deep$profile, deep$top))
    for (b in B) {
      p <- pg_predict_dpl(fit, s$obs, GRID, age = age, covariates = factors(s$pedons),
                          initial_clay = start_by_layer(s$pedons$clay0, s$obs, s$obs$ratio, b), forcing = forcing_of(s$pedons))
      out[[paste0("soc_", b)]] <- p$pred_soc
      out[[paste0("clay_", b)]] <- p$pred_clay
    }
    out
  }
  # the dated soils this fit leaves out, from the clay of their youngest soil
  dated <- do.call(rbind, lapply(names(CHRONO_FOLD)[CHRONO_FOLD == fold], function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    h <- usgs1590_horizons
    j <- match(paste(ch$obs$profile_id, ch$obs$top), paste(h$profile_id, h$top))
    p <- chrono_pedons(ch, d)
    obs <- ch$obs
    obs$ratio <- log_silt_sand(h$silt_pct[j], h$sand_pct[j])
    out <- data.frame(site = s, i = obs$profile, age = ch$ages[obs$profile], obs[, c("top", "bottom", "soc", "clay", "ratio")])
    for (b in B) {
      q <- pg_predict_dpl(fit, obs, GRID, age = ch$ages, covariates = factors(p),
                          initial_clay = start_by_layer(p$clay0, obs, obs$ratio, b), forcing = forcing_of(p))
      out[[paste0("soc_", b)]] <- q$pred_soc
      out[[paste0("clay_", b)]] <- q$pred_clay
    }
    out
  }))
  te <- run(which(d$pedons$fold == fold), "held out")
  tr <- run(train, "training")
  slope <- within_slope(d$obs[d$obs$profile %in% train[d$pedons$age_group[train] %in% YOUNG_LANDFORMS], ])$b
  saveRDS(list(held_out = te, training = tr, dated = dated, slope = slope), sprintf("dev/output/m5r_layered_%d_%s.rds", fold, model))
}

if (part == "table") {
  model <- commandArgs(trailingOnly = TRUE)[2]
  r <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_layered_%d_%s.rds", f, model)))
  log_err <- function(z, a) {
    v <- sub("_.*", "", a) # the variable, before the first underscore
    e <- log(z[[a]]) - log(z[[v]])
    replace(e, !is.finite(e), NA)
  }
  by_fold <- function(z, a, keep) mean(vapply(split(seq_len(nrow(z)), z$fold), function(j) rms(stats::na.omit(log_err(z, a)[j][keep[j]])), 0))
  tr <- do.call(rbind, lapply(r, `[[`, "training"))
  te <- do.call(rbind, lapply(r, `[[`, "held_out"))
  cat("Slope within the young training pedons, by fold:", format(vapply(r, `[[`, 0, "slope"), digits = 2), "\n")
  cat("Training pedons at the age of their group, clay without the deepest horizon, RMSLE by fold and b\n")
  show(do.call(rbind, lapply(B, function(b) data.frame(b = b, t(vapply(1:5, function(f) rms(stats::na.omit(log_err(tr, paste0("clay_", b))[!tr$last & tr$fold == f])), 0))))))
  # the forest on the 600 pedons of the fit, and on all those out of the fold
  # (rows in the order of subset_pedons())
  te$row <- unlist(lapply(1:5, function(f) {
    j <- which(d$pedons$fold[d$obs$profile] == f)
    j[order(d$obs$profile[j], d$obs$top[j])]
  }))
  stopifnot(identical(d$obs$clay[te$row], te$clay), identical(d$obs$profile[te$row], te$i))
  jobs <- expand.grid(fold = 1:5, v = c("clay", "soc"), set = c("600", "all"), with = c(FALSE, TRUE), stringsAsFactors = FALSE)
  fitted <- parallel::mclapply(seq_len(nrow(jobs)), function(q) {
    z <- jobs[q, ]
    use <- if (z$set == "600") unique(tr$i[tr$fold == z$fold]) else which(d$pedons$fold != z$fold)
    forest(which(d$obs$profile %in% use), te$row[te$fold == z$fold], z$v, z$with)
  }, mc.cores = 4)
  for (q in seq_len(nrow(jobs))) {
    te[[paste0(jobs$v[q], "_forest ", jobs$set[q], if (jobs$with[q]) " + ratio")]][te$fold == jobs$fold[q]] <- fitted[[q]]
  }
  block <- split(seq_len(nrow(te)), d$pedons$block[te$i])
  set.seed(1)
  draws <- lapply(1:1000, function(q) unlist(block[sample.int(length(block), replace = TRUE)]))
  what <- c(B, "forest 600", "forest all", "forest 600 + ratio", "forest all + ratio")
  for (v in c("clay", "soc")) {
    cat("\nHeld-out pedons,", v, "(RMSLE, mean of the folds; difference from b = 0 over all horizons, with the 95 % bootstrap over the blocks)\n")
    ref <- log_err(te, paste0(v, "_0"))
    show(do.call(rbind, lapply(what, function(a) {
      e <- log_err(te, paste0(v, "_", a))
      ok <- is.finite(e) & is.finite(ref)
      dif <- function(j) rms(e[j][ok[j]]) - rms(ref[j][ok[j]])
      ci <- stats::quantile(vapply(draws, dif, 0), c(0.025, 0.975))
      k <- function(w) by_fold(te, paste0(v, "_", a), w)
      data.frame(start = if (a %in% B) paste("b =", a) else a, all = k(rep(TRUE, nrow(te))), not_deepest = k(!te$last),
                 uniform = k(!te$last & third[te$i] == "uniform"), middle = k(!te$last & third[te$i] == "middle"),
                 layered = k(!te$last & third[te$i] == "layered"), difference = dif(seq_len(nrow(te))), low = ci[[1]], high = ci[[2]],
                 bias = mean(e, na.rm = TRUE))
    })))
  }
  dated <- do.call(rbind, lapply(r, `[[`, "dated"))
  cat("\nDated chronosequences left out of the fit: RMSLE by site\n")
  show(do.call(rbind, lapply(c("clay", "soc"), function(v) do.call(rbind, lapply(B, function(b) {
    e <- log_err(dated, paste0(v, "_", b))
    x <- tapply(e, dated$site, function(q) rms(stats::na.omit(q)))
    data.frame(var = v, b = b, t(x), mean = mean(x))
  })))))
}

if (part == "refit") {
  # the gain of the start by layer against that of the rates learned with it
  # (linear_cm14xtgr of dev/m5r_run.R), all at b = 0.4, the slope of the data
  read <- function(m) lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_layered_%d_%s.rds", f, m)))
  a <- read("linear_cm14xtg")
  b <- read("linear_cm14xtgr")
  te <- do.call(rbind, lapply(a, `[[`, "held_out"))
  tr <- do.call(rbind, lapply(b, `[[`, "held_out"))
  stopifnot(identical(te$i, tr$i), identical(te$top, tr$top))
  block <- split(seq_len(nrow(te)), d$pedons$block[te$i])
  set.seed(1)
  draws <- lapply(1:1000, function(q) unlist(block[sample.int(length(block), replace = TRUE)]))
  cat("Held-out pedons, RMSLE over all horizons (95 % bootstrap over the blocks)\n")
  show(do.call(rbind, lapply(c("clay", "soc"), function(v) {
    e <- log(cbind(te[[paste0(v, "_0")]], te[[paste0(v, "_0.4")]], tr[[paste0(v, "_0.4")]]) / te[[v]])
    ok <- which(rowSums(!is.finite(e)) == 0)
    keep <- seq_len(nrow(e)) %in% ok
    score <- function(j) apply(e[j[keep[j]], ], 2, rms)
    x <- score(ok)
    s <- vapply(draws, score, numeric(3))
    row <- function(what, p, q) {
      ci <- stats::quantile(s[q, ] - s[p, ], c(0.025, 0.975))
      data.frame(var = v, step = what, from = x[p], to = x[q], difference = x[q] - x[p], low = ci[[1]], high = ci[[2]])
    }
    rbind(row("start by layer, same rates", 1, 2), row("rates learned with it", 2, 3))
  })))
  cat("\nDated soils left out of the fit, RMSLE of the clay by site: one start for the column (0) or by layer (0.4)\n")
  show(do.call(rbind, lapply(list(linear_cm14xtg = a, linear_cm14xtgr = b), function(r) {
    z <- do.call(rbind, lapply(r, `[[`, "dated"))
    do.call(rbind, lapply(c("0", "0.4"), function(k) {
      e <- log(z[[paste0("clay_", k)]] / z$clay)
      x <- tapply(e, z$site, function(q) rms(q[is.finite(q)]))
      data.frame(rates = if (identical(r, a)) "linear_cm14xtg" else "linear_cm14xtgr", start = k, t(x), mean = mean(x))
    }))
  })))
}
