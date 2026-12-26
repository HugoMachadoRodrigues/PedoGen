# Why the rates learned with the start by layer lose at Honcut, and what the
# old soils ask of the primary minerals (design.md, section 6.3 item 29).
# `sites` to `table` need no new fits: the saved fits of the reference (linear_cm14xtg) and of the
# start by layer (linear_cm14xtgr) are taken apart and put together again.
# Usage (from the package root, after dev/sci_layered_parent.R):
#   Rscript dev/sci_clay_rates.R sites
#     the dated soils in every fold, the rates there and the clay of the
#     column of the Honcut soils.
#   Rscript dev/sci_clay_rates.R swap
#     fold 1, which leaves Honcut out: each rate of one fit put in the other.
#   Rscript dev/sci_clay_rates.R stock <fold>
#     (the folds in parallel) more primary minerals weathering more slowly,
#     so that the clay formed by a young soil stays the same; and primary
#     minerals that change with depth. Writes dev/output/m5r_stock_<fold>.rds.
#   Rscript dev/sci_clay_rates.R table
#   Rscript dev/sci_clay_rates.R held <fold>
#     (after dev/m5r_run.R for linear_cm14xtgrp, the fits with the primary
#     minerals held at 650 kg m-3, and linear_cm14xtgrpf, with phi held at 3
#     m-1 too; the folds in parallel) both, and the first with
#     the mobility of the clay of the reference, or with one mobility for all
#     factors. Writes dev/output/m5r_held_<fold>.rds.
#   Rscript dev/sci_clay_rates.R confirm
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
options(width = 150)
d <- readRDS("dev/output/m5r_data.rds")
sites <- names(CHRONO_FOLD)
rms <- function(e) sqrt(mean(e[is.finite(e)]^2))
read <- function(k, m) readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, m))
show <- function(x, digits = 3) print(round(x, digits))
MOBILITY <- c("kd", "phi")
STOCK <- c(1, 1.5, 2, 3)
BY_LAYER <- c(-0.4, 0, 0.4)

chrono <- function(s) {
  ch <- prepare_chrono(s, max_depth = 200)
  list(ch = ch, p = chrono_pedons(ch, d))
}
# the dated soils of a site at their known ages, from the clay of their
# youngest soil
predict_site <- function(fit, x, vars = "clay") {
  pg_predict_dpl(fit, x$ch$obs[, c("profile", "top", "bottom", "soc", "clay")], GRID, age = x$ch$ages, covariates = factors(x$p),
                 initial_clay = x$p$clay0, forcing = forcing_of(x$p), vars = vars)
}
# fit `a` with the parameters `what` of fit `b`
swap <- function(a, b, what) {
  for (w in what) {
    j <- match(w, a$learn)
    i <- match(w, a$shared)
    if (!is.na(j)) {
      a$net$intercept[j] <- b$net$intercept[j]
      a$net$W[, j] <- b$net$W[, j]
    } else if (!is.na(i)) {
      a$net$shared[i] <- b$net$shared[i]
    } else {
      a$net[[w]] <- b$net[[w]]
    }
  }
  a
}
# `m` times the primary minerals at 1 / m of the weathering rate
stock <- function(fit, m) {
  j <- match("kw", fit$learn)
  fit$net$log_primary <- fit$net$log_primary + log(m)
  fit$net$intercept[j] <- fit$net$intercept[j] - log(m)
  fit
}
# values of a fit for the factors of a site
rates <- function(fit, p) {
  x <- (as.matrix(factors(p))[1, ] - fit$centre) / fit$scale
  v <- stats::setNames(exp(fit$net$intercept + drop(x %*% fit$net$W)), fit$learn)
  s <- stats::setNames(exp(fit$net$shared), fit$shared)
  if (!"phi" %in% fit$shared) s["phi"] <- as.numeric(fit$start$phi) # held
  c(v[c("kw", "kd", "D0")], s[c("zb", "phi")], primary = exp(fit$net$log_primary))
}

if (part == "sites") {
  x <- lapply(stats::setNames(nm = sites), chrono)
  fits <- lapply(c(reference = "linear_cm14xtg", refit = "linear_cm14xtgr"), function(m) lapply(1:5, function(k) read(k, m)$fit))
  for (n in names(fits)) {
    cat("\nClay (RMSLE) of the dated soils by fold,", n, "(* the fold that leaves the site out)\n")
    e <- vapply(x, function(z) vapply(fits[[n]], function(f) rms(log(predict_site(f, z)$pred_clay / z$ch$obs$clay)), 0), numeric(5))
    out <- matrix(sprintf("%.3f%s", e, ifelse(outer(1:5, CHRONO_FOLD, "=="), "*", " ")), 5, dimnames = list(paste("fold", 1:5), sites))
    print(out, quote = FALSE)
  }
  h <- x$Honcut
  o <- h$ch$obs
  age <- h$ch$ages[o$profile]
  mid <- cut((o$top + o$bottom) / 2, c(0, 50, 100, 200))
  cat("\nHoncut, fold 1: bias of the clay (log predicted less log measured) by age and depth\n")
  for (n in names(fits)) {
    e <- log(predict_site(fits[[n]][[1]], h)$pred_clay / o$clay)
    cat(n, "\n")
    show(tapply(e, list(mid, age), mean, na.rm = TRUE), 2)
  }
  cat("\nRates at Honcut by fold\n")
  for (n in names(fits)) {
    cat(n, "\n")
    print(signif(t(vapply(fits[[n]], rates, numeric(6), p = h$p)), 3))
  }
  cat("\nClay of 0-200 cm at Honcut (kg m-2): measured, and simulated by fold\n")
  a <- sort(unique(h$ch$ages))
  column <- function(f) {
    p <- h$p[rep(1, length(a)), ]
    q <- pg_predict_dpl(f, data.frame(profile = seq_along(a), top = 0, bottom = 200), GRID, age = a, covariates = factors(p),
                        initial_clay = p$clay0, forcing = forcing_of(p), vars = "clay")
    2 * q$pred_clay
  }
  w <- o$bottom - o$top
  measured <- vapply(a, function(z) 2 * stats::weighted.mean(o$clay[age == z], w[age == z], na.rm = TRUE), 0)
  y <- rbind(measured, do.call(rbind, lapply(fits$reference, column)), do.call(rbind, lapply(fits$refit, column)))
  dimnames(y) <- list(c("measured", paste("reference", 1:5), paste("refit", 1:5)), a)
  show(y, 0)
}

if (part == "swap") {
  h <- chrono("Honcut")
  old <- h$ch$ages[h$ch$obs$profile] == max(h$ch$ages)
  a <- read(1, "linear_cm14xtg")$fit
  b <- read(1, "linear_cm14xtgr")$fit
  score <- function(f) {
    e <- log(predict_site(f, h)$pred_clay / h$ch$obs$clay)
    c(all = rms(e), oldest = rms(e[old]), others = rms(e[!old]))
  }
  sets <- list(weathering = "kw", primary = "log_primary", start = "log_clay", mobility = "kd", filter = "phi", mixing = c("D0", "zb"),
               `mobility and filter` = MOBILITY, `weathering, primary and start` = c("kw", "log_primary", "log_clay"))
  cat("Honcut, fold 1, clay (RMSLE); oldest: the soils of 1.6 Myr\n")
  show(rbind(reference = score(a), refit = score(b)))
  cat("\nThe refit with these of the reference\n")
  show(t(vapply(sets, function(w) score(swap(b, a, w)), numeric(3))))
  cat("\nThe reference with these of the refit\n")
  show(t(vapply(sets, function(w) score(swap(a, b, w)), numeric(3))))
}

# pg_predict_dpl() with the primary minerals of each layer multiplied by
# `times` (profiles x layers)
predict_layers <- function(fit, obs, age, p, clay0, times) {
  B <- length(age)
  X <- dpl_tensor(sweep(sweep(as.matrix(factors(p)), 2, fit$centre), 2, fit$scale, "/"))
  net <- lapply(fit$net, dpl_tensor)
  params <- dpl_params(net, do.call(pg_params, c(fit$start, list(B = 1L))), fit$learn, fit$shared, X, seq_len(B), fit$climate,
                       transform = fit_transforms(c(fit$learn, fit$shared), fit$transform, legacy = TRUE))
  state <- dpl_state(net, dpl_start_clay(clay0, B, GRID) * torch::torch_exp(net$log_clay), GRID, B)
  state$P <- state$P * dpl_tensor(times)
  sim <- pg_simulate(params, GRID, years = dpl_tensor(age), steps = fit$steps, forcing = forcing_of(p), state = state,
                     processes = fit$processes)
  probe <- obs[, c("profile", "top", "bottom")]
  probe$clay <- 1
  as.numeric(torch::as_array(pg_observe(sim, pg_obs_design(probe, GRID), "clay")$clay$detach()))
}

if (part == "stock") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  tex <- readRDS("dev/output/m5r_texture.rds")
  stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
  d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
  ref <- read(k, "linear_cm14xtg")
  a <- ref$fit
  b <- read(k, "linear_cm14xtgr")$fit
  fits <- list(reference = a, refit = b, mixed = swap(b, a, MOBILITY))
  pedons <- function(set, i, stocks, layers) {
    s <- subset_pedons(d, i)
    clay0 <- start_by_layer(s$pedons$clay0, s$obs, s$obs$ratio, 0.4)
    age <- function(f) {
      q <- f$age_factor[s$pedons$age_group]
      s$pedons$age_prior * ifelse(is.na(q), 1, q)
    }
    out <- data.frame(set = set, fold = k, i = i[s$obs$profile], s$obs[, c("top", "bottom", "soc", "clay")])
    for (n in names(fits)) for (m in stocks) {
      q <- pg_predict_dpl(stock(fits[[n]], m), s$obs, GRID, age = age(fits[[n]]), covariates = factors(s$pedons),
                          initial_clay = clay0, forcing = forcing_of(s$pedons))
      out[[paste("clay", n, m)]] <- q$pred_clay
      out[[paste("soc", n, m)]] <- q$pred_soc
    }
    for (b in layers) {
      times <- start_by_layer(rep(1, nrow(s$pedons)), s$obs, s$obs$ratio, b, most = 3)
      out[[paste("clay layers", b)]] <- predict_layers(fits$mixed, s$obs, age(fits$mixed), s$pedons, clay0, times)
    }
    out
  }
  held <- pedons("held out", which(d$pedons$fold == k), STOCK, BY_LAYER)
  stopifnot(isTRUE(all.equal(held[["clay layers 0"]], held[["clay mixed 1"]])))
  train <- pedons("training", match(ref$train[seq_len(ref$n_kssl)], d$pedons$pedon_key), 1, BY_LAYER)
  dated <- do.call(rbind, lapply(sites, function(s) {
    x <- chrono(s)
    o <- x$ch$obs
    out <- data.frame(site = s, fold = k, out = CHRONO_FOLD[[s]] == k, profile = o$profile, age = x$ch$ages[o$profile], o[, c("top", "bottom", "soc", "clay")])
    for (n in names(fits)) for (m in STOCK) {
      q <- predict_site(stock(fits[[n]], m), x, c("soc", "clay"))
      out[[paste("clay", n, m)]] <- q$pred_clay
      out[[paste("soc", n, m)]] <- q$pred_soc
    }
    out
  }))
  saveRDS(list(held = held, train = train, dated = dated, primary = vapply(fits, function(f) exp(f$net$log_primary), 0)),
          sprintf("dev/output/m5r_stock_%d.rds", k))
}

if (part == "table") {
  r <- lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_stock_%d.rds", k)))
  held <- do.call(rbind, lapply(r, `[[`, "held"))
  train <- do.call(rbind, lapply(r, `[[`, "train"))
  dated <- do.call(rbind, lapply(r, `[[`, "dated"))
  what <- c(outer(STOCK, c("reference", "refit", "mixed"), function(m, n) paste(n, m)))
  err <- function(z, v, n) sapply(n, function(a) log(z[[paste(v, a)]] / z[[v]]))
  score <- function(e) apply(e, 2, rms)
  block <- split(seq_len(nrow(held)), d$pedons$block[held$i])
  set.seed(1)
  draws <- lapply(1:1000, function(q) unlist(block[sample.int(length(block), replace = TRUE)]))
  interval <- function(s, i, j) sprintf("%+.3f (%+.3f to %+.3f)", s$x[i] - s$x[j], stats::quantile(s$b[i, ] - s$b[j, ], 0.025), stats::quantile(s$b[i, ] - s$b[j, ], 0.975))
  # the scores `x` of all columns of `e`, and those of the resamplings
  boot <- function(e, x, f) list(x = x, b = f(e))
  cat("Primary minerals at the start (kg m-3) by fold\n")
  show(t(vapply(r, `[[`, numeric(3), "primary")), 0)
  cat("\nTraining pedons, clay started by layer (RMSLE): the mobility of the refit is not one the pedons ask for\n")
  e <- err(train, "clay", c("reference 1", "refit 1", "mixed 1"))
  show(rbind(t(vapply(1:5, function(k) score(e[train$fold == k, ]), numeric(3))), all = score(e)))
  cat("\nPrimary minerals by layer, times exp(b (r - r_deep)), on `mixed` (RMSLE of the clay)\n")
  for (s in c("train", "held")) {
    z <- get(s)
    e <- err(z, "clay", paste("layers", BY_LAYER))
    cat(s, "\n")
    show(rbind(t(vapply(1:5, function(k) score(e[z$fold == k, ]), numeric(length(BY_LAYER)))), all = score(e)))
  }
  cat("\nm times the primary minerals at 1 / m of the rate. Space: the held-out pedons, all horizons (difference from the\nreference, 95 % bootstrap over the blocks). Time: mean of the sites, each in the fold that leaves it out (over the profiles)\n")
  left <- dated[dated$out, ]
  key <- split(seq_len(nrow(left)), paste(left$site, left$profile))
  at <- sub(" [0-9]+$", "", names(key))
  mean_site <- function(e, j) rowMeans(vapply(split(j, left$site[j]), function(q) score(e[q, , drop = FALSE]), numeric(ncol(e))))
  picks <- lapply(1:1000, function(q) unlist(lapply(split(seq_along(key), at), function(u) unlist(key[u[sample.int(length(u), replace = TRUE)]]))))
  for (v in c("clay", "soc")) {
    e <- err(held, v, what)
    s <- boot(e, score(e), function(e) vapply(draws, function(j) score(e[j, ]), numeric(ncol(e))))
    et <- err(left, v, what)
    st <- boot(et, mean_site(et, seq_len(nrow(et))), function(e) vapply(picks, function(j) mean_site(e, j), numeric(ncol(e))))
    by <- vapply(split(seq_len(nrow(et)), left$site), function(q) score(et[q, ]), numeric(ncol(et)))
    cat("\n", v, "\n", sep = "")
    print(data.frame(rates = what, space = round(s$x, 3), bias = round(colMeans(replace(e, !is.finite(e), NA), na.rm = TRUE), 3),
                     `space, difference` = vapply(seq_along(what), function(i) interval(s, i, 1), ""), round(by, 3), time = round(st$x, 3),
                     `time, difference` = vapply(seq_along(what), function(i) interval(st, i, 1), ""), check.names = FALSE), row.names = FALSE)
  }
  cat("\nm chosen for each fold on the dated soils in its training set, and the score of the sites it leaves out (clay)\n")
  for (n in c("reference", "refit", "mixed")) {
    a <- paste(n, STOCK)
    e <- err(dated, "clay", a)
    m <- vapply(1:5, function(k) {
      j <- which(!dated$out & dated$fold == k)
      which.min(rowMeans(vapply(split(j, dated$site[j]), function(q) score(e[q, ]), numeric(length(a)))))
    }, 1L)
    x <- vapply(sites, function(s) rms(e[dated$out & dated$site == s, m[CHRONO_FOLD[[s]]]]), 0)
    h <- err(held, "clay", a)
    cat(n, ": m =", STOCK[m], "| left out", sprintf("%s %.3f,", sites, x), "mean", sprintf("%.3f", mean(x)), "| space",
        sprintf("%.3f", rms(h[cbind(seq_len(nrow(h)), m[held$fold])])), "\n")
  }
}

if (part == "held") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  tex <- readRDS("dev/output/m5r_texture.rds")
  stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
  d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
  a <- read(k, "linear_cm14xtg")$fit
  b <- read(k, "linear_cm14xtgr")$fit
  f <- read(k, "linear_cm14xtgrp")$fit
  # the same mobility whatever the factors: that of the mean training profile
  one <- function(fit) {
    fit$net$W[, match("kd", fit$learn)] <- 0
    fit
  }
  fits <- list(reference = a, `reference, one kd` = one(a), refit = b, `refit, one kd` = one(b), held = f, `held, kd of the reference` = swap(f, a, "kd"),
               `held, phi of the reference` = swap(f, a, "phi"), `held, both` = swap(f, a, MOBILITY), `held, one kd` = one(f),
               `held, one kd, phi of the reference` = swap(one(f), a, "phi"),
               `held with phi` = read(k, "linear_cm14xtgrpf")$fit)
  i <- which(d$pedons$fold == k)
  s <- subset_pedons(d, i)
  clay0 <- start_by_layer(s$pedons$clay0, s$obs, s$obs$ratio, 0.4)
  space <- data.frame(fold = k, i = i[s$obs$profile], s$obs[, c("top", "bottom", "clay")])
  for (n in names(fits)) {
    q <- fits[[n]]$age_factor[s$pedons$age_group]
    space[[n]] <- pg_predict_dpl(fits[[n]], s$obs, GRID, age = s$pedons$age_prior * ifelse(is.na(q), 1, q), covariates = factors(s$pedons),
                                 initial_clay = clay0, forcing = forcing_of(s$pedons), vars = "clay")$pred_clay
  }
  time <- do.call(rbind, lapply(sites, function(s) {
    x <- chrono(s)
    o <- x$ch$obs
    out <- data.frame(site = s, fold = k, out = CHRONO_FOLD[[s]] == k, profile = o$profile, age = x$ch$ages[o$profile], o[, c("top", "bottom", "clay")])
    for (n in names(fits)) out[[n]] <- predict_site(fits[[n]], x)$pred_clay
    out
  }))
  p <- lapply(stats::setNames(nm = sites), function(s) chrono(s)$p)
  at <- do.call(rbind, lapply(sites, function(s) do.call(rbind, lapply(c("reference", "refit", "held", "held with phi"), function(n) {
    data.frame(site = s, fold = k, out = CHRONO_FOLD[[s]] == k, rates = n, t(rates(fits[[n]], p[[s]])))
  }))))
  saveRDS(list(space = space, time = time, at = at, names = names(fits)), sprintf("dev/output/m5r_held_%d.rds", k))
}

if (part == "confirm") {
  r <- lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_held_%d.rds", k)))
  space <- do.call(rbind, lapply(r, `[[`, "space"))
  time <- do.call(rbind, lapply(r, `[[`, "time"))
  at <- do.call(rbind, lapply(r, `[[`, "at"))
  n <- r[[1]]$names
  err <- function(z) sapply(n, function(a) log(z[[a]] / z$clay))
  score <- function(e) apply(e, 2, rms)
  cat("Rates at each site in the fold that leaves it out\n")
  print(at[at$out, setdiff(names(at), c("fold", "out"))], digits = 3, row.names = FALSE)
  cat("\nHoncut in every fold (* left out), clay (RMSLE)\n")
  e <- err(time)
  j <- time$site == "Honcut"
  show(t(vapply(1:5, function(k) score(e[j & time$fold == k, ]), numeric(length(n))))[, c("reference", "refit", "held", "held with phi")])
  left <- which(time$out)
  by <- vapply(split(left, time$site[left]), function(q) score(e[q, ]), numeric(length(n)))
  mean_site <- function(j) rowMeans(vapply(split(j, time$site[j]), function(q) score(e[q, ]), numeric(length(n))))
  key <- split(left, paste(time$site, time$profile)[left])
  site <- sub(" [0-9]+$", "", names(key))
  set.seed(1)
  bt <- replicate(1000, mean_site(unlist(lapply(split(seq_along(key), site), function(u) unlist(key[u[sample.int(length(u), replace = TRUE)]])))))
  es <- err(space)
  block <- split(seq_len(nrow(space)), d$pedons$block[space$i])
  bs <- replicate(1000, score(es[unlist(block[sample.int(length(block), replace = TRUE)]), ]))
  ci <- function(x, b) sprintf("%+.3f (%+.3f to %+.3f)", x - x[1], apply(b - rep(b[1, ], each = length(n)), 1, stats::quantile, 0.025),
                               apply(b - rep(b[1, ], each = length(n)), 1, stats::quantile, 0.975))
  x <- score(es)
  y <- mean_site(left)
  cat("\nClay (RMSLE): the held-out pedons, all horizons, started by layer, and the sites in the fold that leaves them out;\n")
  cat("differences from the reference with the 95 % bootstrap over the blocks and over the profiles\n")
  print(data.frame(rates = n, space = round(x, 3), `space, difference` = ci(x, bs), round(by, 3), time = round(y, 3),
                   `time, difference` = ci(y, bt), check.names = FALSE), row.names = FALSE)
}
