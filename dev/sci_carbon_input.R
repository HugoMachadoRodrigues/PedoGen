# Does the carbon input differ between pedons in a way the climate does not
# tell? (design.md, section 6.3 item 40). The reference (linear_cm14xtg) has
# one input for all pedons. An input that follows the rain or is learned from
# the factors gains nothing (sections 9 and 31 of m5-regional-results.md).
# What the vegetation and the use of the land do to it has not been looked at.
# No fit is made.
#
# Written on 2026-12-29 before any of the results was seen:
# 1. One factor by pedon (`factor`). An input `a` times larger gives about `a`
#    times the carbon at every depth (`response` measures it in the model). So
#    the error of a pedon above 30 cm must carry over to its horizons below,
#    with a slope near one. Held if the slope, once the noise of the topsoil
#    error is allowed for, is above 0.5 with its interval, and the topsoil error
#    corrects the horizons below (coefficient learned on the other folds;
#    interval of the difference in RMSLE below zero).
# 2. What tells the factor (`witness`). Known for the pedons and not used by
#    any fit: a ploughed layer (Ap), litter sampled on top (O), a national
#    forest, and the land resource area (MLRA). Each corrects the error of the
#    model by one factor for the whole profile, learned on the other folds,
#    against a correction by depth alone; and each is added to the predictors of
#    the random forest. It is taken to the fits if both are better with their
#    intervals below zero and the first by more than 1 % of the error.
# After the first results: the forest draws 3 of its predictors at each split
# up to 15 of them and 4 from 16 on (the default of ranger), which alone
# changes its error, so that all the forests are compared at 4 (`witness`); the
# carry-over by depth is set beside that of the model (`carry`).
# The ratio of carbon to nitrogen is read beside them: it is measured on the
# same sample as the carbon, so it can tell a cause and not predict.
# Usage (from the package root, after dev/m5r_baselines.R and the
# linear_cm14xtg fits): Rscript dev/sci_carbon_input.R <part>
#   data: the witnesses from the cached KSSL snapshot (labtaxa); writes
#     dev/output/m5r_input_witness.rds.
#   response, factor, witness, then carry; topsoil <fold> in parallel, then
#   topsoiltable; package <fold> in parallel, then packagetable: the same with
#   pg_topsoil_input(), and its defaults (each a minute or less).
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
options(width = 150)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
WITNESS <- "dev/output/m5r_input_witness.rds"

if (part == "data") {
  x <- labtaxa::load_labtaxa()
  s <- aqp::site(x)
  s <- s[match(d$pedons$pedon_key, s$pedon_key), ]
  h <- aqp::horizons(x)
  h <- h[h$pedon_key %in% d$pedons$pedon_key, ]
  name <- gsub("^[0-9^]+", "", h$hzn_desgn)
  has <- function(k) as.numeric(d$pedons$pedon_key %in% h$pedon_key[which(k)])
  h$row <- seq_len(nrow(h))
  o <- d$obs[, c("profile", "top", "bottom", "clay_total")]
  o$pedon_key <- d$pedons$pedon_key[o$profile]
  m <- snapshot_rows(o, h[!is.na(h$clay_total), ])
  cn <- suppressWarnings(as.numeric(h$carbon_to_nitrogen_ratio[!is.na(h$clay_total)][m]))
  out <- list(pedons = data.frame(ploughed = has(grepl("^A[a-z]*p", name)), litter = has(grepl("^O", name)),
                                  national_forest = as.numeric(!is.na(s$nforest_key) & s$nforest_key > 0), mlra = as.character(s$mlra_key)),
              cn = cn)
  saveRDS(out, WITNESS)
  print(colSums(out$pedons[, 1:3]))
  cat("MLRA known:", sum(!is.na(out$pedons$mlra)), "pedons,", length(unique(stats::na.omit(out$pedons$mlra))), "areas; C:N of", sum(is.finite(cn)), "horizons\n")
  print(with(out$pedons, table(ploughed, litter)))
  quit(save = "no")
}

# error of the held-out horizons (log): measured less predicted
base <- readRDS("dev/output/m5r_baselines.rds")
e <- do.call(rbind, lapply(1:5, function(f) {
  j <- which(d$pedons$fold[d$obs$profile] == f)
  j <- j[order(d$obs$profile[j], d$obs$top[j])]
  q <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$pred
  b <- base[base$fold == f, ]
  stopifnot(identical(q$soc, d$obs$soc[j]), identical(b$soc, d$obs$soc[j]))
  y <- log(d$obs$soc[j])
  data.frame(fold = f, row = j, i = d$obs$profile[j], top = d$obs$top[j], mid = (d$obs$top[j] + d$obs$bottom[j]) / 2,
             y = y, model = y - log(q$pred_soc), forest = y - log(b$pred_forest_soc))
}))
e <- e[is.finite(e$y), ]
e$block <- d$pedons$block[e$i]
draws <- function(block, f, n = 500) {
  k <- split(seq_along(block), block)
  set.seed(1)
  replicate(n, f(unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE)))
}
ci <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
versus <- function(e1, e0, block) {
  b <- ci(draws(block, function(j) rms(e1[j]) - rms(e0[j])))
  data.frame(before = rms(e0), after = rms(e1), difference = rms(e1) - rms(e0), low = b[1], high = b[2])
}

if (part == "response") {
  # the held-out carbon of the model with the input 1.5 times as large
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
  r <- do.call(rbind, lapply(1:5, function(f) {
    fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$fit
    s <- subset_pedons(d, which(d$pedons$fold == f))
    g <- fit$age_factor[s$pedons$age_group]
    age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
    say <- function(a) {
      pg_predict_dpl(fit, s$obs[, c("profile", "top", "bottom")], GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0,
                     forcing = forcing_of(s$pedons), vars = "soc", fixed = list(I_tot = rep(0.3 * a, nrow(s$pedons))))$pred_soc
    }
    data.frame(i = which(d$pedons$fold == f)[s$obs$profile], top = s$obs$top, mid = (s$obs$top + s$obs$bottom) / 2, x = log(say(1.5) / say(1)) / log(1.5))
  }))
  saveRDS(r, "dev/output/m5r_input_response.rds")
  cat("Change of the log carbon by that of the log input: median, 5 and 95 % by depth (cm)\n")
  print(t(vapply(split(r$x, cut(r$mid, c(0, 10, 30, 60, 100, 200))), stats::quantile, numeric(3), c(0.5, 0.05, 0.95))), digits = 3)
}

if (part == "factor") {
  # error less its mean by depth band
  band <- cut(e$mid, c(0, 10, 30, 60, 100, 200))
  for (m in c("model", "forest")) {
    r <- e[[m]] - stats::ave(e[[m]], band)
    cat("\n", m, ": RMSLE", format(rms(e[[m]]), digits = 3), "; without the mean error of each pedon (a bound)", format(rms(r - stats::ave(r, e$i)), digits = 3), "\n")
    P <- sort(unique(e$i))
    mean_of <- function(k) as.numeric(tapply(r[k], factor(e$i[k], P), mean))
    n_of <- function(k) as.numeric(table(factor(e$i[k], P)))
    up <- e$mid <= 30
    low <- !up
    a <- mean_of(up)
    b <- mean_of(low)
    n <- n_of(up)
    # noise of the topsoil mean: the variance within the pedon over its horizons
    s2 <- sum((r[up] - stats::ave(r[up], e$i[up]))^2) / sum(pmax(n - 1, 0))
    ok <- is.finite(a) & is.finite(b)
    slope <- function(j) {
      j <- j[ok[j]]
      v <- stats::var(a[j])
      c(raw = stats::cov(a[j], b[j]) / v, allowing = stats::cov(a[j], b[j]) / (v - mean(s2 / n[j])), r = stats::cor(a[j], b[j]))
    }
    z <- slope(seq_along(P))
    B <- draws(d$pedons$block[P], slope)
    show(data.frame(what = c("slope", "slope, noise allowed for", "correlation"), value = z, low = apply(B, 1, ci)[1, ], high = apply(B, 1, ci)[2, ], row.names = NULL))
    # the topsoil error corrects each depth below
    f_of <- d$pedons$fold[P]
    k <- match(e$i, P)
    fix <- numeric(nrow(e))
    for (f in 1:5) {
      j <- low & e$fold != f & is.finite(a[k])
      cf <- stats::coef(stats::lm(r[j] ~ a[k][j]))
      w <- low & e$fold == f & is.finite(a[k])
      fix[w] <- cf[1] + cf[2] * a[k][w]
    }
    w <- low & is.finite(a[k])
    parts <- list("30-200" = w, "30-60" = w & e$mid <= 60, "60-100" = w & e$mid > 60 & e$mid <= 100, "100-200" = w & e$mid > 100)
    show(do.call(rbind, lapply(names(parts), function(v) {
      q <- parts[[v]]
      cbind(cm = v, versus(e[[m]][q] - fix[q], e[[m]][q], e$block[q]))
    })))
  }
}

if (part == "witness") {
  W <- readRDS(WITNESS)
  p <- W$pedons
  p$mlra[is.na(p$mlra)] <- "none"
  X <- p[e$i, ]
  D <- splines::ns(e$mid, 3)
  # one factor by profile: the witnesses as a regression, the areas as means
  # drawn to zero (variance between the areas from the training pedons)
  shift <- function(r, tr, use) {
    out <- numeric(length(r))
    k <- setdiff(use, "mlra")
    M <- cbind(1, D, as.matrix(X[, k, drop = FALSE]))
    cf <- stats::lm.fit(M[tr, , drop = FALSE], r[tr])$coefficients
    cf[is.na(cf)] <- 0
    out <- drop(M %*% cf)
    if ("mlra" %in% use) {
      q <- r - out
      pm <- tapply(q[tr], e$i[tr], mean)
      a <- p$mlra[as.integer(names(pm))]
      n <- table(a)
      within <- sum((pm - stats::ave(pm, a))^2) / (length(pm) - length(n))
      mu <- tapply(pm, a, mean)
      between <- max(stats::var(mu) - mean(within / n), 0)
      u <- mu * between / (between + within / as.numeric(n[names(mu)]))
      g <- u[X$mlra]
      out <- out + ifelse(is.na(g), 0, g)
    }
    out
  }
  SETS <- list(ploughed = "ploughed", litter = "litter", `national forest` = "national_forest", MLRA = "mlra",
               `first three` = c("ploughed", "litter", "national_forest"), all = c("ploughed", "litter", "national_forest", "mlra"))
  held <- function(r, use) {
    out <- numeric(length(r))
    for (f in 1:5) {
      w <- e$fold == f
      out[w] <- shift(r, !w, use)[w]
    }
    r - out
  }
  cat("1. One factor by profile, learned on the other folds, against a correction by depth alone (RMSLE of the held-out SOC)\n")
  for (m in c("model", "forest")) {
    zero <- held(e[[m]], character(0))
    show(do.call(rbind, lapply(names(SETS), function(n) cbind(of = m, witness = n, versus(held(e[[m]], SETS[[n]]), zero, e$block)))))
  }
  cat("\nMean error of the pedons (log, less that by depth): with the witness and without\n")
  r <- stats::residuals(stats::lm(e$model ~ D))
  a <- as.numeric(tapply(r, factor(e$i, seq_len(nrow(p))), mean))
  show(do.call(rbind, lapply(c("ploughed", "litter", "national_forest"), function(v) {
    b <- ci(draws(d$pedons$block, function(j) mean(a[j][p[[v]][j] == 1], na.rm = TRUE) - mean(a[j][p[[v]][j] == 0], na.rm = TRUE)))
    data.frame(witness = v, pedons = sum(p[[v]]), with = mean(a[p[[v]] == 1], na.rm = TRUE), without = mean(a[p[[v]] == 0], na.rm = TRUE), low = b[1], high = b[2])
  })))
  cat("\n2. The witnesses among the predictors of the random forest\n")
  tab <- function(j, use) {
    o <- d$obs[j, ]
    q <- d$pedons[o$profile, ]
    out <- data.frame(mid = (o$top + o$bottom) / 2, factors(q), log_clay0 = log(q$clay0), log_age = log(q$age_prior))
    if (length(use)) out <- cbind(out, p[o$profile, use, drop = FALSE])
    if ("mlra" %in% use) out$mlra <- factor(out$mlra, levels = sort(unique(p$mlra)))
    out
  }
  usable <- is.finite(log(d$obs$soc))
  rf <- function(use, mtry = 4) {
    unlist(lapply(1:5, function(f) {
      j <- which(d$pedons$fold[d$obs$profile] != f & usable)
      w <- e$fold == f
      g <- ranger::ranger(x = tab(j, use), y = log(d$obs$soc[j]), num.trees = 500, mtry = mtry, seed = 1, num.threads = 3, respect.unordered.factors = "order")
      e$y[w] - stats::predict(g, tab(e$row[w], use), num.threads = 3)$predictions
    }))
  }
  zero <- rf(character(0))
  cat("without the witnesses, 3 predictors at each split and 4:", format(c(rms(rf(character(0), 3)), rms(zero)), digits = 3), "\n")
  show(do.call(rbind, lapply(names(SETS), function(n) cbind(witness = n, versus(rf(SETS[[n]]), zero, e$block)))))
  cat("\nC:N (not a predictor): the error against its log, by depth\n")
  l <- log(W$cn[e$row])
  show(do.call(rbind, lapply(split(which(is.finite(l) & abs(l) < 5), cut(e$mid, c(0, 10, 30, 60, 100, 200))[is.finite(l) & abs(l) < 5]), function(j) {
    data.frame(depth = round(mean(e$mid[j])), horizons = length(j), slope = stats::coef(stats::lm(e$model[j] ~ l[j]))[[2]], r = stats::cor(e$model[j], l[j]))
  })))
}

if (part == "carry") {
  # error below for one unit of error above 30 cm: measured, noise of the
  # topsoil allowed for, and in the model when only the input differs
  z <- readRDS("dev/output/m5r_input_response.rds")
  cn <- log(readRDS(WITNESS)$cn[e$row])
  cn[!is.finite(cn) | abs(cn) > 5] <- NA
  band <- cut(e$mid, c(0, 10, 30, 60, 100, 200))
  r <- e$model - stats::ave(e$model, band)
  P <- sort(unique(e$i))
  k <- match(e$i, P)
  up <- e$mid <= 30
  mean_of <- function(v, w) as.numeric(tapply(v[w], factor(e$i[w], P), mean, na.rm = TRUE))
  a <- mean_of(r, up)
  n <- as.numeric(table(factor(e$i[up], P)))
  s2 <- sum((r[up] - stats::ave(r[up], e$i[up]))^2) / sum(pmax(n - 1, 0))
  top_cn <- mean_of(cn, up)
  model_top <- as.numeric(tapply(z$x[z$mid <= 30], factor(z$i[z$mid <= 30], P), mean))
  show(do.call(rbind, lapply(levels(band)[3:5], function(v) {
    b <- mean_of(r, band == v)
    x <- as.numeric(tapply(z$x[cut(z$mid, c(0, 10, 30, 60, 100, 200)) == v], factor(z$i[cut(z$mid, c(0, 10, 30, 60, 100, 200)) == v], P), mean))
    ok <- is.finite(a) & is.finite(b)
    f <- function(j) {
      j <- j[ok[j]]
      stats::cov(a[j], b[j]) / (stats::var(a[j]) - mean(s2 / n[j]))
    }
    q <- ci(draws(d$pedons$block[P], f))
    w <- is.finite(top_cn) & is.finite(b)
    data.frame(cm = v, pedons = sum(ok), measured = f(seq_along(P)), low = q[1], high = q[2], input_in_the_model = stats::median(x / model_top, na.rm = TRUE),
               r_with_topsoil_CN = stats::cor(top_cn[w], b[w]))
  })))
}

# What a measured topsoil tells of the carbon below, in the model: the input of
# each pedon, or the decay of its slow carbon, or both, moved until the model
# has the carbon measured above 30 cm. The error of the topsoil is part noise,
# so that only a share of it is taken, learned on the other folds.
SHARE <- c(0, 0.25, 0.5, 0.75, 1)
WAYS <- list(input = c(1, 0), decay = c(0, 1), both = c(1, 1))
if (part == "topsoil") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$fit
  i <- which(d$pedons$fold == f)
  s <- subset_pedons(d, i)
  g <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
  z <- (as.matrix(factors(s$pedons)) - rep(fit$centre, each = nrow(s$pedons))) / rep(fit$scale, each = nrow(s$pedons))
  j <- match("ks", fit$learn)
  ks <- exp(fit$net$intercept[j] + drop(z %*% fit$net$W[, j]))
  # `ks` given by pedon: taken out of what the network learned
  given <- fit
  given$learn <- fit$learn[-j]
  given$net$intercept <- fit$net$intercept[-j]
  given$net$W <- fit$net$W[, -j, drop = FALSE]
  given$net$U <- NULL
  say <- function(l, way) {
    fixed <- list(I_tot = 0.3 * exp(way[1] * l))
    fixed$ks <- ks * exp(-way[2] * l)
    log(pg_predict_dpl(given, s$obs[, c("profile", "top", "bottom")], GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0,
                       forcing = forcing_of(s$pedons), vars = "soc", fixed = fixed)$pred_soc)
  }
  y <- log(s$obs$soc)
  up <- (s$obs$top + s$obs$bottom) / 2 <= 30 & is.finite(y)
  P <- factor(s$obs$profile, seq_along(i))
  top <- function(v) as.numeric(tapply(v[up], P[up], mean))
  zero <- say(rep(0, length(i)), c(1, 1))
  target <- top(y)
  target[!is.finite(target)] <- top(zero)[!is.finite(target)]
  target[!is.finite(target)] <- 0
  out <- lapply(WAYS, function(way) {
    do.call(cbind, lapply(SHARE, function(a) {
      # the topsoil wanted, by bisection on the log of the factor
      want <- top(zero) + a * (target - top(zero))
      lo <- rep(log(0.02), length(i))
      hi <- rep(log(50), length(i))
      for (n in 1:12) {
        l <- (lo + hi) / 2
        less <- top(say(l, way)) < want
        less[is.na(less)] <- FALSE
        lo <- ifelse(less, l, lo)
        hi <- ifelse(less, hi, l)
      }
      if (a == 0) zero else say((lo + hi) / 2, way)
    }))
  })
  saveRDS(list(i = i[s$obs$profile], top = s$obs$top, up = up, out = out), sprintf("dev/output/m5r_topsoil_%d.rds", f))
}
if (part == "topsoiltable") {
  z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_topsoil_%d.rds", f)))
  # the horizons of a fold are in the same order here and in `e`
  row <- unlist(lapply(1:5, function(f) {
    j <- which(d$pedons$fold[d$obs$profile] == f)
    j[order(d$obs$profile[j], d$obs$top[j])]
  }))
  m <- match(e$row, row)
  stopifnot(identical(unlist(lapply(z, `[[`, "i"))[m], e$i), identical(unlist(lapply(z, `[[`, "top"))[m], e$top))
  has <- unique(e$i[e$mid <= 30])
  low <- which(e$mid > 30 & e$i %in% has)
  # the model as it is, with the elevations of 16 pedons now in metres
  zero <- e$y - do.call(rbind, lapply(z, function(q) q$out$input))[m, 1]
  stopifnot(length(unique(e$i[abs(zero - e$model) > 1e-6])) <= 16)
  e$model <- zero
  held <- function(E, k) {
    # the share is chosen on the other folds
    best <- vapply(1:5, function(f) which.min(apply(E[e$fold[k] != f, , drop = FALSE], 2, rms)), 0L)
    list(e = E[cbind(seq_along(k), best[e$fold[k]])], share = SHARE[best])
  }
  ways <- lapply(names(WAYS), function(w) {
    X <- do.call(rbind, lapply(z, function(q) q$out[[w]]))[m, ]
    held(e$y[low] - X[low, ], low)
  })
  names(ways) <- names(WAYS)
  # the forest told the measured topsoil too
  top <- as.numeric(tapply(e$y[e$mid <= 30], factor(e$i[e$mid <= 30], seq_len(nrow(d$pedons))), mean))
  tab <- function(j) {
    q <- d$pedons[d$obs$profile[j], ]
    data.frame(mid = (d$obs$top[j] + d$obs$bottom[j]) / 2, factors(q), log_clay0 = log(q$clay0), log_age = log(q$age_prior), topsoil = top[d$obs$profile[j]])
  }
  rf <- unlist(lapply(1:5, function(f) {
    j <- low[e$fold[low] != f]
    w <- low[e$fold[low] == f]
    g <- ranger::ranger(x = tab(e$row[j]), y = e$y[j], num.trees = 500, seed = 1, num.threads = 3)
    e$y[w] - stats::predict(g, tab(e$row[w]), num.threads = 3)$predictions
  }))
  b <- e$block[low]
  cat("Carbon below 30 cm of the held-out pedons (RMSLE), against the model without the topsoil;", length(low), "horizons\n")
  show(rbind(data.frame(told = names(ways), do.call(rbind, lapply(ways, function(w) versus(w$e, e$model[low], b))), row.names = NULL),
             data.frame(told = "forest, not told", versus(e$forest[low], e$model[low], b)),
             data.frame(told = "forest, told", versus(rf, e$model[low], b))))
  for (w in names(ways)) cat("share of the topsoil error taken,", w, ":", ways[[w]]$share, "\n")
  k <- cut(e$mid[low], c(30, 60, 100, 200))
  cat("by depth\n")
  print(round(vapply(c(list(model = e$model[low]), lapply(ways, `[[`, "e"), list(forest = e$forest[low], forest_told = rf)), function(r) tapply(r, k, rms), numeric(3)), 3))
}

# pg_topsoil_input() on the held-out pedons. Only sigma / input_sd matters for
# what it finds: chosen on the other folds. Told the horizons above 30 cm, or
# the first one alone
RATIO <- c(0.35, 0.7, 1, 1.5, 2.5)
if (part == "package") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$fit
  s <- subset_pedons(d, which(d$pedons$fold == f))
  g <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
  o <- s$obs
  up <- (o$top + o$bottom) / 2 <= 30 & is.finite(log(o$soc))
  TOLD <- list("above 30 cm" = o[up, ], "first horizon" = o[up & !duplicated(ifelse(up, o$profile, NA)), ])
  say <- function(fixed = NULL) {
    log(pg_predict_dpl(fit, o[, c("profile", "top", "bottom")], GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0,
                       forcing = forcing_of(s$pedons), vars = "soc", fixed = fixed)$pred_soc)
  }
  out <- lapply(TOLD, function(x) {
    lapply(RATIO, function(q) {
      I <- pg_topsoil_input(fit, x[, c("profile", "top", "bottom", "soc")], GRID, horizons = "all", age = age, covariates = factors(s$pedons),
                            initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons), sigma = 0.7 * q, input_sd = 0.7, iter = 6)
      list(input = I, pred = say(list(I_tot = I)))
    })
  })
  saveRDS(list(zero = say(), out = out), sprintf("dev/output/m5r_topsoilpkg_%d.rds", f))
}
if (part == "packagetable") {
  z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_topsoilpkg_%d.rds", f)))
  row <- unlist(lapply(1:5, function(f) {
    j <- which(d$pedons$fold[d$obs$profile] == f)
    j[order(d$obs$profile[j], d$obs$top[j])]
  }))
  m <- match(e$row, row)
  low <- which(e$mid > 30 & e$i %in% unique(e$i[e$mid <= 30]))
  zero <- (e$y - unlist(lapply(z, `[[`, "zero"))[m])[low]
  for (told in names(z[[1]]$out)) {
    E <- vapply(seq_along(RATIO), function(q) (e$y - unlist(lapply(z, function(x) x$out[[told]][[q]]$pred))[m])[low], numeric(length(low)))
    cat("\nTold the", told, ": carbon below 30 cm (RMSLE);", length(low), "horizons\n")
    show(data.frame("sigma / input_sd" = RATIO, rmsle = apply(E, 2, rms), check.names = FALSE))
    best <- vapply(1:5, function(f) which.min(apply(E[e$fold[low] != f, ], 2, rms)), 0L)
    cat("chosen on the other folds:", RATIO[best], "\n")
    show(versus(E[cbind(seq_along(low), best[e$fold[low]])], zero, e$block[low]))
    I <- unlist(lapply(z, function(x) x$out[[told]][[2]]$input))
    cat("input found at the defaults of the package (kg C m-2 yr-1), 5, 25, 50, 75, 95 %:", round(stats::quantile(I, c(0.05, 0.25, 0.5, 0.75, 0.95)), 2), "\n")
  }
}
