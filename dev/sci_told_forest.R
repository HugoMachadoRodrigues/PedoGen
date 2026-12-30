# Told the same topsoil, why is the random forest still ahead below 30 cm?
# (design.md, section 6.3 item 42). The reference (linear_cm14xtg) with the
# input of the pedon found from its horizons above 30 cm, and a clay that
# follows it (n_min = 1), has RMSLE 0.728; the forest given the mean of the
# same horizons 0.684 (sections 43 and 44 of m5-regional-results.md). No fit
# is made.
#
# Written on 2026-12-29 before any of the results was seen:
# 1. `who`: the error of the model told is given to a forest, learned on the
#    other folds, with depth alone and then with one group of what the forest
#    knows: the topsoil, the climate, the relief, the parent material, the
#    clay of the deepest horizon, the age. A group is a cause if, against
#    depth alone, it lowers the RMSLE with its interval below zero and by more
#    than 1 %. If depth alone does so against the model, the mean profile is
#    one too.
# 2. `gradient`: the horizons above 30 cm also tell how fast the carbon falls
#    with depth, which one input cannot use. The slope of the error of the log
#    carbon with depth above 30 cm is given to the correction of the model and
#    to the forest told; the same rule.
# 3. A cause is then looked for in the model (`model`, written after 1 and 2),
#    with nothing fitted on the horizons it is scored on.
# After the results of 1 and 2: a forest with depth alone follows the noise and
# is worse than the model it corrects (0.750 against 0.728), so that a group
# can beat it and be worth nothing. `linear` takes the same groups with a
# regression, against the model itself as well.
# Written after 1 and 2 and before `linear` and the results of 3: the horizons
# above 30 cm give each pedon a second value beside its input, the depth of the
# input (`lambda`), log-normal around that of the fit. The sd of its prior is
# chosen on the other folds from SPREAD, where 0 is the input alone. It is taken
# to the package if the RMSLE below 30 cm is lower than with the input alone
# with its interval below zero and by more than 1 %. The bioturbation (`D0`) in
# its place is the control: it bends the profile too.
# 4. `near`, written after 3 and before its results. The gradient corrects
#    much and a second value for the shape little, so the error may change by
#    small steps with depth: horizons near each other share more of it. The
#    error of the log carbon is then the input (sd 0.7, the same at every
#    depth), a part that is correlated over the distance `L` (sd `near`) and
#    the noise of the horizon (sd `noise`); the horizons below follow from
#    those above as in kriging. The three are chosen on the other folds from
#    NEAR, L and NOISE; near = 0 is the input alone. The same rule. The input
#    from the lowest horizon above 30 cm alone is set beside it.
# 5. `default`, written on 2026-12-29 before its results: `horizons = "lowest"`
#    is the default of pg_topsoil_input() if it also lowers the RMSLE below
#    30 cm with a clay that does not follow the input (n_min = 0, the default
#    of the package), with its interval below zero. What it costs above 30 cm
#    is told in the help. With samples down to 60 cm the horizons below 60 cm
#    are scored; if `lowest` is worse there the help restricts it to topsoils.
# Usage (from the package root, after dev/sci_deep_input.R package and pools):
#   Rscript dev/sci_told_forest.R <who|gradient|linear|near>; shape <fold> in
#   parallel, then model (each a minute or two);
#   package <fold> in parallel, then packagetable;
#   default <fold> in parallel, then defaulttable.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
options(width = 150)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
draws <- function(block, f, n = 500) {
  k <- split(seq_along(block), block)
  set.seed(1)
  replicate(n, f(unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE)))
}
versus <- function(e1, e0, block) {
  b <- stats::quantile(draws(block, function(j) rms(e1[j]) - rms(e0[j])), c(0.025, 0.975), names = FALSE)
  data.frame(before = rms(e0), after = rms(e1), difference = rms(e1) - rms(e0), low = b[1], high = b[2])
}
# The carbon of the held-out horizons with the depth of the input, or the
# bioturbation, times exp(SHIFT). With n_min = 1 it is a + b I_tot, a the
# inherited carbon: two runs tell both
SHIFT <- seq(-1.5, 1.5, by = 0.5)
if (part == "shape") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$fit
  s <- subset_pedons(d, which(d$pedons$fold == f))
  g <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
  fit$processes <- setdiff(fit$processes, "radiocarbon")
  say <- function(v, l, I) {
    j <- match(v, fit$shared)
    if (is.na(j)) fit$net$intercept[match(v, fit$learn)] <- fit$net$intercept[match(v, fit$learn)] + l else fit$net$shared[j] <- fit$net$shared[j] + l
    pg_predict_dpl(fit, s$obs[, c("profile", "top", "bottom")], GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0,
                   forcing = forcing_of(s$pedons), vars = "soc", fixed = list(I_tot = I, n_min = 1))$pred_soc
  }
  out <- lapply(c(lambda = "lambda", D0 = "D0"), function(v) lapply(SHIFT, function(l) {
    one <- say(v, l, 0.3)
    two <- say(v, l, 0.6)
    cbind(inherited = 2 * one - two, follows = two - one)
  }))
  saveRDS(out, sprintf("dev/output/m5r_shape_%d.rds", f))
  quit(save = "no")
}
# pg_topsoil_input() told the lowest horizon above 30 cm alone
SIGMA <- c(0.5, 0.35, 0.2)
if (part == "package") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$fit
  fit$processes <- setdiff(fit$processes, "radiocarbon")
  s <- subset_pedons(d, which(d$pedons$fold == f))
  g <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
  o <- s$obs[, c("profile", "top", "bottom", "soc")]
  told <- o[(o$top + o$bottom) / 2 <= 30 & is.finite(log(o$soc)), ]
  out <- lapply(SIGMA, function(sigma) {
    I <- pg_topsoil_input(fit, told, GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons),
                          fixed = list(n_min = 1), horizons = "lowest", sigma = sigma, iter = 6)
    log(pg_predict_dpl(fit, o, GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons),
                       vars = "soc", fixed = list(n_min = 1, I_tot = I))$pred_soc)
  })
  saveRDS(out, sprintf("dev/output/m5r_lowestpkg_%d.rds", f))
  quit(save = "no")
}
# the choice of the horizons, by the depth of the sample and n_min
CASES <- expand.grid(horizons = c("lowest", "all"), n_min = 0:1, depth = c(30, 60), stringsAsFactors = FALSE)
if (part == "default") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$fit
  fit$processes <- setdiff(fit$processes, "radiocarbon")
  s <- subset_pedons(d, which(d$pedons$fold == f))
  g <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
  o <- s$obs[, c("profile", "top", "bottom", "soc")]
  out <- lapply(seq_len(nrow(CASES)), function(k) {
    told <- o[(o$top + o$bottom) / 2 <= CASES$depth[k] & is.finite(log(o$soc)), ]
    I <- pg_topsoil_input(fit, told, GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons),
                          fixed = list(n_min = CASES$n_min[k]), horizons = CASES$horizons[k], iter = 6)
    log(pg_predict_dpl(fit, o, GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons),
                       vars = "soc", fixed = list(n_min = CASES$n_min[k], I_tot = I))$pred_soc)
  })
  saveRDS(out, sprintf("dev/output/m5r_lowestdef_%d.rds", f))
  quit(save = "no")
}
q <- do.call(rbind, lapply(1:5, function(f) {
  z <- readRDS(sprintf("dev/output/m5r_deepinput_%d.rds", f))
  p <- readRDS(sprintf("dev/output/m5r_deeppkg_%d.rds", f))
  data.frame(fold = f, i = z$i, top = z$top, mid = (z$top + z$bottom) / 2, y = z$y, zero = log(rowSums(z$C[[7]])), told = p[["n_min = 1"]])
}))
if (part == "model") {
  Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_shape_%d.rds", f)))
  A <- lapply(c(lambda = "lambda", D0 = "D0"), function(v) lapply(seq_along(SHIFT), function(k) do.call(rbind, lapply(Z, function(z) z[[v]][[k]]))[is.finite(q$y), ]))
}
if (part == "packagetable") {
  Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_lowestpkg_%d.rds", f)))
  lowest <- vapply(seq_along(SIGMA), function(k) unlist(lapply(Z, `[[`, k)), numeric(nrow(q)))[is.finite(q$y), ]
}
if (part == "defaulttable") {
  Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_lowestdef_%d.rds", f)))
  said <- vapply(seq_len(nrow(CASES)), function(k) unlist(lapply(Z, `[[`, k)), numeric(nrow(q)))[is.finite(q$y), ]
}
q <- q[is.finite(q$y), ]
q$block <- d$pedons$block[q$i]
up <- which(q$mid <= 30)
P <- factor(q$i, sort(unique(q$i[up])))
q$topsoil <- as.numeric(tapply(q$y[up], P[up], mean))[as.integer(P)]
# slope of the error of the model above 30 cm with depth (log per 10 cm), drawn
# to zero as one horizon less than the pedon has tells it: 0 with one horizon
g <- vapply(split(up, P[up]), function(j) {
  x <- (q$mid[j] - mean(q$mid[j])) / 10
  sum(x * (q$y[j] - q$zero[j])) / (sum(x^2) + 1)
}, 0)
q$gradient <- g[as.integer(P)]
p <- d$pedons[q$i, ]
X <- data.frame(q[, c("mid", "topsoil", "gradient")], factors(p), log_clay0 = log(p$clay0), log_age = log(p$age_prior))
GROUPS <- list(topsoil = "topsoil", climate = c("mat", "log_map", "prec_seasonality"), relief = c("elevation_km", "log_slope", "drainage_class"),
               "parent material" = grep("^pm_", names(X), value = TRUE), clay = "log_clay0", age = "log_age")
low <- which(q$mid > 30 & !is.na(P))
# held-out prediction of `v` by a forest on the columns `use`
rf <- function(v, use, seed = 1) {
  out <- numeric(length(low))
  for (f in 1:5) {
    tr <- q$fold[low] != f
    m <- ranger::ranger(x = X[low[tr], use, drop = FALSE], y = v[tr], num.trees = 500, min.node.size = 20, seed = seed, num.threads = 3)
    out[!tr] <- stats::predict(m, X[low[!tr], use, drop = FALSE], num.threads = 3)$predictions
  }
  out
}
y <- q$y[low]
e <- y - q$told[low]
b <- q$block[low]
known <- c("mid", unlist(GROUPS, use.names = FALSE))
band <- cut(q$mid[low], c(30, 60, 100, 200))
by <- function(L) print(round(vapply(L, function(r) tapply(r, band, rms), numeric(3)), 3))

if (part == "who") {
  cat(length(low), "horizons below 30 cm. The model told, and a forest told, on the same predictors\n")
  forest <- y - rf(y, known)
  show(rbind(data.frame(of = "forest told", versus(forest, e, b)), data.frame(of = "mean of the two", versus((forest + e) / 2, e, b))))
  depth <- e - rf(e, "mid")
  cat("\nThe error of the model corrected by a forest: depth alone, against the model\n")
  show(versus(depth, e, b))
  E <- lapply(GROUPS, function(u) e - rf(e, c("mid", u)))
  E$all <- e - rf(e, known)
  cat("\nwith a group, against depth alone\n")
  show(do.call(rbind, lapply(names(E), function(n) cbind(group = n, versus(E[[n]], depth, b)))))
  cat("\nby depth\n")
  by(c(list(model = e, forest = forest, depth = depth), E))
  cat("\nThe forest told without a group, against the forest\n")
  show(do.call(rbind, lapply(names(GROUPS), function(n) cbind(without = n, versus(y - rf(y, setdiff(known, GROUPS[[n]])), forest, b)))))
}
if (part == "gradient") {
  depth <- e - rf(e, "mid")
  forest <- y - rf(y, known)
  cat("Pedons with two horizons or more above 30 cm:", sum(table(P[up]) > 1), "of", nlevels(P), "; sd of the gradient (log per 10 cm)", format(stats::sd(g), digits = 2), "\n")
  show(rbind(data.frame(of = "model, corrected by depth and the gradient", versus(e - rf(e, c("mid", "gradient")), depth, b)),
             data.frame(of = "forest told the gradient too", versus(y - rf(y, c(known, "gradient")), forest, b))))
  cat("\nError of the model below for one unit of the gradient, by depth\n")
  show(do.call(rbind, lapply(levels(band), function(v) {
    j <- which(band == v)
    s <- function(k) stats::cov(q$gradient[low][k], e[k]) / stats::var(q$gradient[low][k])
    w <- stats::quantile(draws(b[j], function(k) s(j[k])), c(0.025, 0.975), names = FALSE)
    data.frame(cm = v, slope = s(j), low = w[1], high = w[2], r = stats::cor(q$gradient[low][j], e[j]))
  })))
}

if (part == "linear") {
  # the correction of a group: linear in it, with a slope that changes with depth
  fix <- function(use) {
    M <- data.frame(splines::ns(q$mid[low], 3), X[low, use, drop = FALSE], X[low, use, drop = FALSE] * (q$mid[low] - 80) / 50)
    out <- numeric(length(low))
    for (f in 1:5) {
      tr <- q$fold[low] != f
      out[!tr] <- stats::predict(stats::lm(e[tr] ~ ., M[tr, , drop = FALSE]), M[!tr, , drop = FALSE])
    }
    out
  }
  depth <- e - fix(character(0))
  G <- c(GROUPS, list(gradient = "gradient", all = known[-1], "all and the gradient" = c(known[-1], "gradient")))
  E <- lapply(G, function(u) e - fix(u))
  cat("The error of the model told, corrected by a regression learned on the other folds\n")
  show(rbind(data.frame(group = "depth alone", versus(depth, e, b)), do.call(rbind, lapply(names(E), function(n) cbind(group = n, versus(E[[n]], e, b))))))
  by(c(list(model = e, depth = depth), E))
}
if (part == "model") {
  SPREAD <- c(0, 0.1, 0.2, 0.35, 0.5, 0.7, 1)
  li <- seq(-3, 3, by = 0.1)
  ls <- seq(min(SHIFT), max(SHIFT), by = 0.1)
  # log carbon of the rows `j` at the log factors `a` on the input and `l`
  carbon <- function(v, j, a, l) {
    k <- pmin(findInterval(l, SHIFT), length(SHIFT) - 1L)
    w <- (l - SHIFT[k]) / 0.5
    part_of <- function(col) {
      m <- vapply(A[[v]], function(x) x[j, col], numeric(length(j)))
      n <- seq_along(j)
      (1 - w) * m[cbind(n, k)] + w * m[cbind(n, k + 1L)]
    }
    log(part_of("inherited") + part_of("follows") * exp(a))
  }
  stopifnot(max(abs(carbon("lambda", seq_len(nrow(q)), 0, rep(0, nrow(q))) - q$zero)) < 1e-6)
  E <- list()
  found <- list()
  for (v in names(A)) {
    # misfit of the horizons above 30 cm on the grid of the two values
    grid <- expand.grid(a = li, l = ls)
    S <- vapply(seq_len(nrow(grid)), function(k) {
      as.numeric(tapply(((q$y[up] - carbon(v, up, grid$a[k], rep(grid$l[k], length(up)))) / 0.5)^2, P[up], sum))
    }, numeric(nlevels(P)))
    S <- S + rep((grid$a / 0.7)^2, each = nrow(S))
    R <- vapply(SPREAD, function(s) {
      cost <- S + rep(if (s == 0) ifelse(abs(grid$l) < 1e-9, 0, Inf) else (grid$l / s)^2, each = nrow(S))
      k <- max.col(-cost, ties.method = "first")[as.integer(P[low])]
      if (s == 0.5) found[[v]] <<- grid$l[max.col(-cost, ties.method = "first")]
      q$y[low] - carbon(v, low, grid$a[k], grid$l[k])
    }, numeric(length(low)))
    best <- vapply(1:5, function(f) which.min(apply(R[q$fold[low] != f, ], 2, rms)), 0L)
    if (v == "lambda") E$input <- R[, 1]
    E[[v]] <- R[cbind(seq_along(low), best[q$fold[low]])]
    cat("\n", v, ": RMSLE below 30 cm by the sd of its prior\n")
    print(stats::setNames(round(apply(R, 2, rms), 4), SPREAD))
    cat("chosen on the other folds:", SPREAD[best], "\n")
  }
  cat("\nagainst the input alone (on this grid; at the function of the package", format(rms(e), digits = 3), ")\n")
  show(rbind(data.frame(second = "lambda", versus(E$lambda, E$input, b)), data.frame(second = "D0", versus(E$D0, E$input, b))))
  by(E)
  cat("\nlog factor found at sd 0.5, quantiles 5, 50, 95 %: lambda", round(stats::quantile(found$lambda, c(0.05, 0.5, 0.95)), 2), "; D0", round(stats::quantile(found$D0, c(0.05, 0.5, 0.95)), 2), "\n")
}

if (part == "near") {
  NEAR <- c(0, 0.2, 0.35, 0.5, 0.7, 1)
  L <- c(15, 30, 60, 120)
  NOISE <- c(0.1, 0.2, 0.35, 0.5)
  grid <- rbind(data.frame(near = 0, L = 30, noise = NOISE), expand.grid(near = NEAR[-1], L = L, noise = NOISE))
  own <- split(up, P[up])
  under <- split(seq_along(low), P[low])
  # the response of the log carbon to the log input is one but for the
  # inherited carbon: taken as one here
  told_by <- function(near, L, noise, lowest = FALSE) {
    out <- numeric(length(low))
    for (n in names(under)) {
      j <- own[[n]]
      if (lowest) j <- j[which.max(q$mid[j])]
      w <- under[[n]]
      K <- function(z1, z2) 0.49 + near^2 * exp(-abs(outer(z1, z2, "-")) / L)
      out[w] <- K(q$mid[low[w]], q$mid[j]) %*% solve(K(q$mid[j], q$mid[j]) + diag(noise^2, length(j)), q$y[j] - q$zero[j])
    }
    q$y[low] - q$zero[low] - out
  }
  R <- vapply(seq_len(nrow(grid)), function(k) told_by(grid$near[k], grid$L[k], grid$noise[k]), numeric(length(low)))
  pick <- function(use) {
    best <- vapply(1:5, function(f) use[which.min(apply(R[q$fold[low] != f, use, drop = FALSE], 2, rms))], 0L)
    list(e = R[cbind(seq_along(low), best[q$fold[low]])], what = grid[best, ])
  }
  one <- pick(which(grid$near == 0))
  two <- pick(seq_len(nrow(grid)))
  cat("chosen on the other folds\n")
  show(two$what)
  cat("noise with the input alone:", one$what$noise, "\n\n")
  lowest <- vapply(NOISE, function(s) told_by(0, 30, s, TRUE), numeric(length(low)))
  k <- vapply(1:5, function(f) which.min(apply(lowest[q$fold[low] != f, ], 2, rms)), 0L)
  lowest <- lowest[cbind(seq_along(low), k[q$fold[low]])]
  forest <- y - rf(y, c(known, "gradient"))
  show(rbind(data.frame(of = "input alone, against the package", versus(one$e, e, b)), data.frame(of = "lowest horizon alone, against the package", versus(lowest, e, b)),
             data.frame(of = "near horizons, against the package", versus(two$e, e, b)), data.frame(of = "near horizons, against the input alone", versus(two$e, one$e, b)),
             data.frame(of = "forest told the gradient, against near horizons", versus(forest, two$e, b))))
  by(list(package = e, input = one$e, lowest = lowest, near = two$e, forest = forest))
  cat("\nby fold\n")
  print(round(vapply(list(package = e, near = two$e, forest = forest), function(r) tapply(r, q$fold[low], rms), numeric(5)), 3))
}

if (part == "packagetable") {
  E <- lapply(seq_along(SIGMA), function(k) (q$y - lowest[, k])[low])
  names(E) <- paste("lowest, sigma", SIGMA)
  cat("pg_topsoil_input() with n_min = 1: told the lowest horizon above 30 cm, against all of them\n")
  show(do.call(rbind, lapply(names(E), function(n) cbind(told = n, versus(E[[n]], e, b)))))
  by(c(list(all = e), E))
  several <- table(P[up])[as.character(q$i[low])] > 1
  cat("pedons with more than one:\n")
  show(versus(E[[1]][several], e[several], b[several]))
  z <- q$mid[up][!duplicated(P[up], fromLast = TRUE)]
  cat("middle of the lowest horizon (cm), 5, 50, 95 %:", stats::quantile(z, c(0.05, 0.5, 0.95)), "\n")
}

if (part == "defaulttable") {
  block <- q$block
  cat("RMSLE told all the horizons of the sample (before) and the lowest (after)\n")
  compare <- function(n_min, depth, j) {
    k <- function(h) which(CASES$horizons == h & CASES$n_min == n_min & CASES$depth == depth)
    versus((q$y - said[, k("lowest")])[j], (q$y - said[, k("all")])[j], block[j])
  }
  for (depth in c(30, 60)) {
    has <- q$i %in% q$i[q$mid <= depth]
    # the lowest horizon of the sample is told in both; those above it only in `all`
    last <- stats::ave(ifelse(q$mid <= depth, q$mid, -1), q$i, FUN = max)
    rows <- list("below the sample" = has & q$mid > depth, "sample" = q$mid <= depth, "sample, above its lowest" = q$mid <= depth & q$mid < last,
                 "lowest of the sample" = q$mid <= depth & q$mid == last)
    show(do.call(rbind, lapply(0:1, function(n) do.call(rbind, lapply(names(rows), function(r) {
      data.frame(sample = paste("to", depth, "cm"), n_min = n, horizons = r, n = sum(rows[[r]]), compare(n, depth, which(rows[[r]])))
    })))))
    cat("\n")
  }
  k <- which(CASES$n_min == 1 & CASES$depth == 30)
  cat("largest difference from `package`, n_min = 1, all:", format(max(abs(said[, k[CASES$horizons[k] == "all"]] - q$told)), digits = 2), "\n")
}
