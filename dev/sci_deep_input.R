# Why does the model carry little of a larger carbon input to depth?
# (design.md, section 6.3 item 41). With the input of a pedon found from its
# topsoil, the reference (linear_cm14xtg) gives 0.49 of the change of the
# topsoil at 60-100 cm where the soils have 0.77 (section 43 of
# m5-regional-results.md). No fit is made.
#
# In the model the fast, the slow and the deep pool are in proportion to the
# input. Two parts are not: the carbon inherited from the parent material,
# which does not know the input, and the carbon held by the clay, which
# fills up to its capacity (Langmuir).
#
# Written on 2026-12-29 before any of the results was seen:
# 1. The measured carry-over (`slope`) must not come from the data: it is
#    taken again with the noise of the topsoil removed by its second horizon
#    (one horizon as the instrument of the other), by method of the carbon,
#    and without the horizons at the lowest values of the laboratory. The
#    weakness stands if the carry-over at 60-100 cm is above that of the model
#    in each, and with its interval in the first.
# 2. `pools`: the shortfall of the response, 1 - d log C / d log I, is the sum
#    over the pools of share x (1 - response). The culprit is the pool with
#    more than half of it below 60 cm.
# 3. `laws`: the same fits, with the carbon held by the clay, the inherited
#    carbon, or both made to follow the input of the pedon. At the input of
#    the fit nothing changes. The input of each held-out pedon is found from
#    its horizons above 30 cm as pg_topsoil_input() does. A law is taken to
#    the fits if it lowers the RMSLE of the carbon below 30 cm with its
#    interval below zero and by more than 1 % of it.
# 4. `radiocarbon`: a pool that follows the input leaves the age of the deep
#    carbon as it is, a full one makes it younger where there is more carbon.
#    The slope of the error of the Delta-14C on that of the log carbon, below
#    30 cm of the ISRaD profiles, is set beside that of each law. A law whose
#    slope is outside the interval of the measured one is not taken.
# Usage (from the package root, after the linear_cm14xtg fits, the parts
# `data` of dev/sci_carbon_error.R and `response` of dev/sci_carbon_input.R):
#   Rscript dev/sci_deep_input.R <part>
#   slope; pools <fold> in parallel (writes dev/output/m5r_deepinput_<fold>.rds),
#   then poolstable, laws, radiocarbon; refit <fold> <same|own|own50> in
#   parallel (15 minutes each), then refittable; package <fold> in parallel,
#   then packagetable: the law with pg_topsoil_input().
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
options(width = 150)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
BREAKS <- c(0, 10, 30, 60, 100, 200)
POOLS <- c("Cf", "Cs", "Cd", "Ci", "Cm")
# log of the factor on the input
L <- seq(-3, 3, by = 0.5)
draws <- function(block, f, n = 500) {
  k <- split(seq_along(block), block)
  set.seed(1)
  replicate(n, f(unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE)))
}
ci <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE, na.rm = TRUE)
versus <- function(e1, e0, block) {
  b <- ci(draws(block, function(j) rms(e1[j]) - rms(e0[j])))
  data.frame(before = rms(e0), after = rms(e1), difference = rms(e1) - rms(e0), low = b[1], high = b[2])
}

# The pools of the horizons `o` (kg C m-3) under a fit, with the input `I_tot`
# of each profile: as pg_predict_dpl(), which returns their sum only
pools_of <- function(fit, o, age, p, I_tot, clay0, forcing, slower = 0) {
  B <- nrow(p)
  X <- dpl_tensor(sweep(sweep(as.matrix(factors(p)), 2, fit$centre), 2, fit$scale, "/"))
  fit$net$intercept[fit$learn == "ks"] <- fit$net$intercept[fit$learn == "ks"] - slower
  net <- lapply(fit$net[setdiff(names(fit$net), "U")], dpl_tensor)
  start <- do.call(pg_params, c(fit$start, list(B = 1L)))
  tr <- fit_transforms(c(fit$learn, fit$shared), fit$transform, legacy = TRUE)
  params <- dpl_fix(dpl_params(net, start, fit$learn, fit$shared, X, seq_len(B), fit$climate, transform = tr), list(I_tot = I_tot), B)
  clay <- dpl_start_clay(clay0, B, GRID) * torch::torch_exp(net$log_clay)
  sim <- pg_simulate(params, GRID, years = dpl_tensor(age), steps = fit$steps, forcing = forcing,
                     state = dpl_state(net, clay, GRID, B, dpl_iron(NULL, B)), processes = fit$processes)
  probe <- cbind(o[, c("profile", "top", "bottom")], soc = 1)
  W <- pg_obs_design(probe, GRID)
  avg <- function(x) as.numeric(torch::as_array((x[W$profile, ] * W$W)$sum(dim = 2)$detach()))
  pick <- function(v) vapply(v, function(k) avg(sim$state[[k]]), numeric(nrow(o)))
  R <- if ("radiocarbon" %in% fit$processes) pick(sub("^C", "R", POOLS))
  list(C = pick(POOLS), R = R)
}

if (part == "pools") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  x <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))
  fit <- x$fit
  i <- which(d$pedons$fold == f)
  s <- subset_pedons(d, i)
  g <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
  light <- fit
  light$processes <- setdiff(fit$processes, "radiocarbon")
  C <- lapply(L, function(l) {
    pools_of(light, s$obs, age, s$pedons, rep(0.3 * exp(l), length(i)), s$pedons$clay0, forcing_of(s$pedons))$C
  })
  # the radiocarbon profiles, at their fitted ages
  RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon
  p <- RC$pedons
  rc_age <- p$age_prior # those out of the training set are not scored
  rc_age[x$radiocarbon_used] <- fit$age[x$n_kssl + seq_len(sum(x$radiocarbon_used))]
  fo <- pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), B = nrow(p), year = ifelse(is.na(p$year), 1850, p$year))
  rc <- lapply(c(0, 0.5), function(l) pools_of(fit, RC$obs, rc_age, p, rep(0.3 * exp(l), nrow(p)), p$clay0, fo))
  # and with a slower decay of the slow pool instead
  rc[[3]] <- pools_of(fit, RC$obs, rc_age, p, rep(0.3, nrow(p)), p$clay0, fo, slower = 0.5)
  saveRDS(list(i = i[s$obs$profile], top = s$obs$top, bottom = s$obs$bottom, y = log(s$obs$soc), C = C,
               rc = rc, rc_pred = x$radiocarbon, rc_used = x$radiocarbon_used), sprintf("dev/output/m5r_deepinput_%d.rds", f))
  saved <- x$radiocarbon
  cat(f, ": largest difference from the saved predictions of the radiocarbon profiles: log carbon",
      format(max(abs(log(rowSums(rc[[1]]$C) / saved$pred_soc))), digits = 2), ", Delta-14C",
      format(max(abs(1000 * (rowSums(rc[[1]]$R) / rowSums(rc[[1]]$C) - 1) - saved$pred_d14c)), digits = 2), "\n")
  quit(save = "no")
}

# 5. `refit`, written after `laws` and `radiocarbon` and before its results:
#    can the model find this by itself? With one input for all pedons nothing
#    in the data tells a full clay from one with room. The carbon parameters
#    of the reference (REFIT) are fitted again on its training pedons, the
#    rest and the ages held, with one input for all (`same`, the control), and
#    with an input for each pedon, log-normal around 0.3 with sd 0.7 (`own`;
#    `own50` starts from a capacity of 0.05 kg C per kg clay, not the fitted
#    one). An input for each pedon is worth full fits if, against `same`, the
#    carbon below 30 cm of the held-out pedons told their topsoil is better
#    with its interval below zero and by more than 1 %, and neither the carbon
#    of those not told nor the RMSE of the Delta-14C is worse by more than 1 %
#    and 10 per mil.
REFIT <- c("ks", "c_inh", "lambda", "f_doc", "lambda_doc", "k_doc", "k_inh", "f14_inh", "f_min", "q_min", "k_min", "x_min")
if (part == "refit") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  how <- commandArgs(trailingOnly = TRUE)[3]
  iter <- as.integer(Sys.getenv("PG_ITER", "120"))
  x <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))
  fit <- x$fit
  RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon
  n <- x$n_kssl
  s <- subset_pedons(d, match(x$train[seq_len(n)], d$pedons$pedon_key))
  # the KSSL pedons and the radiocarbon profiles; the chronosequences, after
  # them in the training set, are left out
  r <- subset_pedons(list(pedons = RC$pedons, obs = RC$obs), which(x$radiocarbon_used))
  tr <- fit_transforms(c(fit$learn, fit$shared), fit$transform, legacy = TRUE)
  start <- do.call(pg_params, c(fit$start, list(B = 1L)))
  # one simulation for the pedons without radiocarbon and one for those with
  part_of <- function(s, age, fo, rc) {
    B <- nrow(s$pedons)
    net <- lapply(fit$net[setdiff(names(fit$net), "U")], dpl_tensor)
    list(B = B, X = dpl_tensor(sweep(sweep(as.matrix(factors(s$pedons)), 2, fit$centre), 2, fit$scale, "/")), age = dpl_tensor(age), fo = fo,
         state = dpl_state(net, dpl_start_clay(s$pedons$clay0, B, GRID) * torch::torch_exp(net$log_clay), GRID, B, dpl_iron(NULL, B)),
         design = pg_obs_design(s$obs, GRID), vars = if (rc) c("soc", "d14c") else "soc", processes = if (rc) fit$processes else setdiff(fit$processes, "radiocarbon"))
  }
  year <- ifelse(is.na(r$pedons$year), 1850, r$pedons$year)
  parts <- list(part_of(list(pedons = s$pedons, obs = s$obs[, c("profile", "top", "bottom", "soc")]), fit$age[seq_len(n)], forcing_of(s$pedons), FALSE),
                part_of(list(pedons = r$pedons, obs = r$obs[, c("profile", "top", "bottom", "soc", "d14c")]), fit$age[n + seq_len(nrow(r$pedons))],
                        pg_forcing(temp = r$pedons$mat, perc = pg_percolation(r$pedons$map, r$pedons$mat), B = nrow(r$pedons), year = year), TRUE))
  base <- c(stats::setNames(fit$net$intercept, fit$learn), stats::setNames(as.numeric(fit$net$shared), fit$shared))
  at <- base
  if (how == "own50") at[["q_min"]] <- log(0.05)
  free <- dpl_tensor(at[REFIT])$requires_grad_(TRUE)
  own <- how != "same"
  input <- dpl_tensor(numeric(sum(vapply(parts, `[[`, 0, "B"))))$requires_grad_(own)
  held <- lapply(fit$net[setdiff(names(fit$net), "U")], dpl_tensor)
  put <- function(names) {
    torch::torch_stack(lapply(names, function(v) if (v %in% REFIT) free[match(v, REFIT)] else dpl_tensor(base[[v]])$squeeze()))
  }
  loss_of <- function() {
    net <- held
    net$intercept <- put(fit$learn)
    net$shared <- put(fit$shared)
    # the prior of the fits, sd 2 around the starting values
    from <- vapply(REFIT, function(v) {
      if (tr[[v]] == "logit") stats::qlogis(fit$start[[v]]) else log(fit$start[[v]])
    }, 0)
    out <- 0.5 * ((free - dpl_tensor(from)) / 2)$pow(2)$sum() + 0.5 * (input / 0.7)$pow(2)$sum()
    done <- 0
    for (q in parts) {
      p <- dpl_params(net, start, fit$learn, fit$shared, q$X, seq_len(q$B), fit$climate, transform = tr)
      p$I_tot <- 0.3 * torch::torch_exp(input[done + seq_len(q$B)])
      sim <- pg_simulate(p, GRID, years = q$age, steps = fit$steps, forcing = q$fo, state = q$state, processes = q$processes)
      e <- log_residuals(pg_observe(sim, q$design, q$vars), q$design, list(soc = SETTINGS$sigma, d14c = 0.1))
      out <- out + 0.5 * e$pow(2)$sum()
      done <- done + q$B
    }
    out
  }
  opt <- torch::optim_adam(if (own) list(free, input) else list(free), lr = 0.05)
  loss <- numeric(iter)
  t0 <- Sys.time()
  for (k in seq_len(iter)) {
    if (k == round(0.75 * iter)) opt$param_groups[[1]]$lr <- 0.015
    opt$zero_grad()
    l <- loss_of()
    l$backward()
    opt$step()
    loss[k] <- l$item()
  }
  value <- stats::setNames(as.numeric(torch::as_array(free$detach())), REFIT)
  cat(f, how, "; seconds per step", format(as.numeric(Sys.time() - t0, units = "secs") / iter, digits = 2), "; loss", format(loss[unique(pmax(c(1, round(iter / 2), iter - 10, iter), 1))], digits = 6), "\n")
  new <- fit
  k <- fit$learn %in% REFIT
  new$net$intercept[k] <- value[fit$learn[k]]
  k <- fit$shared %in% REFIT
  new$net$shared[k] <- value[fit$shared[k]]
  if (iter < 50) quit(save = "no")
  # the held-out pedons, and the radiocarbon profiles at the input found for each
  i <- which(d$pedons$fold == f)
  s <- subset_pedons(d, i)
  g <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
  light <- new
  light$processes <- setdiff(fit$processes, "radiocarbon")
  C <- lapply(L, function(l) pools_of(light, s$obs, age, s$pedons, rep(0.3 * exp(l), length(i)), s$pedons$clay0, forcing_of(s$pedons))$C)
  found <- as.numeric(torch::as_array(input$detach()))
  rc <- pools_of(new, r$obs, fit$age[n + seq_len(nrow(r$pedons))], r$pedons, 0.3 * exp(found[-seq_len(n)]), r$pedons$clay0, parts[[2]]$fo)
  saveRDS(list(i = i[s$obs$profile], top = s$obs$top, bottom = s$obs$bottom, y = log(s$obs$soc), C = C, rc = rc, rc_obs = r$obs, rc_site = r$pedons[, c("lat", "lon")],
               value = value, before = base[REFIT], input = found, loss = loss), sprintf("dev/output/m5r_deeprefit_%d_%s.rds", f, how))
  quit(save = "no")
}

if (part == "slope") {
  X <- readRDS("dev/output/m5r_extracts.rds")
  z <- readRDS("dev/output/m5r_input_response.rds")
  e <- do.call(rbind, lapply(1:5, function(f) {
    j <- which(d$pedons$fold[d$obs$profile] == f)
    j <- j[order(d$obs$profile[j], d$obs$top[j])]
    q <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$pred
    stopifnot(identical(q$soc, d$obs$soc[j]))
    data.frame(row = j, i = d$obs$profile[j], top = d$obs$top[j], mid = (d$obs$top[j] + d$obs$bottom[j]) / 2, e = log(q$soc) - log(q$pred_soc))
  }))
  # estimated organic carbon (total carbon) where there is one, else Walkley-Black
  e$wb <- !is.finite(X$oc_est[e$row])
  e$least <- d$obs$oc[e$row] < 0.15
  e <- e[is.finite(e$e), ]
  carry <- function(e, how) {
    band <- cut(e$mid, BREAKS)
    r <- e$e - stats::ave(e$e, band)
    P <- factor(e$i, sort(unique(e$i)))
    o <- order(P, e$top)
    up <- o[e$mid[o] <= 30]
    first <- up[!duplicated(P[up])]
    rest <- setdiff(up, first)
    m <- function(j) as.numeric(tapply(r[j], P[j], mean))
    a1 <- m(first)
    a2 <- m(rest)
    a <- m(up)
    n <- as.numeric(table(P[up]))
    s2 <- sum((r[up] - stats::ave(r[up], P[up]))^2) / sum(pmax(n - 1, 0))
    block <- d$pedons$block[as.integer(levels(P))]
    x <- as.numeric(tapply(z$x[z$mid <= 30], factor(z$i[z$mid <= 30], levels(P)), mean))
    do.call(rbind, lapply(levels(band)[3:5], function(v) {
      b <- m(which(band == v))
      # the second horizon as the instrument of the first and the first of the
      # second, their mean
      iv <- function(j) {
        j <- j[is.finite(a1[j]) & is.finite(a2[j]) & is.finite(b[j])]
        (stats::cov(a2[j], b[j]) + stats::cov(a1[j], b[j])) / 2 / stats::cov(a1[j], a2[j])
      }
      noise <- function(j) {
        j <- j[is.finite(a[j]) & is.finite(b[j])]
        stats::cov(a[j], b[j]) / (stats::var(a[j]) - mean(s2 / n[j]))
      }
      w <- z$i %in% as.integer(levels(P)) & cut(z$mid, BREAKS) == v
      y <- as.numeric(tapply(z$x[w], factor(z$i[w], levels(P)), mean))
      q <- ci(draws(block, iv))
      q2 <- ci(draws(block, noise))
      data.frame(horizons = how, cm = v, pedons = sum(is.finite(a1) & is.finite(a2) & is.finite(b)), instrument = iv(seq_along(b)), low = q[1], high = q[2],
                 noise_allowed = noise(seq_along(b)), low2 = q2[1], high2 = q2[2], model = stats::median(y / x, na.rm = TRUE))
    }))
  }
  cat("Error below for one unit of error above 30 cm\n")
  show(rbind(carry(e, "all"), carry(e[!e$wb, ], "total carbon"), carry(e[e$wb, ], "Walkley-Black"), carry(e[!e$least, ], "OC of 0.15 % and more")))
  quit(save = "no")
}

# the law in the package: pg_topsoil_input() and pg_predict_dpl() with
# `n_min = 1`, at the defaults of the package
if (part == "package") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$fit
  s <- subset_pedons(d, which(d$pedons$fold == f))
  g <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(g), 1, g)
  o <- s$obs[, c("profile", "top", "bottom", "soc")]
  up <- (o$top + o$bottom) / 2 <= 30 & is.finite(log(o$soc))
  out <- lapply(list("one capacity" = NULL, "n_min = 1" = list(n_min = 1)), function(fixed) {
    I <- pg_topsoil_input(fit, o[up, ], GRID, horizons = "all", age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons), fixed = fixed)
    log(pg_predict_dpl(fit, o, GRID, age = age, covariates = factors(s$pedons), initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons),
                       vars = "soc", fixed = c(fixed, list(I_tot = I)))$pred_soc)
  })
  saveRDS(out, sprintf("dev/output/m5r_deeppkg_%d.rds", f))
  quit(save = "no")
}

Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_deepinput_%d.rds", f)))
at0 <- which(L == 0)
q <- do.call(rbind, lapply(1:5, function(f) data.frame(fold = f, i = Z[[f]]$i, top = Z[[f]]$top, mid = (Z[[f]]$top + Z[[f]]$bottom) / 2, y = Z[[f]]$y)))
q$block <- d$pedons$block[q$i]
C <- lapply(seq_along(L), function(k) do.call(rbind, lapply(Z, function(z) z$C[[k]])))
band <- cut(q$mid, BREAKS)

if (part == "poolstable") {
  young <- C[[at0]][, 1:3]
  cat("the fast, slow and deep pools are in proportion to the input: largest error of the log",
      format(max(abs(log(rowSums(C[[length(L)]][, 1:3]) / rowSums(young)) - 3)), digits = 2), "\n")
  C0 <- C[[at0]]
  up <- C[[at0 + 1]]
  share <- C0 / rowSums(C0)
  resp <- (up - C0) / C0 / (exp(0.5) - 1)
  resp[C0 < 1e-9] <- 0
  cat("\nShare of the carbon by pool (mean over the horizons; f fast, s slow, d deep, i inherited, m held by the clay)\n")
  print(round(apply(share, 2, function(v) tapply(v, band, mean)), 3))
  cat("\nResponse of each pool to the input (1: in proportion), median\n")
  print(round(apply(resp, 2, function(v) tapply(v, band, stats::median)), 3))
  cat("\nWhat is missing to the response of the whole, by pool (mean)\n")
  miss <- share * (1 - resp)
  print(round(cbind(apply(miss, 2, function(v) tapply(v, band, mean)), whole = tapply(rowSums(miss), band, mean)), 3))
}

# The carbon of each law at the log factor `l` of each horizon: the pools in
# proportion as they are, the others following the input or not
law_of <- function(clay, inherited, C = get("C", globalenv())) {
  C0 <- C[[at0]]
  Cm <- vapply(C, function(x) x[, "Cm"], numeric(nrow(C0)))
  # `clay` between 0 and 1: the capacity goes as that power of the input
  function(l, rows = seq_len(nrow(C0))) {
    l <- pmin(pmax(l, min(L)), max(L))
    k <- pmin(findInterval(l, L), length(L) - 1L)
    w <- (l - L[k]) / (L[k + 1] - L[k])
    held <- C0[rows, "Cm"]^clay * exp(clay * l) * ((1 - w) * Cm[cbind(rows, k)] + w * Cm[cbind(rows, k + 1)])^(1 - clay)
    log(rowSums(C0[rows, 1:3, drop = FALSE]) * exp(l) + held + C0[rows, "Ci"] * exp(inherited * l))
  }
}
# the most probable log factor of each pedon from its horizons `use`, as
# pg_topsoil_input() finds it: sigma 0.5, prior sd 0.7
find_input <- function(law, use, P) {
  try <- seq(-3, 3, by = 0.02)
  cost <- vapply(try, function(l) as.numeric(tapply(((q$y[use] - law(rep(l, length(use)), use)) / 0.5)^2, P[use], sum)) + (l / 0.7)^2, numeric(nlevels(P)))
  try[max.col(-cost, ties.method = "first")]
}
LAWS <- list("as it is" = c(FALSE, FALSE), "clay follows" = c(TRUE, FALSE), "inherited follows" = c(FALSE, TRUE), "both follow" = c(TRUE, TRUE))
if (part == "laws") {
  up <- which(q$mid <= 30 & is.finite(q$y))
  low <- which(q$mid > 30 & is.finite(q$y) & q$i %in% q$i[up])
  P <- factor(q$i, sort(unique(q$i[up])))
  find <- function(law) find_input(law, up, P)
  zero <- (q$y - law_of(FALSE, FALSE)(numeric(nrow(q))))[low]
  E <- lapply(LAWS, function(a) {
    law <- law_of(a[1], a[2])
    l <- find(law)
    q$y[low] - law(l[as.integer(P[low])], low)
  })
  cat("Carbon below 30 cm of the held-out pedons, told their horizons above 30 cm;", length(low), "horizons; without them RMSLE", format(rms(zero), digits = 3), "\n")
  show(do.call(rbind, lapply(names(E)[-1], function(n) cbind(law = n, versus(E[[n]], E[[1]], q$block[low])))))
  cat("\nby depth\n")
  k <- cut(q$mid[low], BREAKS[3:6])
  print(round(vapply(c(list("not told" = zero), E), function(r) tapply(r, k, rms), numeric(3)), 3))
  cat("\nbias by depth (measured less predicted, log)\n")
  print(round(vapply(c(list("not told" = zero), E), function(r) tapply(r, k, mean), numeric(3)), 3))
  # after the first results: how far the clay follows
  POWER <- seq(0, 1.5, by = 0.25)
  S <- vapply(POWER, function(s) {
    law <- law_of(s, 0)
    q$y[low] - law(find(law)[as.integer(P[low])], low)
  }, numeric(length(low)))
  best <- vapply(1:5, function(f) which.min(apply(S[q$fold[low] != f, ], 2, rms)), 0L)
  cat("\nThe clay-held carbon as a power of the input\n")
  show(data.frame(power = POWER, rmsle = apply(S, 2, rms)))
  cat("chosen on the other folds:", POWER[best], "\n")
  show(versus(S[cbind(seq_along(low), best[q$fold[low]])], E[[1]], q$block[low]))
  cat("\nby fold\n")
  print(round(vapply(c(list("not told" = zero), E), function(r) tapply(r, q$fold[low], rms), numeric(5)), 3))
}

if (part == "radiocarbon") {
  RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon
  site <- paste(round(RC$pedons$lat, 1), round(RC$pedons$lon, 1))
  o <- RC$obs
  mid <- (o$top + o$bottom) / 2
  one <- lapply(1:5, function(f) {
    z <- Z[[f]]
    C0 <- z$rc[[1]]$C
    R0 <- z$rc[[1]]$R
    C1 <- z$rc[[2]]$C
    R1 <- z$rc[[2]]$R
    a <- exp(0.5)
    d14 <- function(C, R) 1000 * (rowSums(R) / rowSums(C) - 1)
    # the change of the Delta-14C for that of the log carbon under each law
    change <- vapply(LAWS, function(w) {
      C2 <- C1
      R2 <- R1
      if (w[1]) {
        C2[, "Cm"] <- a * C0[, "Cm"]
        R2[, "Rm"] <- a * R0[, "Rm"]
      }
      if (w[2]) {
        C2[, "Ci"] <- a * C0[, "Ci"]
        R2[, "Ri"] <- a * R0[, "Ri"]
      }
      (d14(C2, R2) - d14(C0, R0)) / log(rowSums(C2) / rowSums(C0))
    }, numeric(nrow(o)))
    C2 <- z$rc[[3]]$C
    change <- cbind(change, "slower decay" = (d14(C2, z$rc[[3]]$R) - d14(C0, R0)) / log(rowSums(C2) / rowSums(C0)))
    data.frame(fold = f, row = seq_len(nrow(o)), used = z$rc_used[o$profile], soc = log(o$soc / rowSums(C0)), d14 = o$d14c - d14(C0, R0), change, check.names = FALSE)
  })
  r <- do.call(rbind, one)
  r$profile <- o$profile[r$row]
  r$mid <- mid[r$row]
  r <- r[is.finite(r$soc) & is.finite(r$d14) & r$used, ]
  # the mean over the folds a horizon is in
  m <- stats::aggregate(r[, c("soc", "d14", names(LAWS), "slower decay", "profile", "mid")], list(row = r$row), mean)
  m$band <- cut(m$mid, c(0, 30, 60, 200))
  m$site <- site[m$profile]
  dated <- RC$pedons$dated[m$profile]
  young <- RC$pedons$age_prior[m$profile] <= 3e4
  # after the first results: the dated profiles alone, whose ages cannot take
  # up the error, and the young ones; and the decay as the cause
  show(do.call(rbind, lapply(c("(30,200]", "(0,30]", "(30,60]", "(60,200]", "(30,200] dated", "(30,200] to 30 kyr", "(30,200] older"), function(v) {
    w <- m[if (startsWith(v, "(30,200]")) m$mid > 30 & (if (grepl("dated", v)) dated else if (grepl("kyr", v)) young else if (grepl("older", v)) !young else TRUE) else m$band == v, ]
    # the error less its mean by depth band
    x <- w$soc - stats::ave(w$soc, w$band)
    y <- w$d14 - stats::ave(w$d14, w$band)
    f <- function(j) stats::cov(x[j], y[j]) / stats::var(x[j])
    b <- ci(draws(w$site, f))
    data.frame(cm = v, horizons = nrow(w), profiles = length(unique(w$profile)), sites = length(unique(w$site)), measured = f(seq_along(x)), low = b[1], high = b[2],
               t(vapply(c(names(LAWS), "slower decay"), function(n) mean(w[[n]]), 0)), check.names = FALSE)
  })))
}

if (part == "refittable") {
  up <- which(q$mid <= 30 & is.finite(q$y))
  low <- which(q$mid > 30 & is.finite(q$y) & q$i %in% q$i[up])
  P <- factor(q$i, sort(unique(q$i[up])))
  HOW <- c("same", "own", "own50")
  X <- lapply(stats::setNames(HOW, HOW), function(h) lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_deeprefit_%d_%s.rds", f, h))))
  score <- function(C, clay = 0) {
    law <- law_of(clay, 0, C)
    l <- find_input(law, up, P)
    list(told = (q$y[low] - law(l[as.integer(P[low])], low)), not = q$y - law(numeric(nrow(q))))
  }
  E <- lapply(X, function(x) {
    stopifnot(identical(unlist(lapply(x, `[[`, "i")), q$i), identical(unlist(lapply(x, `[[`, "top")), q$top))
    score(lapply(seq_along(L), function(k) do.call(rbind, lapply(x, function(z) z$C[[k]]))))
  })
  E <- c(list(reference = score(C), "clay follows" = score(C, 1)), E)
  ok <- is.finite(q$y)
  cat("Carbon below 30 cm, told the horizons above 30 cm, against `same`\n")
  show(do.call(rbind, lapply(names(E), function(n) cbind(fit = n, versus(E[[n]]$told, E$same$told, q$block[low])))))
  k <- cut(q$mid[low], BREAKS[3:6])
  print(round(vapply(E, function(r) tapply(r$told, k, rms), numeric(3)), 3))
  cat("\nCarbon of all horizons, not told, against `same`\n")
  show(do.call(rbind, lapply(names(E), function(n) cbind(fit = n, versus(E[[n]]$not[ok], E$same$not[ok], q$block[ok])))))
  # after the first results: is it a wrong level, or the wrong shape?
  cat("\nnot told: bias by depth (measured less predicted, log), and RMSLE without it\n")
  print(round(vapply(E, function(r) as.numeric(tapply(r$not[ok], band[ok], mean)), numeric(5)), 3))
  print(round(vapply(E, function(r) rms(r$not[ok] - stats::ave(r$not[ok], band[ok])), 0), 3))
  cat("mean of the log input found for the training pedons:", format(vapply(X, function(x) mean(vapply(x, function(z) mean(z$input), 0)), 0), digits = 2), "\n")
  cat("\nThe radiocarbon profiles: Delta-14C (per mil) and log carbon; and the slope of section 4 of the rules\n")
  show(do.call(rbind, lapply(HOW, function(h) do.call(rbind, lapply(1:5, function(f) {
    z <- X[[h]][[f]]
    p <- rowSums(z$rc$C)
    r <- 1000 * (rowSums(z$rc$R) / p - 1) - z$rc_obs$d14c
    deep <- (z$rc_obs$top + z$rc_obs$bottom) / 2 > 30
    data.frame(fit = h, fold = f, rmse = rms(r[is.finite(r)]), bias = mean(r, na.rm = TRUE), rmse_deep = rms(r[deep & is.finite(r)]), bias_deep = mean(r[deep], na.rm = TRUE),
               soc = rms(stats::na.omit(log(z$rc_obs$soc / p))))
  })))))
  cat("\nParameters: the reference, and each fit (medians over the folds)\n")
  real <- function(v) ifelse(names(v) %in% c("f14_inh", "f_min", "x_min"), stats::plogis(v), exp(v))
  med <- function(x, w) apply(vapply(x, function(z) real(stats::setNames(z[[w]], REFIT)), numeric(length(REFIT))), 1, stats::median)
  values <- signif(cbind(reference = med(X$same, "before"), vapply(X, med, numeric(length(REFIT)), w = "value")), 3)
  rownames(values) <- REFIT
  print(values)
  cat("\ncapacity of the clay by fold:", vapply(X, function(x) paste(signif(vapply(x, function(z) exp(z$value[["q_min"]]), 0), 2), collapse = " "), ""), sep = "\n")
  cat("\nsd of the log input found for the training pedons:", format(vapply(X, function(x) mean(vapply(x, function(z) stats::sd(z$input), 0)), 0), digits = 2), "\n")
  cat("\nResponse of the carbon to the input, median by depth\n")
  a0 <- which(L == 0)
  print(round(vapply(X, function(x) {
    y <- unlist(lapply(x, function(z) log(rowSums(z$C[[a0 + 1]]) / rowSums(z$C[[a0]])) / 0.5))
    as.numeric(tapply(y, band, stats::median))
  }, numeric(5)), 3))
}

if (part == "packagetable") {
  z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_deeppkg_%d.rds", f)))
  low <- which(q$mid > 30 & is.finite(q$y) & q$i %in% q$i[q$mid <= 30 & is.finite(q$y)])
  e <- lapply(stats::setNames(names(z[[1]]), names(z[[1]])), function(n) (q$y - unlist(lapply(z, `[[`, n)))[low])
  cat("pg_topsoil_input() told the horizons above 30 cm: carbon below 30 cm,", length(low), "horizons\n")
  show(versus(e[["n_min = 1"]], e[["one capacity"]], q$block[low]))
  print(round(vapply(e, function(r) tapply(r, cut(q$mid[low], BREAKS[3:6]), rms), numeric(3)), 3))
}
