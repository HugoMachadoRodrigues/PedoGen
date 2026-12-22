# Latent ages tied by landform (design.md, section 6.3 item 18;
# design/m5-regional-results.md section 21).
# Usage (from the package root): Rscript dev/sci_tied_ages.R <part>
#   twin <seed>: synthetic soils of a group with a prior three times too
#     old, next to six dated ones, with errors the model does not explain;
#     the age of the group and the weathering rate with one age per profile
#     and with one shift for the group.
#   shift <model>: a fit with one latent age per profile predicts the
#     held-out pedons at the prior median of their landform though its
#     rates were learned at other ages. Here they are predicted at that
#     median times the mean factor of the training pedons of their group,
#     without a refit. Writes dev/output/m5r_shift_<model>.rds.
#   compare (after `shift` for linear_cm14xs and linear_cm14xt,
#     dev/m5r_compare.R, dev/m5r_chrono.R and dev/m5r_radiocarbon_eval.R):
#     the _cm14xsg and _cm14xtg fits against those with one age per profile.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
show <- function(x) print(x, digits = 3, row.names = FALSE)

if (part == "twin") {
  seed <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  set.seed(seed)
  g <- pg_grid(1, 0.1)
  n <- 40
  # the soils of the group scatter around 20 kyr (sd 0.5 of the log age)
  ages <- c(20000 * exp(stats::rnorm(n, 0, 0.5)), 1e3, 3e3, 1e4, 3e4, 1e5, 2e5)
  B <- length(ages)
  undated <- seq_len(B) <= n
  temp <- stats::runif(B, 5, 20)
  sim <- pg_simulate(pg_params(B = B), g, years = ages, steps = 20, forcing = pg_forcing(temp = temp, B = B),
                     state = pg_initial_state(g, clay = 100, primary = 300, B = B))
  h <- pg_as_horizons(sim, spc = FALSE)
  id <- match(h$id, unique(h$id))
  # error of each profile and of each horizon, on the log scale
  noise <- function(sd) exp(stats::rnorm(B, 0, sd)[id] + stats::rnorm(length(id), 0, 0.2))
  obs <- data.frame(profile = id, top = h$top, bottom = h$bottom, soc = h$soc * noise(0.4), clay = h$clay * noise(0.3))
  prior <- ifelse(undated, 60000, ages)
  fit <- function(...) {
    pg_fit_dpl(obs, g, age = prior, site = seq_len(B), covariates = data.frame(temp = temp),
               learn = c("ks", "kw"), shared = character(), fit_initial = character(),
               forcing = pg_forcing(temp = temp, B = B), steps = 20, sigma = 0.2, iter = 120, lr = 0.05, ...)
  }
  runs <- list(prior = fit(), free = fit(fit_age = undated, age_sd = 1.2),
               tied = fit(fit_age = undated, age_sd = 1.2, age_group = ifelse(undated, "g", NA)))
  for (m in names(runs)) {
    r <- runs[[m]]
    cat(sprintf("seed %d  %-5s  group age %6.0f (true %6.0f)  kw / true %.2f  ks / true %.2f  sd of log(age / true) %.2f\n",
                seed, m, exp(mean(log(r$age[undated]))), exp(mean(log(ages[undated]))),
                exp(mean(log(r$estimates$kw))) / as.numeric(pg_params()$kw),
                exp(mean(log(r$estimates$ks))) / as.numeric(pg_params()$ks),
                stats::sd(log(r$age / ages)[undated])))
  }
}

if (part == "shift") {
  model <- commandArgs(trailingOnly = TRUE)[2]
  d <- readRDS("dev/output/m5r_data.rds")
  rows <- list()
  factors_of <- list()
  for (k in 1:5) {
    o <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, model))
    n0 <- if (is.null(o$n_kssl)) sum(o$train %in% d$pedons$pedon_key) else o$n_kssl
    i <- seq_len(n0)
    group <- d$pedons$age_group[match(o$train[i], d$pedons$pedon_key)]
    r <- log(o$fit$age[i] / o$age_prior[i])
    # the mean of the group, shrunk to 0 by the weight of one pedon
    shift <- tapply(r, group, function(x) sum(x) / (length(x) + 1))
    te <- subset_pedons(d, which(d$pedons$fold == k))
    s <- as.numeric(shift[te$pedons$age_group])
    s[is.na(s)] <- 0
    factors_of[[k]] <- exp(shift)
    for (at in c("prior", "group")) {
      p <- pg_predict_dpl(o$fit, te$obs, GRID, age = te$pedons$age_prior * if (at == "group") exp(s) else 1,
                          covariates = factors(te$pedons), initial_clay = te$pedons$clay0,
                          forcing = forcing_of(te$pedons), vars = c("soc", "clay"))
      for (v in c("soc", "clay")) {
        rows[[length(rows) + 1]] <- data.frame(model = model, fold = k, ages = at, var = v,
          rmsle = log_metrics(te$obs[[v]], p[[paste0("pred_", v)]])[["rmsle"]])
      }
    }
  }
  rows <- do.call(rbind, rows)
  saveRDS(list(metrics = rows, factors = factors_of), sprintf("dev/output/m5r_shift_%s.rds", model))
  show(stats::aggregate(rmsle ~ model + ages + var, rows, mean))
}

if (part == "compare") {
  d <- readRDS("dev/output/m5r_data.rds")
  FREE <- c("linear_cm14xs", "linear_cm14xt")
  TIED <- paste0(FREE, "g")
  REF <- c("known_cm14xs", "known_cm14xt")
  read <- function(k, m) readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, m))

  space <- do.call(rbind, lapply(FREE, function(m) readRDS(sprintf("dev/output/m5r_shift_%s.rds", m))$metrics))
  for (m in c(TIED, REF)) for (k in 1:5) {
    o <- read(k, m)
    te <- subset_pedons(d, which(d$pedons$fold == k))
    preds <- if (m %in% TIED) list(prior = o$pred_prior, group = o$pred) else list(prior = o$pred)
    for (at in names(preds)) for (v in c("soc", "clay")) {
      space <- rbind(space, data.frame(model = m, fold = k, ages = at, var = v,
        rmsle = log_metrics(te$obs[[v]], preds[[at]][[paste0("pred_", v)]])[["rmsle"]]))
    }
  }
  cat("\nSpace: RMSLE, mean of the folds, held-out pedons at the prior median of their group or at its fitted age\n")
  show(stats::reshape(stats::aggregate(rmsle ~ model + ages + var, space, mean),
                      idvar = c("model", "ages"), timevar = "var", direction = "wide"))

  cat("\nThe same by held-out fold\n")
  f <- stats::reshape(space, idvar = c("model", "ages", "var"), timevar = "fold", direction = "wide")
  show(f[order(f$var, f$ages, f$model), ])

  ch <- readRDS("dev/output/m5r_chrono.rds")
  ch <- ch[ch$var %in% c("soc", "clay") & ch$model %in% c(FREE, TIED, REF) & ch$fold == CHRONO_FOLD[ch$site], ]
  for (v in c("rmsle", "bias")) {
    w <- stats::reshape(ch[, c("var", "model", "site", v)], idvar = c("var", "model"), timevar = "site",
                        direction = "wide")
    names(w) <- sub(paste0(v, "."), "", names(w), fixed = TRUE)
    w$mean <- rowMeans(w[, names(CHRONO_FOLD)])
    cat("\nTime, each chronosequence by the fold that leaves it out:", v, "\n")
    show(w[order(w$var, w$model), ])
  }

  # The interval resamples the profiles within each chronosequence: it covers
  # the profiles scored, not the choice of the four sites nor the optimiser.
  cat("\nTime, paired differences of the RMSLE (a minus b, mean of the four chronosequences), 95 %\n")
  cat("bootstrap interval over the profiles, and profiles where a has the smaller error\n")
  e2 <- list()
  for (s in names(CHRONO_FOLD)) {
    site <- prepare_chrono(s, max_depth = 200)
    p <- chrono_pedons(site, d)
    obs <- site$obs[, c("profile", "top", "bottom", "soc", "clay")]
    for (m in c(FREE, TIED, REF)) {
      q <- pg_predict_dpl(read(CHRONO_FOLD[[s]], m)$fit, obs, GRID, age = site$ages, covariates = factors(p),
                          initial_clay = p$clay0, forcing = forcing_of(p), vars = c("soc", "clay"))
      for (v in c("soc", "clay")) {
        e2[[length(e2) + 1]] <- data.frame(site = s, id = paste(s, q$profile), top = q$top, var = v, model = m,
          e2 = (log(q[[paste0("pred_", v)]]) - log(q[[v]]))^2)
      }
    }
  }
  e2 <- do.call(rbind, e2)
  e2 <- e2[is.finite(e2$e2), ]
  paired <- function(a, b, v) {
    x <- merge(e2[e2$model == a & e2$var == v, ], e2[e2$model == b & e2$var == v, ], by = c("site", "id", "top"))
    rms_diff <- function(z) sqrt(mean(z$e2.x)) - sqrt(mean(z$e2.y))
    site_mean <- function(z) mean(vapply(split(z, z$site), rms_diff, 0))
    l <- split(x, x$id)
    by_site <- split(seq_along(l), vapply(l, function(z) z$site[1], ""))
    set.seed(1)
    boot <- replicate(2000, site_mean(do.call(rbind, l[unlist(lapply(by_site, function(j) {
      j[sample.int(length(j), replace = TRUE)]
    }))])))
    ci <- stats::quantile(boot, c(0.025, 0.975))
    data.frame(var = v, a = a, b = b, difference = site_mean(x), lower = ci[[1]], upper = ci[[2]],
               better = sum(vapply(l, rms_diff, 0) < 0), profiles = length(l))
  }
  pairs <- list(c(TIED[2], TIED[1]), c(TIED[1], FREE[1]), c(TIED[2], FREE[2]), c(TIED[1], REF[1]), c(TIED[2], REF[2]))
  show(do.call(rbind, lapply(c("clay", "soc"), function(v) {
    do.call(rbind, lapply(pairs, function(x) paired(x[1], x[2], v)))
  })))

  RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon$pedons
  p <- readRDS("dev/output/m5r_radiocarbon_eval.rds")$pred
  p <- p[p$model %in% c(FREE, TIED, REF) & is.finite(p$d14c) & is.finite(p$pred_d14c) & !RC$drop[p$profile], ]
  p$e <- p$pred_d14c - p$d14c
  p$chrono <- RC$chrono[p$profile]
  score <- function(x, by) {
    a <- stats::aggregate(x$e, x[by], function(v) c(rmse = sqrt(mean(v^2)), bias = mean(v), n = length(v)))
    cbind(a[by], a$x)
  }
  cat("\nDelta-14C (per mil), all profiles, mean of the folds; then below 30 cm on the soils left out\n")
  show(score(p, "model"))
  show(score(p[!is.na(p$chrono) & p$fold == CHRONO_FOLD[p$chrono] & p$top > 30, ], c("model", "chrono")))

  cat("\nFactor on the prior age of each group: median and range of the folds\n")
  prior <- stats::setNames(d$age_prior$median, d$age_prior$group)
  span <- function(l, g) {
    x <- vapply(l, function(f) unname(f[g]), 0)
    sprintf("%.2f (%.2f-%.2f)", stats::median(x, na.rm = TRUE), min(x, na.rm = TRUE), max(x, na.rm = TRUE))
  }
  tied <- lapply(TIED, function(m) lapply(1:5, function(k) read(k, m)$fit$age_factor))
  free <- lapply(FREE, function(m) lapply(readRDS(sprintf("dev/output/m5r_shift_%s.rds", m))$factors, unlist))
  g <- names(prior)
  tab <- data.frame(group = g, prior = prior[g], pedons = as.integer(table(d$pedons$age_group)[g]))
  for (i in 1:2) {
    tab[[FREE[i]]] <- vapply(g, function(x) span(free[[i]], x), "")
    tab[[TIED[i]]] <- vapply(g, function(x) span(tied[[i]], x), "")
  }
  show(tab)

  cat("\nFitted parameters and median KSSL fitted / prior age of each fold\n")
  rows <- list()
  for (m in c(FREE, TIED)) for (k in 1:5) {
    o <- read(k, m)
    v <- function(nm) stats::median(as.numeric(o$fit$estimates[[nm]]))
    i <- seq_len(o$n_kssl)
    rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, loss = utils::tail(o$fit$loss, 1),
      f_min = v("f_min"), q_min = v("q_min"), k_min = v("k_min"), x_min = v("x_min"), c_inh = v("c_inh"),
      f_doc = v("f_doc"), kw = v("kw"), kd = v("kd"), ages = stats::median(o$fit$age[i] / o$age_prior[i]))
  }
  show(do.call(rbind, rows))
}
