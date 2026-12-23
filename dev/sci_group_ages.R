# Why the latent ages of old landforms come out at 4-12 kyr (design.md,
# section 6.3 item 19).
# Usage (from the package root): Rscript dev/sci_group_ages.R <part>
#   data: the clay of the profiles against the clay they start from, for the
#     KSSL pedons by group and the dated chronosequences by age. A KSSL pedon
#     starts from the clay of its own deepest horizon, a chronosequence from
#     that of its youngest soil: here both rules on the dated soils.
#   trend: does the clay of the KSSL pedons rise with the age of their
#     landform, as that of the dated soils does with their age?
#   scan <fold> <model>: the misfit of each training pedon and of the
#     chronosequences left out by the fold at a grid of ages, at the fitted
#     rates (no refit). Writes dev/output/m5r_agescan_<fold>_<model>.rds.
#   ages <model> (after `scan` for the five folds): the age that each group,
#     and the dated soils under both rules, take at the fitted rates.
#   shape <model> (after `scan`): the same from the shape of the clay profile
#     alone, without the mean log error of each profile.
#   response <fold> <model>: the amount and the contrast of the clay of the
#     fitted model against age.
#   twin <fold> <model>: synthetic KSSL pedons whose true ages are those of
#     the priors, made by the fitted model; the age of each group with each
#     possible cause on its own (the start of the clay, ages and rates that
#     scatter between the pedons of a group).
#   start <seed>: a synthetic region with undated soils on three landforms of
#     5, 30 and 120 kyr, whose parent materials differ from soil to soil,
#     next to eight dated soils with a known one; the rates and the ages of
#     the landforms fitted with each soil started from its deepest horizon
#     (`own`), with the start estimated (`latent`, `fit_clay` of
#     pg_fit_dpl()) and with the true start (`true`).
#   matched <fold> <model>, then matched_ages <model>: the start of the clay
#     solved for each age from the deepest horizon. Writes
#     dev/output/m5r_agematch_<fold>_<model>.rds.
#   refit (after dev/m5r_run.R, dev/m5r_chrono.R and
#     dev/m5r_radiocarbon_eval.R for the four models): the regional fits with
#     the start of the clay estimated (_cm14xtgc, _cm14xtc) against those
#     that start from the deepest horizon (_cm14xtg, _cm14xt).
#   trust <fold> <model>, then trust_table: how far the start of a new
#     pedon should follow its deepest horizon (`sigma` of pg_parent_clay()),
#     on 200 training pedons, whose other horizons are scored, and on the
#     held-out ones. Writes dev/output/m5r_trust_<fold>_<model>.rds.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
show <- function(x) print(x, digits = 3, row.names = FALSE)
d <- readRDS("dev/output/m5r_data.rds")

# clay of the deepest horizon of each profile
own_clay0 <- function(obs, n) {
  vapply(seq_len(n), function(j) {
    x <- obs[obs$profile == j & !is.na(obs$clay), ]
    if (nrow(x)) x$clay[which.max(x$top)] else NA_real_
  }, 0)
}
# thickness-weighted mean clay of 0-100 cm of each profile
mean_clay <- function(obs, n, depth = 100) {
  vapply(seq_len(n), function(j) {
    x <- obs[obs$profile == j & !is.na(obs$clay) & obs$top < depth, ]
    if (nrow(x)) stats::weighted.mean(x$clay, pmin(x$bottom, depth) - x$top) else NA_real_
  }, 0)
}

if (part == "data") {
  k <- data.frame(group = d$pedons$age_group, prior = d$pedons$age_prior, clay0 = d$pedons$clay0,
                  clay = mean_clay(d$obs, nrow(d$pedons)), bottom = tapply(d$obs$bottom, d$obs$profile, max))
  tab <- do.call(rbind, lapply(split(k, k$group), function(x) {
    data.frame(group = x$group[1], prior = x$prior[1], pedons = nrow(x), depth_cm = stats::median(x$bottom),
               start = stats::median(x$clay0), clay = stats::median(x$clay, na.rm = TRUE),
               gain = stats::median(x$clay - x$clay0, na.rm = TRUE),
               share_gaining = mean(x$clay > x$clay0, na.rm = TRUE))
  }))
  cat("KSSL: clay (kg m-3), medians: the start (own deepest horizon), the mean of 0-100 cm, their difference\n")
  show(tab[order(tab$prior), ])
  rows <- do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    n <- length(ch$ages)
    data.frame(site = s, age = ch$ages, youngest = ch$clay0, own = own_clay0(ch$obs, n), clay = mean_clay(ch$obs, n))
  }))
  rows <- rows[is.finite(rows$clay), ]
  rows$class <- cut(rows$age, c(0, 1e4, 5e4, 2e5, Inf), c("< 10 kyr", "10-50 kyr", "50-200 kyr", "> 200 kyr"))
  cat("\nDated chronosequences: the start by the two rules and the gain, medians\n")
  show(do.call(rbind, lapply(split(rows, list(rows$class, rows$site), drop = TRUE), function(x) {
    data.frame(site = x$site[1], age = x$class[1], profiles = nrow(x), youngest = x$youngest[1],
               own = stats::median(x$own), clay = stats::median(x$clay),
               gain_youngest = stats::median(x$clay - x$youngest), gain_own = stats::median(x$clay - x$own))
  })))
  cat("\nLog clay of the own deepest horizon against log age, by site: slope and p value\n")
  show(do.call(rbind, lapply(split(rows, rows$site), function(x) {
    m <- summary(stats::lm(log(own) ~ log(age), x))$coefficients
    data.frame(site = x$site[1], slope = m[2, 1], p = m[2, 4])
  })))
}

if (part == "trend") {
  # Does the clay of the KSSL pedons rise with the age of their landform? The
  # median age of a group in place of the age of the pedon does not bias the
  # slope (Berkson error), if the medians are right.
  p <- d$pedons
  k <- data.frame(factors(p), log_age = log(p$age_prior), fold = p$fold, block = p$block,
                  landform = !grepl("^pm:|^other$", p$age_group),
                  start = log(p$clay0), clay = log(mean_clay(d$obs, nrow(p))))
  k$gain <- k$clay - k$start
  slope <- function(y, x, adjust) {
    f <- stats::reformulate(c("log_age", if (adjust) FACTORS), y)
    est <- function(z) stats::coef(stats::lm(f, z))[["log_age"]]
    b <- split(seq_len(nrow(x)), x$block)
    set.seed(1)
    boot <- replicate(1000, est(x[unlist(b[sample.int(length(b), replace = TRUE)]), ]))
    ci <- stats::quantile(boot, c(0.025, 0.975), na.rm = TRUE)
    data.frame(y = y, adjusted = adjust, n = nrow(x), slope = est(x), low = ci[[1]], high = ci[[2]])
  }
  cat("KSSL pedons with a landform: slope of the log clay on the log prior age (interval: bootstrap of the\n")
  cat("1-degree blocks); start: own deepest horizon, clay: mean of 0-100 cm, gain: their log ratio\n")
  x <- k[k$landform & is.finite(k$clay), ]
  show(do.call(rbind, lapply(c("start", "clay", "gain"), function(y) rbind(slope(y, x, FALSE), slope(y, x, TRUE)))))

  # other marks of age, and other sets of landforms
  layer <- function(j, v) {
    o <- d$obs[d$obs$profile == j & !is.na(d$obs[[v]]) & d$obs$top < 100, ]
    if (nrow(o)) o else NULL
  }
  n <- nrow(p)
  # dithionite iron over clay: iron oxides build up with age, less tied to
  # the texture of the sediment than the clay itself
  k$iron <- log(vapply(seq_len(n), function(j) {
    o <- layer(j, "iron")
    if (is.null(o)) NA_real_ else stats::weighted.mean(o$iron, pmin(o$bottom, 100) - o$top)
  }, 0))
  k$iron_clay <- k$iron - k$clay
  # contrast of the clay: the richest horizon of 0-200 cm over the surface one
  k$contrast <- log(vapply(seq_len(n), function(j) {
    o <- d$obs[d$obs$profile == j, ]
    max(o$clay) / o$clay[which.min(o$top)]
  }, 0))
  k[!is.finite(k$iron), c("iron", "iron_clay")] <- NA
  alluvial <- c("flood plain", "alluvial fan", "terrace", "fan remnant", "marine terrace")
  sets <- list("all landforms" = k$landform, "alluvial landforms" = p$age_group %in% alluvial,
               "without flood plains" = k$landform & p$age_group != "flood plain",
               "well drained alluvial" = p$age_group %in% alluvial & p$drainage_class <= 4)
  cat("\nOther marks of age and sets of landforms, adjusted for the factors\n")
  show(do.call(rbind, lapply(names(sets), function(a) do.call(rbind, lapply(
    c("clay", "contrast", "iron", "iron_clay"), function(y) {
      cbind(set = a, slope(y, k[sets[[a]] & is.finite(k[[y]]), ], TRUE))
    })))))
  cat("\nDated chronosequences, by site\n")
  show(do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    n <- length(ch$ages)
    z <- data.frame(log_age = log(ch$ages), start = log(own_clay0(ch$obs, n)), clay = log(mean_clay(ch$obs, n)))
    z$gain <- z$clay - z$start
    z$contrast <- log(vapply(seq_len(n), function(j) {
      o <- ch$obs[ch$obs$profile == j & !is.na(ch$obs$clay), ]
      if (nrow(o)) max(o$clay) / o$clay[which.min(o$top)] else NA_real_
    }, 0))
    z <- z[is.finite(z$clay), ]
    do.call(rbind, lapply(c("start", "clay", "gain", "contrast"), function(y) {
      m <- stats::lm(stats::reformulate("log_age", y), z)
      ci <- stats::confint(m)["log_age", ]
      data.frame(site = s, y = y, n = nrow(z), slope = stats::coef(m)[["log_age"]], low = ci[[1]], high = ci[[2]])
    }))
  })))
}

AGES <- 10^seq(2.25, 6.5, by = 0.25)
if (part == "scan") {
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  o <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", fold, model))
  # squared log errors of each profile at each age: sum and count by variable
  scan <- function(pedons, obs, clay0, label, start) {
    do.call(rbind, lapply(AGES, function(a) {
      p <- pg_predict_dpl(o$fit, obs, GRID, age = rep(a, nrow(pedons)), covariates = factors(pedons),
                          initial_clay = clay0, forcing = forcing_of(pedons), vars = c("soc", "clay"))
      do.call(rbind, lapply(c("soc", "clay"), function(v) {
        r <- log(p[[paste0("pred_", v)]]) - log(p[[v]])
        ok <- is.finite(r)
        s <- function(x) as.numeric(tapply(x[ok], factor(p$profile[ok], seq_len(nrow(pedons))), sum))
        data.frame(set = label, start = start, profile = seq_len(nrow(pedons)), age = a, var = v,
                   sse = s(r^2), sum = s(r), n = s(rep(1, length(r))))
      }))
    }))
  }
  tr <- subset_pedons(d, match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key))
  out <- list(kssl = scan(tr$pedons, tr$obs, tr$pedons$clay0, "kssl", "own"), group = tr$pedons$age_group)
  for (s in names(CHRONO_FOLD)[CHRONO_FOLD == fold]) {
    ch <- prepare_chrono(s, max_depth = 200)
    p <- chrono_pedons(ch, d)
    obs <- ch$obs[, c("profile", "top", "bottom", "soc", "clay")]
    own <- own_clay0(obs, nrow(p))
    own[is.na(own)] <- ch$clay0
    out[[s]] <- rbind(scan(p, obs, p$clay0, s, "youngest"), scan(p, obs, own, s, "own"))
    attr(out[[s]], "ages") <- ch$ages
  }
  saveRDS(out, sprintf("dev/output/m5r_agescan_%d_%s.rds", fold, model))
}

if (part == "ages") {
  model <- commandArgs(trailingOnly = TRUE)[2]
  read <- function(k) readRDS(sprintf("dev/output/m5r_agescan_%d_%s.rds", k, model))
  la <- log(AGES)
  fine <- seq(min(la), max(la), length.out = 400)
  # squared error of the profiles `keep` (rows of a scan, one variable or
  # both) when each has the age exp(x) * known / reference
  curve <- function(x, keep, offset) {
    x <- x[x$profile %in% keep & x$n > 0 & !is.na(x$n), ]
    rowSums(vapply(split(x, list(x$profile, x$var), drop = TRUE), function(z) {
      z <- z[order(z$age), ]
      # a spline: with straight lines the minimum always falls on a grid age
      x <- pmin(pmax(fine + offset[z$profile[1]], min(la)), max(la))
      stats::spline(la, z$sse, xout = x, method = "natural")$y
    }, fine))
  }
  best <- function(x, keep, offset) {
    # the span within 2 units of the loss (sigma 0.15), as if horizons were independent
    l <- curve(x, keep, offset) / (2 * SETTINGS$sigma^2)
    ok <- range(fine[l <= min(l) + 2])
    c(best = exp(fine[which.min(l)]), low = exp(ok[1]), high = exp(ok[2]))
  }

  cat("Dated soils: the age the model gives them at the fitted rates (one shift of the log age for the\n")
  cat("profiles of a row) over their known age, by the start of the clay; span within 2 units of loss\n")
  rows <- list()
  for (s in names(CHRONO_FOLD)) {
    x <- read(CHRONO_FOLD[[s]])[[s]]
    known <- attr(x, "ages")
    if (is.null(known)) known <- prepare_chrono(s, max_depth = 200)$ages
    sets <- list("all" = seq_along(known), "< 50 kyr" = which(known < 5e4), "> 50 kyr" = which(known >= 5e4))
    for (v in c("clay", "soc")) for (a in names(sets)) for (st in c("youngest", "own")) {
      i <- sets[[a]]
      ref <- exp(mean(log(known[i])))
      b <- best(x[x$start == st & x$var == v, ], i, log(known / ref))
      rows[[length(rows) + 1]] <- data.frame(var = v, site = s, soils = a, n = length(i), start = st,
        known = ref, age = b[["best"]], ratio = b[["best"]] / ref, low = b[["low"]], high = b[["high"]])
    }
  }
  rows <- do.call(rbind, rows)
  show(rows)
  # a minimum at an end of the grid is no estimate: marked, never averaged
  cat("\nRatio by site (at_end: the best age is at an end of the grid of ages)\n")
  rows$at_end <- rows$age < 1.1 * min(AGES) | rows$age > max(AGES) / 1.1
  rows$text <- sprintf("%.2f%s", rows$ratio, ifelse(rows$at_end, " at_end", ""))
  w <- stats::reshape(rows[, c("var", "soils", "start", "site", "text")], idvar = c("var", "soils", "start"),
                      timevar = "site", direction = "wide")
  names(w) <- sub("text.", "", names(w), fixed = TRUE)
  show(w)

  cat("\nKSSL groups: age by variable at the fitted rates, no prior; median and range of the folds\n")
  prior <- stats::setNames(d$age_prior$median, d$age_prior$group)
  g <- d$age_prior$group[d$age_prior$group %in% names(which(table(d$pedons$age_group) >= 10))]
  k5 <- lapply(1:5, read)
  span <- function(v) sprintf("%.0f (%.0f-%.0f)", stats::median(v), min(v), max(v))
  show(do.call(rbind, lapply(g, function(gr) {
    one <- function(vars) vapply(k5, function(o) {
      i <- which(o$group == gr)
      if (!length(i)) return(NA_real_)
      best(o$kssl[o$kssl$var %in% vars, ], i, rep(0, length(o$group)))[["best"]]
    }, 0)
    f <- function(vars) span(stats::na.omit(one(vars)))
    data.frame(group = gr, prior = prior[[gr]], clay = f("clay"), soc = f("soc"), both = f(c("clay", "soc")))
  })))
}

if (part == "response") {
  # How the clay of the fitted model responds to the age: the KSSL training
  # pedons with a landform (at most 150), each run at every age, with and
  # without mixing by the soil fauna (D0) and with twice the primary minerals.
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  o <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", fold, model))
  i <- match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
  i <- i[!grepl("^pm:|^other$", d$pedons$age_group[i])]
  set.seed(1)
  te <- subset_pedons(d, sort(sample(i, min(150, length(i)))))
  n <- nrow(te$pedons)
  contrast <- function(clay) log(vapply(split(data.frame(clay, top = te$obs$top), te$obs$profile), function(z) {
    max(z$clay) / z$clay[which.min(z$top)]
  }, 0))
  run <- function(fit, age, vars = "clay") {
    pg_predict_dpl(fit, te$obs, GRID, age = age, covariates = factors(te$pedons), initial_clay = te$pedons$clay0,
                   forcing = forcing_of(te$pedons), vars = vars)$pred_clay
  }
  still <- o$fit
  j <- match("D0", still$learn)
  still$net$intercept[j] <- -30
  still$net$W[, j] <- 0
  rich <- o$fit
  rich$initial <- NULL
  rich$net$log_primary <- rich$net$log_primary + log(2)
  ages <- c(1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6)
  gain <- function(clay) stats::median(log(mean_clay(cbind(te$obs[, c("profile", "top", "bottom")], clay = clay), n)) -
                                         log(te$pedons$clay0))
  rows <- do.call(rbind, lapply(names(l <- list(fitted = o$fit, "no mixing" = still, "twice primary" = rich)), function(m) {
    do.call(rbind, lapply(ages, function(a) {
      y <- run(l[[m]], rep(a, n))
      data.frame(fold = fold, run = m, age = a, log_gain = gain(y), contrast = stats::median(contrast(y)))
    }))
  }))
  show(rows)
  lp <- log(te$pedons$age_prior)
  f <- o$fit$age_factor[te$pedons$age_group]
  slope <- function(y) stats::coef(stats::lm(y ~ lp))[["lp"]]
  cat("\nSlope of the contrast on the log prior age, the same pedons: observed, and the model at the prior\n")
  cat("ages and at the fitted ages of the groups\n")
  show(data.frame(fold = fold, observed = slope(contrast(te$obs$clay)), model_prior = slope(contrast(run(o$fit, te$pedons$age_prior))),
                  model_fitted = slope(contrast(run(o$fit, te$pedons$age_prior * f))),
                  observed_median = stats::median(contrast(te$obs$clay)),
                  model_median = stats::median(contrast(run(o$fit, te$pedons$age_prior * f)))))
}

if (part == "matched") {
  # The start of the clay solved for each age: the clay from which the model,
  # after that age, has the observed clay in the deepest horizon (`own` takes
  # that horizon as the start itself). Clay alone, at the fitted rates.
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  fit <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", fold, model))
  ages <- 10^seq(2.5, 6.5, by = 0.5)
  scan <- function(pedons, obs, label) {
    obs <- obs[!is.na(obs$clay), ]
    n <- nrow(pedons)
    own <- own_clay0(obs, n)
    keep <- which(is.finite(own))
    deep <- vapply(seq_len(n), function(j) {
      i <- which(obs$profile == j)
      if (length(i)) i[which.max(obs$top[i])] else NA_integer_
    }, 1L)
    f <- factors(pedons)
    fo <- forcing_of(pedons)
    do.call(rbind, lapply(ages, function(a) {
      run <- function(start) pg_predict_dpl(fit$fit, obs, GRID, age = rep(a, n), covariates = f, initial_clay = start,
                                            forcing = fo, vars = "clay")$pred_clay
      start <- ifelse(is.na(own), 100, own)
      out <- list()
      for (it in 1:4) {
        p <- run(start)
        if (it %in% c(1, 4)) {
          r <- (log(p) - log(obs$clay))
          sse <- as.numeric(tapply(r^2, factor(obs$profile, seq_len(n)), sum))
          out[[length(out) + 1]] <- data.frame(set = label, start = if (it == 1) "own" else "matched", profile = seq_len(n),
            age = a, sse = sse, ratio = start / own, miss = r[deep])[keep, ]
        }
        start <- pmin(pmax(start * obs$clay[deep] / p[deep], 0.02 * own), 5 * own)
        start[is.na(start)] <- 100
      }
      do.call(rbind, out)
    }))
  }
  i <- match(fit$train[seq_len(fit$n_kssl)], d$pedons$pedon_key)
  i <- i[!grepl("^pm:|^other$", d$pedons$age_group[i])]
  tr <- subset_pedons(d, i)
  out <- list(kssl = scan(tr$pedons, tr$obs, "kssl"), group = tr$pedons$age_group)
  for (s in names(CHRONO_FOLD)[CHRONO_FOLD == fold]) {
    ch <- prepare_chrono(s, max_depth = 200)
    out[[s]] <- scan(chrono_pedons(ch, d), ch$obs[, c("profile", "top", "bottom", "clay")], s)
  }
  saveRDS(out, sprintf("dev/output/m5r_agematch_%d_%s.rds", fold, model))
}

if (part == "matched_ages") {
  model <- commandArgs(trailingOnly = TRUE)[2]
  k5 <- lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_agematch_%d_%s.rds", k, model)))
  la <- log(sort(unique(k5[[1]]$kssl$age)))
  fine <- seq(min(la), max(la), length.out = 400)
  best <- function(x, offset) {
    l <- rowSums(vapply(split(x, x$profile), function(z) {
      z <- z[order(z$age), ]
      stats::spline(la, z$sse, xout = pmin(pmax(fine + offset[z$profile[1]], min(la)), max(la)), method = "natural")$y
    }, fine))
    b <- which.min(l)
    c(age = exp(fine[b]), end = as.numeric(b %in% c(1, 400)))
  }
  rows <- list()
  for (s in names(CHRONO_FOLD)) {
    known <- prepare_chrono(s, max_depth = 200)$ages
    for (cl in list(c("all", 0, Inf), c("< 50 kyr", 0, 5e4), c("> 50 kyr", 5e4, Inf))) for (st in c("own", "matched")) {
      x <- k5[[CHRONO_FOLD[[s]]]][[s]]
      i <- which(known >= as.numeric(cl[2]) & known < as.numeric(cl[3]))
      ref <- exp(mean(log(known[i])))
      b <- best(x[x$start == st & x$profile %in% i, ], log(known / ref))
      rows[[length(rows) + 1]] <- data.frame(site = s, soils = cl[1], start = st, known = ref, age = b[["age"]],
                                             ratio = b[["age"]] / ref, at_end = b[["end"]] == 1)
    }
  }
  cat("Dated soils: age at the fitted rates by the start of the clay\n")
  show(do.call(rbind, rows))
  cat("\nSpearman correlation of the age of each dated profile, fitted alone, with its known age\n")
  alone <- do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    known <- prepare_chrono(s, max_depth = 200)$ages
    do.call(rbind, lapply(c("own", "matched"), function(st) {
      x <- k5[[CHRONO_FOLD[[s]]]][[s]]
      x <- x[x$start == st, ]
      j <- sort(unique(x$profile))
      a <- vapply(j, function(q) best(x[x$profile == q, ], rep(0, max(j)))[["age"]], 0)
      data.frame(site = s, start = st, n = length(j), rho = stats::cor(a, known[j], method = "spearman"))
    }))
  }))
  show(stats::reshape(alone, idvar = c("site", "n"), timevar = "start", direction = "wide"))
  cat("\nKSSL groups: age by the clay at the fitted rates, no prior; median and range of the folds\n")
  g <- names(which(table(d$pedons$age_group[!grepl("^pm:|^other$", d$pedons$age_group)]) >= 10))
  prior <- stats::setNames(d$age_prior$median, d$age_prior$group)
  g <- g[order(prior[g])]
  one <- function(gr, st) vapply(k5, function(o) {
    i <- which(o$group == gr)
    if (!length(i)) NA_real_ else best(o$kssl[o$kssl$start == st & o$kssl$profile %in% i, ], rep(0, length(o$group)))[["age"]]
  }, 0)
  span <- function(v) sprintf("%.0f (%.0f-%.0f)", stats::median(v, na.rm = TRUE), min(v, na.rm = TRUE), max(v, na.rm = TRUE))
  show(data.frame(group = g, prior = prior[g], own = vapply(g, function(x) span(one(x, "own")), ""),
                  matched = vapply(g, function(x) span(one(x, "matched")), "")))
  m <- do.call(rbind, lapply(k5, function(o) o$kssl[o$kssl$start == "matched", ]))
  cat("\nThe solved start over the own deepest horizon (median), and the share of pedons whose deepest\n")
  cat("horizon is not matched within 5 %, by age\n")
  show(do.call(rbind, lapply(split(m, m$age), function(z) {
    data.frame(age = z$age[1], start = stats::median(z$ratio), unmatched = mean(abs(z$miss) > 0.05))
  })))
}

if (part == "shape") {
  model <- commandArgs(trailingOnly = TRUE)[2]
  k5 <- lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_agescan_%d_%s.rds", k, model)))
  la <- log(AGES)
  fine <- seq(min(la), max(la), length.out = 400)
  # squared error of the amount (the mean log error of the profile) and of
  # the shape (the rest), which add up to the whole
  split_error <- function(x) {
    x <- x[x$var == "clay" & !is.na(x$n) & x$n > 1, ]
    x$amount <- x$sum^2 / x$n
    x$shape <- x$sse - x$amount
    x
  }
  best <- function(x, what, offset) {
    l <- rowSums(vapply(split(x, x$profile), function(z) {
      z <- z[order(z$age), ]
      stats::spline(la, z[[what]], xout = pmin(pmax(fine + offset[z$profile[1]], min(la)), max(la)), method = "natural")$y
    }, fine))
    exp(fine[which.min(l)])
  }
  k5 <- lapply(k5, function(o) {
    for (s in setdiff(names(o), "group")) o[[s]] <- split_error(o[[s]])
    o
  })
  cat("Dated soils: ratio of the age at the fitted rates to the known age, from the amount and the shape\n")
  show(do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    known <- prepare_chrono(s, max_depth = 200)$ages
    ref <- exp(mean(log(known)))
    do.call(rbind, lapply(c("youngest", "own"), function(st) {
      x <- k5[[CHRONO_FOLD[[s]]]][[s]]
      x <- x[x$start == st, ]
      j <- sort(unique(x$profile))
      rho <- function(w) stats::cor(vapply(j, function(q) best(x[x$profile == q, ], w, rep(0, max(j))), 0), known[j],
                                    method = "spearman")
      data.frame(site = s, start = st, amount = best(x, "amount", log(known / ref)) / ref,
                 shape = best(x, "shape", log(known / ref)) / ref, rho_amount = rho("amount"), rho_shape = rho("shape"))
    }))
  })))
  cat("\nKSSL groups: age from the amount, the shape and both, no prior; median and range of the folds\n")
  g <- names(which(table(d$pedons$age_group[!grepl("^pm:|^other$", d$pedons$age_group)]) >= 10))
  prior <- stats::setNames(d$age_prior$median, d$age_prior$group)
  g <- g[order(prior[g])]
  text <- function(w) vapply(g, function(gr) {
    v <- vapply(k5, function(o) {
      x <- o$kssl[o$kssl$profile %in% which(o$group == gr), ]
      if (nrow(x)) best(x, w, rep(0, length(o$group))) else NA_real_
    }, 0)
    sprintf("%.0f (%.0f-%.0f)", stats::median(v, na.rm = TRUE), min(v, na.rm = TRUE), max(v, na.rm = TRUE))
  }, "")
  show(data.frame(group = g, prior = prior[g], amount = text("amount"), shape = text("shape"), both = text("sse")))
  cat("\nShare of the squared error of the KSSL clay in the amount at 10 kyr, by fold; how much each part\n")
  cat("changes over 1 kyr to 1 Myr (units of loss per pedon)\n")
  show(do.call(rbind, lapply(1:5, function(k) {
    x <- k5[[k]]$kssl
    a <- stats::aggregate(cbind(amount, shape) ~ age, x, sum)
    r <- a$age >= 900 & a$age <= 1.1e6
    q <- function(v) diff(range(v[r])) / (2 * SETTINGS$sigma^2) / length(unique(x$profile))
    j <- which.min(abs(a$age - 1e4))
    data.frame(fold = k, amount_share = a$amount[j] / (a$amount[j] + a$shape[j]), amount = q(a$amount), shape = q(a$shape))
  })))
}

if (part == "twin") {
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  o <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", fold, model))
  set.seed(fold)
  i <- match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
  g <- d$pedons$age_group[i]
  big <- names(which(table(g) >= 5 & !grepl("^pm:|^other$", names(table(g)))))
  i <- sort(unlist(lapply(big, function(x) utils::head(sample(i[g == x]), 25))))
  te <- subset_pedons(d, i)
  n <- nrow(te$pedons)
  grp <- te$pedons$age_group
  # deviations of the rates of each pedon enter as covariates of their own,
  # one per learned parameter, with a weight of 1 on its log scale
  fit <- o$fit
  K <- length(fit$learn)
  fit$net$W <- rbind(fit$net$W, diag(K))
  fit$centre <- c(fit$centre, rep(0, K))
  fit$scale <- c(fit$scale, rep(1, K))
  dev <- matrix(0, n, K, dimnames = list(NULL, paste0("dev_", fit$learn)))
  scatter <- dev
  j <- fit$learn %in% c("kw", "kd", "D0")
  scatter[, j] <- stats::rnorm(n * sum(j), 0, 1)
  run <- function(age, start, u) {
    pg_predict_dpl(fit, te$obs, GRID, age = age, covariates = cbind(as.matrix(factors(te$pedons)), u),
                   initial_clay = start, forcing = forcing_of(te$pedons), vars = "clay")$pred_clay
  }
  prior <- te$pedons$age_prior
  start <- te$pedons$clay0
  spread <- prior * exp(stats::rnorm(n, 0, te$pedons$age_sd_log))
  truth <- list("none" = list(prior, dev), "ages" = list(spread, dev), "rates" = list(prior, scatter),
                "ages, rates" = list(spread, scatter))
  ages <- 10^seq(2.5, 6.5, by = 0.5)
  la <- log(ages)
  fine <- seq(min(la), max(la), length.out = 400)
  best <- function(sse) {
    vapply(big, function(x) {
      l <- colSums(sse[grp == x, , drop = FALSE])
      exp(fine[which.min(stats::spline(la, l, xout = fine, method = "natural")$y)])
    }, 0)
  }
  # the runs at the true start do not depend on the case
  known <- vapply(ages, function(a) run(rep(a, n), start, dev), numeric(nrow(te$obs)))
  rows <- do.call(rbind, lapply(names(truth), function(k) {
    y <- run(truth[[k]][[1]], start, truth[[k]][[2]])
    own <- own_clay0(cbind(te$obs[, c("profile", "top", "bottom")], clay = y), n)
    at_own <- vapply(ages, function(a) run(rep(a, n), own, dev), numeric(nrow(te$obs)))
    err <- function(p) apply(p, 2, function(q) as.numeric(tapply((log(q) - log(y))^2, te$obs$profile, sum)))
    do.call(rbind, lapply(c("known", "own"), function(st) {
      data.frame(fold = fold, scatter = k, start = st, group = big, pedons = as.integer(table(grp)[big]),
                 true = d$age_prior$median[match(big, d$age_prior$group)],
                 age = best(err(if (st == "known") known else at_own)))
    }))
  }))
  saveRDS(rows, sprintf("dev/output/m5r_agetwin_%d_%s.rds", fold, model))
}

if (part == "twin_table") {
  model <- commandArgs(trailingOnly = TRUE)[2]
  f <- Sys.glob(sprintf("dev/output/m5r_agetwin_*_%s.rds", model))
  x <- do.call(rbind, lapply(f, readRDS))
  cat("Twin: age given to each group (median and range of", length(f), "folds) when the truth is the prior\n")
  a <- stats::aggregate(age ~ scatter + start + group + true, x, function(v) sprintf("%.0f (%.0f-%.0f)", stats::median(v), min(v), max(v)))
  for (s in unique(x$scatter)) {
    w <- stats::reshape(a[a$scatter == s, c("group", "true", "start", "age")], idvar = c("group", "true"), timevar = "start",
                        direction = "wide")
    cat("\nscatter between pedons:", s, "\n")
    show(w[order(w$true), ])
  }
  cat("\nSlope of the log age given on the log true age over the groups (1: recovered, 0: one age for all)\n")
  show(do.call(rbind, lapply(split(x, list(x$scatter, x$start)), function(z) {
    b <- vapply(split(z, z$fold), function(q) stats::coef(stats::lm(log(age) ~ log(true), q))[[2]], 0)
    data.frame(scatter = z$scatter[1], start = z$start[1], slope = mean(b), low = min(b), high = max(b))
  })))
}

if (part == "start") {
  seed <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  set.seed(seed)
  g <- pg_grid(1, 0.1)
  landform <- rep(c("5 kyr", "30 kyr", "120 kyr"), each = 20)
  prior <- rep(c(5e3, 3e4, 1.2e5), each = 20)
  n <- length(prior)
  dated <- c(1e3, 3e3, 1e4, 3e4, 6e4, 1e5, 2e5, 3e5)
  ages <- c(prior * exp(stats::rnorm(n, 0, 0.5)), dated)
  B <- length(ages)
  undated <- seq_len(B) <= n
  temp <- stats::runif(B, 5, 20)
  # the clay of the parent material: with the temperature, and from soil to soil
  clay0 <- 120 * exp(0.03 * (temp - 12) + stats::rnorm(B, 0, 0.7))
  clay0[!undated] <- 100
  fo <- pg_forcing(temp = temp, B = B)
  state <- pg_initial_state(g, clay = 100, primary = 400, B = B)
  state$Cl <- dpl_tensor(matrix(clay0, B, g$n))
  # 2e-5 yr-1: weathering goes on over the ages of the oldest landform
  sim <- pg_simulate(pg_params(kw = 2e-5, B = B), g, years = ages, steps = 20, forcing = fo, state = state)
  h <- pg_as_horizons(sim, spc = FALSE)
  id <- match(h$id, unique(h$id))
  noise <- function(sd) exp(stats::rnorm(B, 0, sd)[id] + stats::rnorm(length(id), 0, 0.15))
  obs <- data.frame(profile = id, top = h$top, bottom = h$bottom, soc = h$soc * noise(0.3), clay = h$clay * noise(0.1))
  own <- own_clay0(obs, B)
  given <- c(prior, dated)
  fit <- function(clay, fit_initial = "primary", ...) {
    pg_fit_dpl(obs, g, age = given, site = seq_len(B), covariates = data.frame(temp = temp),
               learn = c("ks", "kw", "kd"), shared = character(), fit_initial = fit_initial,
               initial = list(clay = clay, primary = 300), forcing = fo, steps = 20, sigma = 0.15, iter = 200,
               weight_sd = 0.25, fit_age = undated, age_sd = 1.2, age_group = ifelse(undated, landform_all, NA), ...)
  }
  landform_all <- c(landform, rep(NA, B - n))
  runs <- list(
    own = fit(ifelse(undated, own, 100), c("clay", "primary")),
    latent = fit(ifelse(undated, stats::median(own[undated]), 100), c("clay", "primary"), fit_clay = undated),
    true = fit(clay0)
  )
  show(do.call(rbind, lapply(names(runs), function(m) {
    r <- runs[[m]]
    a <- tapply(log(r$age / ages)[undated], landform, mean)
    s0 <- if (m == "latent") r$clay0 else if (m == "own") own * r$initial$clay_factor else clay0
    data.frame(seed = seed, start = m, kw = exp(mean(log(r$estimates$kw))) / 2e-5, primary = r$initial$primary / 400,
               age_5 = exp(a[["5 kyr"]]), age_30 = exp(a[["30 kyr"]]), age_120 = exp(a[["120 kyr"]]),
               bias_start = mean(log(s0 / clay0)[undated]), sd_start = stats::sd(log(s0 / clay0)[undated]))
  })))
}

if (part == "refit") {
  OWN <- c("linear_cm14xtg", "known_cm14xt")
  LATENT <- c("linear_cm14xtgc", "known_cm14xtc")
  MODELS <- c(OWN, LATENT)
  read <- function(k, m) readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, m))
  fits <- lapply(stats::setNames(MODELS, MODELS), function(m) lapply(1:5, read, m = m))

  # space: all the horizons, and without the deepest one of each pedon,
  # which gives the start of the clay under both rules
  space <- list()
  base <- readRDS("dev/output/m5r_baselines.rds")
  for (k in 1:5) {
    te <- subset_pedons(d, which(d$pedons$fold == k))
    deep <- deepest_clay(te$obs)
    key <- paste(te$obs$profile, te$obs$top, te$obs$bottom)
    last <- key %in% paste(deep$profile, deep$top, deep$bottom)
    b <- base[base$fold == k, ]
    # the baselines keep the horizons in the order of the fold
    stopifnot(nrow(b) == nrow(te$obs), isTRUE(all.equal(b$clay, te$obs$clay)))
    preds <- c(lapply(fits, function(f) f[[k]]$pred),
               list(forest = data.frame(pred_soc = b$pred_forest_soc, pred_clay = b$pred_forest_clay)))
    for (m in names(preds)) for (v in c("soc", "clay")) {
      p <- preds[[m]]
      if (m != "forest") p <- p[match(key, paste(p$profile, p$top, p$bottom)), ]
      e <- log(p[[paste0("pred_", v)]] / te$obs[[v]])
      e[!is.finite(e)] <- NA
      space[[length(space) + 1]] <- data.frame(model = m, var = v, fold = k, all = sqrt(mean(e^2, na.rm = TRUE)),
        not_deepest = sqrt(mean(e[!last]^2, na.rm = TRUE)), bias = mean(e, na.rm = TRUE))
    }
  }
  space <- do.call(rbind, space)
  cat("\nSpace: RMSLE of the held-out pedons, mean of the folds, all the horizons and without the deepest one\n")
  a <- stats::aggregate(cbind(all, not_deepest, bias) ~ model + var, space, mean)
  show(a[order(a$var, a$model), ])
  cat("\nBy fold, all the horizons\n")
  w <- stats::reshape(space[, c("model", "var", "fold", "all")], idvar = c("model", "var"), timevar = "fold", direction = "wide")
  show(w[order(w$var, w$model), ])

  ch <- readRDS("dev/output/m5r_chrono.rds")
  ch <- ch[ch$var %in% c("soc", "clay") & ch$model %in% MODELS & ch$fold == CHRONO_FOLD[ch$site], ]
  for (v in c("rmsle", "bias")) {
    w <- stats::reshape(ch[, c("var", "model", "site", v)], idvar = c("var", "model"), timevar = "site", direction = "wide")
    names(w) <- sub(paste0(v, "."), "", names(w), fixed = TRUE)
    w$mean <- rowMeans(w[, names(CHRONO_FOLD)])
    cat("\nTime, each chronosequence by the fold that leaves it out:", v, "\n")
    show(w[order(w$var, w$model), ])
  }

  # errors of each horizon of the chronosequences, for paired differences
  # over the profiles (not over the choice of the four sites)
  e2 <- list()
  for (s in names(CHRONO_FOLD)) {
    site <- prepare_chrono(s, max_depth = 200)
    p <- chrono_pedons(site, d)
    obs <- site$obs[, c("profile", "top", "bottom", "soc", "clay")]
    for (m in MODELS) {
      q <- pg_predict_dpl(fits[[m]][[CHRONO_FOLD[[s]]]]$fit, obs, GRID, age = site$ages, covariates = factors(p),
                          initial_clay = p$clay0, forcing = forcing_of(p), vars = c("soc", "clay"))
      for (v in c("soc", "clay")) {
        e2[[length(e2) + 1]] <- data.frame(site = s, id = paste(s, q$profile), top = q$top, var = v, model = m,
          e2 = log(q[[paste0("pred_", v)]] / q[[v]])^2)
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
  cat("\nTime, paired differences of the RMSLE (a minus b), 95 % bootstrap interval over the profiles\n")
  pairs <- list(c(LATENT[1], OWN[1]), c(LATENT[2], OWN[2]), c(LATENT[1], LATENT[2]))
  show(do.call(rbind, lapply(c("clay", "soc"), function(v) {
    do.call(rbind, lapply(pairs, function(x) paired(x[1], x[2], v)))
  })))

  RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon$pedons
  p <- readRDS("dev/output/m5r_radiocarbon_eval.rds")$pred
  p <- p[p$model %in% MODELS & is.finite(p$d14c) & is.finite(p$pred_d14c) & !RC$drop[p$profile], ]
  p$e <- p$pred_d14c - p$d14c
  p$held <- !is.na(RC$chrono[p$profile]) & p$fold == CHRONO_FOLD[RC$chrono[p$profile]]
  score <- function(x) {
    a <- stats::aggregate(x$e, x["model"], function(v) c(rmse = sqrt(mean(v^2)), bias = mean(v), n = length(v)))
    cbind(a["model"], a$x)
  }
  cat("\nDelta-14C (per mil), all the profiles; then below 30 cm on the chronosequences left out\n")
  show(score(p))
  show(score(p[p$held & p$top > 30, ]))

  cat("\nAge of each landform (kyr), median and range of the folds; a shift held at the prior is a group\n")
  cat("with no training pedon\n")
  prior <- stats::setNames(d$age_prior$median, d$age_prior$group)
  span <- function(x, f = "%.1f (%.1f-%.1f)") {
    x <- x[is.finite(x)]
    if (length(x)) sprintf(f, stats::median(x), min(x), max(x)) else "-"
  }
  g <- names(prior)
  tab <- data.frame(group = g, prior = prior / 1000, pedons = as.integer(table(d$pedons$age_group)[g]))
  for (m in c(OWN[1], LATENT[1])) {
    tab[[m]] <- vapply(g, function(x) span(vapply(fits[[m]], function(o) unname(o$fit$age_factor[x]), 0) * prior[[x]] / 1000), "")
  }
  show(tab)

  # training pedons: the start against their own deepest horizon, and the
  # clay the model adds to 1 m
  cat("\nStart of the clay / clay of the deepest horizon, median of the pedons of a group, and range of the folds\n")
  tab <- data.frame(group = g)
  for (m in LATENT) {
    x <- lapply(fits[[m]], function(o) {
      j <- match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
      tapply(o$fit$clay0[seq_len(o$n_kssl)] / d$pedons$clay0[j], factor(d$pedons$age_group[j], g), stats::median)
    })
    tab[[m]] <- vapply(g, function(i) span(vapply(x, function(v) v[[i]], 0), "%.2f (%.2f-%.2f)"), "")
  }
  show(tab)

  cat("\nFitted values of each fold: median of the training pedons; sd of the log start of the clay, and of\n")
  cat("the part the factors do not explain\n")
  show(do.call(rbind, lapply(MODELS, function(m) do.call(rbind, lapply(1:5, function(k) {
    f <- fits[[m]][[k]]$fit
    i <- seq_len(fits[[m]][[k]]$n_kssl)
    v <- function(nm) stats::median(as.numeric(f$estimates[[nm]]))
    x <- factors(d$pedons[match(fits[[m]][[k]]$train[i], d$pedons$pedon_key), ])
    from_factors <- if (!is.null(f$clay0)) as.numeric(scale(x, f$centre, f$scale) %*% f$net$W_clay)
    data.frame(model = m, fold = k, loss = utils::tail(f$loss, 1), kw = v("kw"), kd = v("kd"),
               primary = f$initial$primary,
               sd_start = if (is.null(f$clay0)) NA else stats::sd(log(f$clay0[i])),
               sd_dev = if (is.null(f$clay0)) NA else stats::sd(log(f$clay0[i]) - from_factors))
  })))))
}

if (part == "trust") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  o <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, model))
  train <- match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
  set.seed(k)
  sets <- list(train = sort(sample(train, 200)), held_out = which(d$pedons$fold == k))
  factor_of <- function(group) {
    f <- if (is.null(o$fit$age_factor)) rep(1, length(group)) else as.numeric(o$fit$age_factor[group])
    ifelse(is.na(f), 1, f)
  }
  rows <- list()
  for (set in names(sets)) {
    s <- subset_pedons(d, sets[[set]])
    age <- s$pedons$age_prior * factor_of(s$pedons$age_group)
    X <- factors(s$pedons)
    fo <- forcing_of(s$pedons)
    deep <- deepest_clay(s$obs)
    last <- paste(s$obs$profile, s$obs$top, s$obs$bottom) %in% paste(deep$profile, deep$top, deep$bottom)
    # Inf: from the factors alone
    starts <- lapply(c(0.15, 0.3, 0.5, 0.8, 1.2), function(sg) {
      pg_parent_clay(o$fit, deep, GRID, age = age, covariates = X, forcing = fo, sigma = sg)
    })
    names(starts) <- c(0.15, 0.3, 0.5, 0.8, 1.2)
    starts[["Inf"]] <- pg_parent_clay(o$fit, deep[0, ], GRID, age = age, covariates = X, forcing = fo)
    if (set == "train") starts[["fitted"]] <- o$fit$clay0[match(sets$train, train)]
    for (sg in names(starts)) {
      p <- pg_predict_dpl(o$fit, s$obs, GRID, age = age, covariates = X, initial_clay = starts[[sg]], forcing = fo,
                          vars = c("soc", "clay"))
      for (v in c("soc", "clay")) {
        e <- log(p[[paste0("pred_", v)]] / s$obs[[v]])
        e[!is.finite(e)] <- NA
        rows[[length(rows) + 1]] <- data.frame(model = model, fold = k, set = set, sigma = sg, var = v,
          all = sqrt(mean(e^2, na.rm = TRUE)), not_deepest = sqrt(mean(e[!last]^2, na.rm = TRUE)),
          bias = mean(e, na.rm = TRUE), bias_not_deepest = mean(e[!last], na.rm = TRUE))
      }
    }
  }
  saveRDS(do.call(rbind, rows), sprintf("dev/output/m5r_trust_%d_%s.rds", k, model))
}

if (part == "trust_table") {
  r <- do.call(rbind, lapply(list.files("dev/output", "^m5r_trust_", full.names = TRUE), readRDS))
  a <- stats::aggregate(cbind(all, not_deepest, bias, bias_not_deepest) ~ sigma + set + var + model, r, mean)
  show(a)
}
