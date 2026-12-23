# Does the silt-to-sand ratio tell the clay a soil started from better than
# the clay of its deepest horizon does? (design.md, section 6.3 item 21)
# Clay forms and moves with age; silt and sand change slowly, so their ratio
# should stay near that of the parent material.
# The C horizons, the least altered material, are tried as a witness too
# (item 23).
# Usage (from the package root): Rscript dev/sci_parent_texture.R <part>
#   data: sand and silt of the horizons of dev/output/m5r_data.rds, from the
#     cached KSSL snapshot (labtaxa). Writes dev/output/m5r_texture.rds.
#   stability: change of the ratio and of the clay with age and with depth.
#   origin: how much of the clay of the deepest horizon the ratio explains in
#     young soils; then the start of the dated soils, whose parent material
#     is known, by the ratio and by their own deepest horizon.
#   predict <fold> <model>, then table: held-out pedons at the fitted rates
#     (no refit), their start informed by the ratio of the deepest horizon.
#     Writes dev/output/m5r_texpred_<fold>_<model>.rds.
#   layers: the error of the held-out pedons by the change of the ratio
#     between the deepest horizon and the soil above, the mark of a layered
#     sediment.
#   refit (after dev/m5r_run.R for linear_cm14xtgu and linear_cm14xtgl, and
#     dev/m5r_radiocarbon_eval.R): the reference (linear_cm14xtg, 600 pedons
#     drawn at random) against the same fit on the 600 most uniform (u) and
#     on the 600 most layered (l) pedons of each landform. Other models can
#     be named instead, the reference first (linear_cm14xtg linear_cm14xtgr:
#     the start of the clay by layer, dev/sci_layered_parent.R).
#   chorizon (after the linear_cm14xtg and linear_cm14xtgc fits and
#     dev/sci_group_ages.R scan for linear_cm14xtg): the pedons whose deepest
#     horizon is a C, the least altered material, against those that end in a
#     B or a transition to it: the start of the clay, its gain with age, the
#     ages of the landforms and the error (design.md, section 6.3 item 23).
#   endages <fold>, then endages_table (after the same scan): the held-out
#     pedons at one age per group and at one per group and end of the profile
#     (C, or B and BC), both read from the training pedons at the fitted
#     rates. Writes dev/output/m5r_endages_<fold>.rds.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
options(width = 140)
show <- function(x) print(x, digits = 3, row.names = FALSE)
d <- readRDS("dev/output/m5r_data.rds")
TEXTURE <- "dev/output/m5r_texture.rds"
YOUNG <- c("flood plain", "alluvial fan", "dune")

if (part == "data") {
  suppressMessages(library(aqp))
  h <- aqp::horizons(labtaxa::load_labtaxa())
  h <- h[h$pedon_key %in% d$pedons$pedon_key & !is.na(h$clay_total), ]
  o <- d$obs[, c("profile", "top", "bottom", "clay_total", "hzn_desgn")]
  o$pedon_key <- d$pedons$pedon_key[o$profile]
  h <- split(h, h$pedon_key)
  # the depths of m5r_data.rds start at the mineral soil (the litter above is
  # taken off) and stop at 200 cm: the offset of a pedon is the one shift that
  # puts all its horizons on those of the snapshot
  o <- do.call(rbind, lapply(split(o, o$profile), function(x) {
    z <- h[[as.character(x$pedon_key[1])]]
    at <- function(off) {
      vapply(seq_len(nrow(x)), function(i) {
        j <- which(z$hzn_top == x$top[i] + off & pmin(z$hzn_bot - off, 200) == x$bottom[i] & z$clay_total == x$clay_total[i])
        if (length(j)) j[1] else NA_integer_
      }, 1L)
    }
    for (off in unique(z$hzn_top[z$clay_total == x$clay_total[1]] - x$top[1])) {
      j <- at(off)
      if (!anyNA(j)) break
    }
    cbind(x, sand = z$sand_total[j], silt = z$silt_total[j])
  }))
  o <- o[order(o$profile, o$top), ]
  stopifnot(nrow(o) == nrow(d$obs), identical(o$profile, d$obs$profile), all(o$top == d$obs$top))
  cat("horizons:", nrow(o), " without sand or silt:", sum(is.na(o$sand) | is.na(o$silt)),
      " sum outside 99-101 %:", sum(abs(o$sand + o$silt + o$clay_total - 100) > 1, na.rm = TRUE), "\n")
  saveRDS(o[, c("profile", "top", "bottom", "sand", "silt")], TEXTURE)
  quit(save = "no")
}

tex <- readRDS(TEXTURE)
stopifnot(nrow(tex) == nrow(d$obs), all(tex$top == d$obs$top))
d$obs$ratio <- log(pmax(tex$silt, 0.5) / pmax(tex$sand, 0.5))
# value of `v` in the deepest horizon of each profile, and its
# thickness-weighted mean over 0-100 cm
deepest <- function(obs, n, v) {
  vapply(seq_len(n), function(j) {
    x <- obs[obs$profile == j & is.finite(obs[[v]]), ]
    if (nrow(x)) x[[v]][which.max(x$top)] else NA_real_
  }, 0)
}
upper <- function(obs, n, v) {
  vapply(seq_len(n), function(j) {
    x <- obs[obs$profile == j & is.finite(obs[[v]]) & obs$top < 100, ]
    if (nrow(x)) stats::weighted.mean(x[[v]], pmin(x$bottom, 100) - x$top) else NA_real_
  }, 0)
}
# the chronosequences with the ratio of their horizons
chrono <- function(s) {
  ch <- prepare_chrono(s, max_depth = 200)
  h <- usgs1590_horizons
  j <- match(paste(ch$obs$profile_id, ch$obs$top), paste(h$profile_id, h$top))
  stopifnot(!anyNA(j))
  ch$obs$ratio <- log(pmax(h$silt_pct[j], 0.5) / pmax(h$sand_pct[j], 0.5))
  ch$obs$lclay <- log(ch$obs$clay)
  ch
}
n <- nrow(d$pedons)
d$obs$lclay <- log(d$obs$clay)
k <- data.frame(factors(d$pedons), log_age = log(d$pedons$age_prior), group = d$pedons$age_group,
                fold = d$pedons$fold, block = d$pedons$block,
                clay_deep = deepest(d$obs, n, "lclay"), ratio_deep = deepest(d$obs, n, "ratio"),
                clay_up = upper(d$obs, n, "lclay"), ratio_up = upper(d$obs, n, "ratio"))
k$landform <- !grepl("^pm:|^other$", k$group)
boot_slope <- function(f, x, term, B = 500) {
  X <- stats::model.matrix(f, x)
  y <- x[[all.vars(f)[1]]]
  stopifnot(nrow(X) == nrow(x))
  # a block drawn twice weighs two
  est <- function(w) stats::lm.wfit(X[w > 0, ], y[w > 0], w[w > 0])$coefficients[[term]]
  b <- as.integer(factor(x$block))
  set.seed(1)
  bt <- replicate(B, est(tabulate(sample.int(max(b), replace = TRUE), max(b))[b]))
  ci <- stats::quantile(bt, c(0.025, 0.975), na.rm = TRUE)
  data.frame(n = nrow(x), slope = est(rep(1, nrow(x))), low = ci[[1]], high = ci[[2]])
}

if (part == "stability") {
  vars <- c("clay_deep", "clay_up", "ratio_deep", "ratio_up")
  cat("Slope on the log age, dated chronosequences (95 % interval of the regression); clay: log kg m-3,\n")
  cat("ratio: log silt/sand; deep: deepest horizon, up: mean of 0-100 cm\n")
  show(do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    ch <- chrono(s)
    m <- length(ch$ages)
    z <- data.frame(log_age = log(ch$ages), clay_deep = deepest(ch$obs, m, "lclay"), clay_up = upper(ch$obs, m, "lclay"),
                    ratio_deep = deepest(ch$obs, m, "ratio"), ratio_up = upper(ch$obs, m, "ratio"))
    do.call(rbind, lapply(vars, function(v) {
      f <- stats::lm(stats::reformulate("log_age", v), z)
      ci <- stats::confint(f)["log_age", ]
      data.frame(site = s, var = v, n = sum(is.finite(z[[v]])), slope = stats::coef(f)[["log_age"]], low = ci[[1]], high = ci[[2]])
    }))
  })))
  cat("\nKSSL pedons with a landform, on the log prior age, adjusted for the factors\n")
  x <- k[k$landform, ]
  show(do.call(rbind, lapply(vars, function(v) {
    cbind(var = v, boot_slope(stats::reformulate(c("log_age", FACTORS), v), x, "log_age"))
  })))
  cat("\nWithin and between the KSSL profiles: sd of the horizons about their profile, sd of the profile means,\n")
  cat("and mean difference of the richest-clay horizon and of the surface from the deepest one\n")
  show(do.call(rbind, lapply(c("lclay", "ratio"), function(v) {
    x <- d$obs[is.finite(d$obs[[v]]), ]
    m <- stats::ave(x[[v]], x$profile)
    l <- split(x, x$profile)
    dif <- vapply(l, function(z) {
      z0 <- z[[v]][which.max(z$top)]
      c(z[[v]][which.max(z$lclay)] - z0, z[[v]][which.min(z$top)] - z0)
    }, c(0, 0))
    data.frame(var = v, within = sqrt(sum((x[[v]] - m)^2) / (nrow(x) - length(l))), between = stats::sd(tapply(x[[v]], x$profile, mean)),
               richest = mean(dif[1, ]), surface = mean(dif[2, ]))
  })))
}

if (part == "origin") {
  RHS <- list(factors = FACTORS, ratio = "splines::ns(ratio_deep, 3)", both = c(FACTORS, "splines::ns(ratio_deep, 3)"))
  sets <- list("young landforms" = k$group %in% YOUNG, "all pedons" = rep(TRUE, n))
  cat("Log clay of the deepest horizon predicted for the held-out spatial fold: sd, RMSE and R2\n")
  show(do.call(rbind, lapply(names(sets), function(a) {
    x <- k[sets[[a]] & is.finite(k$ratio_deep), ]
    do.call(rbind, lapply(names(RHS), function(r) {
      p <- numeric(nrow(x))
      for (f in 1:5) {
        m <- stats::lm(stats::reformulate(RHS[[r]], "clay_deep"), x[x$fold != f, ])
        p[x$fold == f] <- suppressWarnings(stats::predict(m, x[x$fold == f, ]))
      }
      e <- p - x$clay_deep
      data.frame(set = a, from = r, n = nrow(x), sd = stats::sd(x$clay_deep), rmse = sqrt(mean(e^2)),
                 r2 = 1 - sum(e^2) / sum((x$clay_deep - mean(x$clay_deep))^2))
    }))
  })))
  cat("\nLog clay of the deepest horizon on the log prior age, at equal factors and at equal factors and ratio\n")
  x <- k[k$landform & is.finite(k$ratio_deep), ]
  show(rbind(cbind(adjusted = "factors", boot_slope(stats::reformulate(c("log_age", RHS$factors), "clay_deep"), x, "log_age")),
             cbind(adjusted = "factors + ratio", boot_slope(stats::reformulate(c("log_age", RHS$both), "clay_deep"), x, "log_age"))))

  cat("\nThe same for the mean clay of 0-100 cm\n")
  show(rbind(cbind(adjusted = "factors", boot_slope(stats::reformulate(c("log_age", RHS$factors), "clay_up"), x, "log_age")),
             cbind(adjusted = "factors + ratio", boot_slope(stats::reformulate(c("log_age", RHS$both), "clay_up"), x, "log_age"))))

  # The dated soils, but the youngest of each site: their start is the clay of
  # the youngest soil. The relation is learned on the young KSSL landforms.
  m <- stats::lm(stats::reformulate(RHS$ratio, "clay_deep"), k[k$group %in% YOUNG & is.finite(k$ratio_deep), ])
  rows <- do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    ch <- chrono(s)
    j <- length(ch$ages)
    z <- data.frame(site = s, age = ch$ages, youngest = log(ch$clay0), own = deepest(ch$obs, j, "lclay"),
                    ratio_deep = deepest(ch$obs, j, "ratio"))
    z$ratio <- suppressWarnings(stats::predict(m, z))
    # the ratio in place of the level: what the clay of the youngest soil
    # would be with the ratio of this one
    z$shift <- z$youngest + z$ratio - z$ratio[1]
    z[-1, ]
  }))
  rows <- rows[is.finite(rows$own) & is.finite(rows$ratio), ]
  err <- function(z) {
    data.frame(site = z$site[1], soils = nrow(z), youngest = exp(z$youngest[1]), own = exp(stats::median(z$own)),
               ratio = exp(stats::median(z$ratio)), rmse_own = sqrt(mean((z$own - z$youngest)^2)),
               rmse_ratio = sqrt(mean((z$ratio - z$youngest)^2)),
               bias_own = mean(z$own - z$youngest), bias_ratio = mean(z$ratio - z$youngest))
  }
  cat("\nStart of the dated soils (kg m-3, medians) and its error in log, by their deepest horizon and by the ratio\n")
  old <- rows[rows$age > 5e4, ]
  show(rbind(cbind(ages = "all", do.call(rbind, lapply(split(rows, rows$site), err))),
             cbind(ages = "> 50 kyr", do.call(rbind, lapply(split(old, old$site), err)))))
}

if (part == "predict") {
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  model <- commandArgs(trailingOnly = TRUE)[3]
  o <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", fold, model))
  fit <- o$fit
  train <- match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
  te <- which(d$pedons$fold == fold)
  s <- subset_pedons(d, te)
  f <- if (is.null(fit$age_factor)) rep(1, length(te)) else as.numeric(fit$age_factor[s$pedons$age_group])
  age <- s$pedons$age_prior * ifelse(is.na(f), 1, f)
  X <- factors(s$pedons)
  fo <- forcing_of(s$pedons)
  deep <- deepest_clay(s$obs)
  last <- paste(s$obs$profile, s$obs$top, s$obs$bottom) %in% paste(deep$profile, deep$top, deep$bottom)
  # the start fitted to the training pedons (all their horizons informed it),
  # on the factors with and without the ratio
  tr <- data.frame(k[train, ], start = log(fit$clay0[seq_len(o$n_kssl)]))
  rhs <- list(factors = FACTORS, ratio = c(FACTORS, "splines::ns(ratio_deep, 3)"))
  rows <- list()
  for (a in names(rhs)) {
    m <- stats::lm(stats::reformulate(rhs[[a]], "start"), tr)
    target <- suppressWarnings(stats::predict(m, k[te, ]))
    sd_left <- stats::sigma(m)
    # pg_parent_clay() with this prior: its reference takes the prior where
    # the regression puts it
    own <- pg_parent_clay(fit, deep[0, ], GRID, age = age, covariates = X, forcing = fo)
    ref <- fit$clay_reference * exp(target) / own
    g <- fit
    g$clay_sd <- sd_left
    for (sg in c(0.15, 0.5, 0.8, Inf)) {
      start <- pg_parent_clay(g, if (is.finite(sg)) deep else deep[0, ], GRID, age = age, covariates = X, forcing = fo,
                              sigma = if (is.finite(sg)) sg else 1, reference = ref)
      p <- pg_predict_dpl(fit, s$obs, GRID, age = age, covariates = X, initial_clay = start, forcing = fo, vars = c("soc", "clay"))
      for (v in c("soc", "clay")) {
        e <- log(p[[paste0("pred_", v)]] / s$obs[[v]])
        e[!is.finite(e)] <- NA
        rows[[length(rows) + 1]] <- data.frame(model = model, fold = fold, prior = a, sd = sd_left, sigma = sg, var = v,
          all = sqrt(mean(e^2, na.rm = TRUE)), not_deepest = sqrt(mean(e[!last]^2, na.rm = TRUE)), bias = mean(e, na.rm = TRUE))
      }
    }
  }
  # the forest of dev/m5r_baselines.R with the same ratio
  tab <- function(i) {
    z <- subset_pedons(d, i)
    j <- i[z$obs$profile]
    list(x = data.frame(mid = (z$obs$top + z$obs$bottom) / 2, k[j, FACTORS], log_clay0 = log(d$pedons$clay0[j]),
                        log_age = k$log_age[j], ratio = k$ratio_deep[j]), obs = z$obs)
  }
  a <- tab(train)
  b <- tab(te)
  for (v in c("soc", "clay")) for (with in c(FALSE, TRUE)) {
    x <- a$x[, if (with) names(a$x) else setdiff(names(a$x), "ratio")]
    ok <- stats::complete.cases(x) & is.finite(log(a$obs[[v]]))
    b$x$ratio[is.na(b$x$ratio)] <- stats::median(a$x$ratio, na.rm = TRUE)
    rf <- ranger::ranger(x = x[ok, ], y = log(a$obs[[v]][ok]), num.trees = 500, seed = 1, num.threads = 1)
    e <- stats::predict(rf, b$x[, names(x)], num.threads = 1)$predictions - log(b$obs[[v]])
    e[!is.finite(e)] <- NA
    rows[[length(rows) + 1]] <- data.frame(model = "forest", fold = fold, prior = if (with) "ratio" else "factors", sd = NA,
      sigma = NA, var = v, all = sqrt(mean(e^2, na.rm = TRUE)), not_deepest = sqrt(mean(e[!last]^2, na.rm = TRUE)), bias = mean(e, na.rm = TRUE))
  }
  saveRDS(do.call(rbind, rows), sprintf("dev/output/m5r_texpred_%d_%s.rds", fold, model))
}

if (part == "table") {
  r <- do.call(rbind, lapply(list.files("dev/output", "^m5r_texpred_", full.names = TRUE), readRDS))
  r$sigma <- as.character(r$sigma)
  r$sigma[is.na(r$sigma)] <- "-"
  cat("Held-out pedons, mean of the folds: RMSLE by the prior of the start (factors, factors + ratio)\n")
  a <- stats::aggregate(cbind(all, not_deepest, bias) ~ sigma + prior + var + model, r, mean)
  show(a[, c("model", "var", "prior", "sigma", "all", "not_deepest", "bias")])
  cat("\nRatio minus factors at sigma 0.5 and with no clay measured (Inf), RMSLE by fold\n")
  z <- merge(r[r$prior == "ratio", ], r[r$prior == "factors", ], by = c("model", "fold", "sigma", "var"))
  z$d <- z$all.x - z$all.y
  z <- stats::reshape(z[z$sigma %in% c("-", "0.5", "Inf"), c("model", "var", "sigma", "fold", "d")],
                      idvar = c("model", "var", "sigma"), timevar = "fold", direction = "wide")
  show(z[order(z$model, z$var, z$sigma), ])
  cat("\nsd of the start left by the regression, by fold\n")
  show(unique(r[r$model != "forest", c("model", "fold", "prior", "sd")]))
}

if (part == "layers") {
  change <- texture_change(d, tex)
  third <- cut(change, stats::quantile(change, 0:3 / 3), c("uniform", "middle", "layered"), include.lowest = TRUE)
  cat("Upper bounds of the thirds, log silt/sand:", format(stats::quantile(change, 1:2 / 3), digits = 2), "\n")
  base <- readRDS("dev/output/m5r_baselines.rds")
  rows <- do.call(rbind, lapply(1:5, function(f) {
    te <- subset_pedons(d, which(k$fold == f))
    i <- which(k$fold == f)[te$obs$profile]
    key <- paste(te$obs$profile, te$obs$top, te$obs$bottom)
    deep <- deepest_clay(te$obs)
    last <- key %in% paste(deep$profile, deep$top, deep$bottom)
    b <- base[base$fold == f, ]
    stopifnot(isTRUE(all.equal(b$clay, te$obs$clay)))
    do.call(rbind, lapply(c("linear_cm14xtg", "linear_cm14xtgc", "forest"), function(m) {
      if (m == "forest") {
        p <- b$pred_forest_clay
      } else {
        q <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", f, m))$pred
        p <- q$pred_clay[match(key, paste(q$profile, q$top, q$bottom))]
      }
      data.frame(model = m, fold = f, third = third[i], e2 = log(p / te$obs$clay)^2)[!last, ]
    }))
  }))
  a <- stats::aggregate(e2 ~ third + fold + model, rows, function(x) sqrt(mean(x)))
  cat("Clay of the held-out pedons without the deepest horizon: RMSLE by third, mean of the folds\n")
  show(stats::reshape(stats::aggregate(e2 ~ third + model, a, mean), idvar = "model", timevar = "third", direction = "wide"))
}

if (part == "refit") {
  MODELS <- commandArgs(trailingOnly = TRUE)[-1]
  if (!length(MODELS)) MODELS <- c("linear_cm14xtg", "linear_cm14xtgu", "linear_cm14xtgl")
  fits <- lapply(stats::setNames(MODELS, MODELS), function(m) {
    lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_%d_%s.rds", f, m)))
  })
  change <- texture_change(d, tex)
  third <- cut(change, stats::quantile(change, 0:3 / 3), c("uniform", "middle", "layered"), include.lowest = TRUE)
  base <- readRDS("dev/output/m5r_baselines.rds")
  interval <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)

  span <- vapply(split(d$obs$lclay, factor(d$obs$profile, seq_len(n))), function(x) diff(range(x[is.finite(x)])), 0)
  cat("KSSL training pedons, mean of the folds: median change of the ratio with depth, median clay of the deepest\n")
  cat("horizon (kg m-3), and median range of the log clay within the profile\n")
  show(do.call(rbind, lapply(MODELS, function(m) {
    x <- vapply(fits[[m]], function(o) {
      i <- match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
      c(change = stats::median(change[i]), clay_deep = stats::median(exp(k$clay_deep[i])), clay_range = stats::median(span[i]))
    }, c(change = 0, clay_deep = 0, clay_range = 0))
    data.frame(model = m, t(rowMeans(x)))
  })))

  # squared log errors of the held-out horizons
  e <- do.call(rbind, lapply(1:5, function(f) {
    te <- subset_pedons(d, which(k$fold == f))
    i <- which(k$fold == f)[te$obs$profile]
    key <- paste(te$obs$profile, te$obs$top, te$obs$bottom)
    b <- base[base$fold == f, ]
    stopifnot(isTRUE(all.equal(b$clay, te$obs$clay)))
    do.call(rbind, lapply(c(MODELS, "forest"), function(m) {
      if (m == "forest") {
        q <- data.frame(pred_soc = b$pred_forest_soc, pred_clay = b$pred_forest_clay)
      } else {
        q <- fits[[m]][[f]]$pred
        q <- q[match(key, paste(q$profile, q$top, q$bottom)), ]
      }
      do.call(rbind, lapply(c("clay", "soc"), function(v) {
        data.frame(model = m, var = v, fold = f, block = k$block[i], third = third[i], h = seq_along(i),
                   e = log(q[[paste0("pred_", v)]] / te$obs[[v]]))
      }))
    }))
  }))
  e <- e[is.finite(e$e), ]
  rms <- function(x) sqrt(mean(x^2))
  tab <- stats::aggregate(e ~ model + var + fold, e, rms)
  by <- stats::aggregate(e ~ model + var + fold + third, e, rms)
  out <- merge(stats::aggregate(cbind(all = e) ~ model + var, tab, mean),
               stats::reshape(stats::aggregate(e ~ model + var + third, by, mean), idvar = c("model", "var"),
                              timevar = "third", direction = "wide"))
  names(out) <- sub("^e[.]", "", names(out))
  bias <- stats::aggregate(cbind(bias = e) ~ model + var, e, mean)
  out <- merge(out, bias)
  cat("\nSpace: RMSLE of the held-out pedons, mean of the folds, and by third of the change of the ratio with depth\n")
  show(out[order(out$var, out$model), ])

  cat("\nSpace: difference from the reference, mean of the folds; 95 % bootstrap over the 1-degree blocks\n")
  show(do.call(rbind, lapply(c("clay", "soc"), function(v) do.call(rbind, lapply(MODELS[-1], function(m) {
    x <- merge(e[e$model == m & e$var == v, ], e[e$model == MODELS[1] & e$var == v, ], by = c("fold", "h"))
    # sums of squares by block: the bootstrap adds them up
    s <- stats::aggregate(cbind(a = e.x^2, b = e.y^2, n = 1) ~ block.x + fold, x, sum)
    dif <- function(s) mean(vapply(split(s, s$fold), function(z) sqrt(sum(z$a) / sum(z$n)) - sqrt(sum(z$b) / sum(z$n)), 0))
    set.seed(1)
    l <- split(seq_len(nrow(s)), s$fold)
    ci <- interval(replicate(2000, dif(s[unlist(lapply(l, function(j) j[sample.int(length(j), replace = TRUE)])), ])))
    folds <- vapply(split(s, s$fold), function(z) sqrt(sum(z$a) / sum(z$n)) - sqrt(sum(z$b) / sum(z$n)), 0)
    data.frame(var = v, model = m, difference = dif(s), low = ci[1], high = ci[2], folds_better = sum(folds < 0))
  })))))

  # time: each chronosequence by the fold that leaves it out
  z <- do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    p <- chrono_pedons(ch, d)
    do.call(rbind, lapply(MODELS, function(m) {
      q <- pg_predict_dpl(fits[[m]][[CHRONO_FOLD[[s]]]]$fit, ch$obs[, c("profile", "top", "bottom", "soc", "clay")], GRID,
                          age = ch$ages, covariates = factors(p), initial_clay = p$clay0, forcing = forcing_of(p),
                          vars = c("soc", "clay"))
      do.call(rbind, lapply(c("clay", "soc"), function(v) {
        data.frame(site = s, id = paste(s, q$profile), top = q$top, var = v, model = m, e = log(q[[paste0("pred_", v)]] / q[[v]]))
      }))
    }))
  }))
  z <- z[is.finite(z$e), ]
  w <- stats::reshape(stats::aggregate(e ~ var + model + site, z, rms), idvar = c("var", "model"), timevar = "site", direction = "wide")
  names(w) <- sub("^e[.]", "", names(w))
  w$mean <- rowMeans(w[, names(CHRONO_FOLD)])
  cat("\nTime: RMSLE at the known ages\n")
  show(w[order(w$var, w$model), ])
  cat("\nTime: difference from the reference, mean of the sites; 95 % bootstrap over the profiles\n")
  show(do.call(rbind, lapply(c("clay", "soc"), function(v) do.call(rbind, lapply(MODELS[-1], function(m) {
    x <- merge(z[z$model == m & z$var == v, ], z[z$model == MODELS[1] & z$var == v, ], by = c("site", "id", "top"))
    s <- stats::aggregate(cbind(a = e.x^2, b = e.y^2, n = 1) ~ id + site, x, sum)
    dif <- function(s) mean(vapply(split(s, s$site), function(y) sqrt(sum(y$a) / sum(y$n)) - sqrt(sum(y$b) / sum(y$n)), 0))
    set.seed(1)
    l <- split(seq_len(nrow(s)), s$site)
    ci <- interval(replicate(2000, dif(s[unlist(lapply(l, function(j) j[sample.int(length(j), replace = TRUE)])), ])))
    data.frame(var = v, model = m, difference = dif(s), low = ci[1], high = ci[2])
  })))))

  RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon$pedons
  p <- readRDS("dev/output/m5r_radiocarbon_eval.rds")$pred
  p <- p[p$model %in% MODELS & is.finite(p$d14c) & is.finite(p$pred_d14c) & !RC$drop[p$profile], ]
  cat("\nDelta-14C (per mil), all the profiles\n")
  a <- stats::aggregate(cbind(e = pred_d14c - d14c) ~ model, p, function(x) c(rmse = rms(x), bias = mean(x), n = length(x)))
  show(cbind(a["model"], a$e))

  cat("\nAge of each group (kyr), median and range of the folds\n")
  prior <- stats::setNames(d$age_prior$median, d$age_prior$group)
  g <- names(prior)
  ages <- data.frame(group = g, prior = prior / 1000, pedons = as.integer(table(d$pedons$age_group)[g]))
  for (m in MODELS) {
    ages[[m]] <- vapply(g, function(i) {
      x <- vapply(fits[[m]], function(o) unname(o$fit$age_factor[i]), 0) * prior[[i]] / 1000
      x <- x[is.finite(x)]
      if (length(x)) sprintf("%.1f (%.1f-%.1f)", stats::median(x), min(x), max(x)) else "-"
    }, "")
  }
  show(ages)
  big <- g[!grepl("^pm:|^other$", g) & table(d$pedons$age_group)[g] >= 9]
  cat("\nRank correlation of the fitted age with the prior over the landforms with nine pedons or more, by fold\n")
  show(do.call(rbind, lapply(MODELS, function(m) {
    r <- vapply(fits[[m]], function(o) stats::cor(o$fit$age_factor[big] * prior[big], prior[big], method = "spearman", use = "complete.obs"), 0)
    data.frame(model = m, t(round(r, 2)))
  })))

  cat("\nFitted values, median of the KSSL training pedons (primary minerals: of the region)\n")
  show(do.call(rbind, lapply(MODELS, function(m) do.call(rbind, lapply(1:5, function(f) {
    o <- fits[[m]][[f]]
    v <- function(nm) stats::median(as.numeric(o$fit$estimates[[nm]])[seq_len(min(o$n_kssl, length(o$fit$estimates[[nm]])))])
    data.frame(model = m, fold = f, loss = utils::tail(o$fit$loss, 1), ks = v("ks"), kw = v("kw"), kd = v("kd"), D0 = v("D0"),
               primary = o$fit$initial$primary)
  })))))
}

# C, BC (also CB and the B3 of the older nomenclature) or B; A and the few
# without a designation are "other". Numerals in front mark another material.
numeral <- "^\\^?([0-9]+|I{1,3}|IV|VI{0,3})"
type_of <- function(x) {
  x <- sub("^\\^", "", sub(numeral, "", x))
  ifelse(grepl("^(BC|CB|B/C|C/B|B[+]C|B3)", x), "BC", ifelse(grepl("^C", x), "C", ifelse(grepl("^B", x), "B", "other")))
}
number_of <- function(x) ifelse(grepl(numeral, x), sub(paste0(numeral, ".*"), "\\1", x), "1")

if (part == "chorizon") {
  last_row <- function(o) {
    o <- o[is.finite(o$clay), ]
    o <- o[order(o$profile, -o$top), ]
    o[!duplicated(o$profile), ]
  }
  first <- d$obs[order(d$obs$profile, d$obs$top), ]
  first <- first[!duplicated(first$profile), ]
  l <- last_row(d$obs)
  stopifnot(identical(l$profile, seq_len(n)), identical(first$profile, seq_len(n)))
  k$end <- type_of(l$hzn_desgn)
  k$end[is.na(l$hzn_desgn) | l$hzn_desgn == ""] <- "other"
  k$same <- number_of(first$hzn_desgn) == number_of(l$hzn_desgn)

  # the dated soils, to 200 cm as the KSSL pedons, and to the bottom
  dated <- do.call(rbind, lapply(names(CHRONO_FOLD), function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    full <- prepare_chrono(s, max_depth = Inf)
    l <- last_row(ch$obs)
    f <- full$obs[type_of(full$obs$hzn) == "C", ]
    f <- last_row(f)
    m <- length(ch$ages)
    z <- data.frame(site = s, profile = seq_len(m), age = ch$ages, start = log(ch$clay0), end = NA, clay_deep = NA, c_top = NA, c_clay = NA)
    z$clay_up <- upper(transform(ch$obs, lclay = log(clay)), m, "lclay")
    z$end[l$profile] <- type_of(l$hzn)
    z$clay_deep[l$profile] <- log(l$clay)
    z$c_top[f$profile] <- f$top
    z$c_clay[f$profile] <- log(f$clay)
    z
  }))
  cat("Dated soils: deepest horizon within 200 cm, by age\n")
  dated$class <- cut(dated$age, c(0, 5e3, 5e4, 2e5, Inf), c("< 5 kyr", "5-50 kyr", "50-200 kyr", "> 200 kyr"))
  print(table(dated$class, factor(dated$end, c("C", "BC", "B", "other"))))
  cat("\nDated soils older than the youngest of the site: error in log of the start of the clay, by the deepest\n")
  cat("horizon within 200 cm (by its type) and by the deepest C at any depth\n")
  x <- dated[dated$profile > 1, ]
  err <- function(e, what) data.frame(start = what, soils = sum(is.finite(e)), bias = mean(e, na.rm = TRUE), rmse = sqrt(mean(e^2, na.rm = TRUE)))
  for (a in list(c("all", 0), c("> 50 kyr", 5e4))) {
    y <- x[x$age > as.numeric(a[2]), ]
    show(cbind(ages = a[1], rbind(err(y$clay_deep - y$start, "deepest"), err((y$clay_deep - y$start)[y$end == "C"], "deepest, a C"),
      err((y$clay_deep - y$start)[y$end != "C"], "deepest, not a C"), err(y$c_clay - y$start, "deepest C, any depth"),
      err((y$clay_deep - y$start)[is.finite(y$c_clay)], "deepest, soils with a C"))))
  }

  cat("\nKSSL pedons: share ending in a C, and the age at which the dated soils have that share (logistic\n")
  cat("regression on the log age; 95 % bootstrap over the dated profiles and the pedons)\n")
  dd <- dated[!is.na(dated$end), ]
  dd$is_c <- as.numeric(dd$end == "C")
  dd$la <- log(dd$age)
  age_at <- function(z, share) {
    b <- stats::coef(suppressWarnings(stats::glm(is_c ~ la, stats::binomial, z)))
    exp((stats::qlogis(share) - b[[1]]) / b[[2]]) / 1000
  }
  prior <- stats::setNames(d$age_prior$median, d$age_prior$group)
  g <- names(prior)[!grepl("^pm:|^other$", names(prior)) & table(d$pedons$age_group)[names(prior)] >= 9]
  set.seed(1)
  show(do.call(rbind, lapply(g, function(i) {
    y <- as.numeric(k$end[k$group == i & k$end != "other"] == "C")
    bt <- replicate(1000, age_at(dd[sample.int(nrow(dd), replace = TRUE), ], min(max(mean(sample(y, replace = TRUE)), 0.5 / length(y)), 1 - 0.5 / length(y))))
    ci <- stats::quantile(bt, c(0.025, 0.975), na.rm = TRUE)
    data.frame(group = i, prior_kyr = prior[[i]] / 1000, pedons = length(y), share_C = mean(y), age_kyr = age_at(dd, mean(y)), low = ci[[1]], high = ci[[2]])
  })))

  cat("\nKSSL pedons with a landform: slope on the log prior age at equal factors, by the end of the profile.\n")
  cat("clay_deep: log clay of the deepest horizon; clay_up: of 0-100 cm; gain: clay_up - clay_deep\n")
  k$gain <- k$clay_up - k$clay_deep
  dated$gain_own <- dated$clay_up - dated$clay_deep
  dated$gain_known <- dated$clay_up - dated$start
  sets <- list(C = k$end == "C", "C, one material" = k$end == "C" & k$same, BC = k$end == "BC", B = k$end == "B")
  show(do.call(rbind, lapply(names(sets), function(e) do.call(rbind, lapply(c("clay_deep", "clay_up", "gain"), function(v) {
    cbind(end = e, var = v, boot_slope(stats::reformulate(c("log_age", FACTORS), v), k[k$landform & sets[[e]] & is.finite(k[[v]]), ], "log_age"))
  })))))
  cat("\nThe same slope in the dated soils (site as a factor), gain from the own deepest horizon and from the known start\n")
  show(do.call(rbind, lapply(c("clay_deep", "clay_up", "gain_own", "gain_known"), function(v) {
    f <- stats::lm(stats::reformulate(c("log(age)", "site"), v), dated)
    ci <- stats::confint(f)["log(age)", ]
    data.frame(var = v, n = stats::nobs(f), slope = stats::coef(f)[["log(age)"]], low = ci[[1]], high = ci[[2]])
  })))

  cat("\nKSSL pedons, all: log clay at equal factors and age group, against the pedons that end in a C\n")
  x <- k[k$end != "other", ]
  x$is_b <- as.numeric(x$end == "B")
  x$is_bc <- as.numeric(x$end == "BC")
  x <- x[is.finite(x$ratio_deep), ]
  show(do.call(rbind, lapply(c("clay_deep", "clay_up", "gain", "ratio_deep"), function(v) {
    do.call(rbind, lapply(if (v == "ratio_deep") "" else c("", "ratio_deep"), function(a) do.call(rbind, lapply(c("is_b", "is_bc"), function(t) {
      f <- stats::reformulate(c("is_b", "is_bc", "group", FACTORS, if (nzchar(a)) a), v)
      cbind(var = v, also_equal = if (nzchar(a)) a else "-", end = sub("IS_", "", toupper(t)), boot_slope(f, x[is.finite(x[[v]]), ], t))
    }))))
  })))
  cat("\nShare of residual parent material, and of profiles ending above 150 cm, by landform\n")
  show(do.call(rbind, lapply(g, function(i) {
    j <- k$group == i
    data.frame(group = i, residual = mean(d$pedons$pm_group[j] == "residual"), shallow = mean(l$bottom[j] < 150))
  })))

  cat("\nAge of the landforms by the clay at the fitted rates (kyr, no prior), pedons ending in a C and in a B or BC;\n")
  cat("median and range of the folds with three pedons or more\n")
  k5 <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_agescan_%d_linear_cm14xtg.rds", f)))
  tr <- lapply(1:5, function(f) {
    o <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))
    match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
  })
  best <- function(o, i) {
    z <- o$kssl[o$kssl$var == "clay" & o$kssl$profile %in% i & is.finite(o$kssl$sse), ]
    y <- tapply(z$sse, z$age, sum)
    la <- log(as.numeric(names(y)))
    fine <- seq(min(la), max(la), length.out = 400)
    exp(fine[which.min(stats::spline(la, y, xout = fine, method = "natural")$y)]) / 1000
  }
  show(do.call(rbind, lapply(g, function(i) {
    f <- function(e) {
      v <- unlist(lapply(1:5, function(j) {
        w <- which(k5[[j]]$group == i & k$end[tr[[j]]] %in% e)
        if (length(w) >= 3) best(k5[[j]], w)
      }))
      if (length(v)) sprintf("%.1f (%.1f-%.1f)", stats::median(v), min(v), max(v)) else "-"
    }
    data.frame(group = i, prior = prior[[i]] / 1000, all = f(c("C", "BC", "B", "other")), C = f("C"), B_BC = f(c("B", "BC")))
  })))

  base <- readRDS("dev/output/m5r_baselines.rds")
  rows <- do.call(rbind, lapply(1:5, function(f) {
    te <- subset_pedons(d, which(k$fold == f))
    i <- which(k$fold == f)[te$obs$profile]
    key <- paste(te$obs$profile, te$obs$top, te$obs$bottom)
    deep <- deepest_clay(te$obs)
    last <- key %in% paste(deep$profile, deep$top, deep$bottom)
    b <- base[base$fold == f, ]
    stopifnot(isTRUE(all.equal(b$clay, te$obs$clay)))
    do.call(rbind, lapply(c("linear_cm14xtg", "linear_cm14xtgc", "forest"), function(m) {
      if (m == "forest") {
        p <- b$pred_forest_clay
      } else {
        q <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", f, m))$pred
        p <- q$pred_clay[match(key, paste(q$profile, q$top, q$bottom))]
      }
      data.frame(model = m, fold = f, end = ifelse(k$end[i] == "C", ifelse(k$same[i], "C", "C_other"), k$end[i]), e = log(p / te$obs$clay))[!last, ]
    }))
  }))
  rows <- rows[is.finite(rows$e) & rows$end != "other", ]
  a <- stats::aggregate(cbind(rmsle = e) ~ end + fold + model, rows, function(x) sqrt(mean(x^2)))
  w <- merge(stats::aggregate(rmsle ~ end + model, a, mean), stats::aggregate(cbind(bias = e) ~ end + model, rows, mean))
  cat("\nClay of the held-out pedons without the deepest horizon, by the end of the profile (C_other: a C of another\n")
  cat("material than the surface): RMSLE, mean of the folds, and bias\n")
  show(w[order(w$model, w$end), ])
  print(table(ifelse(k$end == "C", ifelse(k$same, "C", "C_other"), k$end)))
}

if (part == "endages") {
  fold <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  o <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", fold))
  scan <- readRDS(sprintf("dev/output/m5r_agescan_%d_linear_cm14xtg.rds", fold))
  l <- d$obs[is.finite(d$obs$clay), ]
  l <- l[order(l$profile, -l$top), ]
  l <- l[!duplicated(l$profile), ]
  end <- c(C = "C", BC = "B", B = "B")[type_of(l$hzn_desgn)]
  train <- match(o$train[seq_len(o$n_kssl)], d$pedons$pedon_key)
  te <- which(k$fold == fold)
  s <- subset_pedons(d, te)
  best <- function(i) {
    z <- scan$kssl[scan$kssl$profile %in% i & is.finite(scan$kssl$sse), ]
    y <- tapply(z$sse, z$age, sum)
    la <- log(as.numeric(names(y)))
    fine <- seq(min(la), max(la), length.out = 400)
    exp(fine[which.min(stats::spline(la, y, xout = fine, method = "natural")$y)])
  }
  all <- seq_along(train)
  by_group <- vapply(te, function(i) {
    w <- all[k$group[train] == k$group[i]]
    best(if (length(w) >= 5) w else all)
  }, 0)
  # five training pedons or more, else the age of the group
  by_end <- vapply(seq_along(te), function(j) {
    w <- all[k$group[train] == k$group[te[j]] & end[train] %in% end[te[j]]]
    if (!is.na(end[te[j]]) && length(w) >= 5) best(w) else by_group[j]
  }, 0)
  deep <- deepest_clay(s$obs)
  last <- paste(s$obs$profile, s$obs$top) %in% paste(deep$profile, deep$top)
  ages <- list(group = by_group, "group and end" = by_end)
  saveRDS(do.call(rbind, lapply(names(ages), function(a) {
    q <- pg_predict_dpl(o$fit, s$obs, GRID, age = ages[[a]], covariates = factors(s$pedons), initial_clay = s$pedons$clay0,
                        forcing = forcing_of(s$pedons), vars = c("soc", "clay"))
    do.call(rbind, lapply(c("clay", "soc"), function(v) {
      data.frame(ages = a, fold = fold, var = v, h = seq_len(nrow(q)), block = k$block[te][s$obs$profile], end = unname(end[te])[s$obs$profile],
                 last = last, e = log(q[[paste0("pred_", v)]] / q[[v]]), age = ages[[a]][s$obs$profile])
    }))
  })), sprintf("dev/output/m5r_endages_%d.rds", fold))
}

if (part == "endages_table") {
  r <- do.call(rbind, lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_endages_%d.rds", f))))
  r <- r[is.finite(r$e) & !(r$last & r$var == "clay"), ]
  a <- stats::aggregate(cbind(rmsle = e) ~ ages + var + fold, r, function(x) sqrt(mean(x^2)))
  w <- stats::reshape(a, idvar = c("var", "ages"), timevar = "fold", direction = "wide")
  names(w) <- sub("rmsle.", "fold_", names(w), fixed = TRUE)
  w$mean <- rowMeans(w[, paste0("fold_", 1:5)])
  cat("Held-out pedons at the ages read from the training pedons (clay without the deepest horizon): RMSLE\n")
  show(w[order(w$var), ])
  cat("\nGroup and end minus group: mean of the folds, 95 % bootstrap over the 1-degree blocks\n")
  show(do.call(rbind, lapply(c("clay", "soc"), function(v) {
    x <- merge(r[r$ages == "group and end" & r$var == v, ], r[r$ages == "group" & r$var == v, ], by = c("fold", "h"))
    z <- stats::aggregate(cbind(a = e.x^2, b = e.y^2, n = 1) ~ block.x + fold, x, sum)
    dif <- function(z) mean(vapply(split(z, z$fold), function(y) sqrt(sum(y$a) / sum(y$n)) - sqrt(sum(y$b) / sum(y$n)), 0))
    set.seed(1)
    l <- split(seq_len(nrow(z)), z$fold)
    ci <- stats::quantile(replicate(2000, dif(z[unlist(lapply(l, function(j) j[sample.int(length(j), replace = TRUE)])), ])), c(0.025, 0.975))
    data.frame(var = v, difference = dif(z), low = ci[[1]], high = ci[[2]])
  })))
}
