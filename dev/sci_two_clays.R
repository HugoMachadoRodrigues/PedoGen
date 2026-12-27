# Does the fine clay in the fits tell the clay that moved from the clay that
# formed? The fits `linear_cm14xtg2` (fine and coarse clay as two clays, the
# fine to total ratio of the KSSL horizons fitted too) against the reference
# `linear_cm14xtg` (design.md, section 6.3 item 33).
# Usage (from the package root, after the five fits of dev/m5r_run.R):
#   Rscript dev/sci_two_clays.R <part>
#   site <name>: (the sites in parallel) the clay, the carbon and the clay
#     below 1 um of a dated site (Cowlitz River, Honcut, Merced or Ventura) in
#     the fold that leaves it out. Writes dev/output/m5r_two_<name>.rds.
#   table: the rates, the held-out pedons and the dated sites.
#   swap <name>: (the sites in parallel) added after seeing the table: the new
#     fit with one group of its rates taken from the reference, at a dated
#     site. Prints the RMSLE of the clay and the SOC.
#
# The test, set on 2026-12-26 before the fits were started. The new fits
# replace the reference if
#   1. the clay of the dated soils left out is better (mean of the RMSLE of the
#      four sites below the 0.770 of the reference, the 95 % bootstrap
#      interval of the difference, over the profiles, below zero), and
#   2. nothing else is lost: the 95 % interval of the difference is not above
#      zero for the clay and the SOC of the held-out pedons (bootstrap over
#      the blocks) and the SOC of the dated soils left out (over the
#      profiles).
# Not part of the decision: whether the fine clay is told better than by one
# ratio per profile, on the held-out pedons (below 0.2 um, log odds less the
# mean of the pedon) and on the dated soils (below 1 um, not in training).
# For the clay below 1 um, the clay of 0.2 to 1 um is taken to move as the
# rest of the coarse clay, with the share of it that gives the median ratio
# of the site to a soil that starts from the median fine share.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
options(width = 160)
d <- readRDS("dev/output/m5r_data.rds")
SITES <- names(CHRONO_FOLD)
MODELS <- c(reference = "linear_cm14xtg", `two clays` = "linear_cm14xtg2")
run <- function(m, k) readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, MODELS[[m]]))
file_of <- function(s, prefix) sprintf("dev/output/m5r_%s_%s.rds", prefix, sub(" .*$", "", s))
rms <- function(e) sqrt(mean(e^2))
centre <- function(v, g) v - stats::ave(v, g)

if (part == "site") {
  source("dev/m4_prepare.R")
  s <- commandArgs(trailingOnly = TRUE)[2]
  stopifnot(s %in% SITES)
  ch <- prepare_chrono(s, max_depth = 200)
  p <- chrono_pedons(ch, d)
  o <- ch$obs[, c("profile", "top", "bottom", "soc", "clay")]
  # the clay below 1 um of the same horizons (dev/sci_fine_clay.R site)
  f <- readRDS(file_of(s, "fine"))
  stopifnot(nrow(f) == nrow(o), all(f$top == o$top), all(f$bottom == o$bottom))
  out <- cbind(f[, c("site", "profile", "age", "top", "bottom", "total", "fine")], soc = o$soc, clay = o$clay)
  for (m in names(MODELS)) {
    r <- run(m, CHRONO_FOLD[[s]])
    two <- !is.null(r$fi_par)
    q <- pg_predict_dpl(r$fit, o, GRID, age = ch$ages, covariates = factors(p), initial_clay = p$clay0, forcing = forcing_of(p),
                        vars = c("soc", "clay", if (two) "fine_clay_pct"), fixed = if (two) list(fi_par = r$fi_par))
    out[[paste("soc", m)]] <- q$pred_soc
    out[[paste("clay", m)]] <- q$pred_clay
    if (two) {
      out$share <- q$pred_fine_clay_pct / 100
      out$fi_par <- r$fi_par
    }
  }
  saveRDS(out, file_of(s, "two"))
}

if (part == "table") {
  ci <- function(est, bt, digits = 3) {
    q <- stats::quantile(bt, c(0.025, 0.975))
    sprintf("%+.*f (%+.*f to %+.*f)", digits, est, digits, q[[1]], digits, q[[2]])
  }
  runs <- lapply(stats::setNames(nm = names(MODELS)), function(m) lapply(1:5, function(k) run(m, k)))
  cat("Rates by fold (median of the KSSL training pedons); moved: mobility of the whole clay of the parent material\n")
  print(do.call(rbind, lapply(names(MODELS), function(m) do.call(rbind, lapply(1:5, function(k) {
    r <- runs[[m]][[k]]
    e <- r$fit$estimates[seq_len(r$n_kssl), ]
    v <- function(n) if (is.null(e[[n]])) NA else stats::median(e[[n]])
    q <- if (is.null(r$fi_par)) 1 else r$fi_par
    data.frame(model = m, fold = k, kd = v("kd"), r_kd = v("r_kd"), moved = v("kd") * (q + (1 - q) * (if (is.na(v("r_kd"))) 1 else v("r_kd"))),
               fi_par = if (is.null(r$fi_par)) NA else q, fi_new = v("fi_new"), phi = v("phi"), kw = v("kw"),
               primary = r$fit$initial$primary, clay_factor = r$fit$initial$clay_factor, loss = utils::tail(r$fit$loss, 1))
  })))), digits = 3, row.names = FALSE)

  # the held-out pedons
  sp <- do.call(rbind, lapply(1:5, function(k) {
    a <- runs$reference[[k]]
    b <- runs$`two clays`[[k]]
    stopifnot(identical(a$test, b$test), all(a$pred$top == b$pred$top))
    i <- match(b$test, d$pedons$pedon_key)[b$pred$profile]
    data.frame(fold = k, pedon = i, block = d$pedons$block[i], soc = b$pred$soc, clay = b$pred$clay, ratio = b$pred$fine_clay_pct,
               `soc reference` = a$pred$pred_soc, `soc two clays` = b$pred$pred_soc, `clay reference` = a$pred$pred_clay,
               `clay two clays` = b$pred$pred_clay, pred_ratio = b$pred$pred_fine_clay_pct, check.names = FALSE)
  }))
  misfit <- function(z, v) sapply(names(MODELS), function(m) ifelse(!is.na(z[[v]]) & z[[v]] > 0, log(z[[paste(v, m)]] / z[[v]]), NA))
  score <- function(e) sqrt(colMeans(e^2, na.rm = TRUE))
  block <- split(seq_len(nrow(sp)), sp$block)
  set.seed(1)
  draws <- replicate(1000, unlist(block[sample.int(length(block), replace = TRUE)], use.names = FALSE), simplify = FALSE)
  cat("\nHeld-out pedons, all horizons: RMSLE and the difference (95 % bootstrap over the blocks)\n")
  for (v in c("clay", "soc")) {
    e <- misfit(sp, v)
    x <- score(e)
    b <- vapply(draws, function(i) diff(score(e[i, ])), 0)
    cat(sprintf("%-5s reference %.3f  two clays %.3f  difference %s\n", v, x[1], x[2], ci(x[2] - x[1], b)))
  }
  # their fine to total ratio, within the pedons with three horizons or more
  z <- sp[!is.na(sp$ratio), ]
  z <- z[stats::ave(z$ratio, z$pedon, FUN = length) >= 3, ]
  y <- centre(stats::qlogis(z$ratio / 100), z$pedon)
  x <- centre(stats::qlogis(z$pred_ratio / 100), z$pedon)
  arg <- tapply(readRDS("dev/output/m5r_fine_clay.rds")$argillic, d$obs$profile, any)[as.character(z$pedon)]
  cat("\nFine to total clay (below 0.2 um) of the held-out pedons: error of the log odds within the pedons\n")
  for (g in c("all", "argillic", "no argillic")) {
    j <- switch(g, all = rep(TRUE, nrow(z)), argillic = arg, !arg)
    bl <- split(which(j), z$block[j])
    bt <- replicate(1000, {
      i <- unlist(bl[sample.int(length(bl), replace = TRUE)])
      c(rms(y[i] - x[i]) - rms(y[i]), sum(x[i] * y[i]) / sum(x[i]^2))
    })
    cat(sprintf("%-12s pedons %d horizons %d  one ratio %.4f  two clays %.4f  difference %s  slope (1 expected) %s\n", g, length(unique(z$pedon[j])), sum(j),
                rms(y[j]), rms((y - x)[j]), ci(rms((y - x)[j]) - rms(y[j]), bt[1, ], 4), ci(sum((x * y)[j]) / sum(x[j]^2), bt[2, ], 2)))
  }

  # the dated soils
  t <- do.call(rbind, lapply(SITES, function(s) readRDS(file_of(s, "two"))))
  at <- split(seq_len(nrow(t)), t$profile)
  site <- vapply(at, function(i) t$site[i[1]], "")
  set.seed(1)
  picks <- lapply(1:1000, function(q) unlist(lapply(split(seq_along(at), site), function(u) unlist(at[u[sample.int(length(u), replace = TRUE)]], use.names = FALSE))))
  by_site <- function(e, i) vapply(SITES, function(s) score(e[i[t$site[i] == s], , drop = FALSE]), numeric(ncol(e)))
  cat("\nDated soils, each in the fold that leaves it out: RMSLE by site, mean of the sites and the difference (95 % bootstrap over the profiles)\n")
  for (v in c("clay", "soc")) {
    e <- misfit(t, v)
    x <- by_site(e, seq_len(nrow(t)))
    b <- vapply(picks, function(i) diff(rowMeans(by_site(e, i))), 0)
    cat(v, "\n")
    print(data.frame(round(x, 3), mean = round(rowMeans(x), 3), difference = c("", ci(diff(rowMeans(x)), b)), check.names = FALSE))
    if (v == "clay") {
      b <- vapply(picks, function(i) apply(by_site(e, i), 2, diff), numeric(4))
      cat("difference by site:", paste(SITES, vapply(1:4, function(k) ci(x[2, k] - x[1, k], b[k, ]), ""), collapse = " | "), "\n")
    }
  }
  h <- t$site == "Honcut"
  e <- misfit(t, "clay")[h, ]
  g <- factor(t$age[h] / 1000)
  cat("\nHoncut by age (kyr): RMSLE and mean log bias of the clay\n")
  part_by <- function(f) vapply(1:2, function(k) as.numeric(tapply(e[, k], g, f)), numeric(nlevels(g)))
  r <- data.frame(part_by(function(q) sqrt(mean(q^2, na.rm = TRUE))), part_by(function(q) mean(q, na.rm = TRUE)))
  dimnames(r) <- list(levels(g), c(names(MODELS), paste("bias", names(MODELS))))
  print(round(r, 3))

  # the clay below 1 um
  use <- with(t, !is.na(fine) & !is.na(total) & total >= 5 & fine > 0 & fine < total)
  use <- use & stats::ave(use, t$profile, FUN = sum) >= 3
  w <- t[use, ]
  level <- tapply(w$fine / w$total, w$site, stats::median)[w$site]
  a <- pmax((level - w$fi_par) / (1 - w$fi_par), 0)
  y <- centre(stats::qlogis(w$fine / w$total), w$profile)
  x <- centre(log((w$share + a * (1 - w$share)) / ((1 - a) * (1 - w$share))), w$profile)
  e <- cbind(`one ratio` = y, `two clays` = y - x)
  score_w <- function(i) vapply(SITES, function(s) score(e[i[w$site[i] == s], , drop = FALSE]), numeric(2))
  rows <- split(seq_len(nrow(w)), w$profile)
  ps <- vapply(rows, function(i) w$site[i[1]], "")
  set.seed(1)
  b <- replicate(1000, diff(rowMeans(score_w(unlist(lapply(split(seq_along(rows), ps), function(u) unlist(rows[u[sample.int(length(u), replace = TRUE)]])))))))
  s1 <- score_w(seq_len(nrow(w)))
  cat("\nClay below 1 um of the dated soils: error of the log odds within the profiles\n")
  print(data.frame(round(s1, 3), mean = round(rowMeans(s1), 3), difference = c("", ci(diff(rowMeans(s1)), b)), check.names = FALSE))
}

# groups of rates, by the process they drive
GROUPS <- list(movement = c("kd", "r_kd", "phi"), filter = "phi", mobility = c("kd", "r_kd"), formation = c("kw", "log_primary"),
               mixing = c("D0", "zb"), carbon = c("ks", "lambda", "f_doc", "lambda_doc", "k_doc", "c_inh", "k_inh", "f14_inh", "f_min", "q_min", "k_min", "x_min"),
               `slow decay` = "ks", `carbon of the clay` = c("f_min", "q_min", "k_min", "x_min"), `inherited carbon` = c("c_inh", "k_inh", "f14_inh"))

if (part == "swap") {
  source("dev/m4_prepare.R")
  s <- commandArgs(trailingOnly = TRUE)[2]
  stopifnot(s %in% SITES)
  ch <- prepare_chrono(s, max_depth = 200)
  p <- chrono_pedons(ch, d)
  o <- ch$obs[, c("profile", "top", "bottom", "soc", "clay")]
  a <- run("reference", CHRONO_FOLD[[s]])$fit
  r <- run("two clays", CHRONO_FOLD[[s]])
  take <- function(group) {
    b <- r$fit
    for (n in group) {
      if (n == "log_primary") b$net$log_primary <- a$net$log_primary
      if (n %in% b$learn) {
        b$net$intercept[match(n, b$learn)] <- a$net$intercept[match(n, a$learn)]
        b$net$W[, match(n, b$learn)] <- a$net$W[, match(n, a$learn)]
      }
      if (n %in% b$shared) {
        # one clay: the coarse clay as fast as the fine
        b$net$shared[match(n, b$shared)] <- if (n == "r_kd") 20 else a$net$shared[match(n, a$shared)]
      }
    }
    b
  }
  fits <- c(list(`two clays` = r$fit), lapply(GROUPS, take), list(`all of them` = take(unique(unlist(GROUPS)))))
  out <- t(vapply(fits, function(b) {
    q <- pg_predict_dpl(b, o, GRID, age = ch$ages, covariates = factors(p), initial_clay = p$clay0, forcing = forcing_of(p),
                        fixed = list(fi_par = r$fi_par))
    c(clay = log_metrics(q$clay, q$pred_clay)[2:3], soc = log_metrics(q$soc, q$pred_soc)[2:3])
  }, numeric(4)))
  cat(s, "\n")
  print(round(out, 3))
}
