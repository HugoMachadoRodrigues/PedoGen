# Does the fine clay of the KSSL pedons tell the clay that moved from the clay
# that formed in place? (design.md, section 6.3 item 32)
# Fine clay (< 0.2 um) moves with the water more easily than coarse clay, so
# the coarse clay should witness the clay without illuviation.
# Usage (from the package root): Rscript dev/sci_fine_clay.R <part>
#   data: fine clay, CEC-7 to clay ratio and argillic horizon of the pedons of
#     dev/output/m5r_data.rds, from the cached KSSL snapshots (labtaxa).
#     Writes dev/output/m5r_fine_clay.rds.
#   signal: the fine to total ratio by horizon, in pedons with and without an
#     argillic horizon, and its slope on the clay of the horizon.
#   predict <fold>: (the folds in parallel) the clay of the held-out pedons
#     with illuviation and without it, for four sets of rates level on the
#     clay of these pedons, and for other mobilities and filters of the
#     reference. Writes dev/output/m5r_fine_pred_<fold>.rds.
#   table: the ratio against the share of moved clay of each set.
#   classes: the same with fine and coarse clay as two clays that move at
#     different rates, and the change of the ratio between pedons.
#   site <name>: (the sites in parallel) the two clays on a dated site
#     (Cowlitz River, Honcut, Merced or Ventura), whose release has the clay
#     below 1 um (data-raw/usgs-bulletin-1590/1590_dataset.csv), in the fold
#     that leaves it out. Writes dev/output/m5r_fine_<name>.rds.
#   dated: the sites together. Set before it was run: the rates are told apart
#     if the difference in error from the reference excludes zero (95 %
#     bootstrap over the profiles). The other mobilities of the coarse clay,
#     the fits with the mobility of another and the tables by site and age
#     were added after.
# With C the clay simulated, N the clay simulated without illuviation (the
# model is linear in the clay, so C - N is the net clay moved), f the ratio of
# the clay not moved and b the enrichment of the moved clay in fine clay, the
# ratio of a horizon is f + b (1 - N / C): f is one value per pedon and b one
# for all (1 - f if only fine clay moves, 0 if both move alike).
# Set before the predictions were seen: the fine clay is a witness of the
# movement if b is above zero (95 % bootstrap over the blocks) with the log
# clay of the horizon in the regression too, and it tells the rates apart if
# the difference in error between two sets excludes zero.
# `classes` was added after seeing that test. The model is linear in the clay,
# so with one start and one formation for both clays the log odds of the fine
# clay are those of the start plus log(F / K), F and K the clay simulated at
# the mobility of the fine and of the coarse clay: no slope to fit.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
options(width = 150)
d <- readRDS("dev/output/m5r_data.rds")
FINE <- "dev/output/m5r_fine_clay.rds"

if (part == "data") {
  suppressMessages(library(aqp))
  h <- aqp::horizons(labtaxa::load_labtaxa())
  h <- h[h$pedon_key %in% d$pedons$pedon_key & !is.na(h$clay_total), ]
  o <- d$obs[, c("profile", "top", "bottom", "clay_total", "hzn_desgn")]
  o$pedon_key <- d$pedons$pedon_key[o$profile]
  o$row <- seq_len(nrow(o))
  m <- snapshot_rows(o, h)
  o$fine <- h$clay_fine[m]
  o$cec_clay <- h$cec7_clay_ratio[m]
  g <- labtaxa::load_labmorph()@diagnostic
  g <- g[g$featkind %in% "Argillic horizon" & g$peiid %in% d$pedons$peiid, ]
  o$argillic <- d$pedons$peiid[o$profile] %in% g$peiid
  stopifnot(identical(o$row, seq_len(nrow(o))), all(o$clay_total == d$obs$clay_total))
  ok <- !is.na(o$fine)
  cat("horizons with fine clay:", sum(ok), "in", length(unique(o$profile[ok])), "pedons; above the total:", sum(o$fine[ok] > o$clay_total[ok]),
      "; zero:", sum(o$fine[ok] == 0), "\n")
  saveRDS(o[, c("profile", "top", "bottom", "clay_total", "fine", "cec_clay", "argillic")], FINE)
  quit(save = "no")
}

x <- readRDS(FINE)
stopifnot(nrow(x) == nrow(d$obs), all(x$top == d$obs$top))
x$r <- x$fine / x$clay_total
x$block <- d$pedons$block[x$profile]
x$desg <- sub("^[0-9]+", "", ifelse(is.na(d$obs$hzn_desgn), "", d$obs$hzn_desgn))
x$lclay <- log(x$clay_total)
# below 5 % of clay the ratio is mostly rounding; three horizons to have a
# profile
x$use <- !is.na(x$r) & x$clay_total >= 5 & x$fine > 0 & x$fine < x$clay_total
x$use <- x$use & stats::ave(x$use, x$profile, FUN = sum) >= 3
centre <- function(v, g) v - stats::ave(v, g)
rms <- function(e) sqrt(mean(e^2))
# draws of the blocks: weight of each row
block_draws <- function(block, B = 1000) {
  b <- as.integer(factor(block))
  set.seed(1)
  replicate(B, tabulate(sample.int(max(b), replace = TRUE), max(b))[b])
}
ci <- function(est, bt, digits = 3) {
  q <- stats::quantile(bt, c(0.025, 0.975))
  sprintf("%+.*f (%+.*f to %+.*f)", digits, est, digits, q[[1]], digits, q[[2]])
}
# within-pedon regression of the ratio on `v`, with its bootstrap
within <- function(z, v, W) {
  y <- centre(z$r, z$profile)
  X <- vapply(v, function(n) centre(z[[n]], z$profile), y)
  est <- function(w) stats::lm.wfit(X, y, w)$coefficients
  b <- est(rep(1, length(y)))
  bt <- matrix(apply(W, 2, est), length(v))
  stats::setNames(vapply(seq_along(v), function(i) ci(b[[i]], bt[i, ]), ""), v)
}

if (part == "signal") {
  z <- x[x$use, ]
  cat("pedons:", length(unique(z$profile)), " horizons:", nrow(z), "\n")
  z$kind <- ifelse(grepl("^A", z$desg), "A", ifelse(grepl("^E", z$desg), "E", ifelse(grepl("^B.*t", z$desg), "Bt", ifelse(grepl("^B", z$desg), "other B", ifelse(grepl("^C", z$desg), "C", "other")))))
  z$anomaly <- centre(z$r, z$profile)
  cat("\nFine to total clay by horizon, less the mean of its pedon (and number of horizons)\n")
  m <- tapply(z$anomaly, list(z$kind, ifelse(z$argillic, "argillic", "no argillic")), mean)
  k <- table(z$kind, ifelse(z$argillic, "argillic", "no argillic"))
  print(matrix(sprintf("%+.3f (%d)", m, k), nrow(m), dimnames = dimnames(m)), quote = FALSE)
  # largest clay of the subsoil against the horizon above it with least clay
  one <- do.call(rbind, lapply(split(z, z$profile), function(q) {
    b <- which(q$top >= 15 & grepl("^B", q$desg))
    if (!length(b)) return(NULL)
    b <- b[which.max(q$clay_total[b])]
    a <- which(q$top < q$top[b])
    if (!length(a)) return(NULL)
    a <- a[which.min(q$clay_total[a])]
    data.frame(argillic = q$argillic[1], block = q$block[1], clay = log(q$clay_total[b] / q$clay_total[a]), ratio = q$r[b] - q$r[a], times = q$r[b] / q$r[a])
  }))
  W <- block_draws(one$block)
  cat("\nB horizon with most clay against the horizon above it with least: log ratio of the clay, change of the fine\nto total ratio, and pedons where it is 1.2 times or more (the mark of illuviation in Soil Taxonomy)\n")
  for (g in c(TRUE, FALSE)) {
    j <- one$argillic == g
    f <- function(v) ci(mean(v[j]), apply(W[j, ], 2, function(w) stats::weighted.mean(v[j], w)))
    cat(if (g) "argillic   " else "no argillic", "n", sum(j), "| clay", f(one$clay), "| ratio", f(one$ratio), "| 1.2 times", f(as.numeric(one$times >= 1.2)), "\n")
  }
  W <- block_draws(z$block)
  z$depth <- (z$top + z$bottom) / 200
  cat("\nSlope of the ratio on the log clay of the horizon and its depth (m), within the pedons\n")
  for (g in c(TRUE, FALSE)) cat(if (g) "argillic   " else "no argillic", within(z[z$argillic == g, ], c("lclay", "depth"), W[z$argillic == g, ]), "\n")
}

read <- function(k, m) readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, m))$fit
FITS <- c(reference = "linear_cm14xtg", refit = "linear_cm14xtgr", held = "linear_cm14xtgrp", `held with phi` = "linear_cm14xtgrpf")
TIMES <- c(1 / 16, 1 / 4, 4, 16)
FILTER <- c(1, 1.5, 6, 12)

# the mobility of the clay times `m`, and its filter (m-1)
faster <- function(fit, m) {
  j <- match("kd", fit$learn)
  fit$net$intercept[j] <- fit$net$intercept[j] + log(m)
  fit
}
filter <- function(fit, phi) {
  fit$net$shared[match("phi", fit$shared)] <- log(phi)
  fit
}

if (part == "predict") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  tex <- readRDS("dev/output/m5r_texture.rds")
  stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
  d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
  d$obs$row <- seq_len(nrow(d$obs))
  s <- subset_pedons(d, intersect(which(d$pedons$fold == k), unique(x$profile[x$use])))
  clay0 <- start_by_layer(s$pedons$clay0, s$obs, s$obs$ratio, 0.4)
  clay <- function(fit) {
    q <- fit$age_factor[s$pedons$age_group]
    pg_predict_dpl(fit, s$obs, GRID, age = s$pedons$age_prior * ifelse(is.na(q), 1, q), covariates = factors(s$pedons),
                   initial_clay = clay0, forcing = forcing_of(s$pedons), vars = "clay")$pred_clay
  }
  fits <- lapply(FITS, read, k = k)
  out <- data.frame(row = s$obs$row)
  for (n in names(fits)) {
    out[[paste("clay", n)]] <- clay(fits[[n]])
    out[[paste("still", n)]] <- clay(faster(fits[[n]], 1e-12))
  }
  a <- fits$reference
  for (m in TIMES) out[[sprintf("clay kd x %g", m)]] <- clay(faster(a, m))
  for (p in FILTER) out[[sprintf("clay phi %g", p)]] <- clay(filter(a, p))
  # the coarse clay at a quarter of the mobility
  for (n in names(fits)) out[[paste("slow", n)]] <- clay(faster(fits[[n]], 1 / 4))
  for (m in TIMES) out[[sprintf("slow kd x %g", m)]] <- clay(faster(a, m / 4))
  for (p in FILTER) out[[sprintf("slow phi %g", p)]] <- clay(faster(filter(a, p), 1 / 4))
  for (n in c(sprintf("kd x %g", TIMES), sprintf("phi %g", FILTER))) out[[paste("still", n)]] <- out[["still reference"]]
  saveRDS(out, sprintf("dev/output/m5r_fine_pred_%d.rds", k))
}

if (part %in% c("table", "classes")) {
  p <- do.call(rbind, lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_fine_pred_%d.rds", k))))
  z <- cbind(x[p$row, ], p)
  z$clay <- d$obs$clay[p$row]
  z <- z[z$use, ]
  n <- c(names(FITS), sprintf("kd x %g", TIMES), sprintf("phi %g", FILTER))
  W <- block_draws(z$block)
  L <- centre(z$lclay, z$profile)
}

if (part == "table") {
  y <- centre(z$r, z$profile)
  M <- vapply(n, function(a) centre(1 - z[[paste("still", a)]] / z[[paste("clay", a)]], z$profile), y)
  E <- log(as.matrix(z[paste("clay", n)]) / z$clay)
  cat("pedons:", length(unique(z$profile)), " horizons:", nrow(z), "\n")
  cat("\nspread: standard deviation within the pedons of the share of moved clay; b: its slope, alone and with the log clay\n")
  cat("of the horizon; error: of the ratio within the pedons, with b fitted; clay: RMSLE of the clay of these horizons\n")
  w1 <- rep(1, length(y))
  slope <- function(a, w) sum(w * M[, a] * y) / sum(w * M[, a]^2)
  both <- function(a, w) stats::lm.wfit(cbind(M[, a], L), y, w)$coefficients[[1]]
  err <- function(a, w) sqrt(sum(w * (y - slope(a, w) * M[, a])^2) / sum(w))
  flat <- function(w) sqrt(sum(w * y^2) / sum(w))
  B <- vapply(n, function(a) apply(W, 2, function(w) err(a, w)), numeric(ncol(W)))
  B0 <- apply(W, 2, flat)
  e <- vapply(n, err, 0, w = w1)
  print(data.frame(rates = n, spread = round(apply(M, 2, stats::sd), 3),
                   b = vapply(n, function(a) ci(slope(a, w1), apply(W, 2, function(w) slope(a, w))), ""),
                   `b, with the clay` = vapply(n, function(a) ci(both(a, w1), apply(W, 2, function(w) both(a, w))), ""),
                   error = round(e, 4), `less one ratio per pedon` = vapply(n, function(a) ci(e[[a]] - flat(w1), B[, a] - B0, 4), ""),
                   `less the reference` = vapply(n, function(a) ci(e[[a]] - e[[1]], B[, a] - B[, 1], 4), ""),
                   clay = round(apply(E, 2, rms), 3), check.names = FALSE), row.names = FALSE)
  cat("one ratio per pedon: error", round(flat(w1), 4), "\n")
}

if (part == "classes") {
  y <- centre(stats::qlogis(z$r), z$profile)
  for (g in c("all", "argillic")) {
    j <- if (g == "all") rep(TRUE, nrow(z)) else z$argillic
    # columns of W with the weight in these pedons; rows of `e2` the horizons
    error <- function(e2, w) sqrt(colSums(e2[j, , drop = FALSE] * w[j]) / sum(w[j]))
    cat("\n", if (g == "all") "All pedons" else "Pedons with an argillic horizon", ": ", length(unique(z$profile[j])), ", horizons: ", sum(j),
        ", error of one ratio per pedon ", sprintf("%.4f", rms(y[j])), "\n", sep = "")
    for (k in c("still", "slow")) {
      M <- vapply(n, function(a) centre(log(z[[paste("clay", a)]] / z[[paste(k, a)]]), z$profile), y)
      e2 <- cbind(one = y^2, (y - M)^2)
      e <- error(e2, rep(1, length(y)))
      B <- apply(W, 2, function(w) error(e2, w))
      slope <- function(w) colSums((w * M * y)[j, ]) / colSums((w * M^2)[j, ])
      S <- apply(W, 2, slope)
      s1 <- slope(rep(1, length(y)))
      cat("\ncoarse clay", if (k == "still") "not moving" else "at a quarter of the mobility", "\n")
      print(data.frame(rates = n, spread = round(apply(M[j, ], 2, stats::sd), 3), apart = round(apply(M[j, ] - M[j, 1], 2, rms), 3), error = round(e[-1], 4),
                       `less one ratio per pedon` = vapply(seq_along(n), function(i) ci(e[[i + 1]] - e[[1]], B[i + 1, ] - B[1, ], 4), ""),
                       `less the reference` = vapply(seq_along(n), function(i) ci(e[[i + 1]] - e[[2]], B[i + 1, ] - B[2, ], 4), ""),
                       `slope (1 expected)` = vapply(seq_along(n), function(i) ci(s1[[i]], S[i, ], 2), ""), check.names = FALSE), row.names = FALSE)
    }
  }
  # between the pedons: 25-125 cm less 0-25 cm
  lo <- stats::qlogis(z$r)
  q <- do.call(rbind, lapply(split(seq_len(nrow(z)), z$profile), function(i) {
    u <- i[z$top[i] < 25]
    l <- i[z$top[i] >= 25 & z$top[i] < 125]
    if (!length(u) || !length(l)) return(NULL)
    m <- function(v) stats::weighted.mean(v[l], (z$bottom - z$top)[l]) - stats::weighted.mean(v[u], (z$bottom - z$top)[u])
    data.frame(profile = z$profile[i[1]], fine = m(lo), clay = m(z$lclay), cec = m(log(z$cec_clay)))
  }))
  q$age <- log(d$pedons$age_prior[q$profile])
  q$perc <- log(as.numeric(pg_percolation(d$pedons$map[q$profile], d$pedons$mat[q$profile])))
  q <- q[stats::complete.cases(q) & is.finite(q$perc) & is.finite(q$cec), ]
  W <- block_draws(d$pedons$block[q$profile])
  cat("\nChange of the log odds of the fine clay from 0-25 to 25-125 cm, regression over", nrow(q), "pedons: log change of the clay,\n")
  cat("log change of the CEC-7 to clay ratio, log prior age, log percolation\n")
  X <- cbind(1, as.matrix(q[, c("clay", "cec", "age", "perc")]))
  est <- function(w) stats::lm.wfit(X, q$fine, w)$coefficients
  b <- est(rep(1, nrow(q)))
  bt <- apply(W, 2, est)
  print(stats::setNames(vapply(2:5, function(i) ci(b[[i]], bt[i, ]), ""), colnames(X)[-1]), quote = FALSE)
}

SITES <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
# mobility of the coarse clay, times that of the fine clay
COARSE <- c(0, 1 / 16, 1 / 4, 1 / 2)

if (part == "site") {
  source("dev/m4_prepare.R")
  s <- commandArgs(trailingOnly = TRUE)[2]
  stopifnot(s %in% SITES)
  raw <- utils::read.csv("data-raw/usgs-bulletin-1590/1590_dataset.csv", check.names = FALSE, na.strings = c("", "NA"))
  key <- paste(raw$pro_chrono_name, raw$site_name, raw$pro_name, raw$lyr_top, raw$lyr_bot, sep = "|")
  ch <- prepare_chrono(s, max_depth = 200)
  o <- ch$obs
  p <- chrono_pedons(ch, d)
  m <- match(paste(o$profile_id, o$top, o$bottom, sep = "|"), key)
  # horizons cut at 200 cm
  i <- which(is.na(m))
  m[i] <- match(paste(o$profile_id[i], o$top[i], sep = "|"), sub("[|][^|]*$", "", key))
  stopifnot(!anyNA(m))
  clay <- function(fit) {
    pg_predict_dpl(fit, o[, c("profile", "top", "bottom", "soc", "clay")], GRID, age = ch$ages, covariates = factors(p),
                   initial_clay = p$clay0, forcing = forcing_of(p), vars = "clay")$pred_clay
  }
  # fit `a` with the mobility and the filter of `b`
  moving <- function(a, b) {
    j <- match("kd", a$learn)
    a$net$intercept[j] <- b$net$intercept[j]
    a$net$W[, j] <- b$net$W[, j]
    a$net$shared[match("phi", a$shared)] <- b$net$shared[match("phi", b$shared)]
    a
  }
  fits <- lapply(FITS, read, k = CHRONO_FOLD[[s]])
  a <- fits$reference
  fits[["reference, moving as refit"]] <- moving(a, fits$refit)
  fits[["refit, moving as reference"]] <- moving(fits$refit, a)
  for (q in TIMES) fits[[sprintf("kd x %g", q)]] <- faster(a, q)
  for (q in FILTER) fits[[sprintf("phi %g", q)]] <- filter(a, q)
  out <- data.frame(site = s, profile = paste(s, o$profile), age = ch$ages[o$profile], top = o$top, bottom = o$bottom,
                    total = raw$lyr_clay_tot_psa[m], fine = raw$lyr_fi_clay[m], measured = o$clay)
  for (n in names(fits)) {
    out[[paste("clay", n)]] <- clay(fits[[n]])
    for (k in COARSE) out[[paste(k, n)]] <- clay(faster(fits[[n]], max(k, 1e-12)))
  }
  saveRDS(out, sprintf("dev/output/m5r_fine_%s.rds", sub(" .*$", "", s)))
}

if (part == "dated") {
  z <- do.call(rbind, lapply(SITES, function(s) readRDS(sprintf("dev/output/m5r_fine_%s.rds", sub(" .*$", "", s)))))
  n <- sub("^clay ", "", grep("^clay ", names(z), value = TRUE))
  use <- with(z, !is.na(fine) & !is.na(total) & total >= 5 & fine > 0 & fine < total)
  cat("horizons with the clay below 1 um:", sum(!is.na(z$fine)), " not used (clay below 5 %, or all or none of it fine):", sum(!is.na(z$fine) & !use), "\n")
  z <- z[use, ]
  z <- z[stats::ave(z$top, z$profile, FUN = length) >= 3, ]
  z$r <- z$fine / z$total
  y <- centre(stats::qlogis(z$r), z$profile)
  at <- split(seq_len(nrow(z)), z$profile)
  site <- vapply(at, function(i) z$site[i[1]], "")
  cat("profiles by site:", paste(SITES, table(factor(site, SITES)), collapse = ", "), " horizons:", nrow(z), "\n")
  cat("median ratio:", paste(SITES, round(tapply(z$r, factor(z$site, SITES), stats::median), 2), collapse = ", "), "\n")
  set.seed(1)
  picks <- lapply(1:1000, function(q) unlist(lapply(split(seq_along(at), site), function(u) unlist(at[u[sample.int(length(u), replace = TRUE)]]))))
  moved <- function(k) vapply(n, function(a) centre(log(z[[paste("clay", a)]] / z[[paste(k, a)]]), z$profile), y)
  by_site <- function(e2, i) vapply(SITES, function(s) sqrt(colMeans(e2[i[z$site[i] == s], , drop = FALSE])), numeric(ncol(e2)))
  for (k in COARSE) {
    M <- moved(k)
    e2 <- cbind(one = y^2, (y - M)^2)
    e <- by_site(e2, seq_along(y))
    B <- vapply(picks, function(i) rowMeans(by_site(e2, i)), numeric(ncol(e2)))
    m <- rowMeans(e)
    cat("\nError of the log odds of the fine clay within the profiles, mean of the sites; coarse clay moving", k, "times as fast\n")
    print(data.frame(rates = c("one ratio", n), round(e, 3), mean = round(m, 3),
                     `less one ratio per profile` = vapply(seq_along(m), function(i) ci(m[[i]] - m[[1]], B[i, ] - B[1, ]), ""),
                     `less the reference` = vapply(seq_along(m), function(i) ci(m[[i]] - m[[2]], B[i, ] - B[2, ]), ""), check.names = FALSE), row.names = FALSE)
  }
  M <- moved(1 / 4)
  a <- c("reference", names(FITS)[-1])
  cat("\nCoarse clay moving 0.25 times as fast: difference in error from the reference at each site\n")
  e2 <- (y - M)^2
  e <- by_site(e2, seq_along(y))
  B <- lapply(picks, function(i) by_site(e2, i))
  for (s in SITES) cat(sprintf("%-14s", s), paste(a[-1], vapply(a[-1], function(q) ci(e[q, s] - e["reference", s], vapply(B, function(b) b[q, s] - b["reference", s], 0)), ""), collapse = " | "), "\n")
  cat("\nHoncut by age (kyr): profiles, error of the log odds, and RMSLE of the clay of the same horizons\n")
  j <- z$site == "Honcut"
  g <- factor(z$age[j] / 1000)
  f <- function(v) vapply(split(v, g), function(q) sqrt(mean(q^2)), 0)
  print(round(data.frame(profiles = as.integer(tapply(z$profile[j], g, function(v) length(unique(v)))), `one ratio` = f(y[j]),
                         vapply(a[1:3], function(q) f((y - M[, q])[j]), numeric(nlevels(g))),
                         vapply(stats::setNames(a[1:3], paste("clay", a[1:3])), function(q) f(log(z[[paste("clay", q)]] / z$measured)[j]), numeric(nlevels(g))), check.names = FALSE), 3))
  cat("\nHoncut: log odds of the fine clay less the mean of its profile by depth, measured and simulated\n")
  h <- cut((z$top + z$bottom)[j] / 2, c(0, 25, 50, 100, 200))
  old <- ifelse(z$age[j] >= 1e5, "130 kyr and more", "up to 40 kyr")
  for (w in unique(old)) {
    cat(w, "\n")
    print(round(t(vapply(c(list(measured = y), lapply(stats::setNames(nm = a[1:3]), function(q) M[, q])), function(v) tapply(v[j][old == w], h[old == w], mean), numeric(4))), 2))
  }
}
