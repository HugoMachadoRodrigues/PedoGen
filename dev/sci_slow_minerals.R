# A slow stock of primary minerals in the fits, tested on the dated marine
# terraces of Santa Cruz and Mattole, California (design/m5-regional-results.md,
# section 39).
# Usage (from the package root, after dev/sci_clay_ceiling.R minerals and the
# fits of dev/m5r_run.R: linear_cm14xtgs, folds 1 to 5, and linear_cm14xtgm,
# folds 3 and 4):
#   Rscript dev/sci_slow_minerals.R predict <fold>   (the folds in parallel)
#   Rscript dev/sci_slow_minerals.R table
#   Rscript dev/sci_slow_minerals.R why <fold>       (1, 3 and 4; after the test)
#   Rscript dev/sci_slow_minerals.R whytable
#
# The test, set on 2026-12-28 before the fits were started, and before the clay
# of the marine terraces was compared with any prediction. `reference` is
# linear_cm14xtgm in folds 3 and 4 and linear_cm14xtg, the same fit there, in
# the others; `slow minerals` is linear_cm14xtgs. Nothing of the slow stock is
# fitted: 650 kg m-3 and the rate of the sodium.
#   Marine terraces: 5 profiles at Santa Cruz (60 to 226 kyr, fold 3) and 11 at
#   Mattole (3.9 to 300 kyr, fold 4), ages as published, horizons to 200 cm. The
#   start is that of the four chronosequences: the clay of the deepest horizon
#   of the youngest soil with clay. At Santa Cruz that soil is already 60 kyr
#   old, which tells against a model that forms more clay.
#   The slow minerals become part of the reference if
#   1. the clay of the marine terraces left out is better: mean of the RMSLE of
#      the two sites, 95 % bootstrap interval of the difference over the
#      profiles below zero; and
#   2. nothing else is lost: the clay of the four chronosequences left out, the
#      SOC of these and of the marine terraces, and the clay and the SOC of the
#      held-out pedons (bootstrap over the blocks). Lost: the interval of the
#      difference above zero and the difference over 1 % of the error of the
#      reference (section 38 had no smallest size that matters).
#   Read beside the test, not part of it: the marine terraces started from the
#   deepest horizon of each soil, and the radiocarbon.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
options(width = 160)
d <- readRDS("dev/output/m5r_data.rds")
SITES <- names(CHRONO_FOLD)
MODELS <- c("reference", "slow minerals")
run <- function(m, k) {
  readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg%s.rds", k, if (m == "slow minerals") "s" else if (k %in% MARINE_FOLD) "m" else ""))
}
rms <- function(e) sqrt(mean(e[is.finite(e)]^2))

if (part == "predict") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fits <- lapply(stats::setNames(nm = MODELS), run, k = k)
  predict_all <- function(o, age, p, clay0) {
    for (m in MODELS) {
      q <- pg_predict_dpl(fits[[m]]$fit, o[, c("profile", "top", "bottom", "soc", "clay")], GRID, age = age, covariates = factors(p), initial_clay = clay0, forcing = forcing_of(p),
                          vars = c("soc", "clay"))
      o[[paste("soc", m)]] <- q$pred_soc
      o[[paste("clay", m)]] <- q$pred_clay
    }
    o
  }
  dated <- do.call(rbind, lapply(SITES[CHRONO_FOLD == k], function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    p <- chrono_pedons(ch, d)
    data.frame(site = s, age = ch$ages[ch$obs$profile], predict_all(ch$obs[, c("profile", "top", "bottom", "soc", "clay")], ch$ages, p, p$clay0), check.names = FALSE)
  }))
  RC <- readRDS("dev/output/m5r_radiocarbon.rds")
  site <- marine_site(RC$pedons$lat, RC$pedons$lon)
  marine <- do.call(rbind, lapply(names(MARINE_FOLD)[MARINE_FOLD == k], function(s) {
    i <- which(site == s)
    stopifnot(RC$pedons$dated[i], !RC$pedons$pedon_key[i] %in% fits[[1]]$train, !RC$pedons$pedon_key[i] %in% fits[[2]]$train)
    o <- RC$obs[RC$obs$profile %in% i & RC$obs$top < 200, c("profile", "top", "bottom", "soc", "clay")]
    o$bottom <- pmin(o$bottom, 200)
    o$profile <- match(o$profile, i)
    p <- RC$pedons[i, ]
    has <- which(seq_along(i) %in% o$profile[is.finite(o$clay)])
    y <- has[which.min(p$age_prior[has])]
    y <- o[o$profile == y & is.finite(o$clay), ]
    young <- y$clay[which.max(y$top)]
    out <- predict_all(o, p$age_prior, p, rep(young, nrow(p)))
    own <- predict_all(o, p$age_prior, p, p$clay0)
    names(own) <- paste("own start,", names(own))
    data.frame(site = s, name = paste(p$entry, p$profile)[o$profile], age = p$age_prior[o$profile], start = young, out, own[, -(1:5)], check.names = FALSE)
  }))
  i <- which(d$pedons$fold == k)
  s <- subset_pedons(d, i)
  # as in the fits: each at its prior times the factor of its group
  space <- data.frame(fold = k, i = i[s$obs$profile], s$obs[, c("top", "bottom", "soc", "clay")])
  for (m in MODELS) {
    space[[paste("soc", m)]] <- fits[[m]]$pred$pred_soc
    space[[paste("clay", m)]] <- fits[[m]]$pred$pred_clay
  }
  stopifnot(fits[[1]]$pred$top == s$obs$top, fits[[2]]$pred$top == s$obs$top)
  rates <- do.call(rbind, lapply(MODELS, function(m) {
    e <- fits[[m]]$fit$estimates[seq_len(fits[[m]]$n_kssl), ]
    rc <- fits[[m]]$radiocarbon
    ok <- is.finite(rc$d14c)
    data.frame(fold = k, model = m, loss = utils::tail(fits[[m]]$fit$loss, 1), ks = stats::median(e$ks), kw = stats::median(e$kw), kd = stats::median(e$kd),
               D0 = stats::median(e$D0), phi = e$phi[1], primary = fits[[m]]$fit$initial$primary, start = fits[[m]]$fit$initial$clay_factor,
               d14c = rms((rc$pred_d14c - rc$d14c)[ok]))
  }))
  saveRDS(list(dated = dated, marine = marine, space = space, rates = rates), sprintf("dev/output/m5r_slow_%d.rds", k))
}

if (part == "table") {
  r <- lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_slow_%d.rds", k)))
  bind <- function(x) do.call(rbind, lapply(r, `[[`, x))
  cat("Fitted values, median of the KSSL training pedons (primary: of the region), and the Delta-14C of all the profiles (RMSE, per mil)\n")
  print(bind("rates"), digits = 3, row.names = FALSE)
  err <- function(z, v, pre = "") sapply(MODELS, function(m) log(z[[paste0(pre, v, " ", m)]] / z[[v]]))
  # mean over the groups `by` of the RMSLE, and the difference with its 95 %
  # bootstrap over the units `unit` drawn within the groups
  compare <- function(what, z, v, by, unit, pre = "") {
    use <- which(is.finite(z[[v]]) & z[[v]] > 0)
    z <- z[use, ]
    by <- by[use]
    e <- err(z, v, pre)
    score <- function(j) rowMeans(vapply(split(j, by[j]), function(q) apply(e[q, , drop = FALSE], 2, rms), numeric(2)))
    rows <- split(seq_along(use), paste(by, unit[use]))
    at <- by[vapply(rows, `[`, 1L, 1)]
    set.seed(1)
    b <- replicate(1000, score(unlist(lapply(split(seq_along(rows), at), function(u) unlist(rows[u[sample.int(length(u), replace = TRUE)]])))))
    s <- score(seq_along(use))
    q <- stats::quantile(b[2, ] - b[1, ], c(0.025, 0.975))
    lost <- q[[1]] > 0 && s[[2]] - s[[1]] > 0.01 * s[[1]]
    data.frame(what = what, var = v, horizons = length(use), units = length(rows), reference = s[[1]], `slow minerals` = s[[2]], difference = s[[2]] - s[[1]],
               low = q[[1]], high = q[[2]], verdict = if (q[[2]] < 0) "better" else if (lost) "lost" else "level", check.names = FALSE)
  }
  marine <- bind("marine")
  dated <- bind("dated")
  space <- bind("space")
  all <- function(z) rep("all", nrow(z))
  out <- rbind(compare("marine terraces", marine, "clay", marine$site, marine$profile), compare("marine terraces", marine, "soc", marine$site, marine$profile),
               compare("four sites", dated, "clay", dated$site, dated$profile), compare("four sites", dated, "soc", dated$site, dated$profile),
               compare("held-out pedons", space, "clay", all(space), d$pedons$block[space$i]), compare("held-out pedons", space, "soc", all(space), d$pedons$block[space$i]))
  cat("\nThe test: RMSLE (mean of the sites; the pedons all together), difference with its 95 % bootstrap interval\n")
  print(out, digits = 3, row.names = FALSE)
  cat("\nBy site\n")
  print(do.call(rbind, c(lapply(names(MARINE_FOLD), function(s) compare(s, marine[marine$site == s, ], "clay", marine$site[marine$site == s], marine$profile[marine$site == s])),
                         lapply(SITES, function(s) compare(s, dated[dated$site == s, ], "clay", dated$site[dated$site == s], dated$profile[dated$site == s])))),
        digits = 3, row.names = FALSE)
  cat("\nNot part of the test: the marine terraces from the deepest horizon of each soil\n")
  print(compare("own start", marine, "clay", marine$site, marine$profile, "own start, "), digits = 3, row.names = FALSE)
  cat("\nThe marine terraces: mean clay of the horizons with clay (kg m-3), measured and predicted\n")
  m <- marine[is.finite(marine$clay) & marine$clay > 0, ]
  a <- do.call(rbind, lapply(split(m, paste(m$site, sprintf("%07.1f", m$age / 1000), m$name)), function(z) {
    w <- z$bottom - z$top
    f <- function(v) round(stats::weighted.mean(z[[v]], w))
    data.frame(site = z$site[1], profile = z$name[1], kyr = z$age[1] / 1000, depth = max(z$bottom), start = round(z$start[1]), measured = f("clay"), reference = f("clay reference"),
               `slow minerals` = f("clay slow minerals"), check.names = FALSE)
  }))
  print(a, row.names = FALSE)
}

# After the result, not part of the test: which part of the new fits costs the
# clay of the dated soils. The stock added to the reference with nothing fitted
# again, the new fits without the stock, and the new fits with groups of values
# put back to those of the reference.
if (part == "why") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  ref <- run("reference", k)$fit
  new <- run("slow minerals", k)$fit
  stopifnot(identical(ref$learn, new$learn), identical(dim(ref$net$W), dim(new$net$W)), identical(ref$centre, new$centre), identical(ref$scale, new$scale))
  back <- function(learn = NULL, shared = NULL, stock = FALSE) {
    f <- new
    i <- match(learn, new$learn)
    if (length(i)) {
      f$net$intercept[i] <- ref$net$intercept[i]
      f$net$W[, i] <- ref$net$W[, i]
    }
    j <- match(shared, new$shared)
    stopifnot(!anyNA(c(i, j)))
    if (length(j)) f$net$shared[j] <- ref$net$shared[match(shared, ref$shared)]
    if (stock) f$net$log_primary <- ref$net$log_primary
    f
  }
  added <- ref
  added$processes <- new$processes
  added$start[c("p_slow", "kw_slow")] <- new$start[c("p_slow", "kw_slow")]
  without <- new
  without$processes <- setdiff(new$processes, "slow_minerals")
  fits <- list(reference = ref, `reference + slow` = added, refitted = new, `refitted - slow` = without,
               `stock and kw back` = back("kw", stock = TRUE), `movement back` = back("kd", "phi"), `mixing back` = back("D0", "zb"))
  dated <- do.call(rbind, lapply(SITES[CHRONO_FOLD == k], function(s) {
    ch <- prepare_chrono(s, max_depth = 200)
    p <- chrono_pedons(ch, d)
    o <- ch$obs[, c("profile", "top", "bottom", "soc", "clay")]
    out <- data.frame(site = s, age = ch$ages[o$profile], o)
    for (m in names(fits)) out[[m]] <- pg_predict_dpl(fits[[m]], o, GRID, age = ch$ages, covariates = factors(p), initial_clay = p$clay0, forcing = forcing_of(p), vars = "clay")$pred_clay
    out
  }))
  RC <- readRDS("dev/output/m5r_radiocarbon.rds")
  site <- marine_site(RC$pedons$lat, RC$pedons$lon)
  before <- readRDS(sprintf("dev/output/m5r_slow_%d.rds", k))
  marine <- before$marine
  if (!is.null(marine)) {
    i <- which(site == marine$site[1])
    p <- RC$pedons[i, ]
    for (m in names(fits)) marine[[m]] <- pg_predict_dpl(fits[[m]], marine[, c("profile", "top", "bottom", "soc", "clay")], GRID, age = p$age_prior, covariates = factors(p),
                                                         initial_clay = rep(marine$start[1], nrow(p)), forcing = forcing_of(p), vars = "clay")$pred_clay
    stopifnot(max(abs(marine$refitted / marine$`clay slow minerals` - 1)) < 1e-6)
    marine <- marine[, names(dated)]
  }
  stopifnot(max(abs(dated$refitted / before$dated$`clay slow minerals` - 1)) < 1e-6)
  saveRDS(list(dated = dated, marine = marine, models = names(fits)), sprintf("dev/output/m5r_slowwhy_%d.rds", k))
}

if (part == "whytable") {
  r <- lapply(c(1, 3, 4), function(k) readRDS(sprintf("dev/output/m5r_slowwhy_%d.rds", k)))
  o <- do.call(rbind, lapply(r, function(x) rbind(x$dated, x$marine)))
  o <- o[is.finite(o$clay) & o$clay > 0, ]
  ms <- r[[1]]$models
  e <- log(as.matrix(o[, ms]) / o$clay)
  a <- sapply(c(SITES, names(MARINE_FOLD)), function(s) apply(e[o$site == s, ], 2, rms))
  cat("After the test: RMSLE of the clay, by what was fitted again\n")
  print(cbind(round(a, 3), four = round(rowMeans(a[, SITES]), 3), marine = round(rowMeans(a[, names(MARINE_FOLD)]), 3)))
  cat("\nMean log error by age (kyr)\n")
  for (s in SITES) {
    u <- which(o$site == s)
    cat(s, "\n")
    print(round(apply(e[u, ], 2, function(z) tapply(z, o$age[u] / 1000, mean)), 2))
  }
}
