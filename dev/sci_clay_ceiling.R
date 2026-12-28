# The ceiling of the clay formed, and a second, slower stock of primary
# minerals set by the total sodium, calcium and potassium of the dated soils
# (design/m5-regional-results.md, section 38).
# Usage (from the package root):
#   Rscript dev/sci_clay_ceiling.R minerals
#     from the total elements, never from the clay: the clay the minerals of
#     the youngest soils can form, and how fast the sodium leaves. Writes
#     dev/output/m5r_minerals.rds.
#   Rscript dev/sci_clay_ceiling.R budget
#     the clay of 0-200 cm of the dated soils against the ceiling.
#   Rscript dev/sci_clay_ceiling.R predict <fold>
#     (the folds in parallel) the saved fits of the reference
#     (linear_cm14xtg) with the second stock. Writes
#     dev/output/m5r_ceiling_<fold>.rds.
#   Rscript dev/sci_clay_ceiling.R table
#   Rscript dev/sci_clay_ceiling.R siuslaw
#
# The test, set on 2026-12-27 after reading the elements and before any
# prediction with a second stock was computed. Nothing in it is chosen on the
# clay.
#   Stock: the clay formed by weathering to kaolinite all the Na, Ca and K of
#     the soils of 3 kyr or less (5.61, 6.44 and 3.30 kg of clay per kg: two
#     Na or two K per kaolinite, one Ca), mean of the sites, less what the
#     stock of the fit already forms.
#   Rate: that of the loss of Na over Zr with age, at the temperature and depth
#     dependence of the model, over the weathering rate of the fit at the
#     site; geometric mean of the sites other than the one predicted. Sites
#     whose ages span less than 200 kyr do not tell it (Ventura); Honcut has no
#     total elements.
#   The second stock is supported if the clay of the dated soils left out is
#   better than that of the reference (95 % bootstrap interval of the
#   difference, over the profiles, below zero) and that of the held-out pedons
#   is not worse (interval over the blocks not above zero).
# The clay of Santa Cruz and Mattole is not read here: they are kept for the
# test of a model changed because of this.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
options(width = 160)
d <- readRDS("dev/output/m5r_data.rds")
sites <- names(CHRONO_FOLD)
rms <- function(e) sqrt(mean(e[is.finite(e)]^2))
reference <- function(k) readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", k))$fit
KAOLINITE <- c(na_total = 258.16 / (2 * 22.99), ca_total = 258.16 / 40.08, k_total = 258.16 / (2 * 39.10))
YIELD <- 0.5 # `y`, held in the fits

chrono <- function(s) {
  ch <- prepare_chrono(s, max_depth = 200)
  list(ch = ch, p = chrono_pedons(ch, d))
}
# weathering rate of the fit at the surface and 10 degC for the factors `p`
weathering <- function(fit, p) {
  x <- (as.matrix(factors(p))[1, ] - fit$centre) / fit$scale
  exp(fit$net$intercept + drop(x %*% fit$net$W))[[match("kw", fit$learn)]]
}

if (part == "minerals") {
  h <- usgs1590_horizons
  i <- match(h$profile_id, usgs1590_profiles$profile_id)
  h$site <- usgs1590_profiles$chronosequence[i]
  h$age <- usgs1590_profiles$age[i]
  h <- h[h$site %in% sites & h$top < 200 & !is.na(h$na_total), ]
  young <- h[h$age <= 3000, ]
  bd <- vapply(split(h$bd, h$site), stats::median, 0, na.rm = TRUE)
  mean_by <- vapply(names(KAOLINITE), function(v) tapply(young[[v]], young$site, mean, na.rm = TRUE), numeric(length(bd)))
  clay <- 10 * bd[rownames(mean_by)] * drop(mean_by %*% KAOLINITE)
  cat("Soils of 3 kyr or less: total elements (%), bulk density (g cm-3, median of the site) and the clay they can form (kg m-3)\n")
  print(round(cbind(horizons = c(table(young$site)), mean_by, bd = bd[rownames(mean_by)], clay = clay), 2))
  cat("Mean:", round(mean(clay)), "kg m-3\n")
  # log(Na / Zr) = site level - k arrhenius exp(-z / zw) t
  rate <- do.call(rbind, lapply(split(h, h$site), function(z) {
    p <- chrono(z$site[1])$p
    arrhenius <- exp(-60 / 8.314462618e-3 * (1 / (p$mat[1] + 273.15) - 1 / 283.15))
    z$x <- arrhenius * exp(-(z$top + pmin(z$bottom, 200)) / 200) * z$age
    m <- stats::lm(log(na_total / zr_pct) ~ x, z)
    ci <- stats::confint(m)["x", ]
    fits <- vapply(1:5, function(k) weathering(reference(k), p), 0)
    data.frame(site = z$site[1], horizons = nrow(z), span_kyr = diff(range(z$age)) / 1000, k = -stats::coef(m)[["x"]], low = -ci[[2]], high = -ci[[1]],
               kw_fit = exp(mean(log(fits))), ratio = -stats::coef(m)[["x"]] / exp(mean(log(fits))))
  }))
  cat("\nRate of the loss of sodium (yr-1, surface and 10 degC; 95 % interval of the regression) and that of the fits at the site (mean of the folds)\n")
  print(rate, digits = 3, row.names = FALSE)
  cat("\nShare of the sodium (over zirconium) left at 0-200 cm by age, over the soils of 3 kyr or less (Merced: 40 kyr or less)\n")
  for (s in names(bd)) {
    z <- h[h$site == s, ]
    l <- tapply(log(z$na_total / z$zr_pct), z$age / 1000, mean)
    base <- mean(log(z$na_total / z$zr_pct)[z$age <= if (s == "Merced") 40000 else 3000])
    cat(s, paste(sprintf("%s kyr %.2f", names(l), exp(l - base)), collapse = ", "), "\n")
  }
  saveRDS(list(clay = mean(clay), rate = rate), "dev/output/m5r_minerals.rds")
}

if (part == "budget") {
  p0 <- vapply(1:5, function(k) exp(reference(k)$net$log_primary), 0)
  cat("Clay the stock of the fits can form (kg m-3) by fold:", round(YIELD * p0), "\n")
  for (s in sites) {
    x <- chrono(s)
    o <- x$ch$obs[!is.na(x$ch$obs$clay), ]
    w <- o$bottom - o$top
    m <- vapply(split(seq_len(nrow(o)), o$profile), function(j) stats::weighted.mean(o$clay[j], w[j]), 0)
    age <- x$ch$ages[as.integer(names(m))] / 1000
    now <- tapply(m, age, mean)
    # gained since the soils of the youngest age, so no use of the start of the model
    cat("\n", s, ": start of the model ", round(x$ch$clay0), " kg m-3\n", sep = "")
    print(round(rbind(clay = now, gained = now - now[1], `over the ceiling` = (now - now[1]) / (YIELD * p0[CHRONO_FOLD[[s]]])), 1))
  }
}

# The clay (kg m-3) of the second stock alone, on the horizons of `obs`. The
# processes that move clay and minerals are linear, so it adds to that of the
# fit.
alone <- function(fit, obs, age, p, forms, ratio) {
  fit$net$log_primary <- 0 * fit$net$log_primary + log(forms / YIELD)
  j <- match("kw", fit$learn)
  fit$net$intercept[j] <- fit$net$intercept[j] + log(ratio)
  pg_predict_dpl(fit, obs, GRID, age = age, covariates = factors(p), initial_clay = rep(1e-9, length(age)), forcing = forcing_of(p), vars = "clay")$pred_clay
}
# geometric mean of the ratio of the sites that tell it, but `s`
ratio_without <- function(m, s) {
  r <- m$rate[m$rate$span_kyr >= 200 & !m$rate$site %in% s, ]
  exp(mean(log(r$ratio)))
}
TIMES <- expand.grid(stock = c(0.5, 1, 1.5), rate = c(1 / 3, 1, 3))
label <- function(i) sprintf("stock x %.1f, rate x %.2f", TIMES$stock[i], TIMES$rate[i])

if (part == "predict") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  m <- readRDS("dev/output/m5r_minerals.rds")
  fit <- reference(k)
  forms <- m$clay - YIELD * exp(fit$net$log_primary)
  # `m` times the one stock at 1 / m of its rate (section 32)
  slower <- fit
  slower$net$log_primary <- fit$net$log_primary + log(2)
  slower$net$intercept[match("kw", fit$learn)] <- fit$net$intercept[match("kw", fit$learn)] - log(2)
  add <- function(out, obs, age, p, clay0, ratio, own = NA) {
    base <- function(f) pg_predict_dpl(f, obs, GRID, age = age, covariates = factors(p), initial_clay = clay0, forcing = forcing_of(p), vars = "clay")$pred_clay
    out$reference <- base(fit)
    out$`one stock x 2` <- base(slower)
    for (i in seq_len(nrow(TIMES))) out[[label(i)]] <- out$reference + alone(fit, obs, age, p, forms * TIMES$stock[i], ratio * TIMES$rate[i])
    out$`two stocks` <- out[[label(which(TIMES$stock == 1 & TIMES$rate == 1))]]
    out$`two stocks, own rate` <- if (is.na(own)) out$`two stocks` else out$reference + alone(fit, obs, age, p, forms, own)
    out
  }
  time <- do.call(rbind, lapply(sites, function(s) {
    x <- chrono(s)
    o <- x$ch$obs
    # the stock of the fit taken apart in the same way gives the fit back
    empty <- fit
    empty$net$log_primary <- fit$net$log_primary - 50
    sum_of <- pg_predict_dpl(empty, o, GRID, age = x$ch$ages, covariates = factors(x$p), initial_clay = x$p$clay0, forcing = forcing_of(x$p), vars = "clay")$pred_clay +
      alone(fit, o, x$ch$ages, x$p, YIELD * exp(fit$net$log_primary), 1)
    whole <- pg_predict_dpl(fit, o, GRID, age = x$ch$ages, covariates = factors(x$p), initial_clay = x$p$clay0, forcing = forcing_of(x$p), vars = "clay")$pred_clay
    stopifnot(max(abs(sum_of / whole - 1)) < 1e-6)
    own <- m$rate$ratio[m$rate$site == s & m$rate$span_kyr >= 200]
    add(data.frame(site = s, fold = k, out = CHRONO_FOLD[[s]] == k, profile = o$profile, age = x$ch$ages[o$profile], o[, c("top", "bottom", "clay")]),
        o, x$ch$ages, x$p, x$p$clay0, ratio_without(m, s), if (length(own)) own else NA)
  }))
  tex <- readRDS("dev/output/m5r_texture.rds")
  stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
  d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
  i <- which(d$pedons$fold == k)
  s <- subset_pedons(d, i)
  q <- fit$age_factor[s$pedons$age_group]
  space <- add(data.frame(fold = k, i = i[s$obs$profile], s$obs[, c("top", "bottom", "clay")]), s$obs, s$pedons$age_prior * ifelse(is.na(q), 1, q), s$pedons,
               start_by_layer(s$pedons$clay0, s$obs, s$obs$ratio, 0.4), ratio_without(m, sites[CHRONO_FOLD == k]))
  saveRDS(list(time = time, space = space, forms = forms), sprintf("dev/output/m5r_ceiling_%d.rds", k))
}

if (part == "table") {
  r <- lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_ceiling_%d.rds", k)))
  time <- do.call(rbind, lapply(r, `[[`, "time"))
  space <- do.call(rbind, lapply(r, `[[`, "space"))
  m <- readRDS("dev/output/m5r_minerals.rds")
  cat("Clay the second stock forms (kg m-3) by fold:", round(vapply(r, `[[`, 0, "forms")), "\n")
  cat("Its rate over that of the fit:", paste(sprintf("%s %.4f", sites, vapply(sites, function(s) ratio_without(m, s), 0)), collapse = ", "), "\n")
  n <- c("reference", "two stocks", "two stocks, own rate", "one stock x 2", label(setdiff(seq_len(nrow(TIMES)), which(TIMES$stock == 1 & TIMES$rate == 1))))
  err <- function(z) sapply(n, function(a) log(z[[a]] / z$clay))
  score <- function(e) apply(e, 2, rms)
  left <- time[time$out, ]
  et <- err(left)
  mean_site <- function(j) rowMeans(vapply(split(j, left$site[j]), function(q) score(et[q, ]), numeric(length(n))))
  key <- split(seq_len(nrow(left)), paste(left$site, left$profile))
  at <- sub(" [0-9]+$", "", names(key))
  set.seed(1)
  bt <- replicate(1000, mean_site(unlist(lapply(split(seq_along(key), at), function(u) unlist(key[u[sample.int(length(u), replace = TRUE)]])))))
  es <- err(space)
  block <- split(seq_len(nrow(space)), d$pedons$block[space$i])
  bs <- replicate(1000, score(es[unlist(block[sample.int(length(block), replace = TRUE)]), ]))
  ci <- function(x, b) sprintf("%+.3f (%+.3f to %+.3f)", x - x[1], apply(b - rep(b[1, ], each = length(n)), 1, stats::quantile, 0.025),
                               apply(b - rep(b[1, ], each = length(n)), 1, stats::quantile, 0.975))
  by <- vapply(split(seq_len(nrow(left)), left$site), function(q) score(et[q, ]), numeric(length(n)))
  x <- score(es)
  y <- mean_site(seq_len(nrow(left)))
  cat("\nClay (RMSLE): the held-out pedons, all horizons, started by layer, and the sites in the fold that leaves them out;\n")
  cat("differences from the reference with the 95 % bootstrap over the blocks and over the profiles. The first two rows are the test\n")
  print(data.frame(rates = n, space = round(x, 3), `space, difference` = ci(x, bs), round(by, 3), time = round(y, 3), `time, difference` = ci(y, bt),
                   check.names = FALSE), row.names = FALSE)
  cat("\nMean log error by age (kyr), in the fold that leaves the site out\n")
  for (s in sites) {
    j <- which(left$site == s)
    cat(s, "\n")
    print(round(t(vapply(split(j, left$age[j] / 1000), function(q) colMeans(et[q, 1:4, drop = FALSE], na.rm = TRUE), numeric(4))), 2))
  }
}

if (part == "siuslaw") {
  x <- utils::read.csv("dev/output/siuslaw/siuslaw.csv")
  x <- x[x$top < 200 & !is.na(x$clay_pct), ]
  x$bottom <- pmin(x$bottom, 200)
  x$clay <- 10 * x$bd * x$clay_pct
  x$soc <- NA_real_
  pr <- x[!duplicated(x$terrace), ]
  x$profile <- match(x$terrace, pr$terrace)
  wc <- terra::extract(terra::rast("dev/output/worldclim/climate/wc2.1_10m/wc2.1_10m_bio_15.tif"), matrix(c(-123.64, 43.957), 1))[, 1]
  full <- utils::read.csv("dev/output/siuslaw/siuslaw.csv")
  p <- data.frame(mat = 10.25, map = 2175, prec_seasonality = wc, elevation = stats::median(full$elevation[!duplicated(full$terrace)], na.rm = TRUE),
                  slope = stats::median(d$pedons$slope[d$pedons$age_group == "terrace"]), drainage_class = 3, pm_group = "alluvial")[rep(1, nrow(pr)), ]
  m <- readRDS("dev/output/m5r_minerals.rds")
  fit <- reference(3)
  forms <- m$clay - YIELD * exp(fit$net$log_primary)
  slow <- alone(fit, x, 1000 * pr$age_kyr, p, forms, ratio_without(m, character()))
  for (start in list(c("T1a", 41.4), c("T2", 379.5))) {
    q <- pg_predict_dpl(fit, x, GRID, age = 1000 * pr$age_kyr, covariates = factors(p), initial_clay = rep(as.numeric(start[2]), nrow(p)),
                        forcing = forcing_of(p), vars = "clay")$pred_clay
    use <- start[1] == "T1a" | x$terrace != "T1a"
    cat(sprintf("\nStart: clay of %s, %s kg m-3\n", start[1], start[2]))
    print(data.frame(terrace = x$terrace, kyr = x$age_kyr, top = x$top, observed = round(x$clay), reference = round(q), `two stocks` = round(q + slow), check.names = FALSE)[use, ],
          row.names = FALSE)
    cat(sprintf("RMSLE: reference %.3f, two stocks %.3f\n", rms(log(q / x$clay)[use]), rms(log((q + slow) / x$clay)[use])))
  }
}
