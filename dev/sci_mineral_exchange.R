# Why the subsoil carbon of old soils is too young under the carbon held by
# the clay (design.md 4.1 and 6.3 items 13 and 15;
# design/m5-regional-results.md section 18). Parts, by the first argument:
# - minerals: what the subsoil carbon of the KSSL pedons follows, clay,
#   dithionite iron or the short-range-order minerals (oxalate Al + Fe / 2),
#   and how these minerals change with age on the Merced terraces (USGS
#   Bulletin 1590). Needs the labtaxa package (KSSL snapshot).
# - pools: the pools of the dated ISRaD profiles older than 100 kyr and of
#   the younger ones under fold 1 of known_cm14, at 40-100 cm: how full the
#   clay is and the Delta-14C of each pool.
# - scan <set>: fold 1 of known_cm14 without refitting, with the capacity of
#   the clay (q_min), bioturbation (D0, zb) and the slow decay (ks) scaled,
#   or with sorption hysteresis (x_min): the negative log-likelihood of the
#   carbon of the KSSL training pedons and of the Delta-14C of the ISRaD
#   profiles, and the error of Delta-14C by soil age and depth. The sets
#   are numbered as in SETS below; each takes a few minutes.
# - compare: the fits with sorption hysteresis (`_cm14x`) against those with
#   full exchange (`_cm14`), with ages fixed and latent: errors in space and
#   in time, Delta-14C by soil age and depth, and the fitted parameters of
#   each fold. Run after dev/m5r_compare.R, dev/m5r_chrono.R and
#   dev/m5r_radiocarbon_eval.R.
# Usage: Rscript dev/sci_mineral_exchange.R minerals
#        Rscript dev/sci_mineral_exchange.R pools
#        Rscript dev/sci_mineral_exchange.R scan 6
#        Rscript dev/sci_mineral_exchange.R compare
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2L)
source("dev/m5r_common.R")
args <- commandArgs(TRUE)
part <- args[1]
RC <- readRDS("dev/output/m5r_radiocarbon.rds")

if (part == "minerals") {
  d <- readRDS("dev/output/m5r_data.rds")
  h <- aqp::horizons(labtaxa::load_labtaxa())
  h <- h[h$pedon_key %in% d$pedons$pedon_key, ]
  m <- match(paste(d$pedons$pedon_key[d$obs$profile], d$obs$top), paste(h$pedon_key, h$hzn_top))
  # some extracts are stored as text
  num <- function(v) suppressWarnings(as.numeric(h[[v]][m]))
  o <- d$obs
  o$fed <- num("fe_dithionite_citrate_extractable")
  o$alo <- num("aluminum_ammonium_oxalate")
  o$feo <- num("fe_ammoniumoxalate_extractable")
  o$z <- (o$top + o$bottom) / 2
  sub <- subset(o, z >= 50 & oc > 0 & clay_total > 0 & fed > 0)
  f0 <- lm(log(oc) ~ log(clay_total) + log(z), sub)
  f1 <- update(f0, . ~ . + log(fed))
  cat(sprintf("KSSL horizons below 50 cm with Fe_d: %d in %d pedons; R2 clay %.3f, + Fe_d %.3f\n",
              nrow(sub), length(unique(sub$profile)), summary(f0)$r.squared, summary(f1)$r.squared))
  sro <- subset(sub, alo > 0 & feo > 0)
  g0 <- lm(log(oc) ~ log(clay_total) + log(z), sro)
  g1 <- update(g0, . ~ . + log(fed) + log(alo + feo / 2))
  cat(sprintf("with oxalate: %d horizons in %d pedons; R2 clay %.3f, + Fe_d and Al_o + Fe_o / 2 %.3f\n",
              nrow(sro), length(unique(sro$profile)), summary(g0)$r.squared, summary(g1)$r.squared))
  print(summary(g1)$coef, digits = 3)
  x <- usgs1590_horizons[is.finite(usgs1590_horizons$al_ox), ]
  i <- match(x$profile_id, usgs1590_profiles$profile_id)
  x$site <- usgs1590_profiles$chronosequence[i]
  x$age <- usgs1590_profiles$age[i]
  x$sro <- x$al_ox + x$fe_ox / 2
  x$depth <- ifelse(x$top >= 50, "50 cm and below", "above 50 cm")
  cat("\nOxalate Al + Fe / 2 and dithionite Fe (mg g-1), clay and organic carbon (%), median by terrace\n")
  print(aggregate(cbind(sro, fe_dith, clay_pct, oc_pct) ~ site + age + depth, x, function(v) round(stats::median(v), 2)),
        row.names = FALSE)
}

fit <- readRDS("dev/output/m5r_1_known_cm14.rds")$fit
fit$processes <- union(fit$processes, "radiocarbon")
forcing_year <- function(p, year) {
  pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), B = nrow(p), year = year)
}

if (part == "pools") {
  P <- RC$pedons[RC$pedons$dated, ]
  B <- nrow(P)
  Xt <- dpl_tensor(sweep(sweep(as.matrix(factors(P)), 2, fit$centre), 2, fit$scale, "/"))
  net <- lapply(fit$net[setdiff(names(fit$net), "U")], dpl_tensor)
  start <- do.call(pg_params, c(fit$start, list(B = 1L)))
  tr <- fit_transforms(c(fit$learn, fit$shared), fit$transform, legacy = TRUE)
  params <- dpl_params(net, start, fit$learn, fit$shared, Xt, seq_len(B), fit$climate, transform = tr)
  state <- dpl_state(net, dpl_tensor(P$clay0) * torch::torch_exp(net$log_clay), GRID, B, dpl_iron(NULL, B))
  sim <- pg_simulate(params, GRID, years = dpl_tensor(P$age_prior), steps = fit$steps,
                     forcing = forcing_year(P, P$year), state = state, processes = fit$processes)
  a <- function(x) torch::as_array(x$detach())
  s <- sim$state
  deep <- GRID$mid >= 0.4 & GRID$mid <= 1
  full <- a(s$Cm / (params$q_min$unsqueeze(2) * s$Cl))[, deep]
  d14 <- function(v) 1000 * (a(s[[sub("^C", "R", v)]] / s[[v]])[, deep] - 1)
  old <- P$age_prior > 1e5
  for (g in c(TRUE, FALSE)) {
    k <- if (g) old else !old
    cat(sprintf("\n%s: %d profiles, 40-100 cm\n", if (g) "older than 100 kyr" else "younger", sum(k)))
    cat(sprintf("  Cm / Q %.2f-%.2f; Delta-14C of Cm %.0f to %.0f, of Cs %.0f to %.0f per mil\n",
                min(full[k, ]), max(full[k, ]), min(d14("Cm")[k, ]), max(d14("Cm")[k, ]),
                min(d14("Cs")[k, ]), max(d14("Cs")[k, ])))
    cat(sprintf("  share of the carbon: Cs %.2f, Cm %.2f (medians)\n",
                stats::median(a(s$Cs / soc_of(s))[k, deep]), stats::median(a(s$Cm / soc_of(s))[k, deep])))
  }
  cat(sprintf("\nk_min %.2g yr-1, q_min %.4f, f_min %.3f\n", a(params$k_min)[1], a(params$q_min)[1],
              a(params$f_min)[1]))
}

if (part == "scan") {
  d <- readRDS("dev/output/m5r_data.rds")
  o <- readRDS("dev/output/m5r_1_known_cm14.rds")
  ti <- match(o$train, d$pedons$pedon_key)
  # the training set holds the ISRaD profiles too, scored apart
  tr <- subset_pedons(d, ti[!is.na(ti)])
  predict_with <- function(f, P, obs, year, vars) {
    pg_predict_dpl(f, obs, GRID, age = P$age_prior, covariates = factors(P), initial_clay = P$clay0,
                   forcing = forcing_year(P, year), vars = vars)
  }
  nll <- function(o, p, s) {
    ok <- is.finite(o) & is.finite(p) & o > 0 & p > 0
    sum((log(p[ok]) - log(o[ok]))^2) / (2 * s^2)
  }
  scaled <- function(q = 1, D0 = 1, zb = 1, ks = 1, x_min = 0) {
    f <- fit
    shift <- function(nm, s) {
      i <- match(nm, f$shared)
      f$net$shared[i] <<- f$net$shared[i] + log(s)
    }
    shift("q_min", q)
    shift("zb", zb)
    for (nm in c("D0", "ks")) {
      i <- match(nm, f$learn)
      f$net$intercept[i] <- f$net$intercept[i] + log(get(nm))
    }
    f$start$x_min <- x_min
    f
  }
  SETS <- list(list(), list(q = 3), list(q = 10), list(D0 = 0.3), list(zb = 0.5),
               list(q = 3, D0 = 0.3), list(q = 3, D0 = 0.3, ks = 1.5), list(q = 3, D0 = 0.3, ks = 2),
               list(q = 2, D0 = 0.5), list(q = 3, D0 = 0.3, ks = 2, zb = 0.5),
               list(x_min = 0.5), list(x_min = 0.9), list(x_min = 1))
  s <- SETS[[as.integer(args[2])]]
  f <- do.call(scaled, s)
  a <- predict_with(f, tr$pedons, tr$obs[, c("profile", "top", "bottom", "soc")], 1850, "soc")
  b <- predict_with(f, RC$pedons, RC$obs[, c("profile", "top", "bottom", "soc", "d14c")], RC$pedons$year,
                    c("soc", "d14c"))
  label <- if (length(s)) paste(names(s), unlist(s), collapse = ", ") else "as fitted"
  cat(sprintf("%s | KSSL carbon %.0f (bias %+.3f) | ISRaD carbon %.0f | ISRaD Delta-14C %.0f\n", label,
              nll(a$soc, a$pred_soc, 0.15), mean(log(a$pred_soc / a$soc)[a$soc > 0], na.rm = TRUE),
              nll(b$soc, b$pred_soc, 0.15), nll(1 + b$d14c / 1000, 1 + b$pred_d14c / 1000, 0.1)))
  bands <- c(-1, 30, 60, 100, 200)
  labels <- c("0-30", "30-60", "60-100", "100-200")
  a$band <- cut(a$top, bands, labels = labels)
  cat("KSSL carbon bias (mean log) by depth\n")
  print(round(tapply(log(a$pred_soc / a$soc), a$band, function(v) mean(v[is.finite(v)])), 2))
  b$band <- cut(b$top, bands, labels = labels)
  b$age <- cut(RC$pedons$age_prior[b$profile], c(0, 3e4, 1e5, Inf), labels = c("<30 kyr", "30-100 kyr", ">100 kyr"))
  ok <- is.finite(b$d14c) & is.finite(b$pred_d14c)
  cat("Delta-14C error (predicted - observed, mean per mil) by soil age and depth\n")
  print(round(tapply((b$pred_d14c - b$d14c)[ok], list(b$age[ok], b$band[ok]), mean)))
}

if (part == "compare") {
  models <- c("known_cm14", "known_cm14x", "linear_cm14", "linear_cm14x")
  show <- function(x) print(x, digits = 3, row.names = FALSE)
  t <- readRDS("dev/output/m5r_compare.rds")$table
  cat("Space, mean over the folds (RMSLE and bias, log scale)\n")
  show(t[t$model %in% c(models, "forest") & t$var %in% c("soc", "clay"), c("var", "model", "rmse", "bias")])
  ch <- readRDS("dev/output/m5r_chrono.rds")
  ch <- ch[ch$model %in% models & ch$var %in% c("soc", "clay"), ]
  ch <- stats::aggregate(rmsle ~ model + var + site, ch, mean)
  cat("\nTime, the four chronosequences at their dated ages (RMSLE, mean over the folds)\n")
  show(stats::reshape(ch, idvar = c("model", "var"), timevar = "site", direction = "wide"))
  show(stats::aggregate(rmsle ~ model + var, ch, mean))
  rc <- readRDS("dev/output/m5r_radiocarbon_eval.rds")
  cat("\nDelta-14C of the ISRaD profiles (per mil)\n")
  show(rc$overall[rc$overall$model %in% models, ])
  p <- rc$pred[rc$pred$model %in% models & is.finite(rc$pred$d14c) & is.finite(rc$pred$pred_d14c), ]
  p$age <- cut(RC$pedons$age_prior[p$profile], c(0, 3e4, 1e5, Inf), labels = c("<30 kyr", "30-100 kyr", ">100 kyr"))
  p$depth <- cut(p$top, c(-1, 30, 60, 200), labels = c("0-30", "30-60", "60-200"))
  p$e <- p$pred_d14c - p$d14c
  cat("\nDelta-14C bias and RMSE by soil age and depth (cm), per mil\n")
  b <- stats::aggregate(e ~ model + age + depth, p, function(v) c(bias = mean(v), rmse = sqrt(mean(v^2)), n = length(v)))
  show(do.call(data.frame, b))
  cat("\nFitted parameters of each fold (age ratio: median fitted / prior age of the training pedons)\n")
  rows <- list()
  for (m in models) for (k in 1:5) {
    f <- sprintf("dev/output/m5r_%d_%s.rds", k, m)
    if (!file.exists(f)) next
    o <- readRDS(f)
    e <- o$fit$estimates
    v <- function(nm) if (is.null(e[[nm]])) NA_real_ else stats::median(as.numeric(e[[nm]]))
    n <- length(o$age_prior)
    rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, f_min = v("f_min"), q_min = v("q_min"),
      k_min = v("k_min"), x_min = v("x_min"), k_inh = v("k_inh"), f_doc = v("f_doc"), D0 = v("D0"),
      zb = v("zb"), loss = utils::tail(o$fit$loss, 1), age_ratio = stats::median(o$fit$age[seq_len(n)] / o$age_prior))
  }
  show(do.call(rbind, rows))
}
