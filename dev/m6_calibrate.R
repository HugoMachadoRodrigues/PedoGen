# M6: calibration of the pH relation, the hematite fraction, the iron and
# the base deposition against the USGS Bulletin 1590 measurements; writes
# design/m6-calibration-results.md.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_calibrate.R
# pH and hematite are fitted on measured quantities only (measured pH against
# measured base saturation; observed hue against measured dithionite Fe), so
# they are independent of the simulated soils. The iron yield (dev/m6_iron.R)
# has no measured counterpart and is fitted on simulated against measured
# dithionite Fe. Each fit is checked by leaving one chronosequence out, but
# for the iron of volcanic parent material, fitted on its only chronosequence.
devtools::load_all(quiet = TRUE)
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "mat", "map", "age")])
fmt <- function(x) paste(utils::capture.output(print(x, row.names = FALSE)), collapse = "\n")
block <- function(x) c("```", fmt(x), "```", "")
grid_fit <- function(d, loss, G) G[which.min(mapply(function(...) loss(d, ...), G[[1]], G[[2]])), ]
loso <- function(d, loss, G, old) {
  do.call(rbind, lapply(sort(unique(d$chronosequence)), function(s) {
    tr <- d[d$chronosequence != s, ]
    te <- d[d$chronosequence == s, ]
    b <- grid_fit(tr, loss, G)
    data.frame(held_out = s, n = nrow(te), fit_1 = b[[1]], fit_2 = b[[2]],
               error_fitted = round(loss(te, b[[1]], b[[2]]), 2),
               error_old_default = round(loss(te, old[1], old[2]), 2))
  }))
}

# ---- pH = ph50 + ph_slope log10(BS / (1 - BS)), limited to 3.5-7.5 ----------
# non-calcareous horizons (pH <= 7.5) with pH and BS by sum of cations
d <- h[!is.na(h$ph_h2o) & !is.na(h$bs_sum_pct) & h$ph_h2o <= 7.5, ]
d$bs <- d$bs_sum_pct / 100 # ph_from_bs() limits it to 99.5 % (.BS_MAX_PH)
ph_rmse <- function(d, a, b) sqrt(mean((ph_from_bs(d$bs, a, b) - d$ph_h2o)^2))
Gp <- expand.grid(ph50 = seq(4, 7, 0.05), ph_slope = seq(0.25, 2.5, 0.05))
ph_all <- grid_fit(d, ph_rmse, Gp)
ph_cv <- loso(d, ph_rmse, Gp, c(5.5, 1))

# ---- hematite fraction f = sigmoid((T - t_hm) / 3 - hm_perc log(q / q_ref)) ---
# times (1 - exp(-age / tau_hm)) (hematite ripens from ferrihydrite), and
# reddening power of goethite w_gt: the hue follows hematite + w_gt x
# goethite (Fe2O3, %), predicted from the measured dithionite Fe and the
# climate of each chronosequence (Turc percolation); Y hues (yellower than
# any prediction) are counted as 10YR. Error: mean absolute difference in hue
# steps (2.5 = one Munsell page).
hue_index <- function(x) {
  n <- as.numeric(sub("[A-Z]+$", "", x)); l <- sub("^[0-9.]+", "", x)
  ifelse(l == "R", n - 10, ifelse(l == "YR", n, ifelse(l == "Y", n + 10, NA)))
}
e <- h[!is.na(h$hue_moist) & !is.na(h$fe_dith), ]
e$perc <- as.numeric(torch::as_array(pg_percolation(e$map, e$mat)))
e$hobs <- pmin(hue_index(e$hue_moist), 10)
e <- e[!is.na(e$hobs), ]
hue_mae <- function(d, t, w, tau = Inf, hp = 0) {
  f <- stats::plogis((d$mat - t) / 3 - hp * log(d$perc / .Q_REF))
  if (is.finite(tau)) f <- f * (1 - exp(-d$age / tau))
  mean(abs(hue_index(hue_from_hematite(d$fe_dith / 10 * .FE2O3_PER_FE * (f + w * (1 - f)))) - d$hobs))
}
Gh <- expand.grid(t_hm = seq(0, 30, 1), w_gt = c(0, 0.02, 0.04, 0.06, 0.07, 0.08, 0.09, 0.1, 0.12, 0.15, 0.2),
                  tau_hm = c(1e4, 3e4, 1e5, 1.5e5, 2e5, 3e5, 5e5, 7e5, 1e6, Inf))
hue_fit <- function(d, G) G[which.min(mapply(function(t, w, tau) hue_mae(d, t, w, tau), G$t_hm, G$w_gt, G$tau_hm)), ]
hm_all <- hue_fit(e, Gh)
hm_noage <- hue_fit(e, Gh[!is.finite(Gh$tau_hm), ])
hm_cv <- do.call(rbind, lapply(sort(unique(e$chronosequence)), function(s) {
  tr <- e[e$chronosequence != s, ]; te <- e[e$chronosequence == s, ]
  b <- hue_fit(tr, Gh); b0 <- hue_fit(tr, Gh[!is.finite(Gh$tau_hm), ])
  data.frame(held_out = s, n = nrow(te), t_hm = b$t_hm, w_gt = b$w_gt, tau_hm = b$tau_hm,
             error_fitted = round(hue_mae(te, b$t_hm, b$w_gt, b$tau_hm), 2),
             error_no_ripening = round(hue_mae(te, b0$t_hm, b0$w_gt), 2),
             error_hematite_alone = round(hue_mae(te, 20, 0), 2))
}))
# the ripening time and the dryness weight hm_perc at the fitted values
tau_tab <- do.call(rbind, lapply(unique(Gh$tau_hm), function(x) {
  b <- hue_fit(e, Gh[Gh$tau_hm == x, ])
  data.frame(tau_hm = x, t_hm = b$t_hm, w_gt = b$w_gt, mae = round(hue_mae(e, b$t_hm, b$w_gt, x), 3))
}))
hp_tab <- data.frame(hm_perc = c(0, 0.1, 0.2, 0.3, 0.5, 1))
hp_tab$mae <- round(vapply(hp_tab$hm_perc, function(x) hue_mae(e, hm_all$t_hm, hm_all$w_gt, hm_all$tau_hm, x), numeric(1)), 3)
hue_site <- do.call(rbind, lapply(split(e, e$chronosequence), function(d)
  data.frame(chronosequence = d$chronosequence[1], n = nrow(d),
             mae_fitted = round(hue_mae(d, hm_all$t_hm, hm_all$w_gt, hm_all$tau_hm), 2),
             mae_no_ripening = round(hue_mae(d, hm_noage$t_hm, hm_noage$w_gt), 2),
             mae_hematite_alone = round(hue_mae(d, 20, 0), 2))))
hue_honcut <- with(e[e$chronosequence == "Honcut", ], as.data.frame.matrix(table(age, hue_moist)))
hue_honcut$fe_dith <- round(tapply(e$fe_dith[e$chronosequence == "Honcut"], e$age[e$chronosequence == "Honcut"], mean), 1)

# ---- parent-material iron (dev/m6_iron.R) -----------------------------------
# chronosequences with total Fe; error: RMSE of dithionite Fe (g kg-1) over
# the horizons. Granitic and sedimentary parent materials (Merced, Ventura)
# are fitted on the labile share fe_yield, the resistant rate rfe and the
# share fmo of the iron oxides that moves with the clay; the volcanic one
# (Cowlitz River) on the fast share and rate (fast, rfg) and its own rfe, with
# fe_yield and fmo as fitted on the others; the mafic alluvium of Honcut,
# with its total Fe estimated from that of its silt and clay, likewise.
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
source("dev/m6_deposition.R") # PREC_CV, the variability of the precipitation
fe_rmse <- function(d, k) sqrt(mean((d$sim[d$key == k] - d$obs[d$key == k])^2))
fe_best <- function(d, G) G[which.min(vapply(G$key, fe_rmse, numeric(1), d = d)), ]
key <- function(G) paste(G$fe_yield, G$fast, G$rfg, G$rfe, G$fmo)
run_sets <- function(name, G) {
  d <- do.call(rbind, lapply(split(G, ceiling(seq_len(nrow(G)) / 60)), function(g) simulate_iron(name, g)))
  d$key <- key(d)
  d
}
# fmo = 0.99 stands for the oxides moving with all the mobilised clay
OLD_LABILE <- data.frame(fe_yield = 0.4, fast = 0, rfg = 10, rfe = 1e-6, fmo = 0.99) # labile iron alone
OLD_SHARED <- data.frame(fe_yield = 0.3, fast = 0, rfg = 10, rfe = 0.03, fmo = 0.99) # one setting for all
OLD_PARENT <- data.frame(fe_yield = 0, fast = 0, rfg = 10, rfe = 0.03, fmo = 0.99) # all oxides move with clay
Gn <- rbind(expand.grid(fe_yield = c(0, 0.1, 0.2, 0.3), fast = 0, rfg = 10,
                        rfe = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.07, 0.1),
                        fmo = c(0.25, 0.35, 0.5, 0.65, 0.8, 0.99)), OLD_LABILE, OLD_SHARED)
Gn$key <- key(Gn)
fen <- do.call(rbind, lapply(c("Merced", "Ventura"), run_sets, G = Gn))
fen_all <- fe_best(fen, Gn)
fen_cv <- do.call(rbind, lapply(c("Merced", "Ventura"), function(s) {
  te <- fen[fen$chronosequence == s, ]
  b <- fe_best(fen[fen$chronosequence != s, ], Gn)
  a <- fe_best(te, Gn)
  data.frame(held_out = s, fe_yield = b$fe_yield, rfe = b$rfe, fmo = b$fmo,
             rmse_fitted = round(fe_rmse(te, b$key), 2),
             rmse_all_move = round(fe_rmse(te, key(OLD_PARENT)), 2),
             rmse_shared = round(fe_rmse(te, key(OLD_SHARED)), 2),
             best_alone = sprintf("%g / %g / %g", a$fe_yield, a$rfe, a$fmo))
}))
# fmo against RMSE at Merced and Ventura, the other two settings at their best
fmo_tab <- do.call(rbind, lapply(sort(unique(Gn$fmo)), function(m) {
  g <- Gn[Gn$fmo == m & Gn$rfe > 1e-6 & Gn$fe_yield <= 0.3, ]
  b <- fe_best(fen, g)
  data.frame(fmo = m, fe_yield = b$fe_yield, rfe = b$rfe, rmse = round(fe_rmse(fen, b$key), 2),
             merced = round(fe_rmse(fen[fen$chronosequence == "Merced", ], b$key), 2),
             ventura = round(fe_rmse(fen[fen$chronosequence == "Ventura", ], b$key), 2))
}))
OLD_VOLC <- data.frame(fe_yield = 0, fast = 0.15, rfg = 10, rfe = 0.1, fmo = 0.99) # all oxides move with clay
Gv <- expand.grid(fe_yield = fen_all$fe_yield, fast = seq(0, 0.35, 0.05), rfg = c(3, 5, 10, 20, 40),
                  rfe = c(0.03, 0.05, 0.07, 0.1, 0.15, 0.2), fmo = fen_all$fmo)
Gv <- rbind(Gv[!(Gv$fast == 0 & Gv$rfg != 10), ], OLD_LABILE, OLD_SHARED, OLD_VOLC)
Gv$key <- key(Gv)
fev <- run_sets("Cowlitz River", Gv)
fev_all <- fe_best(fev, Gv)
fev_slow <- fe_best(fev, Gv[Gv$fast == 0 & Gv$fe_yield == fen_all$fe_yield & Gv$fmo == fen_all$fmo, ])
fev_tab <- data.frame(
  setting = c("fitted (volcanic)", "no fast iron, best", "granitic / sedimentary setting",
              "previous volcanic setting (all oxides move)", "previous shared setting", "labile iron alone"),
  fe_yield = c(fev_all$fe_yield, fev_slow$fe_yield, fen_all$fe_yield, OLD_VOLC$fe_yield, OLD_SHARED$fe_yield,
               OLD_LABILE$fe_yield),
  fast = c(fev_all$fast, 0, 0, OLD_VOLC$fast, 0, 0), rfg = c(fev_all$rfg, NA, NA, OLD_VOLC$rfg, NA, NA),
  rfe = c(fev_all$rfe, fev_slow$rfe, fen_all$rfe, OLD_VOLC$rfe, OLD_SHARED$rfe, OLD_LABILE$rfe),
  fmo = c(fen_all$fmo, fen_all$fmo, fen_all$fmo, 0.99, 0.99, 0.99))
fev_tab$rmse <- round(vapply(with(fev_tab, paste(fe_yield, fast, ifelse(is.na(rfg), 10, rfg), rfe, fmo)),
                             fe_rmse, numeric(1), d = fev), 2)
near <- stats::aggregate(cbind(rmse = (sim - obs)^2) ~ fast + rfg + rfe, fev[fev$fast > 0 & fev$fmo == fen_all$fmo, ],
                         function(x) round(sqrt(mean(x)), 2))
near <- utils::head(near[order(near$rmse), ], 8)
# Honcut: alluvium recorded as sedimentary, but its silt and clay carry 7-8 %
# Fe (4 % at Merced and Ventura)
Gm <- expand.grid(fe_yield = fen_all$fe_yield, fast = c(0, 0.1, 0.2), rfg = c(5, 10),
                  rfe = c(0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.25, 0.3), fmo = fen_all$fmo)
Gm <- Gm[(Gm$fast == 0) == (Gm$rfg == 10), ]
Gm$key <- key(Gm)
Gm_all <- rbind(Gm, within(Gm, {fmo <- 0.99; key <- key(data.frame(fe_yield, fast, rfg, rfe, fmo))}),
                cbind(rbind(OLD_LABILE, OLD_SHARED), key = key(rbind(OLD_LABILE, OLD_SHARED))))
feh <- run_sets("Honcut", Gm_all[, names(Gm_all) != "key"])
feh_all <- fe_best(feh, Gm)
feh_stat <- function(k) {
  d <- feh[feh$key == k, ]
  c(rmse = round(sqrt(mean((d$sim - d$obs)^2)), 2), bias = round(mean(d$sim - d$obs), 2), r = round(stats::cor(d$sim, d$obs), 2))
}
feh_tab <- data.frame(setting = c("fitted (Honcut)", "granitic / sedimentary setting", "volcanic setting"),
                      fast = c(feh_all$fast, 0, 0.2), rfg = c(feh_all$rfg, 10, 5), rfe = c(feh_all$rfe, fen_all$rfe, 0.07))
feh_tab <- cbind(feh_tab, t(vapply(with(feh_tab, paste(fen_all$fe_yield, fast, rfg, rfe, fen_all$fmo)), feh_stat, numeric(3))))
feh_rfe <- do.call(rbind, lapply(sort(unique(Gm$rfe)), function(r) {
  k <- key(Gm[Gm$rfe == r & Gm$fast == 0, ])
  data.frame(rfe = r, t(feh_stat(k)))
}))
feh_age <- local({
  k <- c(fitted = feh_all$key, granitic = key(data.frame(fe_yield = fen_all$fe_yield, fast = 0, rfg = 10, rfe = fen_all$rfe, fmo = fen_all$fmo)))
  x <- lapply(k, function(kk) stats::aggregate(cbind(obs, sim) ~ age, feh[feh$key == kk, ], mean))
  data.frame(age = x$fitted$age, observed = round(x$fitted$obs, 1), fitted = round(x$fitted$sim, 1),
             granitic_setting = round(x$granitic$sim, 1))
})
fe_age <- local({
  k <- c(fitted = fev_all$key, all_move = key(OLD_VOLC), shared = key(OLD_SHARED))
  x <- lapply(k, function(kk) stats::aggregate(cbind(obs, sim) ~ age, fev[fev$key == kk, ], mean))
  data.frame(age = x$fitted$age, observed = round(x$fitted$obs, 1), fitted = round(x$fitted$sim, 1),
             all_oxides_move = round(x$all_move$sim, 1), previous_shared = round(x$shared$sim, 1))
})
# the oldest profile of each chronosequence (mean over its horizons)
fe_old <- do.call(rbind, lapply(list(fen, fev, feh), function(dd) {
  do.call(rbind, lapply(split(dd, dd$chronosequence), function(d) {
    d <- d[d$age == max(d$age), ]
    cs <- d$chronosequence[1]
    kf <- switch(cs, "Cowlitz River" = fev_all$key, Honcut = feh_all$key, fen_all$key)
    ka <- switch(cs, "Cowlitz River" = key(OLD_VOLC), Honcut = sub(" [^ ]+$", " 0.99", feh_all$key), key(OLD_PARENT))
    m <- function(k) if (any(d$key == k)) round(mean(d$sim[d$key == k]), 1) else NA
    data.frame(chronosequence = cs, age = d$age[1],
               observed = round(mean(d$obs[d$key == kf]), 1), fitted = m(kf),
               all_oxides_move = m(ka), previous_shared = m(key(OLD_SHARED)), labile_alone = m(key(OLD_LABILE)))
  }))
}))

# ---- atmospheric deposition of bases (dev/m6_deposition.R) -----------------
# Cowlitz River, the only chronosequence whose base saturation is not near
# saturation; error: RMSE of base saturation (%) over its horizons
source("dev/m6_deposition.R")
# since 2026-12-15 the deposition comes from the rain (pg_deposition()), not
# from this fit: the grid holds it, at the chosen cb
dep_grid <- sort(unique(c(0, 0.004, 0.005, 0.006, 0.008, 0.01, 0.0125, 0.015, 0.02, BASE_DEP[["Cowlitz River"]])))
bsd <- simulate_bases("Cowlitz River", dep_grid, cb = CB_CHOSEN)
dep_tab <- do.call(rbind, lapply(split(bsd, bsd$bdep), function(d)
  data.frame(bdep = signif(d$bdep[1], 3), rmse = round(sqrt(mean((d$sim - d$obs)^2)), 2), bias = round(mean(d$sim - d$obs), 2),
             r = round(stats::cor(d$sim, d$obs), 2))))
dep_age <- local({
  x <- stats::aggregate(cbind(obs, sim) ~ age + bdep, bsd[bsd$bdep %in% c(0, BASE_DEP[["Cowlitz River"]]), ], mean)
  data.frame(age = x$age[x$bdep == 0], observed = round(x$obs[x$bdep == 0], 1),
             no_deposition = round(x$sim[x$bdep == 0], 1),
             rain = round(x$sim[x$bdep == BASE_DEP[["Cowlitz River"]]], 1))
})

md <- c(
  "# M6 calibration: pH, hematite, parent-material iron and base deposition", "",
  "Generated by `dev/m6_calibrate.R`. Both relations are fitted on measurements of the USGS Bulletin 1590 data release (all chronosequences that have them), never on simulated soils, so the M6 validation (`design/m6-validation-results.md`) tests them on simulated base saturation and iron. Grid search; each fit is checked leaving one chronosequence out (columns `fit_1`, `fit_2`: the parameters fitted without it).", "",
  "## pH against base saturation", "",
  sprintf("%d non-calcareous horizons (pH <= 7.5) with pH (water) and base saturation by sum of cations (BS capped at 99.5 %%), fitted with the 3.5-7.5 limits of the model: `ph50` = %.2f, `ph_slope` = %.2f, RMSE %.2f (old defaults 5.5 and 1: %.2f).",
          nrow(d), ph_all$ph50, ph_all$ph_slope, ph_rmse(d, ph_all$ph50, ph_all$ph_slope), ph_rmse(d, 5.5, 1)), "",
  block(as.data.frame(table(chronosequence = d$chronosequence))),
  "Leaving one chronosequence out (RMSE, pH units):", "", block(ph_cv),
  "## Hematite, goethite and hue", "",
  sprintf("%d horizons with a moist Munsell hue and dithionite Fe. The hue follows the hematite content plus `w_gt` times the goethite content (Fe2O3): hematite reddens a soil far more than goethite, but at Cowlitz River, where the cool climate leaves little hematite, the hue reddens with the amount of oxides (10YR horizons have 13 g kg-1 dithionite Fe on average, 7.5YR and 5YR ones 25). The hematite share ripens with soil age, `f (1 - exp(-age / tau_hm))`: at Honcut, horizons with the same dithionite Fe (about 21-25 g kg-1) are 10YR at 600 yr, 7.5YR at 10 kyr, 5YR at 130 kyr and 2.5YR at 250 kyr (table below), as ferrihydrite and goethite give way to hematite. Fitted: `t_hm` = %g degC, `w_gt` = %g, `tau_hm` = %g yr; mean absolute hue error %.2f steps (without ripening, `t_hm` = %g degC and `w_gt` = %g: %.2f; hematite alone, `t_hm` = 20 degC: %.2f; first guess 15 degC and `hm_perc` = 1: %.2f). With these, the dryness weight `hm_perc` stays at 0 (table below).",
          nrow(e), hm_all$t_hm, hm_all$w_gt, hm_all$tau_hm, hue_mae(e, hm_all$t_hm, hm_all$w_gt, hm_all$tau_hm),
          hm_noage$t_hm, hm_noage$w_gt, hue_mae(e, hm_noage$t_hm, hm_noage$w_gt), hue_mae(e, 20, 0), hue_mae(e, 15, 0, Inf, 1)), "",
  "Honcut: moist hue of the horizons by age (counts) and mean dithionite Fe (g kg-1):", "", block(hue_honcut),
  block(stats::aggregate(cbind(mat, perc, hobs) ~ chronosequence, e, function(x) round(mean(x), 3))),
  "Per chronosequence (mean absolute hue error, steps):", "", block(hue_site),
  "Leaving one chronosequence out (refitted on the others: with ripening, without it, and hematite alone at 20 degC):", "", block(hm_cv),
  "Best fit for each ripening time (`Inf`: no ripening):", "", block(tau_tab),
  "Dryness weight at the fitted `t_hm`, `w_gt` and `tau_hm`:", "", block(hp_tab),
  "## Parent-material iron", "",
  "The terraces of a chronosequence are not cut in one alluvium: total Fe ranges from about 2 % (Modesto, Riverbank and Turlock Lake deposits at Merced) to 3-5 % (post-Modesto, China Hat). `dev/m6_iron.R` gives each simulated age the measured total Fe of its profiles and splits it in four parts: inherited iron oxides (the dithionite / total Fe ratio of the youngest profiles times that total Fe); labile iron released with the bulk primary minerals, `yfe` = `fe_yield` x total Fe / 100 per kg of them; fast iron (`Fg`: volcanic glass, olivine, pyroxene), a share `fast` of the iron not inherited as oxides, released at `rfg` times the weathering rate of the bulk primary minerals; and the rest, resistant iron (`Fp`, magnetite and ilmenite) released at `rfe` times that rate. Iron oxides coat the clay and move down with it, but they also coat silt and sand and cement aggregates: only a share `fmo` of them moves with the mobilised clay. The settings depend on the parent material (`parent_material` of `usgs1590_profiles`); `fmo` is one value for all. Honcut has no bulk total Fe, but the total Fe of its silt and clay (< 50 um): the bulk value of each horizon is estimated as fine Fe x (silt + clay + k x sand) / 100, with k = 0.45 the ratio of the Fe of the sand to that of the silt and clay, the median over 63 Merced horizons that have both (interquartile range 0.33-0.56).", "",
  "### Granitic and sedimentary parent materials", "",
  sprintf("Fitted on simulated against measured dithionite Fe (full scenario; %d horizons at Merced and Ventura): `fe_yield` = %.2f, `rfe` = %.2f, `fmo` = %.2f, RMSE %.2f g kg-1 (all oxides moving with the clay, `fmo` = 0.99 at `fe_yield` = 0 and `rfe` = 0.03: %.2f; previous shared setting, `fe_yield` = 0.3 and `rfe` = 0.03: %.2f; labile iron alone, `fe_yield` = 0.4: %.2f).",
          sum(fen$key == fen_all$key), fen_all$fe_yield, fen_all$rfe, fen_all$fmo, fe_rmse(fen, fen_all$key),
          fe_rmse(fen, key(OLD_PARENT)), fe_rmse(fen, key(OLD_SHARED)), fe_rmse(fen, key(OLD_LABILE))), "",
  "Best setting for each `fmo` (RMSE, g kg-1):", "", block(fmo_tab),
  "Leaving one chronosequence out (RMSE, g kg-1; `best_alone`: `fe_yield` / `rfe` / `fmo` that chronosequence alone would choose):", "", block(fen_cv),
  "### Volcanic parent material", "",
  sprintf("Cowlitz River (%d horizons), the only volcanic chronosequence (andesitic drift) with dithionite Fe, gains iron oxides much faster in its first 25 ka than the granitic and sedimentary settings allow, and keeps gaining them to 1.2 Ma. Fitted with `fe_yield` = %.2f and `fmo` = %.2f as on the granitic and sedimentary sites: `fast` = %.2f, `rfg` = %g, `rfe` = %.2f, RMSE %.2f g kg-1 (%.2f with the previous volcanic setting, every oxide moving with the clay). With one volcanic chronosequence there is nothing to hold out, and `rfg` is weakly constrained: the eight best settings below lie within %.2f g kg-1 of each other with `rfg` from %g to %g. The fast share and the faster resistant rate (titanomagnetite of volcanic rocks against the magnetite and ilmenite of granite) stay a calibration on one site.",
          sum(fev$key == fev_all$key), fev_all$fe_yield, fen_all$fmo, fev_all$fast, fev_all$rfg, fev_all$rfe,
          fe_rmse(fev, fev_all$key), fe_rmse(fev, key(OLD_VOLC)), diff(range(near$rmse)), min(near$rfg),
          max(near$rfg)), "",
  block(fev_tab), "Best settings with fast iron (RMSE, g kg-1):", "", block(near),
  "Mean dithionite Fe per age at Cowlitz River (g kg-1, horizons 0-300 cm):", "", block(fe_age),
  "### Mafic alluvium (Honcut)", "",
  sprintf("Honcut's alluvium is recorded as sedimentary, but its silt and clay carry 7-8 %% Fe against 4 %% at Merced and Ventura: a mafic source, whose iron is held in silicates that weather faster than the magnetite and ilmenite of granite. Its estimated total Fe ranges from 4.3 %% (the sandy 40 ka terrace) to 6.2 %%. With the granitic and sedimentary setting it gains too little iron by 1.6 Ma. Fitted on its %d horizons with `fe_yield` = %.2f and `fmo` = %.2f as on the granitic and sedimentary sites: `fast` = %.2f, `rfe` = %.2f, RMSE %.2f g kg-1 (5.99 with one parent material and labile iron in the previous version). Honcut was the one chronosequence outside every iron fit; it is no longer. Each of these two settings rests on one site; since 2026-12-15 they are one `mafic` setting fitted on both and chosen by the total Fe of the parent material (`dev/m6_iron_loo.R`, `dev/m6_iron.R`, `design/m6-science-fixes-results.md`).",
          sum(feh$key == feh_all$key), fen_all$fe_yield, fen_all$fmo, feh_all$fast, feh_all$rfe, fe_rmse(feh, feh_all$key)), "",
  block(feh_tab), "Resistant rate without fast iron (g kg-1):", "", block(feh_rfe),
  "Mean dithionite Fe per age at Honcut (g kg-1, horizons 0-300 cm):", "", block(feh_age),
  "Oldest profile of each chronosequence (dithionite Fe, g kg-1, mean of its horizons; `all_oxides_move`: the fitted setting of its parent material with `fmo` = 0.99; `labile_alone`: `fe_yield` = 0.4 without resistant iron):", "", block(fe_old),
  "## Atmospheric deposition of bases", "",
  sub("KBVAL", BIO_KB, sprintf("Weathering is the only other source of exchangeable bases, and it fades as the primary minerals run out. At Cowlitz River (%d horizons with base saturation by sum of cations, Na counted as 0) the measured base saturation stays at 30-40 %% from 11 to 500 ka; without deposition the simulated one (full scenario: `cb` = %s, `kb` = KBVAL, `kk` = 1e-6) falls to a few per cent. Deposition (`bdep`, molc m-2 yr-1, into the surface layer) holds a floor near `bdep` / (percolation x `cb`). Since 2026-12-15 it comes from the rain (`pg_deposition()`: Ca, Mg and K of 17 NADP stations of Oregon, Washington and California, against the distance to the coast; `dev/m6_deposition_fit.R`, `design/m6-science-fixes-results.md`): `bdep` = %.4f, RMSE %.1f %% (%.1f without deposition). Fitted on the base saturation alone (table below) it would be %g (RMSE %.1f %%). The other chronosequences keep their own (`dev/m6_deposition.R`). The depth pattern is not reproduced: the measured base saturation is highest at the surface and in the C horizons and lowest in the clay-rich Bt, the simulated one nearly uniform.",
          nrow(bsd) / length(dep_grid), signif(CB_CHOSEN, 3), BASE_DEP[["Cowlitz River"]],
          dep_tab$rmse[dep_tab$bdep == BASE_DEP[["Cowlitz River"]]], dep_tab$rmse[dep_tab$bdep == 0], dep_tab$bdep[which.min(dep_tab$rmse)], min(dep_tab$rmse))), "",
  block(dep_tab), "Mean base saturation per age at Cowlitz River (%, horizons 0-300 cm):", "", block(dep_age))
writeLines(md, "design/m6-calibration-results.md")
print(ph_all); print(ph_cv); print(hm_all); print(hm_cv); print(fen_all); print(fmo_tab); print(fen_cv); print(fev_tab); print(fe_age); print(feh_tab); print(feh_rfe); print(feh_age)
