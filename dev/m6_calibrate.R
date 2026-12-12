# M6: calibration of the pH relation, the hematite fraction and the iron
# yield against the USGS Bulletin 1590 measurements; writes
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
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "mat", "map")])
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
d$bs <- pmin(d$bs_sum_pct, 99.5) / 100
ph_rmse <- function(d, a, b) sqrt(mean((ph_from_bs(d$bs, a, b) - d$ph_h2o)^2))
Gp <- expand.grid(ph50 = seq(4, 7, 0.05), ph_slope = seq(0.25, 2.5, 0.05))
ph_all <- grid_fit(d, ph_rmse, Gp)
ph_cv <- loso(d, ph_rmse, Gp, c(5.5, 1))

# ---- hematite fraction f = sigmoid((T - t_hm) / 3 - hm_perc log(q / q_ref)) ---
# hue predicted from the measured dithionite Fe and the climate of each
# chronosequence (Turc percolation); Y hues (yellower than any hematite
# prediction) are counted as 10YR. Error: mean absolute difference in hue
# steps (2.5 = one Munsell page).
hue_index <- function(x) {
  n <- as.numeric(sub("[A-Z]+$", "", x)); l <- sub("^[0-9.]+", "", x)
  ifelse(l == "R", n - 10, ifelse(l == "YR", n, ifelse(l == "Y", n + 10, NA)))
}
e <- h[!is.na(h$hue_moist) & !is.na(h$fe_dith), ]
e$perc <- as.numeric(torch::as_array(pg_percolation(e$map, e$mat)))
e$hobs <- pmin(hue_index(e$hue_moist), 10)
e <- e[!is.na(e$hobs), ]
hue_mae <- function(d, t, w) {
  f <- stats::plogis((d$mat - t) / 3 - w * log(d$perc / .Q_REF))
  mean(abs(hue_index(hue_from_hematite(d$fe_dith / 10 * .FE2O3_PER_FE * f)) - d$hobs))
}
Gh <- expand.grid(t_hm = seq(0, 40, 1), hm_perc = c(0, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5))
hm_all <- grid_fit(e, hue_mae, Gh)
hm_cv <- loso(e, hue_mae, Gh, c(15, 1))

# ---- parent-material iron (dev/m6_iron.R) -----------------------------------
# chronosequences with total Fe; error: RMSE of dithionite Fe (g kg-1) over
# the horizons. Granitic and sedimentary parent materials (Merced, Ventura)
# are fitted on the labile share fe_yield and the resistant rate rfe; the
# volcanic one (Cowlitz River) on the fast share and rate (fast, rfg) and
# its own rfe, with fe_yield as fitted on the others.
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
fe_rmse <- function(d, k) sqrt(mean((d$sim[d$key == k] - d$obs[d$key == k])^2))
fe_best <- function(d, G) G[which.min(vapply(G$key, fe_rmse, numeric(1), d = d)), ]
key <- function(G) paste(G$fe_yield, G$fast, G$rfg, G$rfe)
run_sets <- function(name, G) {
  d <- do.call(rbind, lapply(split(G, ceiling(seq_len(nrow(G)) / 60)), function(g) simulate_iron(name, g)))
  d$key <- key(d)
  d
}
OLD_LABILE <- data.frame(fe_yield = 0.4, fast = 0, rfg = 10, rfe = 1e-6) # labile iron alone
OLD_SHARED <- data.frame(fe_yield = 0.3, fast = 0, rfg = 10, rfe = 0.03) # one setting for all
Gn <- rbind(expand.grid(fe_yield = seq(0, 0.6, 0.1), fast = 0, rfg = 10,
                        rfe = c(0.01, 0.02, 0.03, 0.04, 0.05, 0.07, 0.1, 0.15, 0.25)), OLD_LABILE, OLD_SHARED)
Gn$key <- key(Gn)
fen <- do.call(rbind, lapply(c("Merced", "Ventura"), run_sets, G = Gn))
fen_all <- fe_best(fen, Gn)
fen_cv <- do.call(rbind, lapply(c("Merced", "Ventura"), function(s) {
  te <- fen[fen$chronosequence == s, ]
  b <- fe_best(fen[fen$chronosequence != s, ], Gn)
  a <- fe_best(te, Gn)
  data.frame(held_out = s, fe_yield = b$fe_yield, rfe = b$rfe, rmse_fitted = round(fe_rmse(te, b$key), 2),
             rmse_shared = round(fe_rmse(te, key(OLD_SHARED)), 2),
             rmse_labile_alone = round(fe_rmse(te, key(OLD_LABILE)), 2),
             best_alone = sprintf("%g / %g", a$fe_yield, a$rfe))
}))
Gv <- expand.grid(fe_yield = fen_all$fe_yield, fast = seq(0, 0.35, 0.05), rfg = c(3, 5, 10, 20, 40),
                  rfe = c(0.03, 0.05, 0.07, 0.1, 0.15, 0.2))
Gv <- rbind(Gv[!(Gv$fast == 0 & Gv$rfg != 10), ], OLD_LABILE, OLD_SHARED)
Gv$key <- key(Gv)
fev <- run_sets("Cowlitz River", Gv)
fev_all <- fe_best(fev, Gv)
fev_slow <- fe_best(fev, Gv[Gv$fast == 0 & Gv$fe_yield == fen_all$fe_yield, ])
fev_tab <- data.frame(
  setting = c("fitted (volcanic)", "no fast iron, best", "granitic / sedimentary setting",
              "previous shared setting", "labile iron alone"),
  fe_yield = c(fev_all$fe_yield, fev_slow$fe_yield, fen_all$fe_yield, OLD_SHARED$fe_yield, OLD_LABILE$fe_yield),
  fast = c(fev_all$fast, 0, 0, 0, 0), rfg = c(fev_all$rfg, NA, NA, NA, NA),
  rfe = c(fev_all$rfe, fev_slow$rfe, fen_all$rfe, OLD_SHARED$rfe, OLD_LABILE$rfe))
fev_tab$rmse <- round(vapply(with(fev_tab, paste(fe_yield, fast, ifelse(is.na(rfg), 10, rfg), rfe)),
                             fe_rmse, numeric(1), d = fev), 2)
near <- stats::aggregate(cbind(rmse = (sim - obs)^2) ~ fast + rfg + rfe, fev[fev$fast > 0, ],
                         function(x) round(sqrt(mean(x)), 2))
near <- utils::head(near[order(near$rmse), ], 8)
fe_age <- local({
  k <- c(fitted = fev_all$key, shared = key(OLD_SHARED))
  x <- lapply(k, function(kk) stats::aggregate(cbind(obs, sim) ~ age, fev[fev$key == kk, ], mean))
  data.frame(age = x$fitted$age, observed = round(x$fitted$obs, 1), fitted = round(x$fitted$sim, 1),
             previous_shared = round(x$shared$sim, 1))
})
# the oldest profile of each chronosequence (mean over its horizons)
fe_old <- do.call(rbind, lapply(list(fen, fev), function(dd) {
  do.call(rbind, lapply(split(dd, dd$chronosequence), function(d) {
    d <- d[d$age == max(d$age), ]
    kf <- if (d$chronosequence[1] == "Cowlitz River") fev_all$key else fen_all$key
    data.frame(chronosequence = d$chronosequence[1], age = d$age[1],
               observed = round(mean(d$obs[d$key == kf]), 1), fitted = round(mean(d$sim[d$key == kf]), 1),
               previous_shared = round(mean(d$sim[d$key == key(OLD_SHARED)]), 1),
               labile_alone = round(mean(d$sim[d$key == key(OLD_LABILE)]), 1))
  }))
}))

md <- c(
  "# M6 calibration: pH and hematite", "",
  "Generated by `dev/m6_calibrate.R`. Both relations are fitted on measurements of the USGS Bulletin 1590 data release (all chronosequences that have them), never on simulated soils, so the M6 validation (`design/m6-validation-results.md`) tests them on simulated base saturation and iron. Grid search; each fit is checked leaving one chronosequence out (columns `fit_1`, `fit_2`: the parameters fitted without it).", "",
  "## pH against base saturation", "",
  sprintf("%d non-calcareous horizons (pH <= 7.5) with pH (water) and base saturation by sum of cations (BS capped at 99.5 %%), fitted with the 3.5-7.5 limits of the model: `ph50` = %.2f, `ph_slope` = %.2f, RMSE %.2f (old defaults 5.5 and 1: %.2f).",
          nrow(d), ph_all$ph50, ph_all$ph_slope, ph_rmse(d, ph_all$ph50, ph_all$ph_slope), ph_rmse(d, 5.5, 1)), "",
  block(as.data.frame(table(chronosequence = d$chronosequence))),
  "Leaving one chronosequence out (RMSE, pH units):", "", block(ph_cv),
  "## Hematite and hue", "",
  sprintf("%d horizons with a moist Munsell hue and dithionite Fe. Fitted: `t_hm` = %g degC, `hm_perc` = %g; mean absolute hue error %.2f steps (old 15 degC and 1: %.2f).",
          nrow(e), hm_all$t_hm, hm_all$hm_perc, hue_mae(e, hm_all$t_hm, hm_all$hm_perc), hue_mae(e, 15, 1)), "",
  block(stats::aggregate(cbind(mat, perc, hobs) ~ chronosequence, e, function(x) round(mean(x), 3))),
  "Leaving one chronosequence out (mean absolute hue error):", "", block(hm_cv),
  "## Parent-material iron", "",
  "The terraces of a chronosequence are not cut in one alluvium: total Fe ranges from about 2 % (Modesto, Riverbank and Turlock Lake deposits at Merced) to 3-5 % (post-Modesto, China Hat). `dev/m6_iron.R` gives each simulated age the measured total Fe of its profiles and splits it in four parts: inherited iron oxides (the dithionite / total Fe ratio of the youngest profiles times that total Fe); labile iron released with the bulk primary minerals, `yfe` = `fe_yield` x total Fe / 100 per kg of them; fast iron (`Fg`: volcanic glass, olivine, pyroxene), a share `fast` of the iron not inherited as oxides, released at `rfg` times the weathering rate of the bulk primary minerals; and the rest, resistant iron (`Fp`, magnetite and ilmenite) released at `rfe` times that rate. The settings depend on the parent material (`parent_material` of `usgs1590_profiles`). Honcut has no total Fe and keeps one parent material (`yfe` = 0.03, no fast or resistant iron).", "",
  "### Granitic and sedimentary parent materials", "",
  sprintf("Fitted on simulated against measured dithionite Fe (full scenario; %d horizons at Merced and Ventura): `fe_yield` = %.2f, `rfe` = %.2f, RMSE %.2f g kg-1 (previous shared setting, `fe_yield` = 0.3 and `rfe` = 0.03: %.2f; labile iron alone, `fe_yield` = 0.4: %.2f).",
          sum(fen$key == fen_all$key), fen_all$fe_yield, fen_all$rfe, fe_rmse(fen, fen_all$key),
          fe_rmse(fen, key(OLD_SHARED)), fe_rmse(fen, key(OLD_LABILE))), "",
  "Leaving one chronosequence out (RMSE, g kg-1; `best_alone`: `fe_yield` / `rfe` that chronosequence alone would choose):", "", block(fen_cv),
  "### Volcanic parent material", "",
  sprintf("Cowlitz River (%d horizons), the only volcanic chronosequence (andesitic drift) with dithionite Fe, gains iron oxides much faster in its first 25 ka than the granitic and sedimentary settings allow, and keeps gaining them to 1.2 Ma. Fitted with `fe_yield` = %.2f: `fast` = %.2f, `rfg` = %g, `rfe` = %.2f, RMSE %.2f g kg-1. With one volcanic chronosequence there is nothing to hold out, and `rfg` is weakly constrained: the eight best settings below lie within 0.25 g kg-1 of each other with `rfg` from 3 to 40. The fast share and the faster resistant rate (titanomagnetite of volcanic rocks against the magnetite and ilmenite of granite) stay a calibration on one site.",
          sum(fev$key == fev_all$key), fev_all$fe_yield, fev_all$fast, fev_all$rfg, fev_all$rfe,
          fe_rmse(fev, fev_all$key)), "",
  block(fev_tab), "Best settings with fast iron (RMSE, g kg-1):", "", block(near),
  "Mean dithionite Fe per age at Cowlitz River (g kg-1, horizons 0-300 cm):", "", block(fe_age),
  "Oldest profile of each chronosequence (dithionite Fe, g kg-1, mean of its horizons; `labile_alone`: `fe_yield` = 0.4 without resistant iron):", "", block(fe_old))
writeLines(md, "design/m6-calibration-results.md")
print(ph_all); print(ph_cv); print(hm_all); print(hm_cv); print(fen_all); print(fen_cv); print(fev_tab); print(fe_age)
