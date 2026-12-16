# M6 science fixes (2026-12-15): report of the changes to pH, sodium, base
# saturation with depth, the settings fitted on one site and the land-use
# presets. Writes design/m6-science-fixes-results.md and
# design/figures/m6_science_fixes.png.
# Usage (from the package root), after dev/m6_deposition_fit.R,
# dev/m6_fixes.R, dev/m6_iron_loo.R, the M6 pipeline (dev/m6_kb.R,
# dev/m6_validate.R, dev/m6_land_use.R) and with the outputs of the previous
# version in dev/output/before/ (main at ec44ef7: m6vc0.0001k1e-06.rds,
# m6_kb.rds, m6_land_use.rds):
#   Rscript dev/m6_summarise_fixes.R
o <- function(f) file.path("dev/output", f)
kb_new <- readRDS(o("m6_kb.rds"))
kb_old <- readRDS(o("before/m6_kb.rds"))
vtag <- sprintf("m6vc%gk1e-06.rds", kb_new$kb)
v_new <- readRDS(o(vtag))
v_old <- readRDS(o("before/m6vc0.0001k1e-06.rds"))
fx <- readRDS(o("m6_fixes.rds"))
fe <- readRDS(o("m6_iron_loo.rds"))
dep <- readRDS(o("m6_deposition_fit.rds"))
lu_new <- if (file.exists(o("m6_land_use.rds"))) readRDS(o("m6_land_use.rds"))
lu_old <- if (file.exists(o("before/m6_land_use.rds"))) readRDS(o("before/m6_land_use.rds"))

f <- function(x, d = 2) formatC(x, format = "f", digits = d)
md_table <- function(d) {
  c(paste0("| ", paste(names(d), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
    apply(d, 1, function(x) paste0("| ", paste(trimws(x), collapse = " | "), " |")))
}
row_of <- function(t, site, col) t[t$site == site, col]
within_r <- function(v, s) {
  x <- v[v$chronosequence == s & !is.na(v$bs_sum_pct) & !is.na(v$sim_bs_pct), ]
  k <- stats::ave(x$bs_sum_pct, x$profile, FUN = length) >= 3
  stats::cor((x$bs_sum_pct - stats::ave(x$bs_sum_pct, x$profile))[k],
             (x$sim_bs_pct - stats::ave(x$sim_bs_pct, x$profile))[k])
}
merced_esp <- function(v) {
  x <- v[v$chronosequence == "Merced" & !is.na(v$esp_pct) & v$esp_pct < 15 & !is.na(v$sim_esp_pct), ]
  c(obs = mean(x$esp_pct), sim = mean(x$sim_esp_pct), rmse = sqrt(mean((x$sim_esp_pct - x$esp_pct)^2)),
    r = stats::cor(x$esp_pct, x$sim_esp_pct))
}
orders_all <- function(k) k$table$correct[1]
orders_loso <- function(k) sum(k$loso$correct)

# ---- before and after ------------------------------------------------------
m_old <- merced_esp(v_old$val)
m_new <- merced_esp(v_new$val)
ba <- data.frame(
  Metric = c("pH bias, all horizons (387)", "pH RMSE, all horizons", "pH bias, Honcut", "pH RMSE, Honcut",
             "pH RMSE, Merced", "pH RMSE, Ventura", "Base saturation RMSE, all (205, %)",
             "Base saturation RMSE, Cowlitz River", "Base saturation r, Cowlitz River",
             "Base saturation RMSE, Merced", "Base saturation within profiles r, Cowlitz River",
             "Base saturation within profiles r, Merced",
             "Exchangeable Na, Merced non-sodic, simulated (observed %)",
             "Exchangeable Na RMSE, Merced non-sodic", "Exchangeable Na r, Merced non-sodic",
             "Exchangeable Na RMSE, Ventura", "Calcareous horizons at Ventura (of 12 \"ca\")",
             "Dithionite Fe RMSE, Cowlitz River (g kg-1)", "Dithionite Fe RMSE, Honcut",
             "Published orders (of 25)", "Published orders, one chronosequence left out"),
  Before = c(f(row_of(v_old$ph, "all", "bias")), f(row_of(v_old$ph, "all", "rmse")),
             f(row_of(v_old$ph, "Honcut", "bias")), f(row_of(v_old$ph, "Honcut", "rmse")),
             f(row_of(v_old$ph, "Merced", "rmse")), f(row_of(v_old$ph, "Ventura", "rmse")),
             f(row_of(v_old$bs, "all", "rmse"), 1), f(row_of(v_old$bs, "Cowlitz River", "rmse"), 1),
             f(row_of(v_old$bs, "Cowlitz River", "r")), f(row_of(v_old$bs, "Merced", "rmse"), 1),
             f(within_r(v_old$val, "Cowlitz River")), f(within_r(v_old$val, "Merced")),
             sprintf("%s (%s)", f(m_old[["sim"]]), f(m_old[["obs"]])), f(m_old[["rmse"]]), f(m_old[["r"]]),
             f(row_of(v_old$esp, "Ventura", "rmse")), row_of(v_old$calcite, "Ventura", "both"),
             f(row_of(v_old$fe, "Cowlitz River", "rmse")), f(row_of(v_old$fe, "Honcut", "rmse")),
             orders_all(kb_old), orders_loso(kb_old)),
  After = c(f(row_of(v_new$ph, "all", "bias")), f(row_of(v_new$ph, "all", "rmse")),
            f(row_of(v_new$ph, "Honcut", "bias")), f(row_of(v_new$ph, "Honcut", "rmse")),
            f(row_of(v_new$ph, "Merced", "rmse")), f(row_of(v_new$ph, "Ventura", "rmse")),
            f(row_of(v_new$bs, "all", "rmse"), 1), f(row_of(v_new$bs, "Cowlitz River", "rmse"), 1),
            f(row_of(v_new$bs, "Cowlitz River", "r")), f(row_of(v_new$bs, "Merced", "rmse"), 1),
            f(within_r(v_new$val, "Cowlitz River")), f(within_r(v_new$val, "Merced")),
            sprintf("%s (%s)", f(m_new[["sim"]]), f(m_new[["obs"]])), f(m_new[["rmse"]]), f(m_new[["r"]]),
            f(row_of(v_new$esp, "Ventura", "rmse")), row_of(v_new$calcite, "Ventura", "both"),
            f(row_of(v_new$fe, "Cowlitz River", "rmse")), f(row_of(v_new$fe, "Honcut", "rmse")),
            orders_all(kb_new), orders_loso(kb_new)),
  check.names = FALSE)

# ---- experiments (one change at a time from the reference) -----------------
sc <- fx$score
exp_md <- data.frame(Scenario = sc$label, `BS RMSE` = f(sc$bs_rmse, 1), `BS RMSE Cowlitz` = f(sc$bs_cw_rmse, 1),
                     `BS RMSE Merced` = f(sc$bs_me_rmse, 1),
                     `BS within r Cowlitz / Merced` = paste(f(sc$bs_within_r_cw), "/", f(sc$bs_within_r_me)),
                     `pH bias` = f(sc$ph_bias), `pH RMSE` = f(sc$ph_rmse), `pH bias Honcut` = f(sc$ph_honcut_bias),
                     `Na Merced (sim %)` = f(sc$esp_merced_sim), `Na RMSE Merced` = f(sc$esp_merced_rmse),
                     `Na RMSE Ventura` = f(sc$esp_ventura_rmse), `Ventura "ca" calcareous` = sc$ventura_calcareous,
                     Orders = paste0(sc$orders, "/", sc$orders_n), check.names = FALSE)

# Merced sodium by age; Honcut pH by age; Cowlitz River base saturation by depth
agg_by <- function(v, s, col, sim, g, keep = TRUE) {
  x <- v[v$chronosequence == s & !is.na(v[[col]]) & !is.na(v[[sim]]) & keep, ]
  stats::aggregate(x[c(col, sim)], list(g = g(x)), mean)
}
na_keep <- function(v) !is.na(v$esp_pct) & v$esp_pct < 15
esp_age <- merge(agg_by(v_old$val, "Merced", "esp_pct", "sim_esp_pct", function(x) x$age, na_keep(v_old$val)),
                 agg_by(v_new$val, "Merced", "esp_pct", "sim_esp_pct", function(x) x$age, na_keep(v_new$val)), by = "g")
esp_md <- data.frame(`Age (kyr)` = esp_age$g / 1000, Observed = f(esp_age$esp_pct.x),
                     Before = f(esp_age$sim_esp_pct.x), After = f(esp_age$sim_esp_pct.y), check.names = FALSE)
ph_age <- merge(agg_by(v_old$val, "Honcut", "ph_h2o", "sim_ph_h2o", function(x) x$age),
                agg_by(v_new$val, "Honcut", "ph_h2o", "sim_ph_h2o", function(x) x$age), by = "g")
lit_all <- fx$val[fx$val$scen == which(sc$label == "rain bases at Honcut and Merced too") &
                    fx$val$chronosequence == "Honcut" & !is.na(fx$val$ph_h2o), ]
lit_age <- stats::aggregate(sim_ph_h2o ~ age, lit_all, mean)
ph_md <- data.frame(`Age (kyr)` = ph_age$g / 1000, Observed = f(ph_age$ph_h2o.x), Before = f(ph_age$sim_ph_h2o.x),
                    After = f(ph_age$sim_ph_h2o.y), `Rain bases at Honcut` = f(lit_age$sim_ph_h2o[match(ph_age$g, lit_age$age)]),
                    check.names = FALSE)
dcut <- function(x) cut(x$top, c(-1, 20, 50, 100, 150, 300), labels = c("0-20", "20-50", "50-100", "100-150", "150-300"))
bs_depth <- merge(agg_by(v_old$val, "Cowlitz River", "bs_sum_pct", "sim_bs_pct", dcut),
                  agg_by(v_new$val, "Cowlitz River", "bs_sum_pct", "sim_bs_pct", dcut), by = "g")
bs_depth <- bs_depth[order(match(as.character(bs_depth$g), c("0-20", "20-50", "50-100", "100-150", "150-300"))), ]
bsd_md <- data.frame(`Top (cm)` = bs_depth$g, Observed = f(bs_depth$bs_sum_pct.x, 1),
                     Before = f(bs_depth$sim_bs_pct.x, 1), After = f(bs_depth$sim_bs_pct.y, 1), check.names = FALSE)

# ---- figure ----------------------------------------------------------------
png("design/figures/m6_science_fixes.png", width = 1800, height = 1300, res = 150)
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.4, 2.5, 1))
cols <- c(obs = "black", before = "#b23a48", after = "#1b6ca8")
plot(esp_age$g / 1000, esp_age$esp_pct.x, log = "x", type = "b", pch = 19, ylim = c(0, max(unlist(esp_age[-1])) * 1.1),
     xlab = "Age (kyr)", ylab = "Exchangeable Na (% of CEC)", main = "Merced, non-sodic horizons")
lines(esp_age$g / 1000, esp_age$sim_esp_pct.x, type = "b", col = cols[["before"]], pch = 17)
lines(esp_age$g / 1000, esp_age$sim_esp_pct.y, type = "b", col = cols[["after"]], pch = 15)
legend("topleft", c("observed", "before", "after"), col = cols, pch = c(19, 17, 15), lty = 1, bty = "n")
plot(ph_age$g / 1000, ph_age$ph_h2o.x, log = "x", type = "b", pch = 19, ylim = c(4.5, 7.6),
     xlab = "Age (kyr)", ylab = "pH (water)", main = "Honcut, mean pH by age")
lines(ph_age$g / 1000, ph_age$sim_ph_h2o.x, type = "b", col = cols[["before"]], pch = 17)
lines(ph_age$g / 1000, ph_age$sim_ph_h2o.y, type = "b", col = cols[["after"]], pch = 15)
lines(lit_age$age / 1000, lit_age$sim_ph_h2o, type = "b", col = "#e08e0b", pch = 18, lty = 2)
legend("bottomleft", c("observed", "before", "after", "with rain bases (rejected)"),
       col = c(cols, "#e08e0b"), pch = c(19, 17, 15, 18), lty = c(1, 1, 1, 2), bty = "n")
y <- seq_len(nrow(bs_depth))
plot(bs_depth$bs_sum_pct.x, -y, type = "b", pch = 19, xlim = c(0, 60), yaxt = "n", ylab = "Top of horizon (cm)",
     xlab = "Base saturation (%)", main = "Cowlitz River, by depth (all ages)")
axis(2, at = -y, labels = as.character(bs_depth$g), las = 1, cex.axis = 0.8)
lines(bs_depth$sim_bs_pct.x, -y, type = "b", col = cols[["before"]], pch = 17)
lines(bs_depth$sim_bs_pct.y, -y, type = "b", col = cols[["after"]], pch = 15)
legend("bottomright", c("observed", "before", "after"), col = cols, pch = c(19, 17, 15), lty = 1, bty = "n")
fb <- fe$by_age
plot(fb$observed, fb$own_fit, pch = ifelse(fb$chronosequence == "Honcut", 17, 19), col = "black",
     xlim = c(0, 45), ylim = c(0, 45), xlab = "Observed dithionite Fe (g kg-1, mean by age)",
     ylab = "Simulated", main = "Iron of the mafic parent materials")
abline(0, 1, col = "grey60")
points(fb$observed, fb$other_site_fit, pch = ifelse(fb$chronosequence == "Honcut", 2, 1), col = "#b23a48")
points(fb$observed, fb$shared, pch = ifelse(fb$chronosequence == "Honcut", 17, 19), col = "#1b6ca8")
points(fb$observed, fb$granitic, pch = ifelse(fb$chronosequence == "Honcut", 2, 1), col = "grey50")
legend("topleft", c("fitted on its own site", "fitted on the other site", "shared mafic setting",
                    "granitic setting", "circles Cowlitz River, triangles Honcut"),
       col = c("black", "#b23a48", "#1b6ca8", "grey50", NA), pch = c(19, 1, 19, 1, NA), bty = "n", cex = 0.8)
par(op)
dev.off()

# ---- deposition ------------------------------------------------------------
cf <- dep$coefs
sites <- dep$sites
dep_md <- data.frame(Chronosequence = sites$chronosequence, `Coast (km)` = sites$coast_km, `MAP (mm)` = sites$map_mm,
                     `Na in rain (ueq/L)` = f(sites$na_ueq, 1), `Ca+Mg+K in rain (ueq/L)` = f(sites$bases_ueq, 1),
                     `bdep rain` = f(sites$bdep_rain, 4), `bdep before` = f(sites$bdep_fitted_before, 4),
                     `bdep now` = f(sites$bdep_model, 4), `ndep rain` = f(sites$ndep_rain, 4),
                     `ndep before` = f(sites$ndep_fitted_before, 4), `ndep now` = f(sites$ndep_model, 4),
                     check.names = FALSE)
fit_md <- data.frame(Ion = cf$ion, Stations = cf$n, `Inland (ueq/L)` = paste(f(cf$inland), "+/-", f(cf$inland_se)),
                     `Coastal excess (ueq/L)` = paste(f(cf$coast, 1), "+/-", f(cf$coast_se, 1)),
                     `L (km)` = paste(f(cf$L_km, 0), "+/-", f(cf$L_se, 0)), `Residual SD (log)` = f(cf$resid_sd_log),
                     check.names = FALSE)
s_ref <- sc[sc$label == "reference", ]
s_cw <- sc[grepl("Cowlitz River deposition fitted", sc$label), ]
s_lit <- sc[sc$label == "rain bases at Honcut and Merced too", ]
s_dust <- sc[grepl("dust-trap", sc$label), ]
s_g0 <- sc[grepl("g_na = 0", sc$label), ]
s_nr <- sc[sc$label == "no sodium in the rain", ]
s_fw1 <- sc[sc$label == "root-zone leaching (fw = 1)", ]
s_fw <- sc[sc$label == "root-zone leaching (fw = 0.25)", ]
s_kb <- sc[sc$label == "stronger biocycling (kb = 1e-3)", ]
s_kz <- sc[grepl("shallower", sc$label), ]
s_om <- sc[grepl("organic term", sc$label), ]
pa <- fx$ph_all
pl <- fx$ph_loso
ft <- fe$table
ft$setting <- sub("^current (.*) \\(dev/m6_iron.R\\)$", "previous \\1 (main)", ft$setting)
fl <- fe$loo
bt <- fx$bs_trend

# ---- land use --------------------------------------------------------------
lu_md <- NULL
if (!is.null(lu_new$spread)) {
  sp <- lu_new$spread
  sp <- sp[sp$years %in% c(10, 20, 50, 100), ]
  by_draw <- stats::aggregate(soc_top_vs_ref ~ chronosequence + use + years, sp, mean)
  q <- function(x, p) stats::quantile(x, p, names = FALSE)
  cen <- stats::aggregate(soc_top_vs_ref ~ chronosequence + years,
                          lu_new$path[lu_new$path$use == "cropland" & lu_new$path$years %in% c(10, 20, 50, 100), ], mean)
  old <- if (!is.null(lu_old)) stats::aggregate(soc_top_vs_ref ~ chronosequence + years,
                                                lu_old$path[lu_old$path$use == "cropland" &
                                                              lu_old$path$years %in% c(10, 20, 50, 100), ], mean)
  rows <- do.call(rbind, lapply(split(by_draw, list(by_draw$chronosequence, by_draw$years), drop = TRUE), function(d) {
    k <- cen$chronosequence == d$chronosequence[1] & cen$years == d$years[1]
    k0 <- if (!is.null(old)) old$chronosequence == d$chronosequence[1] & old$years == d$years[1]
    data.frame(Chronosequence = d$chronosequence[1], Years = d$years[1],
               `Before (illustrative presets)` = if (!is.null(old) && any(k0)) f(old$soc_top_vs_ref[k0], 0) else "n/a",
               `Now (published central values)` = f(cen$soc_top_vs_ref[k], 0),
               `10th-90th percentile of the draws` = paste(f(q(d$soc_top_vs_ref, 0.1), 0), "to",
                                                           f(q(d$soc_top_vs_ref, 0.9), 0)),
               check.names = FALSE)
  }))
  lu_md <- rows
  lu_md <- lu_md[order(lu_md$Chronosequence, lu_md$Years), ]
}
bud_line <- ""
if (!is.null(lu_new$budget)) {
  b <- lu_new$budget[lu_new$budget$use == "cropland", ]
  b0 <- if (!is.null(lu_old)) lu_old$budget[lu_old$budget$use == "cropland", ]
  bud_line <- sprintf(paste0("Bases removed with the harvest over 100 years: %s molc m-2 on average (%s before, as a ",
                             "share of the plant uptake; the published removal by grain is about 0.19 molc m-2 a year)."),
                      f(mean(b$bases_exported), 1), if (!is.null(b0)) f(mean(b0$bases_exported), 2) else "n/a")
}

# cropland after 100 years against paired sites, and its bases, pH and classes
lu_lit <- character(0)
lu_end <- function(lu) if (!is.null(lu)) stats::aggregate(cbind(soc_top_vs_ref, bs_top_vs_ref, ph_top_vs_ref) ~ chronosequence,
                                                         lu$path[lu$path$use == "cropland" & lu$path$years == 100, ], mean)
if (!is.null(lu_new$spread)) {
  e1 <- lu_end(lu_new)
  e0 <- lu_end(lu_old)
  e10 <- stats::aggregate(soc_top_vs_ref ~ chronosequence,
                          lu_new$path[lu_new$path$use == "cropland" & lu_new$path$years == 10, ], mean)
  d100 <- by_draw[by_draw$years == 100, ]
  acid <- e1$chronosequence != "Ventura"
  bsd <- stats::aggregate(bs_top_vs_ref ~ chronosequence + use,
                          lu_new$spread[lu_new$spread$years == 100 & lu_new$spread$chronosequence != "Ventura", ], mean)
  rng <- function(x, d = 0) paste(f(min(x), d), "to", f(max(x), d))
  cl <- lu_new$classes[lu_new$classes$use == "cropland", ]
  cl0 <- if (!is.null(lu_old)) lu_old$classes[lu_old$classes$use == "cropland", ]
  lu_lit <- c(
    paste0("**Against the paired sites.** After 100 years the central values remove ", rng(-rev(range(e1$soc_top_vs_ref))),
           " % of the topsoil carbon (", rng(-rev(range(d100$soc_top_vs_ref))), " % over the draws), and ",
           rng(-rev(range(e10$soc_top_vs_ref))), " % after 10 years. Meta-analyses give -25 % (95 % CI -34 to -16) from ",
           "forest to cropland and -16 to -19 % from grassland (Beillouin et al. 2023), -35 % within 10 years and -45 to -53 % ",
           "later from forest (Wei et al. 2014), new equilibria at -32 to -36 % after 17-23 years (Poeplau et al. 2011). ",
           "The simulated loss reaches the grassland range only at Merced after a century and is a tenth of the published one ",
           "after 10 years; Cowlitz River (forest) loses ", f(-e1$soc_top_vs_ref[e1$chronosequence == "Cowlitz River"], 0),
           " % against 25-53 %. The published multipliers of input and decay act on the carbon pools of the M4 fits, whose ",
           "slow pool turns over in centuries, while the losses at paired sites are mostly fast: aggregate-protected and ",
           "particulate carbon exposed by the plough, and erosion, neither of them in the model. The illustrative presets ",
           "before (half the input, 1.5 times the decay) gave ", rng(-rev(range(e0$soc_top_vs_ref))), " % at 100 years, ",
           "the size of the published losses, without a source for either multiplier. Not fixed: with published settings ",
           "the carbon response to cultivation is too small and too slow; reported, not tuned (a v2 candidate: a ",
           "tillage-sensitive protected pool)."),
    "",
    paste0("**Bases, pH and classes.** With the harvest removal the topsoil base saturation under cropland falls by ",
           rng(-rev(range(e1$bs_top_vs_ref[acid]))), " points and the pH by ", rng(-rev(range(e1$ph_top_vs_ref[acid])), 2),
           " in 100 years at Cowlitz River, Honcut and Merced (", rng(-rev(range(bsd$bs_top_vs_ref))), " points over the ",
           "draws; before, a rise of ", rng(e0$bs_top_vs_ref[acid], 1), " points: the harvest took almost nothing); Ventura stays ",
           "saturated by its calcite. No fertiliser is modelled: potassium returned as fertiliser is the low end of the ",
           "export range (0.07). Under cropland ", sum(cl$wrb_before != cl$wrb_after), " WRB groups and ",
           sum(cl$usda_before != cl$usda_after), " USDA orders of ", nrow(cl), " profiles change (before ",
           if (!is.null(cl0)) sum(cl0$wrb_before != cl0$wrb_after) else "n/a", " and ",
           if (!is.null(cl0)) sum(cl0$usda_before != cl0$usda_after) else "n/a", "): ",
           paste(unique(with(cl[cl$wrb_before != cl$wrb_after | cl$usda_before != cl$usda_after, ],
                             paste0(chronosequence, " ", age / 1000, " kyr ", wrb_before, " to ", wrb_after, " (",
                                    usda_before, " to ", usda_after, ")"))), collapse = "; "),
           ". The plough now reaches 25 cm (20 before) and the harvest removes bases; which of the two changes them ",
           "was not traced."),
    "")
}

md <- c(
  "# M6 science fixes: pH, sodium, base saturation with depth, single-site settings and land use",
  "",
  paste0("Generated by `dev/m6_summarise_fixes.R` from `dev/m6_fixes.R` (one change at a time from the reference set-up, ",
         "all four chronosequences, published orders by soilKey), `dev/m6_iron_loo.R`, `dev/m6_deposition_fit.R`, the ",
         "M6 validation (`dev/m6_validate.R`) and the choice of `kb` and `cb` (`dev/m6_kb.R`). Before: the M6 pipeline on ",
         "`main` at ec44ef7 (`kb` = 1e-4, `cb` = 0.0562, Cowlitz River `bdep` fitted). After: this version, `kb` = ",
         kb_new$kb, ", `cb` = ", signif(kb_new$cb, 3), "."),
  "",
  "## Before and after (M6 validation, full scenario)",
  "",
  md_table(ba),
  "",
  "![Before and after](figures/m6_science_fixes.png)",
  "",
  "## The experiments",
  "",
  "Each row changes one thing in the reference set-up of this version (horizons 0-300 cm; orders: Cowlitz River | Honcut | Merced, `.` right, `A`/`U`/`E` the simulated order where wrong). Rejected changes stay at their defaults (`fw` = 0, `ph_om` = 0).",
  "",
  md_table(exp_md),
  "",
  "## 1. pH (bias -0.17, Honcut -0.46)",
  "",
  "**Mechanism tested: organic acids.** Organic matter carries weak acid groups that dissociate at a lower pH than the clay sites; a horizon whose CEC is mostly organic would then be more acid at the same base saturation:",
  "",
  "    pH = ph50 + ph_om f_om + ph_slope log10(BS / (1 - BS)),   f_om = a_om C / (a_clay Cl + a_om C)",
  "",
  sprintf(paste0("Implemented (`ph_om`, `pg_ph()`, horizons through `pg_horizonate()`) and fitted on the %d measured horizons of the ",
                 "pH calibration (pH <= 7.5, measured base saturation by sum; `f_om` from measured organic carbon and clay). ",
                 "The data say the opposite: the fitted `ph_om` is %+.1f (more organic, *less* acid at the same base saturation), ",
                 "RMSE %s against %s. Leaving one chronosequence out it is worse where it matters (table): %s. ",
                 "Residual of the relation without the term (simulated - observed) by organic share: %s. `ph_om` stays 0; ",
                 "in the simulations the fitted term changes the pH bias from %s to %s."),
          as.integer(sum(fx$ph_by_om$res0[, "n"])), pa$ph_om[2], f(pa$rmse[2], 3),
          f(pa$rmse[1], 3),
          paste(sprintf("%s %s against %s", pl$held_out, f(pl$rmse_with, 3), f(pl$rmse_without, 3)), collapse = "; "),
          paste(sprintf("%s: %s (n %d)", levels(fx$ph_by_om[[1]]), f(fx$ph_by_om$res0[, "mean"]),
                        as.integer(fx$ph_by_om$res0[, "n"])), collapse = ", "),
          f(s_ref$ph_bias), f(s_om$ph_bias)),
  "",
  md_table(data.frame(`Held out` = pl$held_out, Horizons = pl$n, `ph_om fitted without it` = pl$ph_om,
                      `RMSE with term` = f(pl$rmse_with, 3), `RMSE without` = f(pl$rmse_without, 3),
                      check.names = FALSE)),
  "",
  "**Where the bias is.** Honcut has no exchange data, so its pH is the only test of its bases. By age (mean of the horizons):",
  "",
  md_table(ph_md),
  "",
  sprintf(paste0("The young terraces are saturated and capped at pH 6.70 (`ph50` + 2.3 `ph_slope`; the measured saturated, ",
                 "non-calcareous horizons of all sites average 6.74), while Honcut's are at 7.0-7.3; the 1.6 Myr Ultisols are ",
                 "simulated at about 4 %% base saturation, which the relation turns into pH 4.8 against 5.8 measured: even ",
                 "35 %%, the Ultisol limit, gives only 5.4. Giving Honcut the base cations of its rain (0.0020 molc m-2 yr-1, ",
                 "`pg_deposition()`) brings its bias from %s to %s but turns its two 1.6 Myr Ultisols into Alfisols (orders ",
                 "%d/25) and, applied at Merced as it must be, saturates the 3 Myr terrace (Merced base saturation RMSE %s to %s). ",
                 "Not adopted: the pH bias is not fixed (%s to %s overall, Honcut %s to %s). The cause is structural: the floor ",
                 "`bdep / (q cb)` holds where little water percolates (Merced 3.8 mm a year), because the leaching water carries ",
                 "at most `cb` whatever the evapotranspiration concentrates."),
          f(s_ref$ph_honcut_bias), f(s_lit$ph_honcut_bias), s_lit$orders, f(s_ref$bs_me_rmse, 1), f(s_lit$bs_me_rmse, 1),
          f(row_of(v_old$ph, "all", "bias")), f(row_of(v_new$ph, "all", "bias")),
          f(row_of(v_old$ph, "Honcut", "bias")), f(row_of(v_new$ph, "Honcut", "bias"))),
  "",
  "## 2. Exchangeable sodium at Merced (0.8 % simulated, 4.6 % measured)",
  "",
  "Three changes, each tested alone (experiments above):",
  "",
  "**(a) Sodium in the excess flows through.** Bases above the CEC move down (`pg_settle_excess()`). The water carried the share `s c / (total + (s - 1) Na)` of the excess, clamped at 1: wherever a step's excess passed `CEC / s`, every sodium ion left, so with 200 long steps the old Merced profiles had 0 % at 130-600 kyr whatever their supply. A layer is now a stirred tank over the step: with `m_in` arriving, `N` the sodium of the layer and of its salts, `s' = s / (1 + (s - 1) ESP0)` and `k = c s' / CEC`,",
  "",
  "    dN/dt = m_in - c s' N / CEC   ->   m_out = (1 - (1 - e^-k) / k) m_in + (1 - e^-k) N",
  "",
  "the exact solution over the step (an affine-min scan, still differentiable, with the cap `c_na` of the water). Its through-flow steady state, `ESP / (1 - ESP) = y / (s (1 - y))` with `y` the sodium share of the water, does not depend on the step (test `\"the excess keeps sodium in proportion, whatever the step\"`); 200 and 800 steps give 5.22 and 5.09 % at depth in the 250 kyr Merced profile.",
  "",
  "**(b) Salt-laden water carries sodium less (Gapon).** With Gapon exchange, `ESR = K_G SAR`, `K_G` about 0.0147 (L/mmol)^1/2 (US Salinity Laboratory), the sodium share of the water falls as the square root of its concentration: the selectivity against the bulk bases is `1 / (2 K_G C^1/2)`, about 140 at `cb` = 0.056, the order of `s_na` = 100. `s_na` holds for water at the leaching concentration `cb`, which carries `C_ref = w cb dt / dz` per step (molc m-3, `w` the water leaving the layer); the water that also carries the excess `c` is at `cb (C_ref + c) / C_ref`, so",
  "",
  "    s = max(1, s_na (C_ref / (C_ref + c))^g_na),   C_ref = w cb dt / dz,   g_na = 0.5",
  "",
  "(`g_na`, new, default 0.5: Gapon; 0 restores a constant `s_na`).",
  "",
  paste0("**(c) Sodium in the rain.** `pg_deposition()` (section 4 below) gives Merced 7.1 ueq L-1 of Na in 300 mm, ",
         "0.0021 molc m-2 yr-1, Cowlitz River 0.0141 and Honcut 0.0024. Before (a), a sodium deposition at Merced was ",
         "rejected because it piled up where the water stops."),
  "",
  sprintf(paste0("Together: Merced's non-sodic horizons at %s %% against %s %% measured (before %s), RMSE %s (before %s), r %s ",
                 "(%s). Without (b): %s %%; without (c): %s %%; Ventura's sodium RMSE %s (before %s). The level is now slightly ",
                 "high and the pattern is still weak; the result is sensitive to the sodium of the rain, whose relation to ",
                 "the distance to the coast has a residual of a factor 1.4 (SD of the log; 1.5 leaving one station out)."),
          f(m_new[["sim"]]), f(m_new[["obs"]]), f(m_old[["sim"]]), f(m_new[["rmse"]]), f(m_old[["rmse"]]),
          f(m_new[["r"]]), f(m_old[["r"]]), f(s_g0$esp_merced_sim), f(s_nr$esp_merced_sim),
          f(row_of(v_new$esp, "Ventura", "rmse")), f(row_of(v_old$esp, "Ventura", "rmse"))),
  "",
  md_table(esp_md),
  "",
  "## 3. Base saturation with depth (Cowlitz River r 0.48)",
  "",
  sprintf(paste0("Measured, within profiles (deviation from the profile mean regressed on depth and clay): base saturation ",
                 "rises with depth and falls with clay: %s. The clay-rich Bt is the low point because it has the most exchange ",
                 "sites per bulk volume at the same supply, and because the base saturation rises toward the C horizon. The ",
                 "simulated profiles are nearly uniform at the old ages: below the root zone the deposition floor ",
                 "`bdep / (q cb)` sets the same base saturation in every layer."),
          paste(sprintf("%s %+.3f %%/cm (SE %.3f) and %+.2f per %% clay (SE %.2f)", bt$chronosequence, bt$per_cm,
                        bt$per_cm_se, bt$per_clay_pct, bt$per_clay_pct_se), collapse = "; ")),
  "",
  "Mechanisms tried, none adopted (experiments above):",
  "",
  sprintf(paste0("- **Water taken up by the roots leaches the root zone** (`fw`, new, default 0): the leaching flux of a layer ",
                 "becomes `q + fw (w(z) - q)`, with `w(z)` the water flux of section 4.8, so the surface layers are washed ",
                 "more than the subsoil. `fw` = 0.25: base saturation RMSE %s (reference %s), within-profile r at Merced ",
                 "%s (%s); `fw` = 1: %s. It strips the topsoil instead of the Bt."),
          f(s_fw$bs_rmse, 1), f(s_ref$bs_rmse, 1), f(s_fw$bs_within_r_me), f(s_ref$bs_within_r_me), f(s_fw1$bs_rmse, 1)),
  sprintf(paste0("- **Stronger biocycling** (roots pump bases up from the Bt): `kb` = 1e-3, RMSE %s, within-profile r %s ",
                 "(Cowlitz River) and %s (Merced) against %s and %s; with `zr` = 0.5 m, %s and %s."),
          f(s_kb$bs_rmse, 1), f(s_kb$bs_within_r_cw), f(s_kb$bs_within_r_me), f(s_ref$bs_within_r_cw),
          f(s_ref$bs_within_r_me), f(s_kz$bs_within_r_cw), f(s_kz$bs_within_r_me)),
  sprintf(paste0("- **pH-dependent charge on clay** (acidity held by clay even near neutrality): not supported by the data. ",
                 "Near-neutral horizons (pH >= 6.5, not calcareous) hold a median acidity of %s of the CEC (%s)."),
          paste0(f(100 * fx$acid_sat$acidity_share[, "median"], 1), " %", collapse = " and "),
          paste(fx$acid_sat$chronosequence, collapse = " and ")),
  "",
  "Weakness kept. By depth at Cowlitz River (all ages, mean of the horizons):",
  "",
  md_table(bsd_md),
  "",
  "## 4. Settings fitted at one site",
  "",
  "### Deposition from rainfall and the distance to the coast",
  "",
  sprintf(paste0("`pg_deposition()` (new): wet deposition = annual precipitation x concentration of the rain, with the sea ",
                 "salts (Na, Mg) falling with the distance `d` to the open coast, `c(d) = c_inland + c_coast exp(-d / L)`, ",
                 "and Ca and K at their regional medians (%s and %s ueq L-1). Fitted on the volume-weighted means of %d NADP/NTN ",
                 "stations of Oregon, Washington and California, 36-520 km from the Pacific (three in a rain shadow or the ",
                 "desert left out; `dev/m6_deposition_fit.R`, figure below). Cl / Na in the rain %s (sea water 1.16); leaving ",
                 "one station out, the sodium is predicted within a factor %s (SD of the log ratio)."),
          f(dep$background[["Ca"]]), f(dep$background[["K"]]), cf$n[1], f(dep$ratios[["Cl_Na"]]), f(exp(dep$loo_sd))),
  "",
  md_table(fit_md),
  "",
  "![Rain chemistry against the distance to the coast](figures/m6_deposition.png)",
  "",
  md_table(dep_md),
  "",
  sprintf(paste0("- **Cowlitz River**: the fitted deposition (0.015 at `cb` = 0.1, 0.0084 at 0.056) was 30 %% above its rain ",
                 "(0.0065; the NADP data leave out dry deposition). Now the rain: base saturation RMSE %s against %s ",
                 "with the fitted value, and %d/25 orders against %d with the fitted value and the sodium of the rain ",
                 "(one more of its Ultisols becomes an Alfisol). The deposition no longer follows `cb`."),
          f(s_ref$bs_cw_rmse, 1), f(s_cw$bs_cw_rmse, 1), s_ref$orders, s_cw$orders),
  sprintf(paste0("- **Ventura**: sea salt 0.035 molc m-2 yr-1 stays fitted; the rain alone brings 0.012, and sites within 10 km ",
                 "of the coast receive 0.02-0.22 with the dry deposition of sea spray (literature notes): within that range. ",
                 "The calcium dust (0.15) stays fitted on the calcite: the dust traps of southern California give 4-30 g m-2 ",
                 "yr-1 (Reheis and Kihl 1995), 0.004-0.063 molc m-2 yr-1 of calcium with 5-20 %% carbonate. At their upper ",
                 "bound, %d of the 12 \"ca\" horizons are calcareous against %d, and the pH RMSE of Ventura rises. The fitted ",
                 "dust is 2.4 times the dust-trap bound: kept, and reported as a setting the literature does not support."),
          s_dust$ventura_calcareous, s_ref$ventura_calcareous),
  "- **Honcut and Merced** receive their sodium but not the base cations of their rain (section 1: they would saturate the dry profiles).",
  "",
  "### Iron of the mafic parent materials",
  "",
  sprintf(paste0("The volcanic drift of Cowlitz River and the alluvium of Honcut had an iron setting each, fitted on that site ",
                 "alone. Fitted on both (mean of the two RMSE), one setting: `fast` = %g, `rfg` = %g, `rfe` = %g. Each ",
                 "site's own fit predicts the other with %s and %s g kg-1 (own fits %s and %s, the granitic setting %s and %s): ",
                 "the fast iron is needed at both, and the two are one setting. Adopted: each age takes the mafic setting when ",
                 "the total Fe of its parent material is at least 4 %% (felsic rocks hold about 2-3 %%, intermediate and mafic ",
                 "ones 5-9 %%; Merced 2.0-3.8 %% by age, Ventura 1.4-2.9, Cowlitz River 4.5-6.3, Honcut 4.3-6.3), a measured ",
                 "driver instead of a named site. Cost: Cowlitz River %s (%s), Honcut %s (%s)."),
          fe$shared[2], fe$shared[3], fe$shared[4], f(fl$rmse_held_out[1]), f(fl$rmse_held_out[2]),
          f(fl$rmse_own_fit[1]), f(fl$rmse_own_fit[2]), f(fl$rmse_granitic[1]), f(fl$rmse_granitic[2]),
          f(fl$rmse_shared[1]), f(ft$rmse_cowlitz[ft$setting == "previous volcanic setting (main)"]),
          f(fl$rmse_shared[2]), f(ft$rmse_honcut[ft$setting == "previous Honcut setting (main)"])),
  "",
  md_table(data.frame(Setting = ft$setting, fast = ft$fast, rfg = ft$rfg, rfe = ft$rfe,
                      `RMSE Cowlitz River` = f(ft$rmse_cowlitz), `RMSE Honcut` = f(ft$rmse_honcut), check.names = FALSE)),
  "",
  "## 5. Land-use presets",
  "",
  paste0("The presets of `pg_land_use()` now take published central values, with ranges (`pg_land_use_ranges()`), and ",
         "`pg_land_use_draws()` draws settings within the ranges (Latin hypercube) to carry them through ",
         "`pg_counterfactual()`. Harvest export is now an absolute removal of Ca, Mg and K from the root zone (`h_exp`, ",
         "molc m-2 yr-1; 0.19 for cropland, maize grain at 10 t ha-1): as a share of the plant uptake it scaled with ",
         "`kb`, which the M6 calibration set a hundred times below a forest's uptake. Full tables and the comparison with ",
         "paired-site meta-analyses: `design/m6-land-use-results.md`."),
  "",
  bud_line,
  "",
  if (!is.null(lu_md)) c("Topsoil carbon under cropland against native vegetation (%, mean over the profiles of each chronosequence):", "",
                         md_table(lu_md), "") else character(0),
  lu_lit
)
writeLines(md, "design/m6-science-fixes-results.md")
message("wrote design/m6-science-fixes-results.md")
