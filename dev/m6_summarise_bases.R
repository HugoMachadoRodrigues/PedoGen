# Summarise the base-leaching runs (dev/output/m6b_*.rds) into
# design/m6-bases-results.md and design/figures/m6_bases.png. Run from the
# package root after dev/m6_bases.R.
# Usage: Rscript dev/m6_summarise_bases.R               (leaching only)
#        Rscript dev/m6_summarise_bases.R 3e-5          (with biocycling, kb = 3e-5)
#        Rscript dev/m6_summarise_bases.R 3e-5 1e-6     (and kaolinisation, kk = 1e-6)
devtools::load_all(quiet = TRUE)
pdef <- function(n) { t <- pg_param_table(); t$default[t$name == n] }
# the exchange capacities of the runs, as m4_rates() of dev/m4_prepare.R sets them
cec <- as.numeric(strsplit(Sys.getenv("PG_CEC", paste(pdef("a_clay"), pdef("a_om"), sep = "/")), "/")[[1]])
args <- commandArgs(trailingOnly = TRUE)
arg_num <- function(i) if (length(args) >= i && args[i] != "NA") as.numeric(args[i]) else NA
kb <- arg_num(1)
kk <- arg_num(2)
suffix <- paste0("", if (!is.na(kb)) sprintf("c%g", kb), if (!is.na(kk)) sprintf("k%g", kk))
prefix <- paste0("m6b", suffix, "_")
out_md <- if (!nzchar(suffix)) "design/m6-bases-results.md" else
  sprintf("design/m6-bases-%s-results.md", suffix)
out_png <- if (!nzchar(suffix)) "m6_bases.png" else sprintf("m6_bases_%s.png", suffix)
fig_dir <- "design/figures"
files <- list.files("dev/output", pattern = paste0("^", gsub(".", "\\.", prefix, fixed = TRUE),
                                                    "[A-Za-z_]+\\.rds$"), full.names = TRUE)
runs <- lapply(files, readRDS)
names(runs) <- vapply(runs, function(r) r$name, character(1))
cb_grid <- runs[[1]]$cb_grid

# Score of each cb at each site: profiles whose published order is Alfisols
# or Ultisols (the orders base saturation decides between) and whose
# simulated USDA order is the same.
score <- do.call(rbind, lapply(runs, function(r) {
  o <- r$observed[r$observed$published_order %in% c("Alfisols", "Ultisols"), ]
  if (!nrow(o)) return(NULL)
  do.call(rbind, lapply(cb_grid, function(cb) {
    s <- r$scan[r$scan$cb == cb, ]
    sim <- s$usda_order[match(o$age, s$age)]
    data.frame(site = r$name, cb = cb, correct = sum(sim == o$published_order, na.rm = TRUE),
               n = nrow(o))
  }))
}))
scored_sites <- unique(score$site)

# base saturation error (RMSE, %) of each cb at the sites with measured base
# saturation (dev/m6_bases.R)
bs_err <- do.call(rbind, lapply(runs, function(r) if (!is.null(r$bs_scan)) data.frame(site = r$name, r$bs_scan)))

# choose cb maximising the total over a set of sites (ties: the middle of the
# best values, on the log scale). Breaking ties on the base saturation error
# instead (table below) was tried: it sends the cb chosen without Merced to
# 0.178, where Merced's oldest terraces become Ultisols (5 of 9).
choose_cb <- function(sites) {
  tot <- tapply(score$correct[score$site %in% sites], score$cb[score$site %in% sites], sum)
  best <- as.numeric(names(tot)[tot == max(tot)])
  pick <- best[ceiling(length(best) / 2)]
  cb_grid[which.min(abs(log(cb_grid) - log(pick)))] # exact grid value
}
loso <- do.call(rbind, lapply(scored_sites, function(s) {
  cb <- choose_cb(setdiff(scored_sites, s))
  x <- score[score$site == s & score$cb == cb, ]
  data.frame(held_out = s, cb_from_others = cb, correct = x$correct, n = x$n)
}))
cb_all <- choose_cb(scored_sites)

score_wide <- stats::reshape(score[, c("site", "cb", "correct")], idvar = "cb", timevar = "site",
                             direction = "wide")
names(score_wide) <- sub("^correct\\.", "", names(score_wide))
score_wide$total <- rowSums(score_wide[, -1, drop = FALSE])
score_wide$cb <- signif(score_wide$cb, 3)

dense_at <- function(r, cb) r$dense[[which.min(abs(log(r$cb_grid) - log(cb)))]]
first_age <- function(tr, col, value) {
  a <- tr$age[tr[[col]] %in% value]
  if (length(a)) min(a) else NA
}
onsets <- do.call(rbind, lapply(runs, function(r) {
  d <- dense_at(r, cb_all)
  tr <- d$trajectory
  o <- r$observed
  data.frame(
    chronosequence = r$name, perc_mm = round(1000 * r$perc, 1),
    sim_alfisols = first_age(tr, "usda_order", "Alfisols"),
    sim_ultisols = first_age(tr, "usda_order", "Ultisols"),
    obs_alfisols = first_age(o, "published_order", "Alfisols"),
    obs_ultisols = first_age(o, "published_order", "Ultisols"),
    wrb_sequence = paste(unique(tr$wrb2022_rsg[order(tr$age)]), collapse = " > "),
    bs_min_oldest = round(min(d$bs_profile$bs_pct), 1),
    bs_surface_oldest = round(d$bs_profile$bs_pct[1], 1),
    ph_range_oldest = paste(sprintf("%.1f", range(d$bs_profile$ph_h2o)), collapse = "-"),
    kaolinite_max_oldest = if (is.null(d$bs_profile$kaolinite_frac)) NA else
      round(max(d$bs_profile$kaolinite_frac), 2)
  )
}))

# ---- figure ------------------------------------------------------------------
ord_cols <- c(Entisols = "#E3D3A4", Inceptisols = "#C9A86A", Alfisols = "#B5541C",
              Ultisols = "#6E1F02", Mollisols = "#3B3B3B")
png(file.path(fig_dir, out_png), width = 1500, height = 120 + 190 * length(runs), res = 120)
layout(matrix(seq_len(2 * length(runs)), ncol = 2, byrow = TRUE), widths = c(3, 1))
op <- par(mar = c(3, 8, 1.6, 1), mgp = c(1.9, 0.5, 0))
for (r in runs) {
  d <- dense_at(r, cb_all)
  tr <- d$trajectory[order(d$trajectory$age), ]
  xl <- range(c(tr$age, r$observed$age))
  plot(NA, xlim = xl, ylim = c(0, 2), log = "x", yaxt = "n", xlab = "age (yr)", ylab = "",
       main = sprintf("%s: percolation %.0f mm/yr, cb = %.3g", r$name, 1000 * r$perc, cb_all),
       cex.main = 0.9)
  axis(2, at = c(0.5, 1.5), labels = c("simulated (USDA)", "published"), las = 1, cex.axis = 0.8)
  edges <- c(xl[1], sqrt(tr$age[-1] * tr$age[-nrow(tr)]), xl[2])
  for (i in seq_len(nrow(tr))) {
    col <- ord_cols[tr$usda_order[i]]
    if (is.na(col)) col <- "grey85"
    rect(edges[i], 0.1, edges[i + 1], 0.9, col = col, border = NA)
  }
  o <- r$observed[!is.na(r$observed$published_order), ]
  set.seed(1)
  if (nrow(o)) {
    points(o$age, 1.5 + stats::runif(nrow(o), -0.3, 0.3), pch = 21, cex = 1.3,
           bg = ord_cols[o$published_order], col = "grey20")
  }
  used <- intersect(names(ord_cols), unique(c(tr$usda_order, o$published_order)))
  legend("topleft", used, fill = ord_cols[used], border = NA, bty = "n", cex = 0.7, horiz = TRUE)
  b <- d$bs_profile
  mid <- (b$top + b$bottom) / 2
  par(mar = c(3, 3.2, 1.6, 0.6))
  plot(b$bs_pct, mid, type = "l", ylim = rev(range(mid)), xlim = c(0, 100), lwd = 2,
       col = "#2C6E8F", xlab = "base saturation (%)", ylab = "depth (cm)", cex.main = 0.85,
       main = sprintf("at %s yr", format(max(r$observed$age), big.mark = ",", scientific = FALSE)))
  abline(v = 35, lty = 2)
  par(mar = c(3, 8, 1.6, 1))
}
par(op)
dev.off()

fmt <- function(x) paste(utils::capture.output(print(x, row.names = FALSE)), collapse = "\n")
fe_tab <- do.call(rbind, lapply(runs, function(r) {
  if (is.null(r$fe) || is.null(r$fe$fe_sim)) return(NULL)
  f <- r$fe[order(r$fe$age), ]
  data.frame(chronosequence = r$name, profile = f$profile, age = f$age,
             fe_obs = round(f$fe_obs, 1), fe_sim = round(f$fe_sim, 1), hue_sim = f$hue_sim,
             kaolinite_pct_sim = round(f$kaolinite_sim, 1), gibbsite_pct_sim = signif(f$gibbsite_sim, 2))
}))
fe_section <- if (is.null(fe_tab)) character() else {
  ok <- !is.na(fe_tab$fe_obs) & !is.na(fe_tab$fe_sim)
  r <- stats::cor(fe_tab$fe_obs[ok], fe_tab$fe_sim[ok])
  c("## Iron oxides and clay minerals at the observed ages", "",
    "Dithionite Fe (g kg-1, thickness-weighted 0-100 cm): observed, and simulated with the iron oxides inherited from the youngest profile and `yfe` = 0.03 (not fitted). Simulated hue (most common in 0-100 cm), kaolinite (% of clay) and gibbsite (% of fine earth).",
    "", "```", fmt(fe_tab), "```", "",
    sprintf("Correlation between observed and simulated Fe over %d profiles: %.2f.", sum(ok), r), "")
}
res <- c(
  paste0("# M6 results: base-cation leaching",
         if (!is.na(kb)) sprintf(", biocycling (kb = %g yr-1)", kb),
         if (!is.na(kk)) sprintf(", kaolinisation (kk = %g yr-1)", kk)),
  "",
  sprintf("Generated by `dev/m6_summarise_bases.R` on %s from `dev/m6_bases.R`. The four M4 chronosequences with their M4 rates, now with base-cation leaching (design section 4.5). Percolation from climate (Turc) drives leaching; `kd` is rescaled so that illuviation is exactly the M4 one. CEC, base saturation, pH (H2O), exchangeable Al and the sum of exchangeable bases (reported to soilKey as Ca) are simulated; the other assumptions are those of `design/m6-results.md` (silt, clay films, regimes). Illuviated clay carries its bases. Fixed: `yb` = 2 molc kg-1, `a_clay` = %g and `a_om` = %g cmolc kg-1, `ph50` = %.2f, `ph_slope` = %.2f, `ph_al` = 5 (pH defaults calibrated in `design/m6-calibration-results.md`). Atmospheric deposition from the rain and the distance to the coast (`pg_deposition()`): base cations at Cowlitz River, sodium at Cowlitz River, Honcut and Merced; calcium dust and sea salt at Ventura (`dev/m6_deposition.R`). `cb` (base concentration of percolating water at full saturation) is scanned on a log grid.%s",
          format(Sys.Date()), cec[1], cec[2], pdef("ph50"), pdef("ph_slope"), paste0(
            if (!is.na(kb)) sprintf(" Biocycling (design section 4.6): roots take up bases at `kb` = %g yr-1 at the surface, decreasing with depth with `zr` = 0.3 m, and litterfall returns them to the surface layer.", kb) else "",
            if (!is.na(kk)) sprintf(" Kaolinisation (design section 4.4.3): 2:1 clay turns into kaolinite (`a_kaol` = 8 cmolc kg-1) at `kk` = %g yr-1 at 10 degC and reference percolation.", kk) else "")),
  "",
  "## Choosing `cb` from the published orders",
  "",
  "Profiles whose published order is Alfisols or Ultisols, and whose simulated USDA order is the same, for each `cb` (n per site: ",
  paste(sprintf("%s %d", unique(score$site), tapply(score$n, score$site, unique)[unique(score$site)]), collapse = ", "),
  "):",
  "", "```", fmt(score_wide), "```", "",
  "Ties go to the middle of the best values. Base saturation error (RMSE, %) of the sites with measured base saturation, for reference (not used in the choice; deposition from the rain, `dev/m6_deposition.R`):",
  "", "```", fmt(if (is.null(bs_err)) data.frame() else {
    w <- stats::reshape(bs_err[, c("site", "cb", "rmse")], idvar = "cb", timevar = "site", direction = "wide")
    names(w) <- sub("^rmse\\.", "", names(w)); w$cb <- signif(w$cb, 3); w[, -1] <- round(w[, -1], 1); w
  }), "```", "",
  "Leave one chronosequence out (`cb` chosen on the other sites, scored on the held-out one):",
  "", "```", fmt(loso), "```", "",
  sprintf("`cb` chosen on all sites: %.3g molc m-3.", cb_all),
  "",
  "## Trajectories at that `cb`",
  "", "```", fmt(onsets), "```", "",
  "`sim_*`, `obs_*`: youngest simulated age, and youngest observed profile, in Alfisols and Ultisols; `bs_min_oldest`, `bs_surface_oldest`, `ph_range_oldest`: lowest and surface simulated base saturation (%), and range of pH, at the age of the oldest observed profile.",
  "",
  sprintf("![bases](figures/%s)", out_png),
  "",
  fe_section
)
writeLines(res, out_md)
message("written ", out_md)
