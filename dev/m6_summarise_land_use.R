# M6: report of the land-use counterfactuals (dev/m6_land_use.R).
# Usage (from the package root): Rscript dev/m6_summarise_land_use.R
# Writes design/m6-land-use-results.md and design/figures/m6_land_use.png.
r <- readRDS("dev/output/m6_land_use.rds")
path <- r$path
end <- path[path$years == max(path$years), ]
fmt <- function(x, d = 1) formatC(x, format = "f", digits = d)
md_table <- function(d) {
  c(paste0("| ", paste(names(d), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
    apply(d, 1, function(x) paste0("| ", paste(x, collapse = " | "), " |")))
}

# per profile, after the horizon: topsoil carbon, base saturation, pH
uses <- levels(path$use)
others <- setdiff(uses, "native")
wide <- do.call(rbind, lapply(split(end, list(end$chronosequence, end$profile), drop = TRUE), function(d) {
  n <- d[d$use == "native", ]
  row <- data.frame(Chronosequence = n$chronosequence, `Age (kyr)` = fmt(n$age / 1000 - r$horizon / 1000, 1),
                    `SOC native (kg m-2)` = fmt(n$soc_top, 2), check.names = FALSE)
  for (u in others) row[[paste("SOC", u, "(%)")]] <- fmt(d$soc_top_vs_ref[d$use == u], 0)
  row[["BS native (%)"]] <- fmt(n$bs_top, 0)
  for (u in others) row[[paste("BS", u)]] <- fmt(d$bs_top_vs_ref[d$use == u], 0)
  row[["pH native"]] <- fmt(n$ph_top, 2)
  for (u in others) row[[paste("pH", u)]] <- fmt(d$ph_top_vs_ref[d$use == u], 2)
  row
}))
wide <- wide[order(match(wide$Chronosequence, unique(end$chronosequence)), as.numeric(wide$`Age (kyr)`)), ]

# means by chronosequence and land use, at several times
times <- sort(unique(path$years))
pick <- times[times %in% c(10, 20, 50, 100, r$horizon)]
mean_tab <- do.call(rbind, lapply(pick, function(t) {
  d <- path[path$years == t & path$use != "native", ]
  a <- stats::aggregate(cbind(soc_top_vs_ref, bs_top_vs_ref, ph_top_vs_ref) ~ chronosequence + use, d, mean)
  a$years <- t
  a
}))
mean_tab <- mean_tab[order(mean_tab$use, mean_tab$chronosequence, mean_tab$years), ]
mean_md <- data.frame(`Land use` = mean_tab$use, Chronosequence = mean_tab$chronosequence,
                      Years = mean_tab$years, `SOC (%)` = fmt(mean_tab$soc_top_vs_ref, 0),
                      `BS (points)` = fmt(mean_tab$bs_top_vs_ref, 1),
                      `pH` = fmt(mean_tab$ph_top_vs_ref, 2), check.names = FALSE)

# half-time of the carbon loss under cropland (years to half the final loss)
half <- do.call(rbind, lapply(split(path[path$use == "cropland", ], list(path$chronosequence[path$use == "cropland"],
                                                                      path$profile[path$use == "cropland"]), drop = TRUE),
                              function(d) {
  d <- d[order(d$years), ]
  loss <- -d$soc_top_vs_ref
  data.frame(chronosequence = d$chronosequence[1], profile = d$profile[1],
             half = if (max(loss) > 0) min(d$years[loss >= max(loss) / 2]) else NA)
}))

# classes after the horizon: each land use against the native fork at the
# same time (the class at conversion is reported for reference)
cl <- r$classes
key <- paste(cl$chronosequence, cl$age)
nat <- cl[cl$use == "native", ]
i <- match(key, paste(nat$chronosequence, nat$age))
cl$wrb_native <- nat$wrb_after[i]
cl$usda_native <- nat$usda_after[i]
cl$mollic_native <- nat$mollic_after[i]
cl$wrb_changed <- cl$wrb_after != cl$wrb_native
cl$usda_changed <- cl$usda_after != cl$usda_native
cl$mollic_lost <- cl$mollic_native & !cl$mollic_after
oth <- cl[cl$use != "native", ]
changes <- oth[oth$wrb_changed | oth$usda_changed | oth$mollic_after != oth$mollic_native, ]
cls_count <- stats::aggregate(cbind(wrb_changed, usda_changed, mollic_lost) ~ use, oth, sum)
cls_md <- data.frame(`Land use` = cls_count$use, Profiles = as.numeric(table(oth$use)[as.character(cls_count$use)]),
                     `WRB group changed` = cls_count$wrb_changed, `USDA order changed` = cls_count$usda_changed,
                     `Mollic lost` = cls_count$mollic_lost, check.names = FALSE)
chg_md <- if (nrow(changes)) data.frame(
  Chronosequence = changes$chronosequence, `Age (kyr)` = fmt(changes$age / 1000, 1), `Land use` = changes$use,
  WRB = paste(changes$wrb_native, "→", changes$wrb_after), USDA = paste(changes$usda_native, "→", changes$usda_after),
  Mollic = paste(changes$mollic_native, "→", changes$mollic_after), check.names = FALSE) else NULL
drift <- nat[nat$wrb_before != nat$wrb_after | nat$usda_before != nat$usda_after, ]
drift_md <- if (nrow(drift)) data.frame(
  Chronosequence = drift$chronosequence, `Age (kyr)` = fmt(drift$age / 1000, 1),
  WRB = paste(drift$wrb_before, "→", drift$wrb_after), USDA = paste(drift$usda_before, "→", drift$usda_after),
  check.names = FALSE) else NULL
nd <- path[path$use == "native" & path$years == max(path$years), ]

bud <- stats::aggregate(cbind(bases_exported, bases_leached) ~ chronosequence + use, r$budget, mean)
bud <- bud[order(bud$use, bud$chronosequence), ]
bud_md <- data.frame(`Land use` = bud$use, Chronosequence = bud$chronosequence,
                     `Bases exported` = fmt(bud$bases_exported, 1), `Bases leached` = fmt(bud$bases_leached, 1),
                     check.names = FALSE)

# figure: topsoil carbon relative to native along the horizon
png("design/figures/m6_land_use.png", width = 1800, height = 600, res = 150)
op <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 1))
cols <- c(cropland = "#B5651D", pasture = "#4A8C3A", limed = "#3A6EA5")
sites <- unique(path$chronosequence)
for (v in c("soc_top_vs_ref", "bs_top_vs_ref", "ph_top_vs_ref")) {
  d <- path[path$use != "native", ]
  plot(NA, xlim = c(0, max(path$years)), ylim = range(c(0, d[[v]])), xlab = "Years after conversion",
       ylab = c(soc_top_vs_ref = "Topsoil carbon vs native (%)", bs_top_vs_ref = "Base saturation vs native (points)",
                ph_top_vs_ref = "pH vs native")[[v]],
       main = c(soc_top_vs_ref = "Carbon, 0-30 cm", bs_top_vs_ref = "Base saturation, 0-30 cm",
                ph_top_vs_ref = "pH, 0-30 cm")[[v]])
  abline(h = 0, col = "grey60")
  for (u in names(cols)) for (s in sites) for (pf in unique(d$profile[d$chronosequence == s])) {
    e <- d[d$use == u & d$chronosequence == s & d$profile == pf, ]
    e <- rbind(data.frame(years = 0, val = 0), data.frame(years = e$years, val = e[[v]]))
    lines(e$years, e$val, col = adjustcolor(cols[[u]], 0.5), lty = if (u == "limed") 2 else 1)
  }
  if (v == "soc_top_vs_ref") legend("bottomleft", names(cols), col = cols, lwd = 2, lty = c(1, 1, 2), bty = "n")
}
par(op)
dev.off()

# the same runs without spin-up (PG_SPINUP=0 Rscript dev/m6_land_use.R), if any
spin0_text <- character(0)
if (file.exists("dev/output/m6_land_use_spin0.rds")) {
  r0 <- readRDS("dev/output/m6_land_use_spin0.rds")
  at_end <- function(p) { p <- p[p$years == max(p$years), ]; p$age0 <- p$age - p$years; p }
  n0 <- at_end(r0$path)
  n0 <- n0[n0$use == "native", ]
  m <- merge(at_end(r$path), at_end(r0$path), by = c("chronosequence", "age0", "use"))
  m <- m[m$use != "native", ]
  spin0_text <- c("", sprintf(paste0(
    "Without spin-up (forks started from the state of the long steps) the native fork drifts by at most %s ",
    "points of base saturation and %s %% of topsoil carbon, and the effects of the land uses (against the ",
    "native fork) change by at most %s points of base saturation and %s %% of carbon: since biocycling and ",
    "leaching are one step with the saturation inside it (design section 4.6), the long steps are converged. ",
    "Before that, the base saturation of the oldest Honcut profile rose 45 points in the first 100 years."),
    fmt(max(abs(n0$bs_top_change)), 1), fmt(max(abs(n0$soc_top_change)), 1),
    fmt(max(abs(m$bs_top_vs_ref.x - m$bs_top_vs_ref.y)), 1), fmt(max(abs(m$soc_top_vs_ref.x - m$soc_top_vs_ref.y)), 1)))
}

lines <- c(
  "# M6 — Land-use counterfactuals",
  "",
  sprintf(paste0("Generated by `dev/m6_land_use.R` and `dev/m6_summarise_land_use.R`. Every observed ",
                 "profile of the four chronosequences is simulated under its native vegetation to its age ",
                 "(M4 rates, the set-up of `dev/m6_validate.R`; cb = %g, kb = %g, kk = %g), then for %g years ",
                 "under each land use (`pg_counterfactual()`, yearly steps): `native`, `cropland`, `pasture` ",
                 "and `limed` (cropland with %g molc m-2 yr-1 of lime, about 2.5 t CaCO3 ha-1 every ten ",
                 "years). Presets of `pg_land_use()`; see `design/design.md`, section 6.5."),
          r$cb, r$kb, r$kk, r$horizon, r$lime),
  "",
  "Changes are relative to the `native` fork at the same time (topsoil: 0-30 cm).",
  "",
  sprintf("## After %g years, by profile", r$horizon),
  "",
  "SOC: change of the topsoil carbon stock (%); BS: change of base saturation (points); pH: change of pH.",
  "",
  md_table(wide),
  "",
  "## Means by chronosequence along the horizon",
  "",
  md_table(mean_md),
  "",
  sprintf("Half of the 100-year carbon loss under cropland is reached after %s years (median over profiles; range %s-%s).",
          fmt(stats::median(half$half, na.rm = TRUE), 0), fmt(min(half$half, na.rm = TRUE), 0),
          fmt(max(half$half, na.rm = TRUE), 0)),
  "",
  "![Land-use counterfactuals](figures/m6_land_use.png)",
  "",
  "## Bases removed over the horizon (molc m-2, mean over profiles)",
  "",
  md_table(bud_md),
  "",
  "## Classes",
  "",
  "WRB 2022 reference soil group, USDA order and the mollic horizon (soilKey) after the horizon, each land use against the native fork at the same time.",
  "",
  md_table(cls_md),
  "",
  if (!is.null(chg_md)) c(md_table(chg_md), "") else c("No profile changes class.", ""),
  "## The native fork",
  "",
  sprintf(paste0("Under native vegetation the soil keeps changing after conversion: over %g years the topsoil ",
                 "carbon changes by at most %s %% (young soils still accumulating), the base saturation by at ",
                 "most %s points and the pH by at most %s. The last %g years before conversion run with the ",
                 "yearly step of the forks (`spinup`, see `design/design.md`, section 6.5)."),
          r$horizon, fmt(max(abs(nd$soc_top_change)), 0), fmt(max(abs(nd$bs_top_change)), 1),
          fmt(max(abs(nd$ph_top_change)), 2), r$spinup),
  spin0_text,
  "",
  if (!is.null(drift_md)) c("Classes that change under native vegetation over the horizon:", "", md_table(drift_md), "")
)
writeLines(lines, "design/m6-land-use-results.md")
message("wrote design/m6-land-use-results.md")
