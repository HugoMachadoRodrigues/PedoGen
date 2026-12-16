# M6: rain chemistry against the distance to the Pacific, the basis of
# pg_deposition(). Writes dev/output/m6_deposition_fit.rds and
# design/figures/m6_deposition.png.
# Usage (from the package root): Rscript dev/m6_deposition_fit.R
#
# Volume-weighted mean concentrations (ueq L-1) of the NADP National Trends
# Network stations of Oregon, Washington and California, over the years that
# meet the network's completeness criteria (site pages of
# nadp.slh.wisc.edu, read 2026-12-15); d is the distance to the open Pacific
# (km, measured on the map), P the mean annual precipitation (cm). Montague
# (CA76) lies in a rain shadow, Joshua Tree (CA67) and Converse Flats (CA94)
# in or next to the desert, where dust carries calcium and the sea-salt
# gradient does not hold: they are left out of the fit.
rain <- utils::read.table(header = TRUE, text = "
station d Na Cl Mg Ca K P setting
OR02 36 34.76 39.80 7.53 2.55 0.88 159.1 coast
WA14 38 23.55 27.45 5.15 1.81 0.62 333.5 coast
CA45 50 14.92 17.28 3.36 1.68 0.51 87.3 coast
CA42 58 12.56 14.22 3.11 3.69 0.55 64.1 coast
CA66 65 10.03 11.66 2.24 1.81 0.51 32.9 coast
OR97 69 15.11 17.57 3.33 1.96 0.57 92.4 valley
CA94 112 7.44 8.11 1.89 4.87 0.40 49.9 desert
CA88 115 10.77 13.09 3.97 2.47 0.88 47.0 valley
WA98 136 9.19 10.79 2.00 1.62 0.55 159.6 inland
WA21 138 8.09 9.36 1.83 1.53 0.48 100.0 inland
OR98 141 13.88 15.74 3.11 1.91 0.53 181.1 inland
CA76 143 1.26 1.38 0.66 1.81 0.33 32.8 rainshadow
OR10 147 7.23 8.26 1.61 1.27 0.29 217.1 inland
WA99 151 6.78 8.11 1.49 1.32 0.37 147.5 inland
CA67 155 3.70 4.51 1.51 7.34 0.93 21.0 desert
CA99 210 2.85 3.08 0.81 1.75 0.28 116.9 inland
CA75 230 3.09 3.58 1.04 2.26 0.44 98.5 inland
CA96 230 1.33 1.49 0.41 1.16 0.15 116.5 inland
OR18 400 1.85 1.34 0.55 2.02 0.34 55.7 inland
WA24 520 2.37 1.85 1.04 3.57 0.70 52.5 inland
")
use <- !rain$setting %in% c("rainshadow", "desert")

fit_ion <- function(d, ion) {
  d$y <- d[[ion]]
  f <- stats::nls(log(y) ~ log(ci + cc * exp(-d / L)), data = d, start = list(ci = 2, cc = 40, L = 70),
                  algorithm = "port", lower = c(0.01, 0.1, 5), upper = c(20, 500, 1000))
  f
}
pred <- function(f, d) { p <- stats::coef(f); p[["ci"]] + p[["cc"]] * exp(-d / p[["L"]]) }
fits <- lapply(c(Na = "Na", Mg = "Mg", Cl = "Cl"), function(ion) fit_ion(rain[use, ], ion))
coefs <- do.call(rbind, lapply(names(fits), function(ion) {
  s <- summary(fits[[ion]])$coefficients
  data.frame(ion = ion, n = sum(use), inland = s["ci", 1], inland_se = s["ci", 2],
             coast = s["cc", 1], coast_se = s["cc", 2], L_km = s["L", 1], L_se = s["L", 2],
             resid_sd_log = stats::sd(stats::residuals(fits[[ion]])))
}))
# leave one station out: the error of the fitted relation at a station it
# did not see (log ratio of predicted to measured sodium)
loo <- vapply(which(use), function(i) {
  keep <- use
  keep[i] <- FALSE
  f <- fit_ion(rain[keep, ], "Na")
  log(pred(f, rain$d[i]) / rain$Na[i])
}, numeric(1))
background <- c(Ca = stats::median(rain$Ca[use]), K = stats::median(rain$K[use]))
ratios <- c(Cl_Na = stats::median(rain$Cl / rain$Na), Mg_Na_coast = stats::median((rain$Mg / rain$Na)[rain$d < 80]))

# the four chronosequences
devtools::load_all(quiet = TRUE)
source("dev/m4_prepare.R")
source("dev/m6_deposition.R")
sites <- data.frame(chronosequence = names(COAST_KM), coast_km = unname(COAST_KM), map_mm = unname(MAP_MM))
sites$map_check <- vapply(sites$chronosequence, function(s) prepare_chrono(s)$map, numeric(1))
stopifnot(isTRUE(all.equal(sites$map_mm, sites$map_check)))
dep <- pg_deposition(sites$map_mm, sites$coast_km)
sites$na_ueq <- 1000 * dep$ndep / (sites$map_mm / 1000)
sites$bases_ueq <- 1000 * dep$bdep / (sites$map_mm / 1000)
sites$bdep_rain <- dep$bdep
sites$ndep_rain <- dep$ndep
sites$bdep_model <- vapply(sites$chronosequence, base_deposition, numeric(1))
sites$ndep_model <- vapply(sites$chronosequence, sodium_deposition, numeric(1))
# the deposition of the previous version (fitted): Cowlitz River 0.015 at cb
# = 0.1, following cb (0.0084 at the chosen cb = 0.0562), Ventura 0.15 and
# 0.035, none elsewhere
sites$bdep_fitted_before <- c(0.015 * 0.0562 / 0.1, 0, 0, 0.15)
sites$ndep_fitted_before <- c(0, 0, 0, 0.035)
na_sd <- stats::sd(loo)

saveRDS(list(rain = rain, used = use, coefs = coefs, loo_log_ratio = loo, loo_sd = na_sd,
             background = background, ratios = ratios, sites = sites),
        "dev/output/m6_deposition_fit.rds")

grDevices::png("design/figures/m6_deposition.png", width = 1600, height = 700, res = 160)
op <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 1))
dd <- seq(0, 550, 2)
cols <- c(coast = "#1b6ca8", valley = "#1b6ca8", inland = "#1b6ca8", rainshadow = "#b23a48", desert = "#e08e0b")
for (ion in c("Na", "Mg")) {
  graphics::plot(rain$d, rain[[ion]], log = "y", pch = ifelse(use, 19, 1), col = cols[rain$setting],
                 xlab = "Distance to the open Pacific (km)", ylab = paste(ion, "in rain (ueq/L)"),
                 main = paste(ion, "in rain, NADP/NTN stations"), xlim = c(0, 550),
                 ylim = range(c(rain[[ion]], pred(fits[[ion]], 0))))
  graphics::lines(dd, pred(fits[[ion]], dd), lwd = 2)
  if (ion == "Na") {
    graphics::points(sites$coast_km, sites$na_ueq, pch = 17, col = "#2e7d32", cex = 1.3)
    graphics::text(sites$coast_km, sites$na_ueq, c("Cowlitz", "Honcut", "Merced", "Ventura"), pos = 4, cex = 0.7)
  }
  graphics::legend("topright", c("fitted stations", "rain shadow", "desert", if (ion == "Na") "chronosequences"),
                   pch = c(19, 1, 1, if (ion == "Na") 17), col = c("#1b6ca8", "#b23a48", "#e08e0b", if (ion == "Na") "#2e7d32"),
                   bty = "n", cex = 0.75)
}
graphics::par(op)
grDevices::dev.off()
print(coefs, digits = 3)
print(sites, digits = 3)
message(sprintf("LOO log-ratio SD %.2f (x%.2f)", na_sd, exp(na_sd)))
