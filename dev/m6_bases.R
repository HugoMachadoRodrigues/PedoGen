# M6, base-cation leaching: Alfisol-to-Ultisol trajectories.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_bases.R "Honcut"         # leaching only
#   Rscript dev/m6_bases.R "Honcut" 1e-4    # with biocycling, kb = 1e-4 yr-1
#   Rscript dev/m6_bases.R "Honcut" 1e-4 1e-6  # and clay minerals and iron oxides:
#                                              # kaolinisation (kk = 1e-6 yr-1),
#                                              # gibbsite and iron oxides (parent
#                                              # iron from dev/m6_iron.R)
# For one chronosequence and each value of `cb` on a grid: the classes of
# the simulated profile at the ages of the observed profiles, and a dense
# trajectory. M4 rates; percolation from climate (Turc) drives leaching,
# and kd is rescaled so that illuviation is exactly the M4 one
# (mobilisation is kd * perc / q_ref).
args <- commandArgs(trailingOnly = TRUE)
name <- args[1]
arg_num <- function(i) if (length(args) >= i && args[i] != "NA") as.numeric(args[i]) else NA
kb <- arg_num(2) # biocycling rate (yr-1), NA: no biocycling
kk <- arg_num(3) # kaolinisation rate (yr-1), NA: no kaolinisation
# PG_BTAG: a suffix for scans of a setting given by an environment variable
# (e.g. PG_BDEP_COWLITZ, dev/m6_kb.R)
tag <- paste0("m6b", if (!is.na(kb)) sprintf("c%g", kb), if (!is.na(kk)) sprintf("k%g", kk), Sys.getenv("PG_BTAG"), "_")
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2)
options(soilKey.warn_unrecognised = FALSE)
source("dev/m4_prepare.R")
source("dev/m6_deposition.R")

fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
cs <- prepare_chrono(name)
pr <- cs$profiles
hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]

perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat, PREC_CV[[name]])))
vals <- lapply(fit$params, function(x) x[1])
vals$kd <- vals$kd * 0.3 / perc # same illuviation as M4 (fitted with perc = 0.3)
vals$bdep <- base_deposition(name)
vals$f_na <- sodium_share(hz_obs)
vals$ndep <- sodium_deposition(name)
vals$zb_zr <- root_uptake(name)
if (!is.na(SODIUM_MOBILITY)) vals$s_na <- SODIUM_MOBILITY
if (!is.na(SODIUM_WATER)) vals$c_na <- SODIUM_WATER
if (!is.na(kb)) vals$kb <- kb
if (!is.na(kk)) vals$kk <- kk

# assumptions: as in dev/m6_trajectories.R, but CEC, base saturation, pH,
# exchangeable Al and the sum of bases are now simulated
static <- list(
  silt_pct = stats::median(hz_obs$silt_pct, na.rm = TRUE),
  clay_films_amount = function(h) ifelse(h$clay_pct > 1.2 * h$clay_pct[1], "common", NA)
)
site <- list(soil_moisture_regime = "xeric",
             soil_temperature_regime = if (cs$mat >= 15) "thermic" else "mesic")

grid <- pg_grid(3, 0.05)
forcing <- pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000, prec_cv = prec_variability(name))
state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1])
minerals <- !is.na(kk)
# observed dithionite Fe (mg g-1 = g kg-1), thickness-weighted over 0-100 cm
fe_obs <- local({
  h <- hz_obs[!is.na(hz_obs$fe_dith) & hz_obs$top < 100, ]
  h$w <- pmin(h$bottom, 100) - h$top
  a <- sapply(split(h, h$profile_id), function(x) sum(x$fe_dith * x$w) / sum(x$w))
  data.frame(profile_id = names(a), fe_obs = as.numeric(a))
})
fe_obs <- merge(fe_obs, pr[, c("profile_id", "profile", "age")])
if (minerals) {
  # iron of the parent material (dev/m6_iron.R): one per observed age for the
  # iron oxides at those ages, their mean for the trajectories
  source("dev/m6_iron.R")
  fe_parent <- parent_iron(pr, hz_obs, sort(unique(pr$age)), fit$initial$primary[1])
  vals$yfe <- mean(fe_parent$yfe)
  vals$rfe <- fe_parent$rfe[1]
  vals$rfg <- fe_parent$rfg[1]
  vals$fmo <- fe_parent$fmo[1]
  state$Fo <- state$Cl * 0 + mean(fe_parent$fe0) * 1.4 # g kg-1 x 1400 kg m-3 / 1000
  state$Fp <- state$Cl * 0 + mean(fe_parent$fp0) * 1.4
  state$Fg <- state$Cl * 0 + mean(fe_parent$fg0) * 1.4
}
state <- with_sodium(state, do.call(pg_params, c(vals, list(B = 1))), sodium_initial(pr, hz_obs))
procs <- c("carbon", "weathering", if (minerals) c("iron_oxides", "kaolinisation", "gibbsite"),
           "illuviation", if (!is.na(kb)) "biocycling", CHEM, "bioturbation")
cb_grid <- 10^seq(-3, 0.5, by = 0.25)
obs_ages <- sort(unique(pr$age))

t0 <- Sys.time()
scan <- do.call(rbind, lapply(cb_grid, function(cb) {
  p1 <- do.call(pg_params, c(utils::modifyList(vals, list(cb = cb, bdep = base_deposition(name, cb), ndep = sodium_deposition(name, cb))), list(B = 1)))
  tr <- pg_trajectory(p1, grid, obs_ages, forcing = forcing, state = state, steps = 200,
                      processes = procs, systems = "usda", diagnostics = "argic",
                      static = static, site = site, k = 5)
  data.frame(cb = cb, age = tr$age, usda_order = tr$usda_order, usda = tr$usda, argic = tr$argic)
}))
message(name, ": scan ", format(Sys.time() - t0))

# simulated iron oxides at the observed ages (independent of cb)
fe_sim <- NULL
if (minerals) {
  A <- length(obs_ages)
  pA <- do.call(pg_params, c(utils::modifyList(vals, list(yfe = fe_parent$yfe)), list(B = A)))
  stA <- lapply(state, function(x) x$expand(c(A, grid$n))$contiguous())
  stA <- iron_state(stA, fe_parent)
  stA <- with_sodium(stA, pA, sodium_initial(pr, hz_obs))
  simA <- pg_simulate(pA, grid, years = obs_ages, steps = 200,
                      forcing = pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000, prec_cv = prec_variability(name), B = A), state = stA,
                      processes = procs)
  hA <- pg_as_horizons(simA, spc = FALSE)
  hA <- hA[hA$top < 100, ]
  fe_sim <- data.frame(age = obs_ages,
                       fe_sim = as.numeric(tapply(10 * hA$fe_dcb_pct, hA$id, mean)),
                       hue_sim = tapply(hA$munsell_hue_moist, hA$id, function(x) names(which.max(table(x)))),
                       kaolinite_sim = as.numeric(tapply(hA$kaolinite_pct, hA$id, mean)),
                       gibbsite_sim = as.numeric(tapply(hA$gibbsite_pct, hA$id, mean)))
  fe_obs <- merge(fe_obs, fe_sim, by = "age")
}

# dense trajectory and base-saturation profiles for every cb (for the figure
# and the summary; the chosen cb is decided across sites in m6_summarise_bases.R)
ages_grid <- 10^seq(2, log10(max(cs$ages) * 2), by = 0.125)
# PG_NO_DENSE skips them (scans of kb, dev/m6_kb.R)
dense <- if (nzchar(Sys.getenv("PG_NO_DENSE"))) NULL else lapply(cb_grid, function(cb) {
  p1 <- do.call(pg_params, c(utils::modifyList(vals, list(cb = cb, bdep = base_deposition(name, cb), ndep = sodium_deposition(name, cb))), list(B = 1)))
  tr <- pg_trajectory(p1, grid, ages_grid, forcing = forcing, state = state, steps = 200,
                      processes = procs, systems = c("wrb2022", "usda"), diagnostics = "argic",
                      static = static, site = site, k = 5)
  sim <- pg_simulate(p1, grid, years = max(cs$ages), steps = 200, forcing = forcing,
                     state = state, processes = procs)
  hz <- pg_as_horizons(sim, spc = FALSE)
  list(cb = cb, trajectory = as.data.frame(tr),
       bs_profile = hz[, intersect(c("top", "bottom", "clay_pct", "cec_cmol", "bs_pct", "ph_h2o",
                                     "al_cmol", "kaolinite_frac", "gibbsite_pct", "fe_dcb_pct",
                                     "munsell_hue_moist", "caco3_pct", "esp_pct"), names(hz))])
})
message(name, ": dense ", format(Sys.time() - t0))

# base saturation error at the observed horizons for every cb: ties between
# cb values that classify as many profiles right are broken on it
# (dev/m6_summarise_bases.R)
bs_obs <- merge(hz_obs, pr[, c("profile_id", "age")])
bs_obs <- bs_obs[!is.na(bs_obs$bs_sum_pct) & bs_obs$top < 300, ]
bs_scan <- NULL
if (nrow(bs_obs)) {
  run <- expand.grid(age = obs_ages, cb = cb_grid)
  B <- nrow(run)
  vB <- utils::modifyList(vals, list(cb = run$cb, bdep = vapply(run$cb, function(cb) base_deposition(name, cb), 1),
                                   ndep = vapply(run$cb, function(cb) sodium_deposition(name, cb), 1)))
  stB <- lapply(state, function(x) x$expand(c(B, grid$n))$contiguous())
  simB <- pg_simulate(do.call(pg_params, c(vB, list(B = B))), grid, years = run$age, steps = 200,
                      forcing = pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000,
                                           prec_cv = prec_variability(name), B = B),
                      state = stB, processes = procs)
  hB <- pg_as_horizons(simB, spc = FALSE)
  i <- match(hB$id, sprintf("p%03d", seq_len(B)))
  hB$age <- run$age[i]
  hB$k <- match(run$cb[i], cb_grid)
  bs_scan <- do.call(rbind, lapply(seq_along(cb_grid), function(k) {
    s <- vapply(seq_len(nrow(bs_obs)), function(j) {
      l <- hB[hB$k == k & hB$age == bs_obs$age[j] & hB$bottom > bs_obs$top[j] & hB$top < min(bs_obs$bottom[j], 300), ]
      w <- pmin(l$bottom, bs_obs$bottom[j]) - pmax(l$top, bs_obs$top[j])
      sum(l$bs_pct * w) / sum(w)
    }, numeric(1))
    data.frame(cb = cb_grid[k], n = nrow(bs_obs), rmse = sqrt(mean((s - bs_obs$bs_sum_pct)^2)))
  }))
  message(name, ": base saturation ", format(Sys.time() - t0))
}

taxon <- tolower(pr$soil_taxon)
published_order <- ifelse(is.na(taxon), NA,
  ifelse(grepl("ults?$", taxon), "Ultisols",
  ifelse(grepl("alfs?$", taxon), "Alfisols",
  ifelse(grepl("olls?$", taxon), "Mollisols",
  ifelse(grepl("epts?$", taxon), "Inceptisols",
  ifelse(grepl("ents?$", taxon), "Entisols", NA))))))
observed <- data.frame(profile = pr$profile, age = pr$age, soil_taxon = pr$soil_taxon,
                       published_order = published_order)

saveRDS(list(name = name, kb = kb, kk = kk, perc = perc, fe = fe_obs, mat = cs$mat, map = cs$map, cb_grid = cb_grid,
             scan = scan, dense = dense, observed = observed, bs_scan = bs_scan),
        file.path("dev/output", paste0(tag, gsub("[^A-Za-z]", "_", name), ".rds")))
message(name, ": done")
