# M6, base-cation leaching: Alfisol-to-Ultisol trajectories.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_bases.R "Honcut"
# For one chronosequence and each value of `cb` on a grid: the classes of
# the simulated profile at the ages of the observed profiles, and a dense
# trajectory. M4 rates; percolation from climate (Turc) drives leaching,
# and kd is rescaled so that illuviation is exactly the M4 one
# (mobilisation is kd * perc / q_ref).
args <- commandArgs(trailingOnly = TRUE)
name <- args[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2)
options(soilKey.warn_unrecognised = FALSE)
source("dev/m4_prepare.R")

fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
cs <- prepare_chrono(name)
pr <- cs$profiles
hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]

perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat)))
vals <- lapply(fit$params, function(x) x[1])
vals$kd <- vals$kd * 0.3 / perc # same illuviation as M4 (fitted with perc = 0.3)

# assumptions: as in dev/m6_trajectories.R, but CEC and base saturation are
# now simulated (the split of the exchange complex below is assumed)
static <- list(
  silt_pct = stats::median(hz_obs$silt_pct, na.rm = TRUE),
  ph_h2o = 6,
  clay_films_amount = function(h) ifelse(h$clay_pct > 1.2 * h$clay_pct[1], "common", NA),
  # WRB 2022 compares exchangeable bases with exchangeable Al: the simulated
  # sum of bases is reported as Ca, and the rest of the CEC as Al
  ca_cmol = function(h) h$cec_cmol * h$bs_pct / 100,
  mg_cmol = 0, k_cmol = 0, na_cmol = 0,
  al_cmol = function(h) h$cec_cmol * (1 - h$bs_pct / 100)
)
site <- list(soil_moisture_regime = "xeric",
             soil_temperature_regime = if (cs$mat >= 15) "thermic" else "mesic")

grid <- pg_grid(3, 0.05)
forcing <- pg_forcing(temp = cs$mat, perc = perc)
state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1])
procs <- c("carbon", "weathering", "illuviation", "leaching", "bioturbation")
cb_grid <- 10^seq(-3, 0.5, by = 0.25)
obs_ages <- sort(unique(pr$age))

t0 <- Sys.time()
scan <- do.call(rbind, lapply(cb_grid, function(cb) {
  p1 <- do.call(pg_params, c(utils::modifyList(vals, list(cb = cb)), list(B = 1)))
  tr <- pg_trajectory(p1, grid, obs_ages, forcing = forcing, state = state, steps = 200,
                      processes = procs, systems = "usda", diagnostics = "argic",
                      static = static, site = site, k = 5)
  data.frame(cb = cb, age = tr$age, usda_order = tr$usda_order, usda = tr$usda, argic = tr$argic)
}))
message(name, ": scan ", format(Sys.time() - t0))

# dense trajectory and base-saturation profiles for every cb (for the figure
# and the summary; the chosen cb is decided across sites in m6_summarise_bases.R)
ages_grid <- 10^seq(2, log10(max(cs$ages) * 2), by = 0.125)
dense <- lapply(cb_grid, function(cb) {
  p1 <- do.call(pg_params, c(utils::modifyList(vals, list(cb = cb)), list(B = 1)))
  tr <- pg_trajectory(p1, grid, ages_grid, forcing = forcing, state = state, steps = 200,
                      processes = procs, systems = c("wrb2022", "usda"), diagnostics = "argic",
                      static = static, site = site, k = 5)
  sim <- pg_simulate(p1, grid, years = max(cs$ages), steps = 200, forcing = forcing,
                     state = state, processes = procs)
  hz <- pg_as_horizons(sim, spc = FALSE)
  list(cb = cb, trajectory = as.data.frame(tr),
       bs_profile = hz[, c("top", "bottom", "clay_pct", "cec_cmol", "bs_pct")])
})
message(name, ": dense ", format(Sys.time() - t0))

taxon <- tolower(pr$soil_taxon)
published_order <- ifelse(is.na(taxon), NA,
  ifelse(grepl("ults?$", taxon), "Ultisols",
  ifelse(grepl("alfs?$", taxon), "Alfisols",
  ifelse(grepl("olls?$", taxon), "Mollisols",
  ifelse(grepl("epts?$", taxon), "Inceptisols",
  ifelse(grepl("ents?$", taxon), "Entisols", NA))))))
observed <- data.frame(profile = pr$profile, age = pr$age, soil_taxon = pr$soil_taxon,
                       published_order = published_order)

saveRDS(list(name = name, perc = perc, mat = cs$mat, map = cs$map, cb_grid = cb_grid,
             scan = scan, dense = dense, observed = observed),
        file.path("dev/output", paste0("m6b_", gsub("[^A-Za-z]", "_", name), ".rds")))
message(name, ": done")
