# M6: taxonomic trajectories of the four M4 chronosequences.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_trajectories.R "Merced"
# For one chronosequence: the simulated trajectory (M4 rates), the classes of
# the observed profiles (published taxon, Bt designation, and soilKey on the
# observed clay and carbon with the same assumptions as the simulation), and
# the sensitivity of the argic onset to the number of horizons.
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

# ---- assumptions shared by simulated and observed profiles ------------------
# Attributes the model does not simulate, the same for every profile of the
# chronosequence (recorded as user_assumed by pg_as_pedons()).
silt <- stats::median(hz_obs$silt_pct, na.rm = TRUE)
static <- list(
  silt_pct = silt,
  ph_h2o = 6,
  bs_pct = 60,
  cec_cmol = function(h) 0.5 * h$clay_pct + 2.5 * h$soc_pct,
  # clay films where illuviation has enriched a horizon in clay
  clay_films_amount = function(h) ifelse(h$clay_pct > 1.2 * h$clay_pct[1], "common", NA)
)
site <- list(soil_moisture_regime = "xeric",
             soil_temperature_regime = if (cs$mat >= 15) "thermic" else "mesic")

# ---- simulated trajectory ---------------------------------------------------
grid <- pg_grid(3, 0.05)
p1 <- do.call(pg_params, c(lapply(fit$params, function(x) x[1]), list(B = 1)))
forcing <- pg_forcing(temp = cs$mat, perc = 0.3)
state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1])
ages_grid <- 10^seq(2, log10(max(cs$ages) * 2), by = 0.125)
ages <- sort(unique(c(ages_grid, cs$ages)))
t0 <- Sys.time()
traj <- pg_trajectory(p1, grid, ages, forcing = forcing, state = state, steps = 200,
                      static = static, site = site, k = 5)
message(name, ": trajectory ", format(Sys.time() - t0))

# sensitivity of the argic onset to the number of horizons
sens <- do.call(rbind, lapply(3:7, function(k) {
  tr <- pg_trajectory(p1, grid, ages_grid, forcing = forcing, state = state, steps = 200,
                      systems = "wrb2022", diagnostics = "argic", static = static,
                      site = site, k = k)
  data.frame(k = k, argic_onset = if (any(tr$argic)) min(tr$age[tr$argic]) else NA)
}))

# ---- observed profiles ------------------------------------------------------
taxon <- tolower(pr$soil_taxon)
obs_rows <- lapply(seq_len(nrow(pr)), function(i) {
  h <- hz_obs[hz_obs$profile_id == pr$profile_id[i], ]
  h <- h[order(h$top), ]
  bt <- any(grepl("B", h$hzn) & grepl("t", sub("^[0-9]+", "", h$hzn)))
  h <- h[!is.na(h$clay_pct) & h$top < 300, ]
  # soilKey on the observed clay and carbon, with the simulation's assumptions
  # and no designations (as for a simulated profile); not with < 2 horizons
  cl <- if (nrow(h) >= 2L) {
    ht <- data.frame(id = pr$profile_id[i], horizon = seq_len(nrow(h)), top = h$top,
                     bottom = pmin(h$bottom, 300), clay_pct = h$clay_pct,
                     soc_pct = ifelse(is.na(h$oc_pct), 0, h$oc_pct), age = pr$age[i])
    pg_classify(ht, static = static, site = site)
  } else {
    data.frame(argic = NA, wrb2022_rsg = NA, usda_order = NA)
  }
  data.frame(profile = pr$profile[i], age = pr$age[i], soil_taxon = pr$soil_taxon[i],
             published_argillic = if (is.na(taxon[i])) NA else grepl("alfs?$|ults?$|argi", taxon[i]),
             bt_designation = bt, observed_argic = cl$argic, observed_wrb = cl$wrb2022_rsg,
             observed_usda = cl$usda_order)
})
observed <- do.call(rbind, obs_rows)
sim_at <- traj[match(observed$age, traj$age), ]
observed$simulated_argic <- sim_at$argic
observed$simulated_wrb <- sim_at$wrb2022_rsg
observed$simulated_usda <- sim_at$usda_order

dir.create("dev/output", showWarnings = FALSE)
saveRDS(list(name = name, trajectory = traj, sensitivity = sens, observed = observed,
             static = static, site = site, mat = cs$mat, map = cs$map),
        file.path("dev/output", paste0("m6_", gsub("[^A-Za-z]", "_", name), ".rds")))
message(name, ": done")
