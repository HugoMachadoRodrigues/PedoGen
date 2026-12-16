# M6: land-use counterfactuals on the four chronosequences.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_land_use.R [cb] [kb] [kk] [horizon]
# defaults: the chosen scenario with biocycling and clay minerals (cb and
# kb of dev/m6_deposition.R, kk = 1e-6) and a horizon of 100 yr.
# Every observed profile of a chronosequence is simulated under its native
# vegetation to its age, with the set-up of dev/m6_validate.R (M4 rates,
# Turc percolation, kd rescaled, deposition, sodium, parent iron), then
# continued under four land uses (pg_counterfactual()): native, cropland,
# pasture and limed cropland, with the presets of pg_land_use() (published
# central values). The cropland is then run again with N_DRAWS settings drawn
# within their published ranges (pg_land_use_draws(), Latin hypercube), which
# carries their uncertainty to the change of topsoil carbon, base saturation
# and pH. Reports these changes and the classes before and after.
args <- commandArgs(trailingOnly = TRUE)
arg_num <- function(i, d) if (length(args) >= i && args[i] != "NA") as.numeric(args[i]) else d
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2)
options(soilKey.warn_unrecognised = FALSE)
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
source("dev/m6_deposition.R")
cb <- arg_num(1, CB_CHOSEN)
kb <- arg_num(2, BIO_KB)
kk <- arg_num(3, 1e-6)
horizon <- arg_num(4, 100)
# PG_SPINUP: years before conversion run with yearly steps (default 500);
# PG_SPINUP=0 writes dev/output/m6_land_use_spin0.rds (drift check)
SPIN <- if (nzchar(Sys.getenv("PG_SPINUP"))) as.numeric(Sys.getenv("PG_SPINUP")) else 500

sites <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
grid <- pg_grid(3, 0.05)
LIME <- 0.5 # molc m-2 yr-1: about 2.5 t CaCO3 ha-1 every 10 years
uses <- list(native = pg_land_use("native"), cropland = pg_land_use("cropland"),
             pasture = pg_land_use("pasture"),
             limed = pg_land_use("cropland", lime = LIME, name = "limed"))
N_DRAWS <- as.integer(if (nzchar(Sys.getenv("PG_DRAWS"))) Sys.getenv("PG_DRAWS") else 20)
draws <- c(list(native = pg_land_use("native")), pg_land_use_draws("cropland", N_DRAWS, seed = 2026))

run_site <- function(name) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat, PREC_CV[[name]])))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  vals$cb <- cb
  vals$bdep <- base_deposition(name, cb)
  vals$f_na <- sodium_share(hz_obs)
  vals$ndep <- sodium_deposition(name, cb)
  vals$zb_zr <- root_uptake(name)
  if (!is.na(SODIUM_MOBILITY)) vals$s_na <- SODIUM_MOBILITY
  if (!is.na(SODIUM_WATER)) vals$c_na <- SODIUM_WATER
  vals$kb <- kb
  vals$kk <- kk
  ages <- sort(unique(pr$age))
  A <- length(ages)
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = A)
  fe_parent <- parent_iron(pr, hz_obs, ages, fit$initial$primary[1])
  vals[c("yfe", "rfe", "rfg", "fmo")] <- fe_parent[c("yfe", "rfe", "rfg", "fmo")]
  state <- iron_state(state, fe_parent)
  pA <- do.call(pg_params, c(vals, list(B = A)))
  state <- with_sodium(state, pA, sodium_initial(pr, hz_obs), parent_calcite(name))
  procs <- c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite", "illuviation",
             "biocycling", CHEM, "bioturbation")
  forcing <- pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000,
                        prec_cv = prec_variability(name), B = A)
  cf <- pg_counterfactual(pA, grid, age = ages, land_use = uses, horizon = horizon,
                          forcing = forcing, state = state, processes = procs, steps = 200,
                          dt = 1, spinup = SPIN, record_every = 10)

  # topsoil properties along the horizon
  path <- do.call(rbind, lapply(seq_len(nrow(cf$sim$times)), function(i) {
    s <- summary(cf, time = i)
    s$years <- s$age - rep(ages, length(uses))
    s
  }))
  path$chronosequence <- name

  # classes at conversion and after the horizon under each land use
  static <- list(
    silt_pct = stats::median(hz_obs$silt_pct, na.rm = TRUE),
    clay_films_amount = function(h) ifelse(h$clay_pct > 1.2 * h$clay_pct[1], "common", NA)
  )
  site <- list(soil_moisture_regime = "xeric",
               soil_temperature_regime = if (cs$mat >= 15) "thermic" else "mesic")
  cls <- function(sim) {
    pg_classify(sim, systems = c("wrb2022", "usda"), diagnostics = c("argic", "mollic"),
                static = static, site = site, k = 5)
  }
  c0 <- cls(cf$native)
  c1 <- cls(cf$sim)
  classes <- data.frame(chronosequence = name, age = rep(ages, length(uses)),
                        use = cf$design$use,
                        wrb_before = rep(c0$wrb2022_rsg, length(uses)), wrb_after = c1$wrb2022_rsg,
                        usda_before = rep(c0$usda_order, length(uses)), usda_after = c1$usda_order,
                        mollic_before = rep(c0$mollic, length(uses)), mollic_after = c1$mollic)
  budget <- data.frame(chronosequence = name, age = rep(ages, length(uses)), use = cf$design$use,
                       bases_exported = as.numeric(torch::as_array(cf$sim$bases_exported)),
                       bases_leached = as.numeric(torch::as_array(cf$sim$bases_leached)),
                       respired = as.numeric(torch::as_array(cf$sim$respired)))

  # cropland settings drawn within their published ranges (no classes)
  cd <- pg_counterfactual(pA, grid, age = ages, land_use = draws, horizon = horizon,
                          forcing = forcing, state = state, processes = procs, steps = 200,
                          dt = 1, spinup = SPIN, record_every = 10)
  spread <- do.call(rbind, lapply(seq_len(nrow(cd$sim$times)), function(i) {
    s <- summary(cd, time = i)
    s$years <- s$age - rep(ages, length(draws))
    s[s$use != "native", ]
  }))
  spread$chronosequence <- name
  list(path = path, classes = classes, budget = budget, spread = spread)
}

t0 <- Sys.time()
res <- lapply(sites, function(s) {
  r <- run_site(s)
  message(s, ": ", format(Sys.time() - t0))
  r
})
out <- list(cb = cb, kb = kb, kk = kk, horizon = horizon, lime = LIME, uses = uses, spinup = SPIN,
            draws = draws, ranges = pg_land_use_ranges(),
            spread = do.call(rbind, lapply(res, `[[`, "spread")),
            path = do.call(rbind, lapply(res, `[[`, "path")),
            classes = do.call(rbind, lapply(res, `[[`, "classes")),
            budget = do.call(rbind, lapply(res, `[[`, "budget")))
saveRDS(out, if (SPIN == 500) "dev/output/m6_land_use.rds" else sprintf("dev/output/m6_land_use_spin%g.rds", SPIN))
message("done: ", format(Sys.time() - t0))
