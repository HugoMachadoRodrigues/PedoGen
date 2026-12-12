# M6: iron of the parent material, shared by dev/m6_bases.R,
# dev/m6_validate.R and dev/m6_calibrate_iron.R.
#
# The terraces of a chronosequence are not all cut in the same alluvium: at
# Merced the Modesto, Riverbank and Turlock Lake deposits carry about 2 %
# total Fe, the post-Modesto and China Hat ones 3-5 %. Iron is nearly
# immobile, so the measured total Fe of each profile stands for the iron its
# parent material brought. For each simulated age:
#   fe_total  total Fe (%), thickness-weighted over each profile (0-300 cm)
#             and averaged over the profiles of that age; the chronosequence
#             mean where an age has none;
#   fe0       inherited iron oxides (g kg-1): the dithionite / total Fe ratio
#             of the youngest profiles (0-100 cm) times fe_total;
#   yfe       iron kept as oxides per kg of weathered primary minerals:
#             fe_yield x fe_total / 100.
# Chronosequences without total Fe (Honcut) keep one parent material: fe0 is
# the dithionite Fe of the youngest profiles and yfe the package default.
FE_YIELD <- 0.4 # share of the parent-material total Fe in the weathered minerals (dev/m6_calibrate.R)

parent_iron <- function(pr, hz_obs, ages, fe_yield = FE_YIELD) {
  wmean <- function(x, top, bottom, zmax) {
    w <- pmin(bottom, zmax) - top
    sum(x * w) / sum(w)
  }
  per_profile <- function(col, zmax) {
    h <- hz_obs[!is.na(hz_obs[[col]]) & hz_obs$top < zmax, ]
    if (!nrow(h)) return(stats::setNames(numeric(0), character(0)))
    sapply(split(h, h$profile_id), function(x) wmean(x[[col]], x$top, x$bottom, zmax))
  }
  by_age <- function(v) {
    a <- pr$age[match(names(v), pr$profile_id)]
    tapply(v, a, mean)
  }
  fed <- by_age(per_profile("fe_dith", 100))
  fet_p <- per_profile("fe_total", 300)
  young <- min(pr$age)
  if (!length(fet_p)) {
    return(data.frame(age = ages, fe_total = NA, fe0 = fed[[as.character(young)]],
                      yfe = pg_param_table()$default[pg_param_table()$name == "yfe"]))
  }
  fet <- by_age(fet_p)
  fe_total <- ifelse(as.character(ages) %in% names(fet), fet[as.character(ages)], mean(fet_p))
  ratio <- fed[[as.character(young)]] / (10 * fe_total[ages == young])
  data.frame(age = ages, fe_total = as.numeric(fe_total), fe0 = as.numeric(ratio * 10 * fe_total),
             yfe = as.numeric(fe_yield * fe_total / 100))
}

# Dithionite Fe simulated at the observed horizons of a chronosequence, for
# several values of fe_yield at once (one batch member per age and value);
# all processes, as in the full M6 scenario. Iron oxides do not depend on
# the base-cation parameters. Returns one row per observed horizon and value.
simulate_iron <- function(name, fe_yields, grid = pg_grid(3, 0.05)) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat)))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  vals$kk <- 1e-6
  ages <- sort(unique(pr$age))
  B <- length(ages) * length(fe_yields)
  pis <- do.call(rbind, lapply(fe_yields, function(f) cbind(fe_yield = f, parent_iron(pr, hz_obs, ages, f))))
  vals$yfe <- pis$yfe
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = B)
  state$Fo <- state$Cl * 0 + torch::torch_tensor(pis$fe0 * 1.4, dtype = torch::torch_float64())$unsqueeze(2)
  sim <- pg_simulate(do.call(pg_params, c(vals, list(B = B))), grid, years = pis$age, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, B = B), state = state,
                     processes = c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite",
                                   "illuviation", "leaching", "bioturbation"))
  hs <- pg_as_horizons(sim, spc = FALSE)
  i <- match(hs$id, sprintf("p%03d", seq_len(B)))
  hs$age <- pis$age[i]
  hs$fe_yield <- pis$fe_yield[i]
  obs <- merge(hz_obs, pr[, c("profile_id", "age")])
  obs <- obs[obs$top < 300 & !is.na(obs$fe_dith), ]
  do.call(rbind, lapply(fe_yields, function(f) {
    s <- vapply(seq_len(nrow(obs)), function(j) {
      l <- hs[hs$fe_yield == f & hs$age == obs$age[j] & hs$bottom > obs$top[j] &
                hs$top < min(obs$bottom[j], 300), ]
      w <- pmin(l$bottom, obs$bottom[j]) - pmax(l$top, obs$top[j])
      10 * sum(l$fe_dcb_pct * w) / sum(w)
    }, numeric(1))
    data.frame(chronosequence = name, fe_yield = f, age = obs$age, obs = obs$fe_dith, sim = s)
  }))
}
