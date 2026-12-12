# M6: iron of the parent material, shared by dev/m6_bases.R,
# dev/m6_validate.R and dev/m6_calibrate.R.
#
# The terraces of a chronosequence are not all cut in the same alluvium: at
# Merced the Modesto, Riverbank and Turlock Lake deposits carry about 2 %
# total Fe, the post-Modesto and China Hat ones 3-5 %. Iron is nearly
# immobile, so the measured total Fe of each profile stands for the iron its
# parent material brought. It is split in three parts, which add up to it:
#   fe0  inherited iron oxides (g kg-1): the dithionite / total Fe ratio of
#        the youngest profiles (0-100 cm) times the total Fe;
#   yfe  labile iron (glass, biotite, pyroxene), released with the bulk
#        primary minerals: fe_yield x total Fe / 100 per kg of them;
#   fp0  resistant iron (magnetite, ilmenite; g kg-1), the rest, released at
#        rfe times the weathering rate of the bulk primary minerals.
# The total Fe is thickness-weighted over each profile (0-300 cm) and averaged
# over the profiles of each age (the chronosequence mean where an age has
# none). Chronosequences without total Fe (Honcut) keep one parent material:
# fe0 is the dithionite Fe of the youngest profiles, yfe the package default
# and no resistant iron.
FE_YIELD <- 0.3 # labile share of the parent-material iron (dev/m6_calibrate.R)
FE_RFE <- 0.03 # relative weathering rate of the resistant iron (dev/m6_calibrate.R)

parent_iron <- function(pr, hz_obs, ages, primary, fe_yield = FE_YIELD) {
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
                      yfe = pg_param_table()$default[pg_param_table()$name == "yfe"], fp0 = 0))
  }
  fet <- by_age(fet_p)
  fe_total <- as.numeric(ifelse(as.character(ages) %in% names(fet), fet[as.character(ages)], mean(fet_p)))
  ratio <- fed[[as.character(young)]] / (10 * fe_total[ages == young])
  fe0 <- ratio * 10 * fe_total
  yfe <- fe_yield * fe_total / 100
  # g kg-1: the labile iron is yfe x primary (kg m-3) / 1.4
  data.frame(age = ages, fe_total = fe_total, fe0 = fe0, yfe = yfe,
             fp0 = pmax(10 * fe_total - fe0 - yfe * primary / 1.4, 0))
}

# Initial iron of a batch from parent_iron(): inherited oxides Fo and the
# resistant iron Fp (kg m-3).
iron_state <- function(state, pis) {
  col <- function(x) state$Cl * 0 + torch::torch_tensor(x * 1.4, dtype = torch::torch_float64())$unsqueeze(2)
  state$Fo <- col(pis$fe0)
  state$Fp <- col(pis$fp0)
  state
}

# Dithionite Fe simulated at the observed horizons of a chronosequence, for
# several pairs of fe_yield and rfe at once (one batch member per age and
# pair; `pairs` a data.frame with columns fe_yield and rfe); all processes,
# as in the full M6 scenario. Iron oxides do not depend on the base-cation
# parameters. Returns one row per observed horizon and pair.
simulate_iron <- function(name, pairs, grid = pg_grid(3, 0.05)) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat)))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  vals$kk <- 1e-6
  ages <- sort(unique(pr$age))
  pairs$pair <- seq_len(nrow(pairs))
  B <- length(ages) * nrow(pairs)
  pis <- do.call(rbind, lapply(pairs$pair, function(k) {
    cbind(pair = k, rfe = pairs$rfe[k],
          parent_iron(pr, hz_obs, ages, fit$initial$primary[1], pairs$fe_yield[k]))
  }))
  vals$yfe <- pis$yfe
  vals$rfe <- pis$rfe
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = B)
  state <- iron_state(state, pis)
  sim <- pg_simulate(do.call(pg_params, c(vals, list(B = B))), grid, years = pis$age, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, B = B), state = state,
                     processes = c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite",
                                   "illuviation", "leaching", "bioturbation"))
  hs <- pg_as_horizons(sim, spc = FALSE)
  i <- match(hs$id, sprintf("p%03d", seq_len(B)))
  hs$age <- pis$age[i]
  hs$pair <- pis$pair[i]
  obs <- merge(hz_obs, pr[, c("profile_id", "age")])
  obs <- obs[obs$top < 300 & !is.na(obs$fe_dith), ]
  do.call(rbind, lapply(pairs$pair, function(k) {
    s <- vapply(seq_len(nrow(obs)), function(j) {
      l <- hs[hs$pair == k & hs$age == obs$age[j] & hs$bottom > obs$top[j] &
                hs$top < min(obs$bottom[j], 300), ]
      w <- pmin(l$bottom, obs$bottom[j]) - pmax(l$top, obs$top[j])
      10 * sum(l$fe_dcb_pct * w) / sum(w)
    }, numeric(1))
    data.frame(chronosequence = name, fe_yield = pairs$fe_yield[k], rfe = pairs$rfe[k],
               age = obs$age, profile_id = obs$profile_id, obs = obs$fe_dith, sim = s)
  }))
}
