# M6: iron of the parent material, shared by dev/m6_bases.R,
# dev/m6_validate.R and dev/m6_calibrate.R.
#
# The terraces of a chronosequence are not all cut in the same alluvium: at
# Merced the Modesto, Riverbank and Turlock Lake deposits carry about 2 %
# total Fe, the post-Modesto and China Hat ones 3-5 %. Iron is nearly
# immobile, so the measured total Fe of each profile stands for the iron its
# parent material brought. It is split in four parts, which add up to it:
#   fe0  inherited iron oxides (g kg-1): the dithionite / total Fe ratio of
#        the youngest profiles (0-100 cm) times the total Fe;
#   yfe  labile iron (biotite, hornblende), released with the bulk primary
#        minerals: fe_yield x total Fe / 100 per kg of them;
#   fg0  fast iron (volcanic glass, olivine, pyroxene; g kg-1): a share
#        `fast` of the iron not inherited as oxides, released at rfg times
#        the weathering rate of the bulk primary minerals;
#   fp0  resistant iron (magnetite, ilmenite; g kg-1), the rest, released at
#        rfe times that rate.
# The total Fe is thickness-weighted over each profile (0-100 cm, the depth of
# the inherited oxide ratio) and averaged over the profiles of each age (the
# chronosequence mean where an age has none). Deeper, the profiles often reach
# other deposits: at Cowlitz River the 60 ka profile ends in a sand with 7 %
# total Fe (145-250 cm) that made its parent material richer than its soil.
# Honcut has no bulk total Fe, but the total Fe of its silt and clay
# (< 50 um, XRF): fine_fe_total() estimates the bulk total Fe of each horizon
# from it and the sand content. Chronosequences with neither keep one parent
# material: fe0 is the dithionite Fe of the youngest profiles, yfe the
# package default and no fast or resistant iron.
#
# How the iron is held depends on the parent material (`parent_material` of
# usgs1590_profiles): only volcanic rocks ("igneous extrusive", the Cowlitz
# River drift) carry glass and the mafic minerals that release their iron
# fast. FE_IRON holds the settings fitted in dev/m6_calibrate.R: `default`
# on Merced and Ventura (granitic and sedimentary), `igneous extrusive` on
# Cowlitz River, the only volcanic chronosequence with dithionite Fe, and
# `Honcut` on Honcut, whose alluvium is recorded as sedimentary but whose
# silt and clay carry 7-8 % Fe against 4 % at Merced and Ventura: a mafic
# source, with more iron in silicates that weather. A setting named after a
# chronosequence comes before one named after its parent material. `fmo`,
# the share of the iron oxides that moves with the mobilised clay, is one
# value for all parent materials, fitted on Merced and Ventura.
FE_IRON <- list(
  default = c(fe_yield = 0, fast = 0, rfg = 10, rfe = 0.05, fmo = 0.35),
  "igneous extrusive" = c(fe_yield = 0, fast = 0.3, rfg = 5, rfe = 0.07, fmo = 0.35),
  Honcut = c(fe_yield = 0, fast = 0.1, rfg = 5, rfe = 0.2, fmo = 0.35)
)
iron_set <- function(pr) {
  for (m in c(pr$chronosequence[1], pr$parent_material[1])) {
    if (!is.null(m) && m %in% names(FE_IRON)) return(FE_IRON[[m]])
  }
  FE_IRON$default
}

# Bulk total Fe (%) of the horizons that have none, from the total Fe of
# their silt and clay (< 50 um, XRF) in the data release: fine Fe x (silt +
# clay + k x sand) / 100, with k the ratio of the Fe of the sand to that of
# the silt and clay, the median over the Merced horizons that have both bulk
# and fine-fraction Fe (Merced is the other alluvium from the Sierra Nevada).
# The sand of the oldest profiles has partly weathered to clay, so their
# total Fe is slightly overestimated. NA where the fraction was not analysed.
fine_fe_total <- local({
  fine <- NULL
  k <- NULL
  function(hz_obs) {
    if (is.null(fine)) {
      d <- utils::read.csv("data-raw/usgs-bulletin-1590/1590_dataset.csv", check.names = FALSE)
      d$profile_id <- paste(d$pro_chrono_name, d$site_name, d$pro_name, sep = "|")
      f <- d[!is.na(d$frc_maj_fe) & d$frc_property %in% "silt+clay", ]
      fine <<- stats::aggregate(frc_maj_fe ~ profile_id + lyr_top, f, mean)
      b <- unique(d[!is.na(d$lyr_maj_fe) & d$pro_chrono_name %in% "Merced" & d$lyr_sand_tot_psa > 10,
                    c("profile_id", "lyr_top", "lyr_maj_fe", "lyr_sand_tot_psa")])
      m <- merge(b, fine)
      s <- m$lyr_sand_tot_psa / 100
      k <<- stats::median((m$lyr_maj_fe - (1 - s) * m$frc_maj_fe) / (s * m$frc_maj_fe))
    }
    i <- match(paste(hz_obs$profile_id, hz_obs$top), paste(fine$profile_id, fine$lyr_top))
    est <- fine$frc_maj_fe[i] * (100 - hz_obs$sand_pct + k * hz_obs$sand_pct) / 100
    ifelse(is.na(hz_obs$fe_total), est, hz_obs$fe_total)
  }
})

parent_iron <- function(pr, hz_obs, ages, primary, set = iron_set(pr)) {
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
  fet_p <- per_profile("fe_total", 100)
  if (!length(fet_p)) {
    hz_obs$fe_total <- fine_fe_total(hz_obs)
    fet_p <- per_profile("fe_total", 100)
  }
  young <- min(pr$age)
  if (!length(fet_p)) {
    return(data.frame(age = ages, fe_total = NA, fe0 = fed[[as.character(young)]],
                      yfe = pg_param_table()$default[pg_param_table()$name == "yfe"], fg0 = 0, fp0 = 0,
                      rfg = set[["rfg"]], rfe = set[["rfe"]], fmo = set[["fmo"]]))
  }
  fet <- by_age(fet_p)
  fe_total <- as.numeric(ifelse(as.character(ages) %in% names(fet), fet[as.character(ages)], mean(fet_p)))
  ratio <- fed[[as.character(young)]] / (10 * fe_total[ages == young])
  fe0 <- ratio * 10 * fe_total
  yfe <- set[["fe_yield"]] * fe_total / 100
  fg0 <- set[["fast"]] * (10 * fe_total - fe0)
  # g kg-1: the labile iron is yfe x primary (kg m-3) / 1.4
  data.frame(age = ages, fe_total = fe_total, fe0 = fe0, yfe = yfe, fg0 = fg0,
             fp0 = pmax(10 * fe_total - fe0 - fg0 - yfe * primary / 1.4, 0),
             rfg = set[["rfg"]], rfe = set[["rfe"]], fmo = set[["fmo"]])
}

# Initial iron of a batch from parent_iron(): inherited oxides Fo, the
# resistant iron Fp and the fast iron Fg (kg m-3).
iron_state <- function(state, pis) {
  col <- function(x) state$Cl * 0 + torch::torch_tensor(x * 1.4, dtype = torch::torch_float64())$unsqueeze(2)
  state$Fo <- col(pis$fe0)
  state$Fp <- col(pis$fp0)
  state$Fg <- col(pis$fg0)
  state
}

# Dithionite Fe simulated at the observed horizons of a chronosequence, for
# several iron settings at once (one batch member per age and setting;
# `sets` a data.frame with columns fe_yield, fast, rfg, rfe and fmo); all
# processes, as in the full M6 scenario. Iron oxides do not depend on the
# base-cation parameters. Returns one row per observed horizon and setting.
simulate_iron <- function(name, sets, grid = pg_grid(3, 0.05)) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat, PREC_CV[[name]])))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  vals$kk <- 1e-6
  ages <- sort(unique(pr$age))
  sets$set <- seq_len(nrow(sets))
  B <- length(ages) * nrow(sets)
  pis <- do.call(rbind, lapply(sets$set, function(k) {
    cbind(set = k, parent_iron(pr, hz_obs, ages, fit$initial$primary[1],
                               unlist(sets[k, c("fe_yield", "fast", "rfg", "rfe", "fmo")])))
  }))
  vals$yfe <- pis$yfe
  vals$rfe <- pis$rfe
  vals$rfg <- pis$rfg
  vals$fmo <- pis$fmo
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = B)
  state <- iron_state(state, pis)
  sim <- pg_simulate(do.call(pg_params, c(vals, list(B = B))), grid, years = pis$age, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, B = B), state = state,
                     processes = c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite",
                                   "illuviation", "leaching", "bioturbation"))
  hs <- pg_as_horizons(sim, spc = FALSE)
  i <- match(hs$id, sprintf("p%03d", seq_len(B)))
  hs$age <- pis$age[i]
  hs$set <- pis$set[i]
  obs <- merge(hz_obs, pr[, c("profile_id", "age")])
  obs <- obs[obs$top < 300 & !is.na(obs$fe_dith), ]
  do.call(rbind, lapply(sets$set, function(k) {
    s <- vapply(seq_len(nrow(obs)), function(j) {
      l <- hs[hs$set == k & hs$age == obs$age[j] & hs$bottom > obs$top[j] &
                hs$top < min(obs$bottom[j], 300), ]
      w <- pmin(l$bottom, obs$bottom[j]) - pmax(l$top, obs$top[j])
      10 * sum(l$fe_dcb_pct * w) / sum(w)
    }, numeric(1))
    data.frame(chronosequence = name, set = k, fe_yield = sets$fe_yield[k], fast = sets$fast[k],
               rfg = sets$rfg[k], rfe = sets$rfe[k], fmo = sets$fmo[k],
               age = obs$age, profile_id = obs$profile_id, obs = obs$fe_dith, sim = s)
  }))
}
