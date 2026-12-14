# M6: atmospheric deposition of base cations (`bdep`, molc m-2 yr-1), shared
# by dev/m6_bases.R and dev/m6_validate.R.
#
# Without it the only source of bases is weathering, which fades as the
# primary minerals run out: at Cowlitz River (801 mm percolation) the
# simulated base saturation fell to 3 % at 500 kyr and 0.4 % at 1.2 Myr,
# while the measured one stays at 30-40 % from 11 to 500 kyr and is 16 % at
# 1.2 Myr. Deposition holds a floor: where weathering no longer supplies
# bases, the base saturation tends to bdep / (perc cb). Cowlitz River lies
# about 150 km from the Pacific, under 1375 mm of rain carrying sea salt;
# 0.01 molc m-2 yr-1 (7 ueq L-1 of base cations in that rain) is fitted on its
# 58 horizons with base saturation (dev/m6_calibrate.R scans it). The other
# chronosequences keep none: Merced and Ventura are nearly saturated (1.5 and
# 14 mm percolation), so deposition cannot show there, and Honcut has no
# exchange data; a floor there would keep it from becoming an Ultisol. Like
# the volcanic iron setting, this rests on one chronosequence.
BASE_DEP <- c("Cowlitz River" = 0.01)
base_deposition <- function(name) if (name %in% names(BASE_DEP)) BASE_DEP[[name]] else 0

# Base saturation (%) simulated at the observed horizons of a chronosequence
# for several deposition rates at once (one batch member per age and rate),
# with the processes and rates of the full M6 scenario (cb = 0.1, kb = 0.01,
# kk = 1e-6; iron oxides left out, they do not touch the exchange complex).
# Returns one row per observed horizon with base saturation and rate.
simulate_bases <- function(name, bdeps, cb = 0.1, kb = 0.01, kk = 1e-6, grid = pg_grid(3, 0.05)) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat)))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  vals$cb <- cb
  vals$kb <- kb
  vals$kk <- kk
  ages <- sort(unique(pr$age))
  run <- expand.grid(age = ages, bdep = bdeps)
  B <- nrow(run)
  vals$bdep <- run$bdep
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = B)
  sim <- pg_simulate(do.call(pg_params, c(vals, list(B = B))), grid, years = run$age, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, B = B), state = state,
                     processes = c("carbon", "weathering", "kaolinisation", "gibbsite", "illuviation",
                                   "biocycling", "leaching", "bioturbation"))
  hs <- pg_as_horizons(sim, spc = FALSE)
  i <- match(hs$id, sprintf("p%03d", seq_len(B)))
  hs$age <- run$age[i]
  hs$bdep <- run$bdep[i]
  obs <- merge(hz_obs, pr[, c("profile_id", "age")])
  obs <- obs[obs$top < 300 & !is.na(obs$bs_sum_pct), ]
  do.call(rbind, lapply(bdeps, function(b) {
    s <- vapply(seq_len(nrow(obs)), function(j) {
      l <- hs[hs$bdep == b & hs$age == obs$age[j] & hs$bottom > obs$top[j] &
                hs$top < min(obs$bottom[j], 300), ]
      w <- pmin(l$bottom, obs$bottom[j]) - pmax(l$top, obs$top[j])
      sum(l$bs_pct * w) / sum(w)
    }, numeric(1))
    data.frame(chronosequence = name, bdep = b, age = obs$age, profile_id = obs$profile_id,
               obs = obs$bs_sum_pct, sim = s)
  }))
}
