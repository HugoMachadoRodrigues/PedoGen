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
# scans in dev/m6_calibrate.R override these through environment variables
env_num <- function(v, default) { x <- Sys.getenv(v); if (nzchar(x)) as.numeric(x) else default }
# Ventura: calcium dust onto the coastal terraces, the source of its calcic
# horizons (Ventura is the only chronosequence with them: 12 horizons
# designated "ca", pH 7.5-8.6, at 60-311 cm in the 2 and 80 kyr profiles).
# Scanned on the validation (0.02-1): 0.1 puts calcite at 80-120 cm at
# 2 kyr and from 90 cm at 80 kyr, as measured; the horizons it makes
# calcareous without the "ca" suffix have measured pH 7.9-8.7 but one (V4,
# 40 kyr). Ventura pH RMSE 1.01 to 0.66 (r 0.22 to 0.52). Like Cowlitz River,
# a setting fitted on one chronosequence.
BASE_DEP["Ventura"] <- env_num("PG_BDEP_VENTURA", 0.1)
SODIUM_DEP <- env_num("PG_NDEP", 0)
base_deposition <- function(name) if (name %in% names(BASE_DEP)) BASE_DEP[[name]] else 0
# Ventura: sea-salt sodium with the calcium. Its calcic horizons are also
# sodic (exchangeable Na 15-22 % of the CEC in V8, 80 kyr); without a
# supply the water and the calcium take the sodium out and Ventura ends at
# 0 %. Scanned on the validation (0.005-0.6 with s_na = 300): 0.08 molc m-2
# yr-1 (18 kg Na ha-1 yr-1, within coastal sea-salt deposition) gives
# exchangeable Na 10.0 % against 10.9 % (r 0.64) when sodium salts shared
# the calcite limit; with their own (c_na = 1.5) 8.9 % (r 0.66), and the
# calcite stays in the "ca" horizons. Merced, inland, gets none: there even
# 0.002 doubles the error.
SODIUM_DEP_VENTURA <- env_num("PG_NDEP_VENTURA", 0.08)
sodium_deposition <- function(name) if (name == "Ventura") SODIUM_DEP_VENTURA else SODIUM_DEP
SODIUM_MOBILITY <- env_num("PG_SNA", NA) # NA: the package default
SODIUM_WATER <- env_num("PG_CNA", NA)

# Sodium share of the bases released by weathering (f_na): Na / (Na + K +
# 2 Ca + 2 Mg) in molc of the total analyses of the chronosequence's
# horizons (median). Merced 0.35 (granitic alluvium), Ventura 0.29, Cowlitz
# River 0.23; Honcut has no total analyses and keeps the default 0.2.
sodium_share <- function(hz_obs) {
  m <- with(hz_obs, na_total / 22.99 / (na_total / 22.99 + k_total / 39.10 +
                                          2 * ca_total / 40.08 + 2 * mg_total / 24.31))
  if (all(is.na(m))) 0.2 else stats::median(m, na.rm = TRUE)
}
# Exchangeable sodium inherited from the alluvium: the mean exchangeable
# sodium percentage of the youngest profiles' horizons (non-sodic, < 15 %),
# as a fraction of the initial CEC; 0 where not measured (Cowlitz River,
# Honcut). Merced 8.5 % (200 yr), Ventura 5.3 % (700 yr). The measured ESP
# stays at 3-6 % from the youngest to the oldest terraces, a stock the dry
# sites keep, not a supply: sodium deposition (ndep) piles up where the
# water stops and makes ESP peaks the profiles do not have.
sodium_initial <- function(pr, hz_obs) {
  young <- pr$profile_id[pr$age == min(pr$age)]
  h <- hz_obs[hz_obs$profile_id %in% young, ]
  e <- 100 * h$na_exch / h$cec_sum
  e <- e[!is.na(e) & e < 15]
  if (length(e)) mean(e) / 100 else 0
}
with_sodium <- function(state, params, esp0) {
  state$Bx <- pg_cec(state, params)
  state$Na <- state$Bx * esp0
  state
}
# the chemistry of the exchange complex run with leaching: calcite and sodium
CHEM <- c("leaching", "carbonates", "sodium")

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
  vals$f_na <- sodium_share(hz_obs)
  vals$ndep <- sodium_deposition(name)
  if (!is.na(SODIUM_MOBILITY)) vals$s_na <- SODIUM_MOBILITY
  if (!is.na(SODIUM_WATER)) vals$c_na <- SODIUM_WATER
  ages <- sort(unique(pr$age))
  run <- expand.grid(age = ages, bdep = bdeps)
  B <- nrow(run)
  vals$bdep <- run$bdep
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = B)
  sim <- pg_simulate(do.call(pg_params, c(vals, list(B = B))), grid, years = run$age, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000, B = B),
                     state = state,
                     processes = c("carbon", "weathering", "kaolinisation", "gibbsite", "illuviation",
                                   "biocycling", CHEM, "bioturbation"))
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
