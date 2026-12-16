# M6: atmospheric deposition of base cations (`bdep`) and sodium (`ndep`,
# molc m-2 yr-1), shared by dev/m6_bases.R, dev/m6_validate.R and the other
# M6 scripts.
#
# Without it the only source of bases is weathering, which fades as the
# primary minerals run out: at Cowlitz River (801 mm percolation) the
# simulated base saturation fell to 3 % at 500 kyr and 0.4 % at 1.2 Myr,
# while the measured one stays at 30-40 % from 11 to 500 kyr and is 16 % at
# 1.2 Myr. Deposition holds a floor: where weathering no longer supplies
# bases, the base saturation tends to bdep / (perc cb).
#
# The deposition comes from the rainfall and the distance to the open coast
# (pg_deposition(): wet deposition fitted on 17 NADP/NTN stations of Oregon,
# Washington and California, dev/m6_deposition_fit.R), no longer from a fit
# on one chronosequence. Distances to the open Pacific measured on the map
# (km): Cowlitz River 104 (Long Beach peninsula), Honcut 190 (Golden Gate
# and Point Arena), Merced 136 (Monterey Bay), Ventura 8. Annual
# precipitation as in prepare_chrono().
# Cowlitz River: 0.0065 molc m-2 yr-1 of Ca, Mg and K in 1375 mm (4.7 ueq
# L-1); fitted on its base saturation and the orders it was 0.015 at cb = 0.1,
# 0.0084 at the chosen cb = 0.0562 (6.1 ueq L-1), 30 % more than the rain
# alone brings (the dry deposition is not in the NADP data).
# Ventura: the rain (0.0035), calcium dust onto the coastal terraces, and
# calcite inherited from the marine sandstone (parent_calcite()), the
# sources of its calcic horizons (12 horizons designated "ca", pH 7.5-8.6,
# at 60-311 cm in the 2 and 80 kyr profiles). Since 2026-12-16 the dust is
# the upper bound of the dust traps of southern California, 0.063 molc m-2
# yr-1 of calcium (4-30 g m-2 yr-1 of silt and clay with 5-20 % carbonate;
# Reheis and Kihl 1995), with the inherited calcite: 12 of the 12 "ca"
# horizons calcareous. Before, the dust was fitted at 0.15 without inherited
# calcite (11 of 12), which put 10-26 % CaCO3 in the 40-80 kyr Bt horizons
# whose total Ca (1.1-1.5 %) allows at most 3 % (dev/sci_ventura.R,
# design/design.md, section 4.8). PG_DUST_VENTURA=0.15 PG_CC0_VENTURA=0
# reproduces the M6 reports written before.
# Honcut and Merced: no base cations. The rain brings 0.0020 (Honcut, 570
# mm) and 0.0012 (Merced, 300 mm), but with the little water that percolates
# there (3.8 mm at Merced) the floor bdep / (perc cb) holds the base
# saturation near 100 %: Merced's 3 Myr terrace becomes saturated (base
# saturation RMSE 12.0 -> 22.6) and Honcut's 1.6 Myr Ultisols become
# Alfisols (published orders 24 -> 22), while the Honcut pH bias falls from
# -0.46 to -0.16. The leaching water of the model carries at most cb (56 ueq
# L-1) at full saturation at every site; where evapotranspiration
# concentrates the rain 20-80 times it should carry more. PG_BDEP_LIT=1 gives
# Honcut and Merced their deposition (the alternative scenario).
# Sodium: the rain at every site but Ventura (Cowlitz River 0.0141, Honcut
# 0.0024, Merced 0.0021). Ventura: sea salt 0.035 (8 kg Na ha-1 yr-1), fitted
# on its exchangeable sodium; the rain alone brings 0.012, sites within 10
# km of the coast receive 0.02-0.22 with the dry deposition of sea spray
# (literature, design/m6-science-fixes-results.md).
# scans override these through environment variables
env_num <- function(v, default) { x <- Sys.getenv(v); if (nzchar(x)) as.numeric(x) else default }
COAST_KM <- c("Cowlitz River" = 104, Honcut = 190, Merced = 136, Ventura = 8)
MAP_MM <- c("Cowlitz River" = 1375, Honcut = 570, Merced = 300, Ventura = 360)
RAIN_DEP <- local({
  d <- pg_deposition(MAP_MM, COAST_KM)
  rownames(d) <- names(COAST_KM)
  d
})
DUST_VENTURA <- env_num("PG_DUST_VENTURA", 0.063)
BASE_DEP <- c("Cowlitz River" = env_num("PG_BDEP_COWLITZ", RAIN_DEP["Cowlitz River", "bdep"]),
              Ventura = RAIN_DEP["Ventura", "bdep"] + DUST_VENTURA)
if (nzchar(Sys.getenv("PG_BDEP_LIT"))) BASE_DEP[c("Honcut", "Merced")] <- RAIN_DEP[c("Honcut", "Merced"), "bdep"]
base_deposition <- function(name, cb = NULL) if (name %in% names(BASE_DEP)) BASE_DEP[[name]] else 0
SODIUM_DEP_VENTURA <- env_num("PG_NDEP_VENTURA", 0.035)
sodium_deposition <- function(name, cb = NULL) {
  if (name == "Ventura") return(SODIUM_DEP_VENTURA)
  env_num("PG_NDEP", RAIN_DEP[name, "ndep"])
}
# Depth of the uptake of bases by roots, relative to zr (zb_zr, section 4.6
# of design.md). Honcut: the oldest profiles are under a "mixed
# oak-grassland" never cultivated, and the soils formed under a grass-oak
# savanna (Busacca, Singer and Verosub 1989, USGS Bulletin 1590-G, p. G42,
# G44); blue oak roots reach 24 m or more through fractured rock (Lewis and
# Burgy 1964, in Fryer 2007, FEIS). Merced: sites chosen in "relatively flat,
# grass-covered areas" (Harden 1987, Bulletin 1590-A, p. A1, A9). Bases are
# taken up to 1 m at Honcut (zb_zr = 1 / 0.3), at the depth of the water
# uptake elsewhere (dev/sci_roots.R). PG_ZB_HONCUT overrides (1: off).
ZB_ZR_HONCUT <- env_num("PG_ZB_HONCUT", 1 / 0.3)
root_uptake <- function(name) if (name == "Honcut") ZB_ZR_HONCUT else 1

# kept for the scripts that report it: the deposition no longer follows cb
BDEP_CB_REF <- 0.1
SODIUM_MOBILITY <- env_num("PG_SNA", NA) # NA: the package default
SODIUM_WATER <- env_num("PG_CNA", NA)
# Interannual variability of the annual precipitation (coefficient of
# variation), a climatic input like the mean: about 0.2 in the Pacific
# Northwest (Cowlitz River), 0.35 in the Sacramento and San Joaquin valleys
# (Honcut, Merced) and 0.45 on the southern California coast (Ventura). A wet
# year wets the soil deeper and carries the calcite and the sodium salts
# further down (pg_water_flux()), and percolates far more where the mean
# year barely exceeds evapotranspiration (pg_percolation(); Merced 1.5 mm
# with the mean year, 8.4 mm over variable years). Year by year, that
# overstates it: the soil carries a water deficit from a dry year into the
# next, so a wet year first refills it. The variability is damped by a
# factor scanned on the full scenario (1, 0.75, 0.5): at 1 the 3 Myr Merced
# terrace (China Hat) falls to 46 % base saturation against 61 % and becomes
# an Ultisol (published: Ultic Palexeralfs), 20 of 25 published orders; at
# 0.5 it is at 65 %, 24 of 25 as without variability. PG_CV sets the factor
# (0 turns the variability off).
PREC_CV <- c("Cowlitz River" = 0.2, "Honcut" = 0.35, "Merced" = 0.35, "Ventura" = 0.45) *
  env_num("PG_CV", 0.5)
prec_variability <- function(name) if (PREC_CV[[name]] > 0) PREC_CV[[name]]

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
# stays at 3-6 % from the youngest to the oldest terraces: the stock of the
# alluvium at first, then the sodium of weathering and of the rain, which
# the salt-laden water of these dry soils leaves on the exchange complex
# (pg_settle_excess(), g_na).
sodium_initial <- function(pr, hz_obs) {
  young <- pr$profile_id[pr$age == min(pr$age)]
  h <- hz_obs[hz_obs$profile_id %in% young, ]
  e <- 100 * h$na_exch / h$cec_sum
  e <- e[!is.na(e) & e < 15]
  if (length(e)) mean(e) / 100 else 0
}
with_sodium <- function(state, params, esp0, cc0 = 0) {
  state$Bx <- pg_cec(state, params)
  state$Na <- state$Bx * esp0
  if (cc0 > 0) state$Cc <- torch::torch_zeros_like(state$Bx) + cc0
  state
}
# Calcite inherited from the parent material (molc m-3, the same in every
# layer). Ventura's marine sandstone: its youngest profile (700 yr) holds
# more calcium for its zirconium than the leached horizons (pH < 7.3) of the
# profiles up to 40 kyr, Ca/Zr 69 (median): the excess, depth-weighted, is
# 0.85 % CaCO3, 237 molc m-3 at 1400 kg m-3; in the 2 kyr profile the Ca lost
# from the upper 120 cm is found in the C1ca horizon below. No calcite in the
# other parent materials (their youngest profiles have pH 5.5-7.0).
parent_calcite <- function(name, hz_obs = NULL, pr = NULL) {
  if (name != "Ventura") return(0)
  x <- env_num("PG_CC0_VENTURA", NA)
  if (!is.na(x)) return(x)
  h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "age")])
  v <- h[h$chronosequence == "Ventura" & !is.na(h$ca_total) & !is.na(h$zr_pct), ]
  v$ca_zr <- v$ca_total / v$zr_pct
  sil <- stats::median(v$ca_zr[v$ph_h2o < 7.3 & v$age <= 40000])
  y <- v[v$age == min(v$age), ]
  caco3 <- (y$ca_total - y$zr_pct * sil) * 100.09 / 40.08 # %
  280 * sum(caco3 * (y$bottom - y$top)) / sum(y$bottom - y$top)
}
# the chemistry of the exchange complex run with leaching: calcite and sodium
CHEM <- c("leaching", "carbonates", "sodium")
# The scenario with biocycling: kb chosen with cb on the published orders,
# ties on the base saturation (dev/m6_kb.R, design/m6-kb-results.md), and
# that cb. PG_KB and PG_CB override them.
BIO_KB <- env_num("PG_KB", 1e-4)
CB_CHOSEN <- env_num("PG_CB", 0.0562)

# Base saturation (%) simulated at the observed horizons of a chronosequence
# for several deposition rates at once (one batch member per age and rate),
# with the processes and rates of the full M6 scenario (cb = 0.1, kb = BIO_KB,
# kk = 1e-6; iron oxides left out, they do not touch the exchange complex).
# Returns one row per observed horizon with base saturation and rate.
simulate_bases <- function(name, bdeps, cb = 0.1, kb = BIO_KB, kk = 1e-6, grid = pg_grid(3, 0.05)) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat, PREC_CV[[name]])))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  vals$cb <- cb
  vals$kb <- kb
  vals$kk <- kk
  vals$f_na <- sodium_share(hz_obs)
  vals$ndep <- sodium_deposition(name, cb)
  vals$zb_zr <- root_uptake(name)
  if (!is.na(SODIUM_MOBILITY)) vals$s_na <- SODIUM_MOBILITY
  if (!is.na(SODIUM_WATER)) vals$c_na <- SODIUM_WATER
  ages <- sort(unique(pr$age))
  run <- expand.grid(age = ages, bdep = bdeps)
  B <- nrow(run)
  vals$bdep <- run$bdep
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = B)
  sim <- pg_simulate(do.call(pg_params, c(vals, list(B = B))), grid, years = run$age, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000, prec_cv = prec_variability(name), B = B),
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
