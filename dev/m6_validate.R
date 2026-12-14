# M6: horizon-by-horizon validation of the simulated soil chemistry, colour
# and mineralogy against the USGS Bulletin 1590 measurements.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_validate.R <cb> [kb] [kk]
# e.g. Rscript dev/m6_validate.R 0.0562            (leaching only)
#      Rscript dev/m6_validate.R 0.0178 0.01 1e-6  (all processes)
# For each of the four chronosequences: the M4 rates and the set-up of
# dev/m6_bases.R (Turc percolation, kd rescaled, parent iron of each age),
# simulated at the ages of the observed profiles; every observed horizon is
# compared with the mean of the simulated layers within its limits.
args <- commandArgs(trailingOnly = TRUE)
arg_num <- function(i) if (length(args) >= i && args[i] != "NA") as.numeric(args[i]) else NA
cb <- arg_num(1)
kb <- arg_num(2)
kk <- arg_num(3)
tag <- paste0("m6v", if (!is.na(kb)) sprintf("c%g", kb), if (!is.na(kk)) sprintf("k%g", kk))
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2)
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
source("dev/m6_deposition.R")
minerals <- !is.na(kk)

sites <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
grid <- pg_grid(3, 0.05)

# Munsell hue on a continuous scale: 10R = 0, 2.5YR = 2.5, ..., 10YR = 10,
# 2.5Y = 12.5
hue_index <- function(h) {
  n <- as.numeric(sub("[A-Z]+$", "", h))
  l <- sub("^[0-9.]+", "", h)
  ifelse(l == "R", n - 10, ifelse(l == "YR", n, ifelse(l == "Y", n + 10, NA)))
}

sim_site <- function(name) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat)))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  vals$cb <- cb
  vals$bdep <- base_deposition(name)
  if (!is.na(kb)) vals$kb <- kb
  if (!is.na(kk)) vals$kk <- kk
  ages <- sort(unique(pr$age))
  A <- length(ages)
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = A)
  if (minerals) { # iron of the parent material at each age (dev/m6_iron.R)
    fe_parent <- parent_iron(pr, hz_obs, ages, fit$initial$primary[1])
    vals$yfe <- fe_parent$yfe
    vals$rfe <- fe_parent$rfe
    vals$rfg <- fe_parent$rfg
    vals$fmo <- fe_parent$fmo
    state <- iron_state(state, fe_parent)
  }
  procs <- c("carbon", "weathering", if (minerals) c("iron_oxides", "kaolinisation", "gibbsite"),
             "illuviation", if (!is.na(kb)) "biocycling", "leaching", "bioturbation")
  sim <- pg_simulate(do.call(pg_params, c(vals, list(B = A))), grid, years = ages, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, B = A), state = state,
                     processes = procs)
  hs <- pg_as_horizons(sim, spc = FALSE)
  hs$age <- ages[match(hs$id, sprintf("p%03d", seq_len(A)))]

  # each observed horizon: mean of the simulated layers within its limits
  obs <- merge(hz_obs, pr[, c("profile_id", "profile", "age")])
  obs <- obs[obs$top < 300, ]
  cols <- intersect(c("ph_h2o", "bs_pct", "fe_dcb_pct", "hematite_pct", "redness_pct", "kaolinite_frac", "clay",
                      "kaolinite", "gibbsite"), names(hs))
  sim_at <- t(vapply(seq_len(nrow(obs)), function(i) {
    l <- hs[hs$age == obs$age[i] & hs$bottom > obs$top[i] & hs$top < min(obs$bottom[i], 300), ]
    w <- pmin(l$bottom, obs$bottom[i]) - pmax(l$top, obs$top[i])
    vapply(cols, function(v) sum(l[[v]] * w) / sum(w), numeric(1))
  }, numeric(length(cols))))
  colnames(sim_at) <- paste0("sim_", cols)
  out <- data.frame(chronosequence = name, obs[, c("profile", "age", "top", "bottom", "hzn", "ph_h2o",
                                                   "bs_sum_pct", "fe_dith", "hue_moist")], sim_at)
  if (minerals) {
    out$sim_hue <- hue_from_hematite(out$sim_redness_pct)
    out$sim_fe <- 10 * out$sim_fe_dcb_pct
    out$sim_2to1_frac <- 1 - (out$sim_kaolinite + out$sim_gibbsite) / pmax(out$sim_clay, 1e-12)
  }
  # clay mineralogy, matched on the horizon limits
  mn <- usgs1590_clay_minerals[usgs1590_clay_minerals$profile_id %in% pr$profile_id, ]
  mn <- stats::aggregate(cbind(kaolinite, smectite, vermiculite, illite, mica) ~ profile_id + top + bottom,
                         mn, max)
  mn <- merge(mn, pr[, c("profile_id", "profile")])
  out <- merge(out, mn[, c("profile", "top", "bottom", "kaolinite", "smectite", "vermiculite",
                           "illite", "mica")], all.x = TRUE)
  out
}

t0 <- Sys.time()
val <- do.call(rbind, lapply(sites, sim_site))
message(tag, ": simulated ", format(Sys.time() - t0))

metrics <- function(o, s, by = val$chronosequence) {
  ok <- !is.na(o) & !is.na(s)
  f <- function(i) {
    i <- i & ok
    if (sum(i) < 3) return(c(n = sum(i), obs = NA, sim = NA, bias = NA, rmse = NA, r = NA))
    c(n = sum(i), obs = mean(o[i]), sim = mean(s[i]), bias = mean(s[i] - o[i]),
      rmse = sqrt(mean((s[i] - o[i])^2)), r = stats::cor(o[i], s[i]))
  }
  res <- rbind(t(sapply(sites, function(x) f(by == x))), all = f(rep(TRUE, length(o))))
  data.frame(site = rownames(res), round(res, 2), row.names = NULL)
}

out <- list(cb = cb, kb = kb, kk = kk, val = val,
            ph = metrics(val$ph_h2o, val$sim_ph_h2o),
            bs = metrics(val$bs_sum_pct, val$sim_bs_pct))
if (minerals) {
  out$fe <- metrics(val$fe_dith, val$sim_fe)
  out$hue <- metrics(hue_index(val$hue_moist), hue_index(val$sim_hue))
  hi_o <- hue_index(val$hue_moist)
  hi_s <- hue_index(val$sim_hue)
  ok <- !is.na(hi_o) & !is.na(hi_s)
  out$hue_agree <- data.frame(
    n = sum(ok), exact = mean(hi_o[ok] == hi_s[ok]), within_one_page = mean(abs(hi_o[ok] - hi_s[ok]) <= 2.5),
    obs_redder_than_7.5YR = mean(hi_o[ok] < 7.5), sim_redder_than_7.5YR = mean(hi_s[ok] < 7.5))
  m <- val[!is.na(val$kaolinite) & !is.na(val$sim_kaolinite_frac), ]
  out$minerals <- data.frame(
    n = nrow(m),
    rho_kaolinite = stats::cor(m$kaolinite, m$sim_kaolinite_frac, method = "spearman"),
    rho_smectite_vermiculite = stats::cor(pmax(m$smectite, m$vermiculite), m$sim_2to1_frac,
                                          method = "spearman"))
  out$kaolinite_by_class <- stats::aggregate(sim_kaolinite_frac ~ chronosequence + kaolinite, m,
                                             function(x) round(mean(x), 3))
}
# the pH - base saturation relation in the measured horizons
pb <- val[!is.na(val$ph_h2o) & !is.na(val$bs_sum_pct) & val$bs_sum_pct < 99, ]
pb$logit <- log10(pb$bs_sum_pct / (100 - pb$bs_sum_pct))
lm_pb <- stats::lm(ph_h2o ~ logit, pb)
out$ph_bs <- list(n = nrow(pb), coef = stats::coef(lm_pb), r2 = summary(lm_pb)$r.squared)
saveRDS(out, file.path("dev/output", paste0(tag, ".rds")))
print(out[setdiff(names(out), "val")])
