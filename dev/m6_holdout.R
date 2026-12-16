# M6: the settings fitted on one chronosequence, tested out of sample within
# it. Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_holdout.R
# The calcium dust and sea salt at Ventura and the iron settings of the
# volcanic drift (Cowlitz River) and of the mafic alluvium (Honcut) each rest
# on one chronosequence (dev/m6_iron_loo.R tests the two iron settings on
# each other's site). Each is refitted here leaving one age (all profiles of
# one terrace) out, on the same grid as its fit, and scored on the age left
# out: if a setting only described its own data, the held-out error would be
# far above the in-sample one. The base deposition at Cowlitz River comes
# from the rain since 2026-12-15 (pg_deposition()); the same refit shows the
# deposition its base saturation would choose without each age. Writes
# design/m6-holdout-results.md.
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2)
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
source("dev/m6_deposition.R")
grid <- pg_grid(3, 0.05)
CB <- CB_CHOSEN # cb chosen with kb on the published orders (dev/m6_deposition.R)

# full-scenario simulation of a chronosequence for several settings at once
# (one batch member per age and setting); `sets` a data.frame of parameter
# values. Returns one row per observed horizon and setting with the
# simulated base saturation, pH, exchangeable sodium and calcite.
simulate_sets <- function(name, sets) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat, PREC_CV[[name]])))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  vals$cb <- CB
  vals$kb <- BIO_KB
  vals$kk <- 1e-6
  vals$bdep <- base_deposition(name, CB)
  vals$f_na <- sodium_share(hz_obs)
  vals$ndep <- sodium_deposition(name, CB)
  vals$zb_zr <- root_uptake(name)
  ages <- sort(unique(pr$age))
  sets$set <- seq_len(nrow(sets))
  run <- merge(data.frame(age = ages), sets)
  B <- nrow(run)
  for (v in setdiff(names(sets), "set")) vals[[v]] <- run[[v]]
  pB <- do.call(pg_params, c(vals, list(B = B)))
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = B)
  state <- with_sodium(state, pB, sodium_initial(pr, hz_obs), parent_calcite(name))
  sim <- pg_simulate(pB, grid, years = run$age, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000,
                                          prec_cv = prec_variability(name), B = B),
                     state = state,
                     processes = c("carbon", "weathering", "kaolinisation", "gibbsite", "illuviation",
                                   "biocycling", CHEM, "bioturbation"))
  hs <- pg_as_horizons(sim, spc = FALSE)
  i <- match(hs$id, sprintf("p%03d", seq_len(B)))
  hs$age <- run$age[i]
  hs$set <- run$set[i]
  obs <- merge(hz_obs, pr[, c("profile_id", "age")])
  obs <- obs[obs$top < 300, ]
  cols <- c("bs_pct", "ph_h2o", "esp_pct", "caco3_pct")
  do.call(rbind, lapply(sets$set, function(k) {
    s <- t(vapply(seq_len(nrow(obs)), function(j) {
      l <- hs[hs$set == k & hs$age == obs$age[j] & hs$bottom > obs$top[j] & hs$top < min(obs$bottom[j], 300), ]
      w <- pmin(l$bottom, obs$bottom[j]) - pmax(l$top, obs$top[j])
      vapply(cols, function(v) sum(l[[v]] * w) / sum(w), numeric(1))
    }, numeric(length(cols))))
    data.frame(sets[k, setdiff(names(sets), "set"), drop = FALSE], set = k, age = obs$age,
               bs = obs$bs_sum_pct, ph = obs$ph_h2o, esp = 100 * obs$na_exch / obs$cec_sum,
               calcareous = grepl("ca", obs$hzn), sim_bs = s[, "bs_pct"], sim_ph = s[, "ph_h2o"],
               sim_esp = s[, "esp_pct"], sim_caco3 = s[, "caco3_pct"], row.names = NULL)
  }))
}

# leave one age out: for each age, the setting with the lowest RMSE on the
# other ages, scored on that age; `obs`, `sim` the columns compared
holdout <- function(d, obs, sim, keys, fitted) {
  d <- d[!is.na(d[[obs]]) & !is.na(d[[sim]]), ]
  d$key <- do.call(paste, lapply(d[keys], signif, 3))
  err <- function(x) sqrt(mean((x[[sim]] - x[[obs]])^2))
  fk <- do.call(paste, lapply(as.list(fitted), signif, 3))
  do.call(rbind, lapply(sort(unique(d$age)), function(a) {
    tr <- d[d$age != a, ]
    te <- d[d$age == a, ]
    r <- vapply(split(tr, tr$key), err, numeric(1))
    k <- names(r)[which.min(r)]
    data.frame(age_out = a, n = nrow(te) / length(unique(d$key)), chosen = k,
               rmse_held_out = err(te[te$key == k, ]), rmse_fitted = err(te[te$key == fk, ]))
  }))
}
summary_row <- function(what, h) {
  w <- h$n / sum(h$n)
  data.frame(setting = what, ages = nrow(h), rmse_held_out = sqrt(sum(w * h$rmse_held_out^2)),
             rmse_fitted = sqrt(sum(w * h$rmse_fitted^2)),
             distinct_choices = length(unique(h$chosen)))
}

t0 <- Sys.time()
# ---- base deposition at Cowlitz River (base saturation, %) -----------------
cw <- simulate_sets("Cowlitz River", data.frame(bdep = sort(c(0, 0.004, BASE_DEP[["Cowlitz River"]], 0.008, 0.01,
                                                              0.0125, 0.015))))
h_cw <- holdout(cw, "bs", "sim_bs", "bdep", BASE_DEP[["Cowlitz River"]])
# ---- calcium dust and sea salt at Ventura (pH; exchangeable sodium, %) -----
# the rain plus the dust (0.1-0.3)
vg <- expand.grid(bdep = RAIN_DEP["Ventura", "bdep"] + c(0.1, DUST_VENTURA, 0.2, 0.25, 0.3),
                  ndep = c(0.025, 0.03, 0.035, 0.04, 0.05))
vt <- simulate_sets("Ventura", vg)
h_vb <- holdout(vt[vt$ndep == SODIUM_DEP_VENTURA, ], "ph", "sim_ph", "bdep", BASE_DEP[["Ventura"]])
h_vn <- holdout(vt[vt$bdep == BASE_DEP[["Ventura"]], ], "esp", "sim_esp", "ndep", SODIUM_DEP_VENTURA)
# ---- iron of the volcanic drift and of the mafic alluvium (g kg-1) ---------
# the mafic setting, fitted on both sites (dev/m6_iron_loo.R), is in the grid
fe_grid <- function(fast, rfg, rfe) expand.grid(fe_yield = 0, fast = fast, rfg = rfg, rfe = rfe, fmo = 0.35)
G_fe <- fe_grid(c(0.1, 0.2, 0.3, 0.4), c(3, 5, 10), c(0.05, 0.07, 0.1, 0.15))
fe_sets <- function(name) do.call(rbind, lapply(split(G_fe, ceiling(seq_len(nrow(G_fe)) / 24)),
                                                function(g) simulate_iron(name, g)))
MAFIC <- FE_IRON$mafic[c("fast", "rfg", "rfe")]
fv <- fe_sets("Cowlitz River")
h_fv <- holdout(fv, "obs", "sim", c("fast", "rfg", "rfe"), MAFIC)
fh <- fe_sets("Honcut")
h_fh <- holdout(fh, "obs", "sim", c("fast", "rfg", "rfe"), MAFIC)
message("simulated ", format(Sys.time() - t0))

tab <- rbind(summary_row("Cowlitz River bdep (base saturation, %; the rain value, not fitted)", h_cw),
             summary_row("Ventura bdep (pH)", h_vb),
             summary_row("Ventura ndep (exchangeable Na, %)", h_vn),
             summary_row("Cowlitz River iron fast / rfg / rfe (dithionite Fe, g kg-1; mafic setting)", h_fv),
             summary_row("Honcut iron fast / rfg / rfe (dithionite Fe, g kg-1; mafic setting)", h_fh))
tab[, 3:4] <- round(tab[, 3:4], 2)
block <- function(x) c("```", utils::capture.output(print(x, row.names = FALSE, digits = 3)), "```", "")
md <- c(
  "# M6: settings fitted on one chronosequence, tested out of sample", "",
  paste0("Generated by `dev/m6_holdout.R`. Each setting is refitted on its grid leaving one age (all profiles of one terrace) out and scored on that age, with the scenario of the validation (`cb` = ", signif(CB, 3), ", `kb` = ", BIO_KB, ", `kk` = 1e-6; deposition of `dev/m6_deposition.R`). The Cowlitz River deposition comes from the rain (`pg_deposition()`, ", signif(BASE_DEP[["Cowlitz River"]], 3), " molc m-2 yr-1), not from a fit: its rows show the value the base saturation would choose without each age, and `rmse_fitted` the error with the rain value. Ventura `bdep` is the rain (", signif(RAIN_DEP["Ventura", "bdep"], 3), ") plus the dust. `rmse_held_out`: error on the ages left out, each predicted by the setting fitted without it; `rmse_fitted`: error on the same horizons with the setting fitted on all ages (weighted by horizons). `distinct_choices`: how many different settings the folds chose."), "",
  block(tab),
  "Base deposition at Cowlitz River, by age left out:", "", block(h_cw),
  "Calcium dust at Ventura (pH), by age left out:", "", block(h_vb),
  "Sea salt at Ventura (exchangeable Na), by age left out:", "", block(h_vn),
  "Iron of the volcanic drift (Cowlitz River), by age left out:", "", block(h_fv),
  "Iron of the mafic alluvium (Honcut), by age left out:", "", block(h_fh))
writeLines(md, "design/m6-holdout-results.md")
print(tab); print(h_cw); print(h_vb); print(h_vn); print(h_fv); print(h_fh)
