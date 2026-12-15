# M6 science fixes (2026-12-15): the tests behind the changes to pH, sodium,
# base saturation with depth and deposition. Writes dev/output/m6_fixes.rds,
# read by dev/m6_summarise_fixes.R.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_fixes.R
#
# Part A uses the measurements only (USGS Bulletin 1590): the pH relation
# with an organic term, and the trends of base saturation within profiles.
# Part B simulates the four chronosequences at the ages of their observed
# profiles with the M6 set-up (dev/m6_validate.R: M4 rates, kb and cb chosen,
# deposition of dev/m6_deposition.R) and one change at a time, and scores
# each against the measured horizons and the published orders. All
# scenarios of a chronosequence run in one batch.
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
options(soilKey.warn_unrecognised = FALSE)
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
source("dev/m6_deposition.R")
grid <- pg_grid(3, 0.05)
SITES <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "age")])

# ---------------------------------------------------------------------------
# Part A1: pH against base saturation with an organic term,
#   pH = ph50 + ph_om f_om + ph_slope log10(BS / (1 - BS)),
# f_om the share of the CEC held by organic matter (a_om OC / (a_om OC +
# a_clay clay), 300 and 40 cmolc kg-1, the CEC defaults). Calibration set of
# dev/m6_calibrate.R: measured pH and base saturation by sum, pH <= 7.5.
d <- h[!is.na(h$ph_h2o) & !is.na(h$bs_sum_pct) & h$ph_h2o <= 7.5, ]
d$bs <- d$bs_sum_pct / 100
d$f_om <- with(d, ifelse(is.na(oc_pct), 0, 300 * oc_pct / (300 * oc_pct + 40 * clay_pct)))
d$f_om[is.na(d$f_om)] <- 0
ph_rmse <- function(d, a, b, c) sqrt(mean((ph_from_bs(d$bs, a, b, f_om = d$f_om, ph_om = c) - d$ph_h2o)^2))
G <- expand.grid(ph50 = seq(4.5, 6.5, 0.05), ph_slope = seq(0.3, 1.2, 0.05), ph_om = seq(-2, 3, 0.1))
fit_ph <- function(d, om = TRUE) {
  g <- if (om) G else G[G$ph_om == 0, ]
  e <- mapply(function(a, b, c) ph_rmse(d, a, b, c), g$ph50, g$ph_slope, g$ph_om)
  cbind(g[which.min(e), ], rmse = min(e))
}
ph_all <- rbind(cbind(model = "without organic term", fit_ph(d, FALSE)),
                cbind(model = "with organic term", fit_ph(d, TRUE)))
ph_loso <- do.call(rbind, lapply(sort(unique(d$chronosequence)), function(s) {
  tr <- d[d$chronosequence != s, ]
  te <- d[d$chronosequence == s, ]
  a <- fit_ph(tr, TRUE)
  b <- fit_ph(tr, FALSE)
  data.frame(held_out = s, n = nrow(te), ph_om = a$ph_om,
             rmse_with = ph_rmse(te, a$ph50, a$ph_slope, a$ph_om),
             rmse_without = ph_rmse(te, b$ph50, b$ph_slope, 0))
}))
# mean residual of the relation without the organic term by organic share
d$res0 <- ph_from_bs(d$bs, 5.55, 0.5) - d$ph_h2o
ph_by_om <- stats::aggregate(res0 ~ cut(f_om, c(-0.01, 0.05, 0.2, 0.4, 0.6, 1)), d,
                             function(x) c(n = length(x), mean = mean(x)))

# Part A2: base saturation within profiles (deviation from the profile mean)
# against depth and clay, at the chronosequences with base saturation
bs_trend <- do.call(rbind, lapply(c("Cowlitz River", "Merced", "Ventura"), function(s) {
  x <- h[h$chronosequence == s & !is.na(h$bs_sum_pct) & !is.na(h$clay_pct), ]
  dm <- function(v) v - stats::ave(v, x$profile_id)
  f <- stats::lm(dm(x$bs_sum_pct) ~ dm(x$top) + dm(x$clay_pct))
  cf <- summary(f)$coefficients
  data.frame(chronosequence = s, n = nrow(x), per_cm = cf[2, 1], per_cm_se = cf[2, 2],
             per_clay_pct = cf[3, 1], per_clay_pct_se = cf[3, 2])
}))
# exchangeable acidity of near-neutral horizons (pH >= 6.5, not
# calcareous): the acidity a clay-bound, pH-dependent charge would hold
sat <- h[!is.na(h$cec_sum) & !is.na(h$bs_sum_pct) & !is.na(h$ph_h2o) & h$ph_h2o >= 6.5 & !grepl("ca", h$hzn), ]
acid_sat <- stats::aggregate(cbind(acidity_share = 1 - bs_sum_pct / 100) ~ chronosequence, sat,
                             function(x) c(n = length(x), median = stats::median(x)))

# ---------------------------------------------------------------------------
# Part B: simulations. A scenario is a list with `p` (parameters for all
# sites), `site` (per-site parameters) and `label`.
sim_site <- function(name, scen) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat, PREC_CV[[name]])))
  ages <- sort(unique(pr$age))
  A <- length(ages)
  S <- length(scen)
  fe_parent <- parent_iron(pr, hz_obs, ages, fit$initial$primary[1])
  base <- lapply(fit$params, function(x) x[1])
  base$kd <- base$kd * 0.3 / perc
  base$f_na <- sodium_share(hz_obs)
  base$kk <- 1e-6
  vals_list <- lapply(scen, function(sc) {
    v <- base
    v$cb <- CB_CHOSEN
    v$kb <- BIO_KB
    v$bdep <- base_deposition(name)
    v$ndep <- sodium_deposition(name)
    for (nm in names(sc$p)) v[[nm]] <- sc$p[[nm]]
    for (nm in names(sc$site[[name]])) v[[nm]] <- sc$site[[name]][[nm]]
    v
  })
  defaults <- stats::setNames(pg_param_table()$default, pg_param_table()$name)
  nm_all <- unique(unlist(lapply(vals_list, names)))
  getv <- function(v, nm) if (is.null(v[[nm]])) defaults[[nm]] else v[[nm]]
  vals <- lapply(nm_all, function(nm) unlist(lapply(vals_list, function(v) rep(getv(v, nm), A))))
  names(vals) <- nm_all
  for (nm in c("yfe", "rfe", "rfg", "fmo")) vals[[nm]] <- rep(fe_parent[[nm]], S)
  B <- A * S
  state <- pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = B)
  state <- iron_state(state, fe_parent[rep(seq_len(A), S), ])
  pB <- do.call(pg_params, c(vals, list(B = B)))
  state <- with_sodium(state, pB, sodium_initial(pr, hz_obs))
  procs <- c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite", "illuviation",
             "biocycling", CHEM, "bioturbation")
  sim <- pg_simulate(pB, grid, years = rep(ages, S), steps = 200L,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000,
                                          prec_cv = prec_variability(name), B = B),
                     state = state, processes = procs)
  hs <- pg_as_horizons(sim, spc = FALSE)
  i <- match(hs$id, sprintf("p%03d", seq_len(B)))
  hs$age <- rep(ages, S)[i]
  hs$scen <- rep(seq_len(S), each = A)[i]
  obs <- merge(hz_obs, pr[, c("profile_id", "profile", "age")])
  obs <- obs[obs$top < 300, ]
  cols <- c("ph_h2o", "bs_pct", "esp_pct", "caco3_pct")
  val <- do.call(rbind, lapply(seq_len(S), function(k) {
    sim_at <- t(vapply(seq_len(nrow(obs)), function(j) {
      l <- hs[hs$scen == k & hs$age == obs$age[j] & hs$bottom > obs$top[j] & hs$top < min(obs$bottom[j], 300), ]
      w <- pmin(l$bottom, obs$bottom[j]) - pmax(l$top, obs$top[j])
      vapply(cols, function(v) sum(l[[v]] * w) / sum(w), numeric(1))
    }, numeric(length(cols))))
    colnames(sim_at) <- paste0("sim_", cols)
    data.frame(scen = k, chronosequence = name, obs[, c("profile_id", "profile", "age", "top", "bottom", "hzn",
                                                      "ph_h2o", "bs_sum_pct", "clay_pct")],
               esp_pct = 100 * obs$na_exch / obs$cec_sum, calcareous = grepl("ca", obs$hzn),
               sim_at, row.names = NULL)
  }))
  val$sodic <- (!is.na(val$esp_pct) & val$esp_pct >= 15) | grepl("[0-9]n$|[A-Z]n$", val$hzn)
  orders <- NULL
  if (name != "Ventura") {
    static <- list(silt_pct = stats::median(hz_obs$silt_pct, na.rm = TRUE),
                   clay_films_amount = function(h) ifelse(h$clay_pct > 1.2 * h$clay_pct[1], "common", NA))
    site <- list(soil_moisture_regime = "xeric", soil_temperature_regime = if (cs$mat >= 15) "thermic" else "mesic")
    cl <- pg_classify(sim, systems = "usda", diagnostics = character(0), static = static, site = site, k = 5)
    taxon <- tolower(pr$soil_taxon)
    pub <- ifelse(grepl("ults?$", taxon), "Ultisols", ifelse(grepl("alfs?$", taxon), "Alfisols", NA))
    o <- data.frame(age = pr$age, pub = pub)
    o <- o[!is.na(o$pub), ]
    j <- match(cl$id, sprintf("p%03d", seq_len(B)))
    cl$scen <- rep(seq_len(S), each = A)[j]
    cl$age <- rep(ages, S)[j]
    orders <- do.call(rbind, lapply(seq_len(S), function(k) {
      c2 <- cl[cl$scen == k, ]
      so <- c2$usda_order[match(o$age, c2$age)]
      data.frame(scen = k, site = name, correct = sum(so == o$pub, na.rm = TRUE), n = nrow(o),
                 detail = paste(ifelse(so == o$pub, ".", substr(so, 1, 1)), collapse = ""))
    }))
  }
  list(val = val, orders = orders)
}

within_r <- function(o, s, g) {
  ok <- !is.na(o) & !is.na(s)
  o <- o[ok]
  s <- s[ok]
  g <- g[ok]
  k <- stats::ave(o, g, FUN = length) >= 3
  stats::cor((o - stats::ave(o, g))[k], (s - stats::ave(s, g))[k])
}
score <- function(val, orders, scen) {
  do.call(rbind, lapply(seq_along(scen), function(k) {
    x <- val[val$scen == k, ]
    m <- function(o, s, i = TRUE) {
      i <- i & !is.na(o) & !is.na(s)
      c(bias = mean(s[i] - o[i]), rmse = sqrt(mean((s[i] - o[i])^2)))
    }
    at <- function(s) x$chronosequence == s
    cw <- at("Cowlitz River")
    me <- at("Merced")
    o <- orders[orders$scen == k, ]
    data.frame(label = scen[[k]]$label,
               bs_rmse = m(x$bs_sum_pct, x$sim_bs_pct)[["rmse"]],
               bs_cw_rmse = m(x$bs_sum_pct, x$sim_bs_pct, cw)[["rmse"]],
               bs_me_rmse = m(x$bs_sum_pct, x$sim_bs_pct, me)[["rmse"]],
               bs_within_r_cw = within_r(x$bs_sum_pct[cw], x$sim_bs_pct[cw], x$profile[cw]),
               bs_within_r_me = within_r(x$bs_sum_pct[me], x$sim_bs_pct[me], x$profile[me]),
               ph_bias = m(x$ph_h2o, x$sim_ph_h2o)[["bias"]], ph_rmse = m(x$ph_h2o, x$sim_ph_h2o)[["rmse"]],
               ph_honcut_bias = m(x$ph_h2o, x$sim_ph_h2o, at("Honcut"))[["bias"]],
               esp_merced_sim = mean(x$sim_esp_pct[me & !is.na(x$esp_pct) & x$esp_pct < 15]),
               esp_merced_rmse = m(ifelse(x$esp_pct < 15, x$esp_pct, NA), x$sim_esp_pct, me)[["rmse"]],
               esp_ventura_rmse = m(x$esp_pct, x$sim_esp_pct, at("Ventura"))[["rmse"]],
               ventura_calcareous = sum(x$calcareous & at("Ventura") & x$sim_caco3_pct >= 0.5),
               orders = sum(o$correct), orders_n = sum(o$n),
               orders_detail = paste(o$detail, collapse = " | "))
  }))
}

ph_om_fit <- ph_all[ph_all$model == "with organic term", ]
rain_all <- list(Honcut = list(bdep = RAIN_DEP["Honcut", "bdep"]), Merced = list(bdep = RAIN_DEP["Merced", "bdep"]))
scen <- list(
  list(label = "reference", p = list()),
  list(label = "no Gapon dilution (g_na = 0)", p = list(g_na = 0)),
  list(label = "no sodium in the rain", p = list(),
       site = list("Cowlitz River" = list(ndep = 0), Honcut = list(ndep = 0), Merced = list(ndep = 0))),
  list(label = "Cowlitz River deposition fitted (0.0084)", p = list(),
       site = list("Cowlitz River" = list(bdep = 0.015 * CB_CHOSEN / BDEP_CB_REF))),
  list(label = "rain bases at Honcut and Merced too", p = list(), site = rain_all),
  list(label = "Ventura dust at the dust-trap bound (0.063)", p = list(),
       site = list(Ventura = list(bdep = RAIN_DEP["Ventura", "bdep"] + 0.063))),
  list(label = "root-zone leaching (fw = 0.25)", p = list(fw = 0.25)),
  list(label = "root-zone leaching (fw = 1)", p = list(fw = 1)),
  list(label = "stronger biocycling (kb = 1e-3)", p = list(kb = 1e-3)),
  list(label = "stronger, shallower biocycling (kb = 1e-3, zr = 0.5)", p = list(kb = 1e-3, zr = 0.5)),
  list(label = sprintf("organic term of the pH (ph_om = %g, ph50 = %g, ph_slope = %g)",
                       ph_om_fit$ph_om, ph_om_fit$ph50, ph_om_fit$ph_slope),
       p = list(ph_om = ph_om_fit$ph_om, ph50 = ph_om_fit$ph50, ph_slope = ph_om_fit$ph_slope))
)
t0 <- Sys.time()
res <- lapply(SITES, function(s) { message(s); sim_site(s, scen) })
val <- do.call(rbind, lapply(res, `[[`, "val"))
orders <- do.call(rbind, lapply(res, `[[`, "orders"))
sc <- score(val, orders, scen)
message(format(Sys.time() - t0))
print(sc[, 1:9], digits = 3)
print(sc[, c(1, 10:ncol(sc))], digits = 3)

saveRDS(list(ph_all = ph_all, ph_loso = ph_loso, ph_by_om = ph_by_om, bs_trend = bs_trend,
             acid_sat = acid_sat, scen = scen, score = sc, val = val, orders = orders,
             cb = CB_CHOSEN, kb = BIO_KB, base_dep = BASE_DEP, rain_dep = RAIN_DEP),
        "dev/output/m6_fixes.rds")
