# Shared set-up of the 2026-12 science scripts (dev/sci_*.R): the M6
# simulation of the four USGS chronosequences at the ages of their observed
# profiles (dev/m6_fixes.R, part B), scored against the measured horizons
# and the published orders. A scenario is a list with `label`, `p`
# (parameters for all sites) and optionally `site` (per-site parameters) and
# `processes` (the process list; default the M6 set). sim_site() also
# returns the simulated horizons (`hs`).
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
options(soilKey.warn_unrecognised = FALSE)
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
source("dev/m6_deposition.R")
grid <- pg_grid(3, 0.05)
SITES <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "age")])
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
    v$zb_zr <- root_uptake(name)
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
  state <- with_sodium(state, pB, sodium_initial(pr, hz_obs), parent_calcite(name))
  # kaolinite inherited from the parent material: a share k0 of the clay
  k0 <- vapply(scen, function(sc) if (is.null(sc$k0)) 0 else sc$k0, numeric(1))
  if (any(k0 > 0)) state$Kc <- state$Cl * new_tensor(rep(k0, each = A), dtype = state$Cl$dtype)$unsqueeze(2)
  procs <- c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite", "illuviation",
             "biocycling", CHEM, "bioturbation")
  if (!is.null(scen[[1]]$processes)) procs <- scen[[1]]$processes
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
  cols <- intersect(c("ph_h2o", "bs_pct", "esp_pct", "caco3_pct", "kaolinite_frac", "cec_cmol"), names(hs))
  val <- do.call(rbind, lapply(seq_len(S), function(k) {
    sim_at <- t(vapply(seq_len(nrow(obs)), function(j) {
      l <- hs[hs$scen == k & hs$age == obs$age[j] & hs$bottom > obs$top[j] & hs$top < min(obs$bottom[j], 300), ]
      w <- pmin(l$bottom, obs$bottom[j]) - pmax(l$top, obs$top[j])
      vapply(cols, function(v) sum(l[[v]] * w) / sum(w), numeric(1))
    }, numeric(length(cols))))
    colnames(sim_at) <- paste0("sim_", cols)
    data.frame(scen = k, chronosequence = name, obs[, c("profile_id", "profile", "age", "top", "bottom", "hzn",
                                                      "ph_h2o", "bs_sum_pct", "clay_pct", "cec_sum")],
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
  list(val = val, orders = orders, hs = hs)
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

