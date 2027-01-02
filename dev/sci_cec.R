# The exchange capacities of clay and organic carbon (2027-01-01). Until now
# a_clay = 40 and a_om = 300 cmolc kg-1. Here they are estimated from
# laboratory data by the two methods in use, ammonium acetate at pH 7 and the
# sum of cations with the acidity at pH 8.2, and the leaching (cb) and the
# biocycling (kb) are calibrated again with each pair on the four
# chronosequences, as in dev/m6_kb.R but on a finer grid of cb. yb is also
# tried at the bases of each parent material (dev/sci_yb.R).
# Writes dev/output/sci_cec_lab.rds, sci_cec_<site>.rds and sci_cec.rds.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/sci_cec.R lab             # needs labtaxa and its local copy of
#                                         # the National Soil Survey Center data
#   Rscript dev/sci_cec.R "Honcut"        # and the other three sites
#   Rscript dev/sci_cec.R summary
step <- commandArgs(trailingOnly = TRUE)[1]
CEC <- list("40/300" = c(40, 300), "50/350" = c(50, 350), "60/525" = c(60, 525))
CB <- 10^seq(-1.5, -0.75, by = 0.125)
KB <- c(1e-12, 1e-5, 3e-5, 1e-4, 3e-4, 1e-3) # the first: no biocycling

if (step == "lab") {
  x <- labtaxa::load_labtaxa()
  s <- aqp::site(x)
  h <- aqp::horizons(x)
  num <- function(x) suppressWarnings(as.numeric(x))
  oc <- num(h$organic_carbon_walkley_black)
  oc <- ifelse(is.na(oc), num(h$estimated_organic_carbon), oc)
  i <- match(h$pedon_key, s$pedon_key)
  d <- data.frame(ped = h$pedon_key, clay = num(h$clay_total), oc = oc, ph7 = num(h$cec_nh4_ph_7),
                  ph82 = num(h$sum_of_cations_cec_pH_8_2), al = num(h$aluminum_ammonium_oxalate),
                  fe = num(h$fe_ammoniumoxalate_extractable),
                  lat = num(s$latitude_std_decimal_degrees)[i], lon = num(s$longitude_std_decimal_degrees)[i])
  andic <- !is.na(d$al) & !is.na(d$fe) & d$al + d$fe / 2 >= 1
  # both methods on the same horizons, mineral and not andic
  d <- d[!andic & stats::complete.cases(d[c("clay", "oc", "ph7", "ph82")]), ]
  d <- d[d$clay >= 1 & d$clay <= 100 & d$oc >= 0 & d$oc <= 8 & d$ph7 > 0.2 & d$ph82 > 0.2 &
           d$ph7 < 100 & d$ph82 < 100, ]
  us <- !is.na(d$lat) & !is.na(d$lon) & d$lat > 24 & d$lat < 50 & d$lon > -125 & d$lon < -66
  regions <- list(all = TRUE, "lower 48 states" = us, "west of 117 W" = us & d$lon < -117,
                  "southeast" = us & d$lon > -95 & d$lat < 37, "outside the lower 48" = !is.na(d$lat) & !us)
  tab <- do.call(rbind, lapply(names(regions), function(r) do.call(rbind, lapply(c("ph7", "ph82"), function(m) {
    q <- d[regions[[r]], ]
    b <- 100 * stats::coef(stats::lm(q[[m]] ~ 0 + q$clay + q$oc))
    lad <- exp(stats::optim(log(c(50, 300)), function(p)
      sum(abs(log(q[[m]]) - log(0.01 * (exp(p[1]) * q$clay + exp(p[2]) * q$oc)))))$par)
    data.frame(region = r, method = m, horizons = nrow(q), pedons = length(unique(q$ped)),
               a_clay = b[[1]], a_om = b[[2]], a_clay_log = lad[1], a_om_log = lad[2],
               bias_40_300 = mean(0.4 * q$clay + 3 * q$oc - q[[m]]))
  }))))
  print(tab, digits = 3, row.names = FALSE)
  saveRDS(tab, "dev/output/sci_cec_lab.rds")
} else if (step != "summary") {
  source("dev/sci_common.R")
  parent_bases <- function(name) {
    x <- h[h$chronosequence == name & !is.na(h$ca_total), ]
    if (!nrow(x)) return(NA)
    y <- x[x$age == min(x$age), ]
    b <- mean(10 * (2 * y$ca_total / 40.08 + 2 * y$mg_total / 24.305 + y$na_total / 22.99 + y$k_total / 39.10))
    bd <- mean(y$bd, na.rm = TRUE)
    fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
    b * (if (is.finite(bd)) bd else 1.5) * 1000 / (fit$initial$primary[1] + fit$initial$clay[1])
  }
  rock <- vapply(SITES, parent_bases, numeric(1))
  rock[is.na(rock)] <- mean(rock, na.rm = TRUE)
  grid_s <- rbind(expand.grid(cb = CB, kb = KB, cec = names(CEC), yb = "default", stringsAsFactors = FALSE),
                  expand.grid(cb = CB, kb = 1e-4, cec = names(CEC), yb = "rock", stringsAsFactors = FALSE))
  grid_s$scen <- seq_len(nrow(grid_s))
  # PG_RESUME=1 keeps the scenarios already in the output (a longer grid)
  out <- sprintf("dev/output/sci_cec_%s.rds", gsub("[^A-Za-z]", "_", step))
  val <- orders <- list()
  if (nzchar(Sys.getenv("PG_RESUME")) && file.exists(out)) {
    old <- readRDS(out)
    key <- function(g) paste(signif(g$cb, 6), g$kb, g$cec, g$yb)
    new_id <- grid_s$scen[match(key(old$grid), key(grid_s))]
    for (k in c("val", "orders")) if (!is.null(old[[k]])) old[[k]]$scen <- new_id[match(old[[k]]$scen, old$grid$scen)]
    val <- list(old$val)
    if (!is.null(old$orders)) orders <- list(old$orders)
  }
  todo <- grid_s[!grid_s$scen %in% unlist(lapply(val, `[[`, "scen")), ]
  # in batches, to keep the memory and the threads low
  for (b in split(todo, (todo$scen - 1) %/% length(CB))) {
    scen <- lapply(seq_len(nrow(b)), function(i) {
      p <- list(a_clay = CEC[[b$cec[i]]][1], a_om = CEC[[b$cec[i]]][2], cb = b$cb[i], kb = b$kb[i])
      if (b$yb[i] == "rock") p$yb <- rock[[step]]
      list(label = paste(b$cec[i], b$yb[i]), p = p)
    })
    r <- sim_site(step, scen)
    r$val$scen <- b$scen[r$val$scen]
    val[[length(val) + 1]] <- r$val
    if (!is.null(r$orders)) {
      r$orders$scen <- b$scen[r$orders$scen]
      orders[[length(orders) + 1]] <- r$orders
    }
    message(step, ": ", max(b$scen), " of ", nrow(grid_s))
  }
  saveRDS(list(grid = grid_s, rock = rock, val = do.call(rbind, val), orders = do.call(rbind, orders)),
          out)
} else {
  sites <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
  R <- lapply(sites, function(s) readRDS(sprintf("dev/output/sci_cec_%s.rds", gsub("[^A-Za-z]", "_", s))))
  g <- R[[1]]$grid
  val <- do.call(rbind, lapply(R, `[[`, "val"))
  ord <- do.call(rbind, lapply(R, `[[`, "orders"))
  rmse <- function(s, o) sqrt(mean((s - o)^2, na.rm = TRUE))
  measure <- function(use) {
    v <- val[val$chronosequence %in% use, ]
    o <- ord[ord$site %in% use, ]
    by <- function(f) vapply(split(v, factor(v$scen, g$scen)), f, numeric(1))
    data.frame(g, orders = if (nrow(o)) as.numeric(tapply(o$correct, factor(o$scen, g$scen), sum)) else 0,
               n = if (nrow(o)) sum(o$n[o$scen == 1]) else 0,
               bs = by(function(x) rmse(x$sim_bs_pct, x$bs_sum_pct)),
               ph = by(function(x) rmse(x$sim_ph_h2o, x$ph_h2o)),
               ph_bias = by(function(x) mean(x$sim_ph_h2o - x$ph_h2o, na.rm = TRUE)),
               cec_rmse = by(function(x) rmse(x$sim_cec_cmol, x$cec_sum)),
               cec_bias = by(function(x) mean(x$sim_cec_cmol - x$cec_sum, na.rm = TRUE)))
  }
  # the rule of dev/m6_kb.R: most published orders right, ties on the error of
  # the base saturation
  best <- function(m) m[order(-m$orders, ifelse(is.na(m$bs), Inf, m$bs)), ][1, ]
  a <- measure(sites)
  a$set <- paste(a$cec, a$yb)
  chosen <- do.call(rbind, lapply(split(a, factor(a$set, unique(a$set))), best))
  by_bs <- do.call(rbind, lapply(split(a, factor(a$set, unique(a$set))), function(m) m[which.min(m$bs), ]))
  show <- function(x) print(x[c("set", "kb", "cb", "orders", "n", "bs", "ph", "ph_bias", "cec_rmse", "cec_bias")],
                            digits = 3, row.names = FALSE)
  cat("Most published orders, ties on the base saturation\n")
  show(chosen)
  cat("\nLeast error of the base saturation\n")
  show(by_bs)
  cat("\nAt the chosen kb of each set, every cb\n")
  for (s in chosen$set) show(a[a$set == s & a$kb == chosen$kb[chosen$set == s], ])
  loso <- do.call(rbind, lapply(sites, function(s) {
    tr <- measure(setdiff(sites, s))
    te <- measure(s)
    te$set <- tr$set <- paste(tr$cec, tr$yb)
    do.call(rbind, lapply(split(tr, factor(tr$set, unique(tr$set))), function(m)
      data.frame(held_out = s, te[match(best(m)$scen, te$scen), ])))
  }))
  cat("\nChosen without a site, scored on it\n")
  print(loso[c("held_out", "set", "kb", "cb", "orders", "n", "bs", "ph", "ph_bias")], digits = 3, row.names = FALSE)
  saveRDS(list(all = a, chosen = chosen, loso = loso, rock = R[[1]]$rock), "dev/output/sci_cec.rds")
}
