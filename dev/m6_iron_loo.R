# M6: is the iron of the mafic parent materials one setting? Writes
# dev/output/m6_iron_loo.rds, read by dev/m6_summarise_fixes.R.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/m6_iron_loo.R
#
# Until 2026-12-15 dev/m6_iron.R held two settings fitted each on one
# chronosequence (PREVIOUS below): the andesitic drift of Cowlitz River
# (`igneous extrusive`) and the alluvium of Honcut, recorded as sedimentary
# but with 7.4 % Fe in its silt and clay (4.0-4.4 % at Merced and Ventura). Both carry fast iron (glass, olivine, pyroxene) and
# resistant iron that weathers faster than the magnetite and ilmenite of
# granite. Here the fast share, its rate and the resistant rate are fitted on
# each site alone and on both together (`fe_yield` and `fmo` as fitted on
# Merced and Ventura), and each fit is scored on the site it did not see.
# The fit on both is the `mafic` setting of dev/m6_iron.R.
devtools::load_all(quiet = TRUE)
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
source("dev/m6_deposition.R")
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
key <- function(G) paste(G$fe_yield, G$fast, G$rfg, G$rfe, G$fmo)
gran <- FE_IRON$default
PREVIOUS <- list("igneous extrusive" = c(fe_yield = 0, fast = 0.3, rfg = 5, rfe = 0.07, fmo = 0.35),
                 Honcut = c(fe_yield = 0, fast = 0.1, rfg = 5, rfe = 0.2, fmo = 0.35))
G <- expand.grid(fe_yield = gran[["fe_yield"]], fast = c(0, 0.1, 0.15, 0.2, 0.25, 0.3), rfg = c(3, 5, 10, 20),
                 rfe = c(gran[["rfe"]], 0.07, 0.1, 0.15, 0.2, 0.25), fmo = gran[["fmo"]])
G <- G[G$fast > 0 | G$rfg == 10, ]
for (s in c("igneous extrusive", "Honcut")) {
  x <- PREVIOUS[[s]]
  G <- rbind(G, data.frame(fe_yield = x[["fe_yield"]], fast = x[["fast"]], rfg = x[["rfg"]], rfe = x[["rfe"]],
                           fmo = x[["fmo"]]))
}
G <- unique(G)
G$key <- key(G)
run_sets <- function(name) {
  d <- do.call(rbind, lapply(split(G, ceiling(seq_len(nrow(G)) / 40)), function(g) simulate_iron(name, g)))
  d$key <- key(d)
  d
}
t0 <- Sys.time()
fe <- rbind(run_sets("Cowlitz River"), run_sets("Honcut"))
message(format(Sys.time() - t0))

rmse <- function(d, k) sqrt(mean((d$sim[d$key == k] - d$obs[d$key == k])^2))
site <- function(s) fe[fe$chronosequence == s, ]
cw <- site("Cowlitz River")
ho <- site("Honcut")
# both sites, each weighted equally (mean of the two RMSE)
both <- function(k) (rmse(cw, k) + rmse(ho, k)) / 2
best <- function(f) G$key[which.min(vapply(G$key, f, numeric(1)))]
k_cw <- best(function(k) rmse(cw, k))
k_ho <- best(function(k) rmse(ho, k))
k_both <- best(both)
k_gran <- key(data.frame(t(gran)))
k_volc <- key(data.frame(t(PREVIOUS[["igneous extrusive"]])))
k_hon <- key(data.frame(t(PREVIOUS[["Honcut"]])))
parts <- function(k) as.numeric(strsplit(k, " ")[[1]])
tab <- do.call(rbind, lapply(list(
  c("fitted on Cowlitz River alone", k_cw), c("fitted on Honcut alone", k_ho),
  c("fitted on both (shared mafic setting)", k_both), c("previous volcanic setting", k_volc),
  c("previous Honcut setting", k_hon), c("granitic / sedimentary setting", k_gran)), function(x) {
    p <- parts(x[2])
    data.frame(setting = x[1], fast = p[2], rfg = p[3], rfe = p[4],
               rmse_cowlitz = rmse(cw, x[2]), rmse_honcut = rmse(ho, x[2]))
  }))
# shared setting with one site held out = the other site's own fit
loo <- data.frame(held_out = c("Cowlitz River", "Honcut"),
                  setting_from = c("Honcut", "Cowlitz River"),
                  rmse_held_out = c(rmse(cw, k_ho), rmse(ho, k_cw)),
                  rmse_own_fit = c(rmse(cw, k_cw), rmse(ho, k_ho)),
                  rmse_shared = c(rmse(cw, k_both), rmse(ho, k_both)),
                  rmse_granitic = c(rmse(cw, k_gran), rmse(ho, k_gran)))
# mean dithionite Fe by age with each setting
by_age <- do.call(rbind, lapply(c("Cowlitz River", "Honcut"), function(s) {
  d <- site(s)
  ks <- c(own = if (s == "Honcut") k_ho else k_cw, other = if (s == "Honcut") k_cw else k_ho,
          shared = k_both, granitic = k_gran)
  a <- lapply(ks, function(k) stats::aggregate(cbind(obs, sim) ~ age, d[d$key == k, ], mean))
  data.frame(chronosequence = s, age = a$own$age, observed = a$own$obs, own_fit = a$own$sim,
             other_site_fit = a$other$sim, shared = a$shared$sim, granitic = a$granitic$sim)
}))
print(tab, digits = 3)
print(loo, digits = 3)
saveRDS(list(grid = G, fe = fe, table = tab, loo = loo, by_age = by_age, shared = parts(k_both)),
        "dev/output/m6_iron_loo.rds")
