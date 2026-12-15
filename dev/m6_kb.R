# M6: the biocycling rate kb, cb and the Cowlitz River base deposition,
# chosen together on the full scenario (kk = 1e-6).
# Usage (from the package root), after the scans of dev/m6_bases.R:
#   - every site but Cowlitz River, for every kb on the grid:
#       PG_NO_DENSE=1 Rscript dev/m6_bases.R "<site>" <kb> 1e-6
#   - Cowlitz River for every kb and deposition d (molc m-2 yr-1 at cb = 0.1):
#       PG_NO_DENSE=1 PG_BDEP_COWLITZ=<d> PG_BTAG=d<d> Rscript dev/m6_bases.R "Cowlitz River" <kb> 1e-6
#   Rscript dev/m6_kb.R
# The criterion is the one cb is chosen on (dev/m6_summarise_bases.R): most
# published Alfisol and Ultisol orders right. For each kb and deposition, cb
# is chosen on them (ties to the middle of the best values); among the (kb,
# deposition) pairs, the most orders right, ties on the base saturation error
# at the measured horizons (Cowlitz River, Merced and Ventura, weighted by
# horizons). Leaving one site out repeats the choice without it; the
# deposition, a setting of Cowlitz River alone, keeps its value when another
# site is left out, and is the value that best fits Cowlitz River's base
# saturation when Cowlitz River is (it cannot be chosen without the site).
# Writes design/m6-kb-results.md and dev/output/m6_kb.rds.
devtools::load_all(quiet = TRUE)
source("dev/m6_deposition.R")
base_dep_cowlitz <- base_deposition("Cowlitz River")
files <- list.files("dev/output", pattern = "^m6bc[0-9.e-]+k1e-06(d[0-9.e-]+)?_[A-Za-z_]+\\.rds$", full.names = TRUE)
runs <- lapply(files, function(f) {
  r <- readRDS(f)
  d <- sub("^.*k1e-06d?([0-9.e-]*)_.*$", "\\1", basename(f))
  r$bdep <- if (nzchar(d)) as.numeric(d) else NA
  r
})
# Cowlitz River only from the scans tagged with a deposition, when there are
# any; without them its deposition is the one of dev/m6_deposition.R (from
# the rain since 2026-12-15) and one scan per kb holds it
tagged <- any(vapply(runs, function(r) r$name == "Cowlitz River" && !is.na(r$bdep), logical(1)))
if (tagged) runs <- Filter(function(r) (r$name == "Cowlitz River") == !is.na(r$bdep), runs)
kbs <- sort(unique(vapply(runs, `[[`, numeric(1), "kb")))
deps <- sort(unique(stats::na.omit(vapply(runs, `[[`, numeric(1), "bdep"))))
if (!length(deps)) deps <- NA_real_
cb_grid <- runs[[1]]$cb_grid

score <- do.call(rbind, lapply(runs, function(r) {
  o <- r$observed[r$observed$published_order %in% c("Alfisols", "Ultisols"), ]
  if (!nrow(o)) return(NULL)
  do.call(rbind, lapply(cb_grid, function(cb) {
    s <- r$scan[r$scan$cb == cb, ]
    sim <- s$usda_order[match(o$age, s$age)]
    data.frame(kb = r$kb, bdep = r$bdep, site = r$name, cb = cb,
               correct = sum(sim == o$published_order, na.rm = TRUE), n = nrow(o))
  }))
}))
bs <- do.call(rbind, lapply(runs, function(r)
  if (!is.null(r$bs_scan)) data.frame(kb = r$kb, bdep = r$bdep, site = r$name, r$bs_scan)))
sites <- unique(score$site)
# only the kb scanned at every site
kbs <- kbs[vapply(kbs, function(k) all(sites %in% score$site[score$kb == k]), logical(1))]

# rows for one (kb, deposition): the deposition applies to Cowlitz River, the
# other sites have one scan per kb
pick <- function(d, k, dep) d[d$kb == k & (is.na(d$bdep) | d$bdep == dep), ]
choose_cb <- function(k, dep, use) {
  d <- pick(score, k, dep)
  d <- d[d$site %in% use, ]
  tot <- tapply(d$correct, d$cb, sum)
  best <- as.numeric(names(tot)[tot == max(tot)])
  p <- best[ceiling(length(best) / 2)]
  cb_grid[which.min(abs(log(cb_grid) - log(p)))]
}
bs_rmse <- function(k, dep, cb, use) {
  d <- pick(bs, k, dep)
  d <- d[abs(log(d$cb) - log(cb)) < 1e-9 & d$site %in% use, ]
  if (!nrow(d)) return(NA)
  sqrt(sum(d$rmse^2 * d$n) / sum(d$n))
}
candidates <- function(use, dep_set) do.call(rbind, lapply(kbs, function(k) do.call(rbind, lapply(dep_set, function(dep) {
  cb <- choose_cb(k, dep, use)
  d <- pick(score, k, dep)
  d <- d[d$cb == cb & d$site %in% use, ]
  data.frame(kb = k, bdep = dep, cb = cb, correct = sum(d$correct), n = sum(d$n),
             bs_rmse = bs_rmse(k, dep, cb, use))
}))))
choose <- function(use, dep_set = deps) {
  t <- candidates(use, dep_set)
  t <- t[order(-t$correct, ifelse(is.na(t$bs_rmse), Inf, t$bs_rmse)), ]
  list(table = t, kb = t$kb[1], bdep = t$bdep[1], cb = t$cb[1])
}
all <- choose(sites)
loso <- do.call(rbind, lapply(sites, function(s) {
  ch <- choose(setdiff(sites, s), all$bdep)
  dep <- all$bdep
  if (s == "Cowlitz River")
    dep <- deps[which.min(vapply(deps, function(d) bs_rmse(ch$kb, d, ch$cb, s), numeric(1)))]
  x <- pick(score, ch$kb, dep)
  x <- x[x$cb == ch$cb & x$site == s, ]
  data.frame(held_out = s, kb = ch$kb, cb = signif(ch$cb, 3), bdep = dep, correct = x$correct, n = x$n,
             bs_rmse_held_out = round(bs_rmse(ch$kb, dep, ch$cb, s), 1))
}))

# Cowlitz River at the chosen kb and cb: orders and base saturation for each
# deposition (the trade-off between them)
cw <- do.call(rbind, lapply(deps, function(dep) {
  d <- pick(score, all$kb, dep)
  d <- d[d$cb == all$cb & d$site == "Cowlitz River", ]
  data.frame(bdep = dep, correct = paste0(d$correct, "/", d$n),
             bs_rmse = round(bs_rmse(all$kb, dep, all$cb, "Cowlitz River"), 1))
}))
# each kb at its best deposition
per_kb <- do.call(rbind, lapply(kbs, function(k) {
  t <- all$table[all$table$kb == k, ][1, ]
  d <- pick(score, k, t$bdep)
  d <- d[d$cb == t$cb, ]
  b <- pick(bs, k, t$bdep)
  b <- b[abs(log(b$cb) - log(t$cb)) < 1e-9, ]
  data.frame(kb = k, bdep = t$bdep, cb = signif(t$cb, 3),
             t(stats::setNames(paste0(d$correct, "/", d$n), d$site)),
             t(stats::setNames(round(b$rmse, 1), paste("BS RMSE", b$site))),
             all = paste0(t$correct, "/", t$n), bs_rmse = round(t$bs_rmse, 1), check.names = FALSE)
}))

md <- function(d) c(paste0("| ", paste(names(d), collapse = " | "), " |"),
                    paste0("|", paste(rep("---", ncol(d)), collapse = "|"), "|"),
                    apply(d, 1, function(x) paste0("| ", paste(trimws(x), collapse = " | "), " |")))
writeLines(c(
  if (tagged) "# M6 — Biocycling rate, cb and the Cowlitz River deposition" else "# M6 — Biocycling rate and cb",
  "",
  if (tagged) paste0("Generated by `dev/m6_kb.R` from scans of `dev/m6_bases.R` on the full scenario (kk = 1e-6): kb = ",
         paste(kbs, collapse = ", "), " yr-1; Cowlitz River base deposition `bdep` = ", paste(deps, collapse = ", "),
         " molc m-2 yr-1 (at `cb` = 0.1; it follows `cb`, `dev/m6_deposition.R`). For each pair cb is chosen on the ",
         "published Alfisol and Ultisol orders (ties to the middle); the pair on the orders, ties on the base ",
         "saturation error at the measured horizons (Cowlitz River, Merced, Ventura; weighted by horizons).") else
    paste0("Generated by `dev/m6_kb.R` from scans of `dev/m6_bases.R` on the full scenario (kk = 1e-6): kb = ",
           paste(kbs, collapse = ", "), " yr-1. The deposition of every site comes from the rainfall and the ",
           "distance to the coast (`pg_deposition()`, `dev/m6_deposition.R`; Cowlitz River ",
           signif(base_dep_cowlitz, 3), " molc m-2 yr-1), no longer chosen here. For each kb cb is chosen on the ",
           "published Alfisol and Ultisol orders (ties to the middle); kb on the orders, ties on the base ",
           "saturation error at the measured horizons (Cowlitz River, Merced, Ventura; weighted by horizons)."),
  "",
  sprintf("Chosen: kb = %g yr-1, %scb = %s molc m-3 (%d of %d published orders, base saturation RMSE %.1f %%).",
          all$kb, if (tagged) sprintf("`bdep` = %g, ", all$bdep) else "", signif(all$cb, 3),
          all$table$correct[1], all$table$n[1], all$table$bs_rmse[1]),
  "",
  if (tagged) "## Each kb at its best deposition" else "## Each kb",
  "",
  md(if (tagged) per_kb else per_kb[, names(per_kb) != "bdep"]),
  "",
  if (tagged) c(sprintf("## Cowlitz River against the deposition (kb = %g, cb = %s)", all$kb, signif(all$cb, 3)),
                "", md(cw), ""),
  "## Leaving one chronosequence out",
  "",
  if (tagged) paste("kb and cb chosen without the site, scored on it. The deposition keeps its value when another",
                    "site is left out; with Cowlitz River left out it is the value that best fits Cowlitz River's base",
                    "saturation at that kb and cb (it cannot be chosen without the site).") else
    "kb and cb chosen without the site, scored on it (the deposition of every site comes from its rain).",
  "",
  md(if (tagged) loso else loso[, names(loso) != "bdep"]),
  ""
), "design/m6-kb-results.md")
saveRDS(list(kb = all$kb, cb = all$cb, bdep = all$bdep, table = all$table, loso = loso, cowlitz = cw, per_kb = per_kb),
        "dev/output/m6_kb.rds")
message(sprintf("kb = %g, bdep = %g, cb = %g", all$kb, all$bdep, all$cb))
