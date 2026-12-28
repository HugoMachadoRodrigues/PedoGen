# Dated soils that no fit has seen: the Siuslaw River terraces, Oregon Coast
# Range, 0.041 to 990 kyr (design/m5-regional-results.md, section 37).
# Usage (from the package root): Rscript dev/sci_siuslaw.R
# Reads dev/output/siuslaw/siuslaw.csv (not in the repository): horizons, bulk
# density and organic carbon of Table A1 of Hunter et al. (2023, Geoderma 436,
# 116531); clay at 30 and 100 cm of Lindeburg et al. (2013), from the
# supplement of Obeidy and Polizzotto (2024, Geoderma 442, 116784), given to
# the horizons it was measured on.
#
# The test, set on 2026-12-27 before any prediction for these soils was
# computed. The fits are those of fold 3, which leaves out the KSSL pedons
# nearest to the terraces. RMSLE of the clay and of the SOC over the horizons
# to 200 cm; 95 % bootstrap over the profiles of the differences.
#   1. The reference tells the clay in time if it beats the starting clay left
#      unchanged (interval of the difference below zero).
#   2. Two clays do better than the reference if the interval of the clay is
#      below zero and that of the SOC is not above zero.
#   3. The filter holds if the same is true of two clays with the `phi` of the
#      reference.
# The starting clay is that of the deepest horizon of the youngest soil. Not
# part of the test: the same from the clay of T2 at 100 cm, without T1a.
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
options(width = 160)
d <- readRDS("dev/output/m5r_data.rds")
x <- utils::read.csv("dev/output/siuslaw/siuslaw.csv")
x <- x[x$top < 200, ]
x$bottom <- pmin(x$bottom, 200)
x$soc <- 10 * x$bd * x$soc_pct
x$clay <- 10 * x$bd * x$clay_pct
pr <- x[!duplicated(x$terrace), ]
x$profile <- match(x$terrace, pr$terrace)
ages <- 1000 * pr$age_kyr
# as chrono_pedons(): the published climate, the rest of the terraces
wc <- terra::extract(terra::rast("dev/output/worldclim/climate/wc2.1_10m/wc2.1_10m_bio_15.tif"), matrix(c(-123.64, 43.957), 1))[, 1]
p <- data.frame(mat = 10.25, map = 2175, prec_seasonality = wc, elevation = stats::median(pr$elevation, na.rm = TRUE),
                slope = stats::median(d$pedons$slope[d$pedons$age_group == "terrace"]), drainage_class = 3, pm_group = "alluvial")[rep(1, nrow(pr)), ]

one <- readRDS("dev/output/m5r_3_linear_cm14xtg.rds")
two <- readRDS("dev/output/m5r_3_linear_cm14xtg2.rds")
# two clays with the filter of the reference
held <- readRDS("dev/output/m5r_3_linear_cm14xtg2.rds")
stopifnot("phi" %in% held$fit$shared, "phi" %in% one$fit$shared)
held$fit$net$shared[match("phi", held$fit$shared)] <- one$fit$net$shared[match("phi", one$fit$shared)]
MODELS <- list(reference = one, `two clays` = two, `two clays, phi held` = held)

obs <- x[, c("profile", "top", "bottom", "soc", "clay")]
predict_from <- function(clay0) {
  lapply(MODELS, function(r) {
    pg_predict_dpl(r$fit, obs, GRID, age = ages, covariates = factors(p), initial_clay = rep(clay0, nrow(p)), forcing = forcing_of(p),
                   vars = c("soc", "clay"), fixed = if (!is.null(r$fi_par)) list(fi_par = r$fi_par))
  })
}
score <- function(e) sqrt(colMeans(e^2, na.rm = TRUE))
ci <- function(est, bt) sprintf("%+.3f (%+.3f to %+.3f)", est, stats::quantile(bt, 0.025), stats::quantile(bt, 0.975))
report <- function(clay0, keep) {
  q <- predict_from(clay0)
  for (v in c("clay", "soc")) {
    use <- which(!is.na(x[[v]]) & x[[v]] > 0 & x$terrace %in% keep)
    e <- sapply(q, function(r) log(r[[paste0("pred_", v)]][use] / x[[v]][use]))
    if (v == "clay") e <- cbind(`clay unchanged` = log(clay0 / x$clay[use]), e)
    rows <- split(seq_along(use), x$profile[use])
    set.seed(1)
    b <- replicate(1000, score(e[unlist(rows[sample.int(length(rows), replace = TRUE)]), , drop = FALSE]))
    s <- score(e)
    cat(sprintf("\n%s: %d horizons, %d profiles\n", v, length(use), length(rows)))
    print(data.frame(rmsle = round(s, 3), bias = round(colMeans(e), 3)))
    pairs <- list(c("two clays", "reference"), c("two clays, phi held", "reference"))
    if (v == "clay") pairs <- c(list(c("reference", "clay unchanged")), pairs)
    for (k in pairs) cat(sprintf("%s less %s: %s\n", k[1], k[2], ci(s[[k[1]]] - s[[k[2]]], b[k[1], ] - b[k[2], ])))
    if (v == "clay") {
      print(data.frame(terrace = x$terrace[use], kyr = x$age_kyr[use], top = x$top[use], bottom = x$bottom[use], observed = round(x$clay[use]),
                       round(sapply(q, function(r) r$pred_clay[use])), check.names = FALSE), row.names = FALSE)
    } else {
      print(data.frame(terrace = pr$terrace[as.integer(names(rows))], kyr = pr$age_kyr[as.integer(names(rows))],
                       round(t(sapply(rows, function(i) colMeans(e[i, , drop = FALSE]))), 2), check.names = FALSE), row.names = FALSE)
    }
  }
}
cat("Filter phi (m-1): reference", round(as.numeric(one$fit$estimates$phi[1]), 2), " two clays", round(as.numeric(two$fit$estimates$phi[1]), 2), "\n")
young <- x[x$profile == 1 & !is.na(x$clay), ]
cat("\n=== The test: starting clay", round(max(young$clay[which.max(young$top)]), 1), "kg m-3 (youngest soil) ===\n")
report(young$clay[which.max(young$top)], pr$terrace)
t2 <- x$clay[x$terrace == "T2" & x$top == 88]
cat("\n=== Not part of the test: starting clay", round(t2, 1), "kg m-3 (T2 at 100 cm), without T1a ===\n")
report(t2, setdiff(pr$terrace, "T1a"))
