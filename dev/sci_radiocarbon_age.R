# The Delta-14C error of the ISRaD profiles of the region by soil age and
# depth, the inherited carbon fitted for each parent material and the
# carbon held by the clay (design.md, section 6.3 items 12 and 13).
# Ages are those of the profiles (dated, else the parent-material prior).
# Usage (after dev/m5r_radiocarbon_eval.R):
#   Rscript dev/sci_radiocarbon_age.R
ev <- readRDS("dev/output/m5r_radiocarbon_eval.rds")
RC <- readRDS("dev/output/m5r_radiocarbon.rds")
MODELS <- c("known_cd14", "known_ci14", "known_ci14f", "known_ci14d", "known_cj14", "known_cm14",
            "known_cm14k", "linear_cd14", "linear_ci14", "linear_ci14f", "linear_ci14d", "linear_cj14",
            "linear_cm14", "linear_cm14k", "known_cm14x", "linear_cm14x", "linear_cm14h", "linear_cm14xh")
p <- ev$pred[ev$pred$model %in% MODELS & is.finite(ev$pred$d14c), ]
p$age <- RC$pedons$age_prior[p$profile]
p$age_class <- cut(p$age, c(0, 5e3, 3e4, 1e5, Inf), labels = c("<5 kyr", "5-30", "30-100", ">100"))
p$depth <- cut(p$top, c(-1, 30, 60, 1000), labels = c("0-30", "30-60", ">=60"))
cat("Profiles by soil age and parent material\n")
u <- unique(p[, c("profile", "age_class")])
print(table(u$age_class, RC$pedons$pm_group[u$profile]))
cat("\nMedian observed Delta-14C (per mil) and horizons\n")
q <- p[p$model == MODELS[1], ]
print(stats::aggregate(d14c ~ age_class + depth, data = q,
                       FUN = function(x) c(median = stats::median(x), n = length(x))), digits = 3)
cat("\nBias (per mil) by soil age and depth\n")
a <- stats::aggregate(cbind(bias = pred_d14c - d14c) ~ model + age_class + depth, data = p, FUN = mean)
w <- stats::reshape(a, idvar = c("age_class", "depth"), timevar = "model", direction = "wide")
names(w) <- sub("^bias\\.", "", names(w))
print(w[order(w$age_class, w$depth), c("age_class", "depth", MODELS)], digits = 3, row.names = FALSE)
cat("\nRMSE (per mil), soils up to and older than 100 kyr\n")
r <- stats::aggregate(cbind(rmse = (pred_d14c - d14c)^2) ~ model + I(age > 1e5), data = p,
                      FUN = function(x) sqrt(mean(x)))
print(r, digits = 3, row.names = FALSE)
cat("\nInherited carbon (median kg C m-3, 0 below 0) and f14_inh by parent material\n")
pm_of <- function(e) {
  g <- c("alluvial", "residual", "eolian", "glacial", "volcanic")
  x <- vapply(g, function(k) e[[paste0("pm_", k)]] > 0.5, logical(length(e$c_inh)))
  ifelse(rowSums(x) > 0, g[max.col(x, ties.method = "first")], "other")
}
for (m in c("known_ci14", "linear_ci14", "known_ci14f", "linear_ci14f", "known_ci14d", "linear_ci14d",
            "known_cj14", "linear_cj14", "known_cm14", "linear_cm14", "known_cm14k",
            "linear_cm14k", "known_cm14x", "linear_cm14x", "linear_cm14h", "linear_cm14xh")) for (k in 1:5) {
  f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
  if (!file.exists(f)) next
  o <- readRDS(f)
  e <- o$fit$estimates
  pm <- pm_of(e)
  n <- length(o$train)
  cat(sprintf("%-13s %d  c_inh: %s | f14_inh: %s | k_inh %.2g, f_doc %.3f, age/prior %.2f\n", m, k,
              paste(sprintf("%s %.2f", sort(unique(pm)), pmax(tapply(e$c_inh, pm, stats::median), 0)), collapse = " "),
              paste(sprintf("%s %.2f", sort(unique(pm)), tapply(e$f14_inh, pm, stats::median)), collapse = " "),
              as.numeric((if (is.null(e$k_inh)) o$fit$start$k_inh else e$k_inh)[1]), as.numeric((if (is.null(e$f_doc)) o$fit$start$f_doc else e$f_doc)[1]),
              stats::median(o$fit$age[seq_len(n)] / o$age_prior[seq_len(n)])))
}
cat("\nThe deep pool, the inherited carbon and the carbon held by the clay, fitted together\n")
for (m in c("known_cj14", "linear_cj14", "known_cm14", "linear_cm14", "known_cm14k", "linear_cm14k",
            "known_cm14x", "linear_cm14x", "linear_cm14h", "linear_cm14xh")) for (k in 1:5) {
  f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
  if (!file.exists(f)) next
  e <- readRDS(f)$fit$estimates
  v <- function(nm) if (is.null(e[[nm]])) NA_real_ else as.numeric(e[[nm]][1])
  cat(sprintf("%-12s %d  f_doc %.4f, lambda_doc %.2f, k_doc %.2g | k_inh %.2g | f_min %.3f, q_min %.3f, k_min %.2g, x_min %.2f\n",
              m, k, v("f_doc"), v("lambda_doc"), v("k_doc"), v("k_inh"), v("f_min"), v("q_min"), v("k_min"), v("x_min")))
}
