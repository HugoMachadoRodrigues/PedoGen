# Would the drainage and the gypsum tell the wet, saline soils that become
# sodic from those that do not? (design.md, section 6.3 item 24)
# No new fits: the held-out predictions of the sodium variants
# (dev/m5r_run.R), the water table of the soil survey
# (dev/m5r_seasonal_wt.R), the wells (dev/m5r_groundwater.R) and the gypsum,
# carbonate and salts of the horizons in the cached KSSL snapshot (labtaxa).
#   1. the salts and the drainage of the pedons by group, sodic (largest ESP
#      15 or more) and not, and how well each variable ranks them;
#   2. the share of the squared error of the ESP that each group holds;
#   3. the spread of the simulated ESP against that of the measured one;
#   4. the error left when a forest learns the residuals of the model from
#      these variables, by spatial fold, and that of a forest alone.
# Usage (after the fits): Rscript dev/sci_esp_drainage.R (under a minute, on
# five cores)
devtools::load_all(quiet = TRUE)
suppressMessages(library(aqp))
source("dev/m5r_common.R")
options(width = 140)
show <- function(x) print(x, digits = 3, row.names = FALSE)
d <- readRDS("dev/output/m5r_data.rds")
p <- d$pedons
n <- nrow(p)
sw <- readRDS("dev/output/m5r_seasonal_wt.rds")
gw <- readRDS("dev/output/m5r_groundwater.rds")
h <- aqp::horizons(labtaxa::load_labtaxa())
h <- h[h$pedon_key %in% p$pedon_key & h$hzn_top < 200, ]
largest <- function(x, by) {
  as.numeric(tapply(x, by, function(z) if (any(is.finite(z))) max(z[is.finite(z)]) else NA))
}
key <- factor(h$pedon_key, p$pedon_key)
j <- match(p$pedon_key, sw$pedon_key)
g <- match(p$pedon_key, gw$pedon_key)
k <- data.frame(factors(p), fold = p$fold, block = p$block, wet_months = sw$wet_months[j], wt_min = pmin(sw$wt_min[j], 10),
                c_gw = gw$c_gw[g], f_gw = gw$f_gw[g], map = p$map,
                gypsum = largest(h$corrected_gypsum_lt_2_mm, key), caco3 = largest(h$caco3_lt_2_mm, key),
                ec = largest(h$electrical_conductivity_satx, key),
                esp = largest(d$obs$esp, factor(d$obs$profile, seq_len(n))))
k$sodic <- k$esp >= 15
wet <- k$wet_months > 0
saline <- (k$c_gw >= 10) %in% TRUE
k$group <- ifelse(wet & saline, "wet, saline", ifelse(saline, "saline only", ifelse(wet, "wet only", "neither")))
GROUPS <- c("wet, saline", "saline only", "wet only", "neither")

cat("Pedons with ESP measured: gypsum and carbonate (%, largest of the profile), conductivity of the paste\n")
cat("(dS m-1, largest), wells within 10 km (molc m-3; f_gw: share of sodium), rain (mm), drainage class\n")
x <- k[!is.na(k$sodic), ]
med <- function(v) stats::median(v, na.rm = TRUE)
show(do.call(rbind, lapply(GROUPS, function(a) do.call(rbind, lapply(c(TRUE, FALSE), function(s) {
  z <- x[x$group == a & x$sodic == s, ]
  data.frame(group = a, sodic = s, pedons = nrow(z), gypsum_n = sum(!is.na(z$gypsum)), with_gypsum = mean(z$gypsum > 0, na.rm = TRUE),
             caco3 = med(z$caco3), ec_n = sum(!is.na(z$ec)), ec = med(z$ec), c_gw = med(z$c_gw), f_gw = med(z$f_gw),
             wet_months = med(z$wet_months), drainage = mean(z$drainage_class), rain = med(z$map))
})))))

cat("\nChance that a sodic pedon has the larger value than a non-sodic one (0.5: no information), with the 95 %\n")
cat("bootstrap over the pedons, and the pedons of each kind that have the variable\n")
auc <- function(v, s) {
  a <- v[s]
  b <- v[!s]
  (sum(rank(c(a, b))[seq_along(a)]) - length(a) * (length(a) + 1) / 2) / (length(a) * length(b))
}
show(do.call(rbind, lapply(c("wet, saline", "all wet"), function(a) {
  z <- if (a == "all wet") x[x$group %in% c("wet, saline", "wet only"), ] else x[x$group == a, ]
  do.call(rbind, lapply(c("gypsum", "caco3", "drainage_class", "wet_months", "wt_min", "c_gw", "f_gw", "map", "ec"), function(v) {
    y <- z[is.finite(z[[v]]), ]
    set.seed(1)
    bt <- replicate(1000, {
      i <- c(sample(which(y$sodic), replace = TRUE), sample(which(!y$sodic), replace = TRUE))
      auc(y[[v]][i], y$sodic[i])
    })
    ci <- stats::quantile(bt, c(0.025, 0.975))
    data.frame(group = a, var = v, sodic = sum(y$sodic), not = sum(!y$sodic), chance = auc(y[[v]], y$sodic), low = ci[[1]], high = ci[[2]])
  }))
})))

MODELS <- c("known_chemgw", "known_chemwt", "linear_chemgw", "linear_chemwt")
e <- do.call(rbind, lapply(MODELS, function(m) do.call(rbind, lapply(1:5, function(f) {
  q <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", f, m))$pred
  data.frame(model = m, fold = f, i = which(p$fold == f)[q$profile], mid = (q$top + q$bottom) / 2, esp = q$esp, pred = q$pred_esp)
}))))
e <- e[is.finite(e$esp) & e$esp > 0, ]
e$e <- log(e$pred / e$esp)
e$group <- k$group[e$i]
e$sodic <- k$sodic[e$i]
cat("\nESP of the held-out horizons: share of the squared log error by group, and RMSLE of all the horizons and of\n")
cat("all but that group\n")
show(do.call(rbind, lapply(c("known_chemwt", "linear_chemwt"), function(m) do.call(rbind, lapply(GROUPS, function(a) do.call(rbind, lapply(c(TRUE, FALSE), function(s) {
  z <- e[e$model == m, ]
  w <- z$group == a & z$sodic == s
  data.frame(model = m, group = a, sodic = s, pedons = length(unique(z$i[w])), horizons = sum(w), rmsle = sqrt(mean(z$e[w]^2)), bias = mean(z$e[w]),
             share = sum(z$e[w]^2) / sum(z$e^2), all = sqrt(mean(z$e^2)), all_without = sqrt(mean(z$e[!w]^2)))
})))))))

cat("\nSpread of the ESP of the held-out horizons (log): sd, correlation of simulated and measured; RMSLE of the\n")
cat("model, of the line of the measured on the simulated and of the mean alone, both learned on the other folds;\n")
cat("slope of that line; quantiles 5, 50 and 95 in %\n")
out_of_fold <- function(z, f) unlist(lapply(1:5, function(i) {
  stats::predict(stats::lm(f, z[z$fold != i, ]), z[z$fold == i, ]) - z$y[z$fold == i]
}))
spread <- lapply(stats::setNames(MODELS, MODELS), function(m) {
  z <- e[e$model == m, ]
  data.frame(z, y = log(z$esp), x = log(z$pred), block = k$block[z$i])
})
qu <- function(v) paste(format(stats::quantile(v, c(0.05, 0.5, 0.95)), digits = 1, nsmall = 1, trim = TRUE), collapse = " / ")
show(do.call(rbind, lapply(MODELS, function(m) {
  z <- spread[[m]]
  data.frame(model = m, sd_measured = stats::sd(z$y), sd_simulated = stats::sd(z$x), r = stats::cor(z$x, z$y), rmsle = sqrt(mean(z$e^2)),
             line = sqrt(mean(out_of_fold(z, y ~ x)^2)), mean_alone = sqrt(mean(out_of_fold(z, y ~ 1)^2)),
             slope = stats::coef(stats::lm(y ~ x, z))[[2]], measured = qu(z$esp), simulated = qu(z$pred))
})))
cat("\nSeasonal water table (_chemwt) minus the wells alone (_chemgw): correlation and RMSLE, with the 95 % bootstrap\n")
cat("over the 1-degree blocks\n")
show(do.call(rbind, lapply(c("known", "linear"), function(a) {
  u <- spread[[paste0(a, "_chemwt")]]
  v <- spread[[paste0(a, "_chemgw")]]
  stopifnot(nrow(u) == nrow(v), all(u$i == v$i), all(u$esp == v$esp))
  f <- function(j) c(stats::cor(u$x[j], u$y[j]) - stats::cor(v$x[j], v$y[j]), sqrt(mean(u$e[j]^2)) - sqrt(mean(v$e[j]^2)))
  b <- split(seq_len(nrow(u)), u$block)
  set.seed(1)
  bt <- replicate(1000, f(unlist(b[sample.int(length(b), replace = TRUE)])))
  ci <- apply(bt, 1, stats::quantile, c(0.025, 0.975))
  data.frame(models = a, what = c("r", "rmsle"), difference = f(seq_len(nrow(u))), low = ci[1, ], high = ci[2, ])
})))

# What the variables could add, however the process used them: a forest on
# the residuals of the training folds' held-out predictions. The missing
# values take the median and a flag.
fill <- function(v, names) {
  do.call(cbind, lapply(names, function(a) {
    z <- v[[a]]
    out <- data.frame(ifelse(is.finite(z), z, med(z)))
    if (any(!is.finite(z))) out$missing <- as.numeric(!is.finite(z))
    stats::setNames(out, paste0(a, c("", "_missing"))[seq_along(out)])
  }))
}
SETS <- list(factors = FACTORS, "+ water table and wells" = c(FACTORS, "wet_months", "wt_min", "c_gw", "f_gw"),
             "+ gypsum" = c(FACTORS, "wet_months", "wt_min", "c_gw", "f_gw", "gypsum"),
             "+ gypsum and carbonate" = c(FACTORS, "wet_months", "wt_min", "c_gw", "f_gw", "gypsum", "caco3"),
             "+ conductivity" = c(FACTORS, "wet_months", "wt_min", "c_gw", "f_gw", "gypsum", "caco3", "ec"))
tab <- lapply(SETS, function(s) fill(k, s))
rms <- function(v) sqrt(mean(v^2))
cat("\nESP, RMSLE mean of the folds: the model, and the model corrected by a forest on its residuals\n")
jobs <- expand.grid(fold = 1:5, model = c("known_chemwt", "linear_chemwt", "no model"), stringsAsFactors = FALSE)
res <- parallel::mclapply(seq_len(nrow(jobs)), function(q) {
  m <- jobs$model[q]
  f <- jobs$fold[q]
  z <- if (m == "no model") transform(e[e$model == "known_chemwt", ], e = -log(esp)) else e[e$model == m, ]
  a0 <- data.frame(mid = z$mid, log_clay0 = log(p$clay0[z$i]))
  after <- vapply(tab, function(t) {
    a <- data.frame(a0, t[z$i, ])
    rf <- ranger::ranger(x = a[z$fold != f, ], y = z$e[z$fold != f], num.trees = 300, seed = 1, num.threads = 1)
    rms(z$e[z$fold == f] - stats::predict(rf, a[z$fold == f, ], num.threads = 1)$predictions)
  }, 0)
  data.frame(model = m, alone = if (m == "no model") NA else rms(z$e[z$fold == f]), t(after), check.names = FALSE)
}, mc.cores = 5)
res <- do.call(rbind, res)
show(do.call(rbind, lapply(unique(res$model), function(m) data.frame(model = m, t(colMeans(res[res$model == m, -1])), check.names = FALSE))))
