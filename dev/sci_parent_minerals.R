# Whether the primary minerals of the parent material set how much clay a soil
# forms (design/m5-regional-results.md, section 40). No new fit.
# Usage (from the package root):
#   Rscript dev/sci_parent_minerals.R formed <fold>
#     (the folds in parallel) the clay of the held-out pedons at the rates of
#     the reference (linear_cm14xtg), and the part of it formed by weathering.
#     Writes dev/output/m5r_formed_<fold>.rds.
#   Rscript dev/sci_parent_minerals.R rock
#
# Weathering, movement and mixing are linear in the minerals, so a stock `f`
# times that of the fit gives the clay reference + (f - 1) formed.
#
# The test of `rock`, set on 2026-12-29 before any of these errors was seen by
# rock. One `f` for each class of rock of the state geologic maps (USGS), from
# the pedons of the other folds: least squares of the log error, each pedon
# counting one, with a normal prior on log f (0, sd 0.5) at an error of 0.5.
# The rock tells the stock if the clay of the held-out pedons is better than
# with one `f` for all (95 % bootstrap interval of the difference of the RMSLE,
# over the blocks, below zero) and by 1 % or more.
#   Rscript dev/sci_parent_minerals.R counts
#     what the laboratory counted (dev/output/kssl_minerals.rds, from
#     dev/m5r_minerals_download.R), without the clay errors.
#   Rscript dev/sci_parent_minerals.R minerals
#   Rscript dev/sci_parent_minerals.R left <fold>
#     (the folds in parallel) the primary minerals left in the horizons with
#     grains counted or elements measured. Writes dev/output/m5r_left_<fold>.rds.
#   Rscript dev/sci_parent_minerals.R loss
#   Rscript dev/sci_parent_minerals.R grains
#     the grains for the fits `_cm14xtgw` (section 41): the pedons of uniform
#     sediment with two horizons or more. Writes dev/output/m5r_grains.rds.
#
# The test of `minerals`, set on 2026-12-29 after reading the counts and before
# comparing them with any clay error.
#   What is measured: the resistant minerals (% of the grains of the coarse
#     silt or the sand). The rest, `w`, can weather.
#   The stock of a pedon: w of the deepest horizon counted, the least
#     weathered, times the silt and sand of the deepest horizon of the pedon
#     (kg m-3).
#   The model: a stock c (S / median S)^g times that of the fit, c and g from
#     the pedons of the other folds, as in `rock` (log c with the same prior,
#     g normal with mean 0 and sd 1).
#   The minerals set the stock if, on the pedons counted, the clay left out is
#   better than with c alone (95 % interval below zero, 1 % or more) and g is
#   above zero in every fold. In proportion to the minerals, g is 1.
#   Second question, not of the clay: the loss of weatherable minerals within
#   the pedon, log of w / (100 - w) in the shallowest horizon counted over that
#   in the deepest, against the loss the fits give the same two depths. The
#   parent material cancels where the sediment is uniform.
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
source("dev/m5r_common.R")
options(width = 160)
d <- readRDS("dev/output/m5r_data.rds")
rms <- function(e) sqrt(mean(e[is.finite(e)]^2))
YIELD <- 0.5 # `y`, held in the fits

# The pedons counted: weatherable share (%) of the grains by horizon, on the
# depths of the prepared data (litter taken off). Two size fractions of one
# horizon are averaged.
counted <- function() {
  g <- readRDS("dev/output/kssl_minerals.rds")$grains
  n <- function(v) suppressWarnings(as.numeric(v))
  g$w <- 100 - n(g$Resistant_Minerals_Total_Mineral_Soil)
  g <- g[!is.na(g$w), ]
  placed(stats::aggregate(w ~ pedon_key + hzn_top + hzn_bot, transform(g, hzn_top = n(hzn_top), hzn_bot = n(hzn_bot)), mean))
}
# Total sodium over zirconium and over titanium of the fine earth, by horizon
elements <- function() {
  e <- readRDS("dev/output/kssl_minerals.rds")$elements
  n <- function(v) suppressWarnings(as.numeric(v))
  e <- data.frame(pedon_key = e$pedon_key, hzn_top = n(e$hzn_top), hzn_bot = n(e$hzn_bot), na = n(e$sodium_major_element),
                  zr = n(e$zirconium_major_element), ti = n(e$titanium_major_element))
  e <- e[!is.na(e$na) & e$na > 0 & !is.na(e$zr) & e$zr > 0 & !is.na(e$ti) & e$ti > 0, ]
  placed(stats::aggregate(cbind(na, zr, ti) ~ pedon_key + hzn_top + hzn_bot, e, mean))
}
placed <- function(a) {
  a$i <- match(a$pedon_key, d$pedons$pedon_key)
  # the prepared depths start at the mineral soil: the one shift that puts the
  # clay horizons of the pedon on those of the laboratory
  a$shift <- vapply(seq_len(nrow(a)), function(j) {
    o <- d$obs[d$obs$profile == a$i[j], ]
    if (any(abs(o$top - a$hzn_top[j]) < 0.6 & abs(o$bottom - pmin(a$hzn_bot[j], 200)) < 0.6)) return(0)
    s <- a$hzn_top[j] - o$top[abs((o$bottom - o$top) - (a$hzn_bot[j] - a$hzn_top[j])) < 0.6]
    s <- s[s > 0 & s < 40]
    if (length(s)) min(s) else NA_real_
  }, 0)
  a$top <- a$hzn_top - a$shift
  a$bottom <- a$hzn_bot - a$shift
  a[order(a$i, a$hzn_top), ]
}
deepest_of <- function(x) x[!duplicated(x$i, fromLast = TRUE), ]
# silt and sand (kg m-3) of the deepest horizon of each pedon
coarse_mass <- function() {
  o <- d$obs
  j <- vapply(split(seq_len(nrow(o)), factor(o$profile, seq_len(nrow(d$pedons)))), function(q) q[which.max(o$top[q])], 0L)
  o$clay[j] * (100 / o$clay_total[j] - 1)
}

if (part == "formed") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", k))$fit
  tex <- readRDS("dev/output/m5r_texture.rds")
  stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
  d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
  i <- which(d$pedons$fold == k)
  s <- subset_pedons(d, i)
  q <- fit$age_factor[s$pedons$age_group]
  age <- s$pedons$age_prior * ifelse(is.na(q), 1, q)
  clay <- function(f, clay0) {
    pg_predict_dpl(f, s$obs, GRID, age = age, covariates = factors(s$pedons), initial_clay = clay0, forcing = forcing_of(s$pedons), vars = "clay")$pred_clay
  }
  out <- data.frame(fold = k, i = i[s$obs$profile], s$obs[, c("top", "bottom", "clay")], age = age[s$obs$profile],
                    reference = clay(fit, start_by_layer(s$pedons$clay0, s$obs, s$obs$ratio, 0.4)), formed = clay(fit, rep(1e-9, length(i))))
  saveRDS(list(pred = out, primary = exp(fit$net$log_primary)), sprintf("dev/output/m5r_formed_%d.rds", k))
}

# The primary minerals left, over those at the start, in the horizons with
# grains counted or elements measured, by the saved fits. Without the movement
# of the clay, minerals times the yield and clay formed add up to the same
# everywhere, mixed or not.
MODELS <- c(reference = "linear_cm14xtg", `start estimated` = "linear_cm14xtgc", `slow minerals` = "linear_cm14xtgs")
if (part == "left") {
  k <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  i <- which(d$pedons$fold == k)
  p <- d$pedons[i, ]
  out <- lapply(list(grains = counted(), elements = elements()), function(a) {
    a <- a[a$i %in% i & !is.na(a$top) & a$top >= 0 & a$top < 200, ]
    a$profile <- match(a$i, i)
    a$bottom <- pmin(a$bottom, 200)
    for (m in names(MODELS)) {
      fit <- readRDS(sprintf("dev/output/m5r_%d_%s.rds", k, MODELS[[m]]))$fit
      slow <- "slow_minerals" %in% fit$processes
      fit$processes <- c("weathering", "bioturbation", if (slow) "slow_minerals")
      q <- fit$age_factor[p$age_group]
      z <- pg_predict_dpl(fit, a, GRID, age = p$age_prior * ifelse(is.na(q), 1, q), covariates = factors(p), initial_clay = rep(1e-9, nrow(p)),
                          forcing = forcing_of(p), vars = "clay")
      a[[m]] <- 1 - z$pred_clay / (YIELD * (exp(fit$net$log_primary) + if (slow) 650 else 0))
    }
    a
  })
  saveRDS(out, sprintf("dev/output/m5r_left_%d.rds", k))
}

formed <- function() do.call(rbind, lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_formed_%d.rds", k))$pred))
# The log error of the clay of `r` with the stock times exp(theta)
error <- function(r, theta) log((r$reference + (exp(theta) - 1) * r$formed) / r$clay)
# The log factor that serves the rows `j` best
best <- function(r, j, sd = 0.5, noise = 0.5) {
  if (!length(j)) return(0)
  w <- 1 / stats::ave(j, r$i[j], FUN = length)
  stats::optimize(function(t) sum(w * error(r[j, ], t)^2) / (2 * noise^2) + t^2 / (2 * sd^2), c(-3, 3))$minimum
}
# The factor of each row by the class of its pedon, from the other folds
by_class <- function(r, class) {
  out <- numeric(nrow(r))
  for (k in 1:5) for (a in unique(class)) out[r$fold == k & class == a] <- best(r, which(r$fold != k & class == a))
  out
}
interval <- function(a, b, block, n = 2000) {
  key <- split(seq_along(a), block)
  set.seed(1)
  x <- replicate(n, {
    j <- unlist(key[sample.int(length(key), replace = TRUE)])
    rms(a[j]) - rms(b[j])
  })
  stats::quantile(x, c(0.025, 0.975))
}
compare <- function(r, errors, against = 2) {
  block <- d$pedons$block[r$i]
  do.call(rbind, lapply(seq_along(errors), function(m) {
    ci <- interval(errors[[m]], errors[[against]], block)
    data.frame(stock = names(errors)[m], rmsle = rms(errors[[m]]), difference = rms(errors[[m]]) - rms(errors[[against]]), low = ci[[1]], high = ci[[2]],
               per_cent = 100 * (rms(errors[[m]]) / rms(errors[[against]]) - 1))
  }))
}

# Class of rock of each pedon, from the first rock type of its map unit
rock_class <- function() {
  g <- readRDS("dev/output/m5r_geol_ages.rds")
  stopifnot(all(g$pedon_key == d$pedons$pedon_key))
  u <- do.call(rbind, lapply(c("CA", "OR", "WA"), function(s) {
    x <- utils::read.csv(sprintf("dev/output/usgs_geol/%scsv/%sunits.csv", s, s), stringsAsFactors = FALSE)
    names(x) <- tolower(names(x))
    x[, c("unit_link", "rocktype1")]
  }))
  t <- tolower(u$rocktype1[match(g$unit, u$unit_link)])
  ifelse(grepl("granodiorite|tonalite|granite|plutonic|quartz diorite|gneiss", t), "felsic plutonic",
  ifelse(grepl("basalt|tholeiite|gabbro|mafic volcanic|^diorite|peridotite|blueschist", t), "mafic",
  ifelse(grepl("andesite|dacite|rhyolite|intermediate volcanic|volcanic", t), "andesite to rhyolite",
  ifelse(grepl("sandstone|graywacke|arkose|conglomerate|sedimentary rock|limestone", t), "sandstone",
  ifelse(grepl("mudstone|shale|siltstone|argillite|slate|schist|clay or mud", t) & !grepl("clay or mud", t), "mudstone and slate",
  ifelse(grepl("loess|dune", t), "eolian",
  ifelse(grepl("glacial|outwash|till", t) & !grepl("non-glacial", t), "glacial", "alluvium and other")))))))
}

if (part == "rock") {
  r <- formed()
  rock <- rock_class()[r$i]
  e <- list(reference = error(r, 0), `one factor` = error(r, by_class(r, rep("all", nrow(r)))), `by rock` = error(r, by_class(r, rock)),
            `by parent material of the pedon` = error(r, by_class(r, d$pedons$pm_group[r$i])), `by both` = error(r, by_class(r, paste(rock, d$pedons$pm_group[r$i]))))
  cat("Clay of the held-out pedons (RMSLE), against one factor for all; the row `by rock` is the test\n")
  print(compare(r, e), digits = 3, row.names = FALSE)
  first <- !duplicated(r$i)
  all <- vapply(sort(unique(rock)), function(a) best(r, which(rock == a)), 0)
  cat("\nBy rock: the factor from all the folds, the clay formed over that predicted, and the mean log error of the reference\n")
  print(data.frame(pedons = c(table(rock[first])), horizons = c(table(rock)), factor = round(exp(all), 2),
                   formed = round(c(tapply(r$formed / r$reference, rock, mean)), 2), error = round(c(tapply(e$reference, rock, mean)), 2),
                   rmsle = round(c(tapply(e$reference, rock, rms)), 3)))
  # not part of the test: is it the rock, or what goes with it? The landform
  # tells the age; the glacial soils are young
  form <- d$pedons$age_group[r$i]
  theta <- by_class(r, form)
  z <- list(reference = e$reference, `one factor` = e$`one factor`, `by landform` = error(r, theta))
  s <- r
  s$reference <- r$reference + (exp(theta) - 1) * r$formed
  s$formed <- exp(theta) * r$formed
  z$`by landform and rock` <- error(s, by_class(s, rock))
  cat("\nNot part of the test: factors by landform, and by rock on top of them (against the landform alone)\n")
  print(compare(r, z, against = 3), digits = 3, row.names = FALSE)
  j <- rock != "glacial"
  cat("\nNot part of the test: the pedons off the glacial units\n")
  print(compare(r[j, ], lapply(e[1:3], `[`, j)), digits = 3, row.names = FALSE)
  # how much a stock of its own for each pedon could give at most: fitted on
  # the pedon itself, so a bound and not a prediction
  own <- vapply(split(seq_len(nrow(r)), r$i), function(j) best(r, j, sd = 1), 0)
  cat(sprintf("\nA stock fitted to each pedon itself (a bound): RMSLE %.3f; factor, quantiles 5, 25, 50, 75, 95 %%: %s\n",
              rms(error(r, own[as.character(r$i)])), paste(round(exp(stats::quantile(own, c(5, 25, 50, 75, 95) / 100)), 2), collapse = " ")))
}

if (part == "counts") {
  a <- counted()
  z <- deepest_of(a)
  cat(nrow(a), "horizons of", nrow(z), "pedons;", sum(is.na(a$shift)), "horizons not placed on the prepared depths,", sum(a$shift > 0, na.rm = TRUE), "shifted\n")
  cat("by fold:", table(d$pedons$fold[z$i]), "\n\nWeatherable grains (%) of the deepest horizon counted\n")
  show <- function(g) print(round(do.call(rbind, tapply(z$w, g, function(x) c(pedons = length(x), stats::quantile(x, c(0.1, 0.5, 0.9))))), 0))
  show(rock_class()[z$i])
  show(d$pedons$age_group[z$i])
  cat("\nTop of the deepest horizon counted (cm), quantiles:", stats::quantile(z$hzn_top), "\n")
  cat("Silt and sand of the deepest horizon (kg m-3), quantiles:", round(stats::quantile(coarse_mass()[z$i])), "\n")
  s <- z$w / 100 * coarse_mass()[z$i]
  cat("Weatherable silt and sand of the deepest horizon (kg m-3), quantiles:", round(stats::quantile(s)), "; mean", round(mean(s)), "\n")
  b <- d$pedons$block[z$i]
  set.seed(1)
  m <- replicate(2000, stats::median(s[unlist(split(seq_along(s), b)[sample.int(length(unique(b)), replace = TRUE)])]))
  cat("Its median, 95 % bootstrap over the blocks:", round(stats::quantile(m, c(0.025, 0.975))), "\n")
}

# c and g of the stock c x^g, `x` the log of the measure of each row, centred
fit_power <- function(r, j, x, noise = 0.5) {
  w <- 1 / stats::ave(j, r$i[j], FUN = length)
  stats::optim(c(0, 0), function(q) sum(w * error(r[j, ], q[1] + q[2] * x[j])^2) / (2 * noise^2) + q[1]^2 / (2 * 0.5^2) + q[2]^2 / 2,
               method = "BFGS")$par
}
power <- function(r, x) {
  theta <- numeric(nrow(r))
  par <- t(vapply(1:5, function(k) fit_power(r, which(r$fold != k), x), numeric(2)))
  for (k in 1:5) theta[r$fold == k] <- par[k, 1] + par[k, 2] * x[r$fold == k]
  list(theta = theta, par = par)
}
# the test on the pedons with a measure `m` (one value per pedon, NA without)
stock_test <- function(r, m) {
  r <- r[is.finite(m[r$i]) & m[r$i] > 0, ]
  x <- log(m[r$i])
  x <- x - stats::median(x[!duplicated(r$i)])
  p <- power(r, x)
  one <- by_class(r, rep("all", nrow(r)))
  # g held at 1
  prop <- numeric(nrow(r))
  s <- r
  s$reference <- r$reference + (exp(x) - 1) * r$formed
  s$formed <- exp(x) * r$formed
  prop <- by_class(s, rep("all", nrow(r)))
  cat("\n", length(unique(r$i)), " pedons, ", nrow(r), " horizons; c by fold ", paste(round(exp(p$par[, 1]), 2), collapse = " "),
      "; g by fold ", paste(round(p$par[, 2], 2), collapse = " "), "\n", sep = "")
  print(compare(r, list(reference = error(r, 0), `one factor` = error(r, one), `c x^g` = error(r, p$theta), `c x` = error(s, prop))), digits = 3, row.names = FALSE)
}

if (part == "minerals") {
  r <- formed()
  z <- deepest_of(counted())
  n <- nrow(d$pedons)
  w <- replace(rep(NA_real_, n), z$i, pmax(z$w, 1))
  mass <- coarse_mass()
  cat("Clay of the held-out pedons (RMSLE); x the weatherable silt and sand (kg m-3). `c x^g` against `one factor` is the test\n")
  stock_test(r, w / 100 * mass)
  cat("\nNot part of the test: x the weatherable share of the grains\n")
  stock_test(r, w)
  cat("\nNot part of the test: x the silt and sand, on the same pedons\n")
  stock_test(r, ifelse(is.na(w), NA, mass))
  cat("\nNot part of the test: the pedons of an age prior of 50 kyr or more\n")
  stock_test(r[d$pedons$age_prior[r$i] >= 5e4, ], w / 100 * mass)

  # total elements of the deepest horizon that has them
  e <- readRDS("dev/output/kssl_minerals.rds")$elements
  num <- function(v) suppressWarnings(as.numeric(v))
  e <- data.frame(i = match(e$pedon_key, d$pedons$pedon_key), top = num(e$hzn_top), na = num(e$sodium_major_element), k = num(e$potassium_major_element),
                  ca = num(e$calcium_major_element))
  e <- e[!is.na(e$na) & e$na > 0, ]
  e <- deepest_of(e[order(e$i, e$top), ])
  o <- d$obs
  bulk <- vapply(split(seq_len(nrow(o)), factor(o$profile, seq_len(n))), function(q) {
    q <- q[which.max(o$top[q])]
    o$clay[q] / o$clay_total[q] * 100
  }, 0)
  sodium <- replace(rep(NA_real_, n), e$i, 1e-6 * 5.61 * e$na) * bulk
  all <- replace(rep(NA_real_, n), e$i, 1e-6 * (5.61 * e$na + 3.30 * e$k + 6.44 * e$ca)) * bulk
  cat(sprintf("\nTotal elements: clay the sodium could form, median %.0f kg m-3 (quartiles %.0f to %.0f); with K and Ca %.0f\n", stats::median(sodium, na.rm = TRUE),
              stats::quantile(sodium, 0.25, na.rm = TRUE), stats::quantile(sodium, 0.75, na.rm = TRUE), stats::median(all, na.rm = TRUE)))
  cat("Not part of the test: x the clay the sodium could form\n")
  stock_test(r, sodium)
}

if (part == "loss") {
  r <- lapply(1:5, function(k) readRDS(sprintf("dev/output/m5r_left_%d.rds", k)))
  odds <- function(w) log(pmin(pmax(w, 1), 99) / (100 - pmin(pmax(w, 1), 99)))
  change <- texture_change(d)
  group <- cut(d$pedons$age_prior, c(0, 1.5e4, 3e4, Inf), c("15 kyr or less", "to 30 kyr", "over 30 kyr"))
  boot <- function(x, f = mean) {
    set.seed(1)
    stats::quantile(replicate(2000, f(sample.int(length(x), replace = TRUE))), c(0.025, 0.975))
  }
  # differences of the shallowest horizon and the deepest, 40 cm or more apart
  pairs_of <- function(a, measure) {
    a <- a[order(a$i, a$top), ]
    up <- a[!duplicated(a$i), ]
    lo <- deepest_of(a)
    out <- data.frame(i = up$i, measured = measure(up) - measure(lo))
    for (m in names(MODELS)) out[[m]] <- log(up[[m]] / lo[[m]])
    out[lo$top - up$top >= 40, ]
  }
  show <- function(l) {
    ci <- boot(l$measured, function(q) mean(l$measured[q]))
    # share of the loss of each model that is measured
    c(pedons = nrow(l), measured = mean(l$measured), low = ci[[1]], high = ci[[2]], colMeans(l[names(MODELS)]))
  }
  for (what in c("weatherable over resistant grains", "sodium over zirconium", "sodium over titanium")) {
    l <- switch(what,
      "weatherable over resistant grains" = pairs_of(do.call(rbind, lapply(r, `[[`, "grains")), function(x) odds(x$w)),
      "sodium over zirconium" = pairs_of(do.call(rbind, lapply(r, `[[`, "elements")), function(x) log(x$na / x$zr)),
      "sodium over titanium" = pairs_of(do.call(rbind, lapply(r, `[[`, "elements")), function(x) log(x$na / x$ti)))
    u <- l[change[l$i] < 0.4, ]
    cat("\nLog of the ", what, ", shallowest horizon less deepest, and the log of the minerals left in the fits\n", sep = "")
    by <- lapply(split(u, group[u$i]), function(z) if (nrow(z) > 4) show(z))
    print(round(do.call(rbind, c(list(all = show(l), `uniform sediment` = show(u)), by)), 2))
    for (m in names(MODELS)) {
      ci <- boot(u$measured, function(q) mean(u$measured[q]) / mean(u[[m]][q]))
      cat(sprintf("  uniform: measured over %s %.2f (%.2f to %.2f)\n", m, mean(u$measured) / mean(u[[m]]), ci[[1]], ci[[2]]))
    }
  }
}

if (part == "grains") {
  a <- counted()
  a <- a[!is.na(a$top) & a$top >= 0 & a$top < 200, ]
  a$bottom <- pmin(a$bottom, 200)
  a <- a[texture_change(d)[a$i] < 0.4 & stats::ave(a$i, a$i, FUN = length) > 1, ]
  w <- pmin(pmax(a$w, 1), 99)
  a$weatherable <- w / (100 - w)
  # error of a horizon: the spread within the pedons around their mean, which
  # holds the change with depth too
  r <- log(a$weatherable)
  sd <- sqrt(sum((r - stats::ave(r, a$i))^2) / (nrow(a) - length(unique(a$i))))
  cat(nrow(a), "horizons of", length(unique(a$i)), "pedons, by fold", table(d$pedons$fold[a$i[!duplicated(a$i)]]), "; sd within the pedon", round(sd, 3), "\n")
  saveRDS(list(obs = a[, c("i", "top", "bottom", "weatherable")], sd = sd), "dev/output/m5r_grains.rds")
}
