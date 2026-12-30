# What is left to the random forest below 60 cm, told the same topsoil
# (design.md, section 6.3 item 43). The reference (linear_cm14xtg) with the
# input found from the lowest horizon above 30 cm and a clay that follows it
# (n_min = 1) is still behind a forest told the same, below 60 cm and in folds
# 3 and 5 (section 45 of m5-regional-results.md). No fit is made.
#
# Written on 2026-12-30 before any of the results was seen. The forest is told
# what the function is told (the lowest horizon above 30 cm and its depth) and
# the other horizons above 30 cm too (their mean and gradient).
# 1. `where`: the squared error of the model less that of the forest below 60
#    cm, by fold, depth, rain and block, and by the carbon measured. A group
#    of pedons is the cause if it holds a quarter of the lead or more and no
#    more than a tenth of the horizons.
# 2. `causes`: the error of the model is corrected on the other folds by a
#    regression on one thing at a time, linear, with a slope that changes with
#    depth:
#      depth     the mean profile is wrong
#      own       its own prediction: it carries too much (slope below one) or
#                too little of the differences between topsoils to depth
#      floor     the share of its carbon that does not follow the input (the
#                inherited carbon)
#      dry       the rain below 300 mm (section 31: too much carbon there)
#      clay      the clay it simulates in the horizon
#      measured  the clay measured in the horizon: not known to either, what
#                a better clay would give
#    One is a cause if it lowers the RMSLE below 60 cm with its interval below
#    zero and by more than 1 %.
# After the results of 1 and 2 (the lead is spread, no one thing corrects the
# model) and before those of 3 and 4:
# 3. `ladder`: the forest with less: the topsoil and the depth alone, then one
#    group of factors more; all of them learned on the 600 pedons of the model;
#    and a regression on the depth and the lowest horizon (`line`). If the
#    topsoil and the depth alone are ahead of the model, the shape of its
#    profile is what it lacks; if not, it is what the factors add.
# 4. `space <km>`: the forest learned without the pedons closer than 50, 100
#    or 200 km to the block it predicts, and without as many pedons drawn from
#    the others (the control). If the lead over the model shrinks by half or
#    more against the control, the forest knows the place from its neighbours,
#    which a model of the processes does not. `spacetable` then also gives the
#    model the mean of its errors at the pedons around, those of the other
#    folds, as kriging does, with the range and the noise chosen on the other
#    folds. It is a cause by the rule of 2.
# Usage (from the package root, after dev/sci_told_forest.R default):
#   Rscript dev/sci_deep_rest.R <where|causes|ladder>; space <50|100|200> in
#   parallel, then spacetable
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
options(width = 150)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
draws <- function(block, f, n = 500) {
  k <- split(seq_along(block), block)
  set.seed(1)
  replicate(n, f(unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE)))
}
versus <- function(e1, e0, block) {
  b <- stats::quantile(draws(block, function(j) rms(e1[j]) - rms(e0[j])), c(0.025, 0.975), names = FALSE)
  data.frame(before = rms(e0), after = rms(e1), difference = rms(e1) - rms(e0), low = b[1], high = b[2])
}

# the case of dev/sci_told_forest.R `default`: lowest, n_min = 1, to 30 cm
CASE <- 3L
q <- do.call(rbind, lapply(1:5, function(f) {
  z <- readRDS(sprintf("dev/output/m5r_deepinput_%d.rds", f))
  s <- readRDS(sprintf("dev/output/m5r_shape_%d.rds", f))$lambda[[4]]
  data.frame(fold = f, i = z$i, top = z$top, bottom = z$bottom, mid = (z$top + z$bottom) / 2, y = z$y,
             told = readRDS(sprintf("dev/output/m5r_lowestdef_%d.rds", f))[[CASE]], inherited = s[, "inherited"])
}))
# clay and carbon (%) as measured, by the pedon and the depth of the horizon
own <- match(paste(q$i, q$top, q$bottom), paste(d$obs$profile, d$obs$top, d$obs$bottom))
stopifnot(!anyNA(own))
q$clay <- d$obs$clay[own]
q$oc <- d$obs$oc[own]
q$ph <- d$obs$ph[own]
q <- q[is.finite(q$y), ]
q$block <- d$pedons$block[q$i]
up <- which(q$mid <= 30)
P <- factor(q$i, sort(unique(q$i[up])))
per <- function(f) vapply(split(up, P[up]), f, 0)[as.integer(P)]
q$topsoil <- per(function(j) mean(q$y[j]))
q$lowest <- per(function(j) q$y[j[which.max(q$mid[j])]])
q$lowest_mid <- per(function(j) max(q$mid[j]))
q$gradient <- per(function(j) {
  x <- (q$mid[j] - mean(q$mid[j])) / 10
  sum(x * (q$y[j] - mean(q$y[j]))) / (sum(x^2) + 1)
})
p <- d$pedons[q$i, ]
X <- data.frame(q[, c("mid", "topsoil", "lowest", "lowest_mid", "gradient")], factors(p), log_clay0 = log(p$clay0), log_age = log(p$age_prior))
low <- which(q$mid > 30 & !is.na(P))
# the forest learns on all the horizons below 30 cm, as in section 45
forest <- numeric(length(low))
for (f in 1:5) {
  tr <- q$fold[low] != f
  m <- ranger::ranger(x = X[low[tr], ], y = q$y[low[tr]], num.trees = 500, min.node.size = 20, seed = 1, num.threads = 2)
  forest[!tr] <- stats::predict(m, X[low[!tr], ], num.threads = 2)$predictions
}
e <- (q$y - q$told)[low]
r <- q$y[low] - forest
z <- q[low, ]
z$rain <- p$map[low]
deep <- which(z$mid > 60)

if (part == "ladder") {
  told_of <- c("mid", "topsoil", "lowest", "lowest_mid", "gradient")
  GROUPS <- list(climate = c("mat", "log_map", "prec_seasonality"), relief = c("elevation_km", "log_slope", "drainage_class"),
                 "parent material" = grep("^pm_", names(X), value = TRUE), clay = "log_clay0", age = "log_age")
  key <- d$pedons$pedon_key
  used <- lapply(1:5, function(f) {
    o <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))
    match(o$train[seq_len(o$n_kssl)], key)
  })
  learn <- function(use, own = FALSE, seed = 1) {
    out <- numeric(length(low))
    for (f in 1:5) {
      te <- z$fold == f
      tr <- if (own) z$i %in% used[[f]] else !te
      stopifnot(!any(te & tr))
      m <- ranger::ranger(x = X[low[tr], use], y = z$y[tr], num.trees = 300, min.node.size = 20, seed = seed, num.threads = 2)
      out[te] <- stats::predict(m, X[low[te], use], num.threads = 2)$predictions
    }
    z$y - out
  }
  line <- numeric(length(low))
  M <- data.frame(y = z$y, mid = z$mid, lowest = z$lowest, at = z$lowest_mid)
  for (f in 1:5) {
    tr <- z$fold != f
    line[!tr] <- M$y[!tr] - stats::predict(stats::lm(y ~ splines::ns(mid, 3) * lowest + at, M[tr, ]), M[!tr, ])
  }
  E <- c(list("line" = line, "topsoil and depth" = learn(told_of)), lapply(GROUPS, function(g) learn(c(told_of, g))),
         list("all" = r, "all, pedons of the model" = learn(names(X), TRUE), "topsoil and depth, pedons of the model" = learn(told_of, TRUE)))
  cat("Below 60 cm, against the model told\n")
  show(do.call(rbind, lapply(names(E), function(n) data.frame(forest = n, versus(E[[n]][deep], e[deep], z$block[deep])))))
  cat("\nby fold\n")
  print(round(vapply(c(list(model = e), E[c(1, 2, 8, 9)]), function(v) tapply(v[deep], z$fold[deep], rms), numeric(5)), 3))
}

if (part %in% c("space", "spacetable")) {
  rad <- pi / 180
  lat <- d$pedons$lat * rad
  lon <- d$pedons$lon * rad
  km <- 2 * 6371 * asin(sqrt(pmin(sin(outer(lat, lat, "-") / 2)^2 + outer(cos(lat), cos(lat)) * sin(outer(lon, lon, "-") / 2)^2, 1)))
  stopifnot(is.matrix(km))
}
if (part == "space") {
  far <- as.numeric(commandArgs(trailingOnly = TRUE)[2])
  set.seed(1)
  out <- matrix(NA_real_, length(low), 3, dimnames = list(NULL, c("without", "control", "taken")))
  for (b in unique(z$block)) {
    te <- which(z$block == b)
    from <- unique(z$i[z$fold != z$fold[te[1]]])
    close <- from[apply(km[from, unique(z$i[te]), drop = FALSE], 1, min) < far]
    drawn <- from[sample.int(length(from), length(close))]
    for (k in 1:2) {
      tr <- which(z$i %in% setdiff(from, list(close, drawn)[[k]]))
      m <- ranger::ranger(x = X[low[tr], ], y = z$y[tr], num.trees = 200, min.node.size = 20, seed = 1, num.threads = 1)
      out[te, k] <- z$y[te] - stats::predict(m, X[low[te], ], num.threads = 1)$predictions
    }
    out[te, 3] <- length(close)
  }
  saveRDS(out, sprintf("dev/output/m5r_deeprest_space_%d.rds", far))
}
if (part == "spacetable") {
  for (far in c(50, 100, 200)) {
    s <- readRDS(sprintf("dev/output/m5r_deeprest_space_%d.rds", far))
    cat("\nWithout the pedons closer than", far, "km (", stats::median(s[!duplicated(z$i), 3]), "in the median ), below 60 cm\n")
    b <- z$block[deep]
    show(rbind(data.frame(of = "forest without, against the model", versus(s[deep, 1], e[deep], b)), data.frame(of = "control, against the model", versus(s[deep, 2], e[deep], b)),
               data.frame(of = "without, against the control", versus(s[deep, 1], s[deep, 2], b))))
  }
  # one error of the model for each pedon and depth class, from those of the
  # pedons of the other folds: they are held-out errors too
  cat("\nThe errors of the model below 60 cm at two pedons, by the distance between them\n")
  own <- vapply(split(e[deep], factor(z$i[deep], unique(z$i[deep]))), mean, 0)
  id <- as.integer(names(own))
  D <- km[id, id]
  two <- which(upper.tri(D) & D < 800, arr.ind = TRUE)
  g <- cut(D[two], c(-1, 2, 10, 25, 50, 100, 200, 400, 800))
  v <- own - mean(own)
  show(data.frame(km = levels(g), pairs = as.vector(table(g)), correlation = as.vector(tapply(v[two[, 1]] * v[two[, 2]], g, mean)) / mean(v^2)))
  RANGE <- c(10, 25, 50, 100, 200)
  NOISE <- c(0.5, 1, 2, 4)
  grid <- expand.grid(range = RANGE, noise = NOISE)
  fold <- d$pedons$fold[id]
  R <- vapply(seq_len(nrow(grid)), function(k) {
    K <- exp(-D / grid$range[k])
    out <- numeric(length(id))
    for (f in 1:5) {
      tr <- fold != f
      a <- mean(own[tr])
      out[!tr] <- a + K[!tr, tr] %*% solve(K[tr, tr] + diag(grid$noise[k], sum(tr)), own[tr] - a)
    }
    e[deep] - out[match(z$i[deep], id)]
  }, numeric(length(deep)))
  best <- vapply(1:5, function(f) which.min(apply(R[z$fold[deep] != f, ], 2, rms)), 0L)
  near <- R[cbind(seq_along(deep), best[z$fold[deep]])]
  cat("\nThe model with the errors of the pedons around; range and noise chosen on the other folds\n")
  show(grid[best, ])
  show(rbind(data.frame(of = "with the errors around, against the model", versus(near, e[deep], z$block[deep])),
             data.frame(of = "forest, against it", versus(r[deep], near, z$block[deep]))))
}

if (part == "where") {
  cat(length(low), "horizons below 30 cm, of them", length(deep), "below 60 cm\n")
  show(rbind(data.frame(depth = "below 30 cm", versus(r, e, z$block)), data.frame(depth = "below 60 cm", versus(r[deep], e[deep], z$block[deep])),
             data.frame(depth = "30-60 cm", versus(r[-deep], e[-deep], z$block[-deep]))))
  gain <- (e^2 - r^2)[deep]
  z <- z[deep, ]
  e <- e[deep]
  r <- r[deep]
  table_by <- function(g) {
    show(do.call(rbind, lapply(split(seq_along(g), g, drop = TRUE), function(j) {
      data.frame(class = as.character(g[j[1]]), pedons = length(unique(z$i[j])), n = length(j), horizons = length(j) / length(g), lead = sum(gain[j]) / sum(gain),
                 model = rms(e[j]), forest = rms(r[j]), bias_model = mean(e[j]), bias_forest = mean(r[j]))
    })))
    cat("\n")
  }
  cat("\nBelow 60 cm: share of the horizons and of the lead of the forest\n")
  table_by(z$fold)
  table_by(cut(z$mid, c(60, 80, 100, 130, 200)))
  table_by(cut(z$rain, c(0, 150, 200, 300, 600, 1000, 5000), dig.lab = 5))
  cat("by the carbon measured (%): what is below the reach of the method has a large error in the log\n")
  table_by(cut(z$oc, c(-1, 0.05, 0.1, 0.2, 0.5, 1, 100)))
  s <- vapply(split(seq_along(gain), z$block), function(j) sum(gain[j]), 0)
  b <- names(sort(s, decreasing = TRUE))
  cat("blocks (latitude, longitude) with the largest lead\n")
  table_by(factor(ifelse(z$block %in% b[1:10], z$block, "the others"), c(b[1:10], "the others")))
  cat("lead without the first blocks (RMSLE of the model, of the forest)\n")
  show(do.call(rbind, lapply(c(0, 1, 2, 3, 5, 10), function(k) {
    j <- !z$block %in% b[seq_len(k)]
    data.frame(without = k, n = sum(j), versus(r[j], e[j], z$block[j]))
  })))
}

if (part == "causes") {
  G <- list(depth = character(0), own = "told", floor = "floor", dry = "dry", clay = "simulated", measured = "log_clay")
  sim <- function(f) {
    fit <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))$fit
    fit$processes <- setdiff(fit$processes, "radiocarbon")
    s <- subset_pedons(d, which(d$pedons$fold == f))
    g <- fit$age_factor[s$pedons$age_group]
    k <- which(d$pedons$fold == f)
    a <- pg_predict_dpl(fit, s$obs[, c("profile", "top", "bottom")], GRID, age = s$pedons$age_prior * ifelse(is.na(g), 1, g), covariates = factors(s$pedons),
                        initial_clay = s$pedons$clay0, forcing = forcing_of(s$pedons), vars = "clay")
    data.frame(key = paste(k[s$obs$profile], s$obs$top, s$obs$bottom), clay = a$pred_clay)
  }
  torch::torch_set_num_threads(2L)
  file <- "dev/output/m5r_deeprest_clay.rds"
  if (!file.exists(file)) saveRDS(do.call(rbind, lapply(1:5, sim)), file)
  s <- readRDS(file)
  z$simulated <- log(s$clay[match(paste(z$i, z$top, z$bottom), s$key)])
  z$log_clay <- log(pmax(z$clay, 5))
  z$floor <- z$inherited / exp(z$told)
  z$dry <- pmax(log(300 / z$rain), 0)
  G$all <- c("told", "floor", "dry", "simulated")
  has <- deep[stats::complete.cases(z[deep, unique(unlist(G))])]
  cat(length(has), "of", length(deep), "horizons below 60 cm with all of them\n")
  fix <- function(use) {
    x <- z[has, use, drop = FALSE]
    M <- data.frame(splines::ns(z$mid[has], 2), x, x * (z$mid[has] - 100) / 40)
    out <- numeric(length(has))
    for (f in 1:5) {
      tr <- z$fold[has] != f
      out[!tr] <- stats::predict(stats::lm(e[has][tr] ~ ., M[tr, , drop = FALSE]), M[!tr, , drop = FALSE])
    }
    e[has] - out
  }
  E <- lapply(G, fix)
  b <- z$block[has]
  show(do.call(rbind, lapply(names(E), function(n) data.frame(corrected_by = n, versus(E[[n]], e[has], b)))))
  cat("\nthe forest, against the model\n")
  show(versus(r[has], e[has], b))
  cat("\nby fold\n")
  print(round(vapply(c(list(model = e[has]), E, list(forest = r[has])), function(v) tapply(v, z$fold[has], rms), numeric(5)), 3))
  cat("\nmeasured on predicted (log), below 60 cm: slope of the model", format(stats::cov(z$y[has], z$told[has]) / stats::var(z$told[has]), digits = 2), ", of the forest",
      format(stats::cov(z$y[has], forest[has]) / stats::var(forest[has]), digits = 2), "; sd measured", format(stats::sd(z$y[has]), digits = 2), ", model",
      format(stats::sd(z$told[has]), digits = 2), ", forest", format(stats::sd(forest[has]), digits = 2), "\n")
}
