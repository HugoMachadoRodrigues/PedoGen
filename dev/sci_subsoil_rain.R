# Does the life of the subsoil carbon depend on the rain? (design.md, section
# 6.3 item 48). Found by looking in dev/sci_clay_filling.R: below 60 cm the
# error of the Delta-14C of the radiocarbon profiles follows the rain (with
# more rain the measured carbon is older against the prediction). In the model
# the rain acts on the decay of the slow pool only (ks, learned from the
# factors); the depth of the input, the dissolved carbon, the deep pool and the
# carbon held by the clay do not know it. No fit is made: linear_cm14xtg.
#
# Written on 2026-12-31, after that look and before any result below.
# 1. `lead`: the lead was found on the same profiles, so it has to hold where
#    it was not looked at. It holds if
#    - with one value per site, the error follows the log of the rain with the
#      interval off zero, alone and with the age, the temperature and the clay;
#    - it has the same sign in the soils to 30 kyr and in the older ones;
#    - a line on the rain, learned without the site, lowers the RMSE of the
#      Delta-14C below 60 cm by more than 10 per mil, the interval below zero.
# 2. `run`, `table`: one rate at a time times (rain / median rain)^b, b from -1
#    to 1. The rate and b are chosen together without the site predicted, by the
#    loss of the fits (carbon and Delta-14C, all depths), so that the choice
#    among many laws is paid for. The law is worth new fits if, below 60 cm,
#    - the RMSE of the Delta-14C falls by more than 10 per mil, the interval
#      below zero (resampling the sites);
#    - the RMSLE of the carbon, of these profiles and of the held-out KSSL
#      pedons, does not rise by more than 1 %.
# Usage (from the package root, after the linear_cm14xtg fits and
# dev/sci_deep_input.R pools): Rscript dev/sci_subsoil_rain.R lead;
#   run <fold> in parallel; table
part <- commandArgs(trailingOnly = TRUE)[1]
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
options(width = 160)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon
POOLS <- c("Cf", "Cs", "Cd", "Ci", "Cm")
RATES <- c("lambda", "f_doc", "lambda_doc", "k_doc", "f_min", "q_min", "k_min", "k_inh")
LAWS <- rbind(data.frame(rate = "none", b = 0), expand.grid(rate = RATES, b = c(-1, -0.5, 0.5, 1), stringsAsFactors = FALSE))
MEDIAN <- stats::median(d$pedons$map)

if (part == "run") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  x <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))
  fit <- x$fit
  soil <- function(o, p, age, forcing, radio) {
    B <- nrow(p)
    X <- dpl_tensor(sweep(sweep(as.matrix(factors(p)), 2, fit$centre), 2, fit$scale, "/"))
    net <- lapply(fit$net[setdiff(names(fit$net), "U")], dpl_tensor)
    start <- do.call(pg_params, c(fit$start, list(B = 1L)))
    tr <- fit_transforms(c(fit$learn, fit$shared), fit$transform, legacy = TRUE)
    params <- dpl_params(net, start, fit$learn, fit$shared, X, seq_len(B), fit$climate, transform = tr)
    first <- dpl_state(net, dpl_start_clay(p$clay0, B, GRID) * torch::torch_exp(net$log_clay), GRID, B, dpl_iron(NULL, B))
    W <- pg_obs_design(cbind(o[, c("profile", "top", "bottom")], soc = 1), GRID)
    avg <- function(v) as.numeric(torch::as_array((v[W$profile, ] * W$W)$sum(dim = 2)$detach()))
    rain <- p$map / MEDIAN
    function(rate, b) {
      q <- params
      if (rate != "none") q[[rate]] <- params[[rate]] * dpl_tensor(rain^b)
      if (rate == "f_min") q[[rate]] <- q[[rate]]$clamp(max = 0.95)
      s <- torch::with_no_grad(pg_simulate(q, GRID, years = dpl_tensor(age), steps = fit$steps, forcing = forcing, state = first,
                                           processes = if (radio) fit$processes else setdiff(fit$processes, "radiocarbon")))$state
      list(C = Reduce(`+`, lapply(POOLS, function(v) avg(s[[v]]))), R = if (radio) Reduce(`+`, lapply(sub("^C", "R", POOLS), function(v) avg(s[[v]]))))
    }
  }
  t0 <- Sys.time()
  p <- RC$pedons
  a <- p$age_prior
  a[x$radiocarbon_used] <- fit$age[x$n_kssl + seq_len(sum(x$radiocarbon_used))]
  isrd <- soil(RC$obs, p, a, pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), B = nrow(p), year = ifelse(is.na(p$year), 1850, p$year)), TRUE)
  i <- which(d$pedons$fold == f)
  s <- subset_pedons(d, i)
  g <- fit$age_factor[s$pedons$age_group]
  kssl <- soil(s$obs, s$pedons, s$pedons$age_prior * ifelse(is.na(g), 1, g), forcing_of(s$pedons), FALSE)
  out <- lapply(seq_len(nrow(LAWS)), function(k) list(isrd = isrd(LAWS$rate[k], LAWS$b[k]), kssl = kssl(LAWS$rate[k], LAWS$b[k])$C))
  z <- readRDS(sprintf("dev/output/m5r_deepinput_%d.rds", f))$rc[[1]]
  one <- out[[1]]$isrd
  cat(f, ": largest difference of the log carbon and of the Delta-14C from dev/sci_deep_input.R:", format(max(abs(log(one$C / rowSums(z$C)))), digits = 2),
      format(1000 * max(abs(one$R / one$C - rowSums(z$R) / rowSums(z$C))), digits = 2), "; minutes", format(as.numeric(Sys.time() - t0, units = "mins"), digits = 2), "\n")
  saveRDS(list(laws = out, y = log(s$obs$soc), i = i[s$obs$profile], mid = (s$obs$top + s$obs$bottom) / 2, used = x$radiocarbon_used), sprintf("dev/output/m5r_subrain_%d.rds", f))
}

o <- RC$obs
P <- RC$pedons[o$profile, ]
site <- paste(round(P$lat, 1), round(P$lon, 1))
mid <- (o$top + o$bottom) / 2
sites <- function(id, B = 500) {
  k <- split(seq_along(id), id)
  set.seed(1)
  replicate(B, unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE), simplify = FALSE)
}
ci <- function(v) stats::quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE)

if (part == "lead") {
  Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_deepinput_%d.rds", f)))
  used <- vapply(Z, function(z) z$rc_used[o$profile], logical(nrow(o)))
  over <- function(v) rowSums(ifelse(used, v, 0)) / rowSums(used)
  C <- over(vapply(Z, function(z) rowSums(z$rc[[1]]$C), numeric(nrow(o))))
  F14 <- over(vapply(Z, function(z) rowSums(z$rc[[1]]$R) / rowSums(z$rc[[1]]$C), numeric(nrow(o))))
  z <- data.frame(site, mid, e14 = o$d14c - 1000 * (F14 - 1), e = log(o$soc / C), d14c = o$d14c, rain = log(P$map / MEDIAN), age = log(P$age_prior), temperature = P$mat, clay = log(P$clay0),
                  cover = P$land_cover, material = P$pm_group, young = P$age_prior <= 3e4)
  z <- z[is.finite(z$e14), ]
  deep <- z[z$mid > 60, ]
  # one value per site, the depth taken out
  per <- function(v, what) {
    v$r <- stats::residuals(stats::lm(v[[what]] ~ v$mid))
    v <- v[is.finite(v$r), ]
    stats::aggregate(cbind(r, rain, age, temperature, clay, young) ~ site, v, mean)
  }
  slope <- function(s, formula) {
    g <- function(j) stats::coef(stats::lm(formula, s[j, ]))["rain"]
    set.seed(1)
    b <- ci(replicate(1000, g(sample.int(nrow(s), replace = TRUE))))
    data.frame(sites = nrow(s), slope = g(seq_len(nrow(s))), low = b[1], high = b[2], rank = stats::cor(s$r, s$rain, method = "spearman"))
  }
  s <- per(deep, "e14")
  top <- z[z$mid <= 30, ]
  sm <- per(z[z$mid > 30 & z$mid <= 60, ], "e14")
  cat("Error of the Delta-14C (measured less predicted, per mil) for one unit of the log rain, one value per site\n")
  show(rbind(cbind(of = "below 60 cm", slope(s, r ~ rain)), cbind(of = "with age, temperature, clay", slope(s, r ~ rain + age + temperature + clay)),
             cbind(of = "to 30 kyr", slope(s[s$young == 1, ], r ~ rain)), cbind(of = "older", slope(s[s$young == 0, ], r ~ rain)),
             cbind(of = "30-60 cm", slope(sm, r ~ rain)), cbind(of = "0-30 cm", slope(per(top, "e14"), r ~ rain))))
  cat("\nThe measured Delta-14C itself, and the error of the log carbon, below 60 cm\n")
  show(rbind(cbind(of = "Delta-14C measured", slope(per(deep, "d14c"), r ~ rain)), cbind(of = "error of the carbon", slope(per(deep[is.finite(deep$e), ], "e"), r ~ rain))))
  # the line learned without the site
  k <- match(deep$site, unique(deep$site))
  fixed <- function(formula) {
    e <- numeric(nrow(deep))
    for (g in unique(k)) e[k == g] <- deep$e14[k == g] - stats::predict(stats::lm(formula, deep[k != g, ]), deep[k == g, ])
    e
  }
  bt <- sites(deep$site)
  cat("\nRMSE of the Delta-14C below 60 cm with a line learned without the site; the reference", format(rms(deep$e14), digits = 4), "\n")
  show(do.call(rbind, lapply(list("a constant" = e14 ~ 1, rain = e14 ~ rain, "rain and age" = e14 ~ rain + age, age = e14 ~ age), function(m) {
    e <- fixed(m)
    b <- ci(vapply(bt, function(j) rms(e[j]) - rms(deep$e14[j]), 0))
    data.frame(line = paste(deparse(m), collapse = ""), rmse = rms(e), difference = rms(e) - rms(deep$e14), low = b[1], high = b[2])
  })))
  # what else goes with the rain
  cat("\nMean error by rain and by land cover, below 60 cm\n")
  g <- cut(exp(deep$rain) * MEDIAN, c(0, 400, 800, 1500, 5000), dig.lab = 5)
  show(data.frame(rain = levels(g), horizons = as.vector(table(g)), sites = as.vector(tapply(deep$site, g, function(v) length(unique(v)))), error = as.vector(tapply(deep$e14, g, mean)), carbon = as.vector(tapply(deep$e, g, mean, na.rm = TRUE))))
  show(data.frame(cover = names(table(deep$cover)), horizons = as.vector(table(deep$cover)), error = as.vector(tapply(deep$e14, deep$cover, mean)), rain = MEDIAN * exp(as.vector(tapply(deep$rain, deep$cover, mean)))))
}

if (part == "table") {
  Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_subrain_%d.rds", f)))
  E <- lapply(seq_len(nrow(LAWS)), function(k) do.call(rbind, lapply(Z, function(z) {
    v <- z$laws[[k]]$isrd
    data.frame(row = seq_len(nrow(o)), e14 = o$d14c - 1000 * (v$R / v$C - 1), e = log(o$soc / v$C), F = log((1 + o$d14c / 1000) / (v$R / v$C)))[z$used[o$profile], ]
  })))
  row <- E[[1]]$row
  id <- site[row]
  deep <- mid[row] > 60
  young <- P$age_prior[row] <= 3e4
  loss <- vapply(E, function(e) rowSums(cbind(e$e / SETTINGS$sigma, e$F / 0.1)^2, na.rm = TRUE), numeric(length(row)))
  by_site <- rowsum(loss, id)
  all <- colSums(by_site)
  # without the site, among the laws `k`
  put <- function(k) {
    best <- k[apply(-sweep(by_site[, k, drop = FALSE], 2, all[k]), 1, which.min)]
    names(best) <- rownames(by_site)
    v <- E[[1]]
    b <- best[id]
    for (a in unique(best)) v[b == a, ] <- E[[a]][b == a, ]
    list(v = v, best = best)
  }
  K <- do.call(rbind, lapply(Z, function(z) data.frame(i = z$i, mid = z$mid, y = z$y)))
  L <- vapply(seq_len(nrow(LAWS)), function(k) log(unlist(lapply(Z, function(z) z$laws[[k]]$kssl))), numeric(nrow(K)))
  w <- is.finite(K$y) & K$mid > 60
  bk <- sites(d$pedons$block[K$i[w]])
  change <- function(v, what, use) {
    use <- which(use & is.finite(v[[what]]) & is.finite(E[[1]][[what]]))
    g <- function(j) rms(v[[what]][j]) - rms(E[[1]][[what]][j])
    x <- ci(vapply(sites(id[use]), function(j) g(use[j]), 0))
    data.frame(before = rms(E[[1]][[what]][use]), difference = g(use), low = x[1], high = x[2])
  }
  kssl <- function(k) {
    e <- (K$y - L[, k])[w]
    e0 <- (K$y - L[, 1])[w]
    x <- ci(vapply(bk, function(j) rms(e[j]) - rms(e0[j]), 0))
    data.frame(before = rms(e0), difference = rms(e) - rms(e0), low = x[1], high = x[2])
  }
  top <- put(seq_len(nrow(LAWS)))
  cat("Rate and power chosen without the site: how many of", length(top$best), "sites\n")
  print(table(paste(LAWS$rate, LAWS$b)[top$best]))
  cat("\nThe rules: the law chosen without the site, against the reference, below 60 cm\n")
  k <- as.integer(names(which.max(table(top$best))))
  show(rbind(cbind(of = "Delta-14C (per mil)", change(top$v, "e14", deep)), cbind(of = "  soils to 30 kyr", change(top$v, "e14", deep & young)), cbind(of = "  older soils", change(top$v, "e14", deep & !young)),
             cbind(of = "carbon of the profiles", change(top$v, "e", deep)), cbind(of = "carbon, KSSL held out", kssl(k))))
  cat("\nEach rate, its power chosen without the site (0 allowed)\n")
  show(do.call(rbind, lapply(RATES, function(r) {
    q <- put(c(1L, which(LAWS$rate == r)))
    m <- as.integer(names(which.max(table(q$best))))
    a <- change(q$v, "e14", deep)
    c0 <- change(q$v, "e", deep)
    h <- kssl(m)
    data.frame(rate = r, b = LAWS$b[m], d14c = a$difference, low = a$low, high = a$high, carbon = c0$difference, kssl = h$difference, kssl_low = h$low, kssl_high = h$high)
  })))
  cat("\nEvery law: loss, change of the RMSE of the Delta-14C below 60 cm, of the RMSLE of the carbon, of the held-out KSSL pedons; slope of the error of the Delta-14C on the log rain\n")
  r <- log(P$map[row])
  show(do.call(rbind, lapply(seq_len(nrow(LAWS)), function(k) {
    v <- E[[k]]
    data.frame(LAWS[k, ], loss = all[k], d14c = rms(v$e14[which(deep & is.finite(v$e14))]) - rms(E[[1]]$e14[which(deep & is.finite(v$e14))]),
               carbon = rms(v$e[which(deep & is.finite(v$e))]) - rms(E[[1]]$e[which(deep & is.finite(v$e))]), kssl = kssl(k)$difference, slope = stats::coef(stats::lm(v$e14[deep] ~ r[deep]))[2])
  })))
}
