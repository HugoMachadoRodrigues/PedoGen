# Does the clay fill with carbon too fast on young soils? (design.md, section
# 6.3 item 47). Below 60 cm the carbon of the soils younger than 30 kyr is
# predicted too old. In the model the clay has all its capacity from the start
# (q_min), and what it takes it keeps (x_min close to 1). No fit is made: the
# rates of linear_cm14xtg.
#
# Written on 2026-12-31, after a first look at the error by age (`where`: below
# 60 cm the soils of 5-30 kyr are too old by some 80 per mil and hold more
# carbon than predicted) and before any result of the other parts.
# 1. `where`: the error of the Delta-14C and of the carbon by age, and the
#    radiocarbon of what is missing (the measured carbon and 14C less the
#    predicted ones). If the clay filled too fast, the young soils would hold
#    too much carbon or as much; if they hold too little, what is missing
#    says which pool is short.
# 2. `run`, `table`: a capacity that opens with time, q_min s (1 - exp(-t /
#    tau)), against one that is open from the start, q_min s (the control).
#    s and tau are chosen on the other sites (five groups), by the loss of the
#    fits (carbon and Delta-14C of the profiles). The law is worth new fits if,
#    against the control and below 60 cm,
#    - the RMSE of the Delta-14C of the soils of 5-30 kyr falls by more than
#      10 per mil, the interval below zero (resampling the sites);
#    - that of the older soils does not rise by more than 10 per mil;
#    - the RMSLE of the carbon, of these profiles and of the held-out KSSL
#      pedons, does not rise by more than 1 %.
# 3. The ages of the undated profiles are not measured: the same with half
#    their age (`half`), to see whether the age is an answer as good.
# Usage (from the package root, after the linear_cm14xtg fits and
# dev/sci_deep_input.R pools): Rscript dev/sci_clay_filling.R where;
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
LAWS <- expand.grid(s = c(0.35, 0.6, 1, 1.7, 3), tau = c(0, 3e3, 1e4, 3e4, 1e5))
SEGMENTS <- 20L
ages_of <- function(x) {
  a <- RC$pedons$age_prior
  a[x$radiocarbon_used] <- x$fit$age[x$n_kssl + seq_len(sum(x$radiocarbon_used))]
  a
}

if (part == "run") {
  torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "1")))
  f <- as.integer(commandArgs(trailingOnly = TRUE)[2])
  x <- readRDS(sprintf("dev/output/m5r_%d_linear_cm14xtg.rds", f))
  fit <- x$fit
  stopifnot(fit$steps %% SEGMENTS == 0)
  # the carbon (kg C m-3) and its 14C of the horizons `o`, the life of the
  # soil run in pieces, each with the capacity of its middle; the bomb carbon
  # comes at the end of the last one
  soil <- function(o, p, age, forcing, radio) {
    B <- nrow(p)
    X <- dpl_tensor(sweep(sweep(as.matrix(factors(p)), 2, fit$centre), 2, fit$scale, "/"))
    net <- lapply(fit$net[setdiff(names(fit$net), "U")], dpl_tensor)
    start <- do.call(pg_params, c(fit$start, list(B = 1L)))
    tr <- fit_transforms(c(fit$learn, fit$shared), fit$transform, legacy = TRUE)
    params <- dpl_params(net, start, fit$learn, fit$shared, X, seq_len(B), fit$climate, transform = tr)
    clay <- dpl_start_clay(p$clay0, B, GRID) * torch::torch_exp(net$log_clay)
    first <- dpl_state(net, clay, GRID, B, dpl_iron(NULL, B))
    W <- pg_obs_design(cbind(o[, c("profile", "top", "bottom")], soc = 1), GRID)
    avg <- function(v) as.numeric(torch::as_array((v[W$profile, ] * W$W)$sum(dim = 2)$detach()))
    before <- forcing
    before$year <- NULL
    processes <- if (radio) fit$processes else setdiff(fit$processes, "radiocarbon")
    function(s, tau, age_now = age) {
      state <- first
      whole <- s == 1 && tau == 0
      n <- if (whole) 1L else SEGMENTS
      for (k in seq_len(n)) {
        q <- params
        g <- if (tau > 0) -expm1(-age_now * (k - 0.5) / n / tau) else rep(1, B)
        q$q_min <- params$q_min * dpl_tensor(pmax(s * g, 1e-6))
        sim <- torch::with_no_grad(pg_simulate(q, GRID, years = dpl_tensor(age_now / n), steps = fit$steps / n,
                                               forcing = if (k == n) forcing else before, state = state, processes = processes))
        state <- sim$state
      }
      C <- Reduce(`+`, lapply(POOLS, function(v) avg(state[[v]])))
      list(C = C, Cm = avg(state$Cm), R = if (radio) Reduce(`+`, lapply(sub("^C", "R", POOLS), function(v) avg(state[[v]]))))
    }
  }
  p <- RC$pedons
  a <- ages_of(x)
  fo <- pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), B = nrow(p), year = ifelse(is.na(p$year), 1850, p$year))
  isrd <- soil(RC$obs, p, a, fo, TRUE)
  i <- which(d$pedons$fold == f)
  s <- subset_pedons(d, i)
  g <- fit$age_factor[s$pedons$age_group]
  kssl <- soil(s$obs, s$pedons, s$pedons$age_prior * ifelse(is.na(g), 1, g), forcing_of(s$pedons), FALSE)
  # in pieces and with nothing changed: the reference again
  one <- isrd(1, 0)
  z <- readRDS(sprintf("dev/output/m5r_deepinput_%d.rds", f))$rc[[1]]
  pieces <- isrd(1 + 1e-12, 0)
  cat(f, ": largest difference of the log carbon and of the Delta-14C from dev/sci_deep_input.R:", format(max(abs(log(one$C / rowSums(z$C)))), digits = 2),
      format(1000 * max(abs(one$R / one$C - rowSums(z$R) / rowSums(z$C))), digits = 2), "; in pieces:", format(max(abs(log(one$C / pieces$C))), digits = 2),
      format(1000 * max(abs(one$R / one$C - pieces$R / pieces$C)), digits = 2), "\n")
  t0 <- Sys.time()
  if (Sys.getenv("PG_TRY") != "") {
    isrd(1.7, 1e4)
    t1 <- Sys.time()
    kssl(1.7, 1e4)
    cat("seconds: profiles", format(as.numeric(t1 - t0, units = "secs"), digits = 2), ", pedons", format(as.numeric(Sys.time() - t1, units = "secs"), digits = 2), "\n")
    quit(save = "no")
  }
  half <- ifelse(p$dated, a, a / 2)
  out <- lapply(seq_len(nrow(LAWS)), function(k) list(isrd = isrd(LAWS$s[k], LAWS$tau[k]), kssl = kssl(LAWS$s[k], LAWS$tau[k])$C))
  saveRDS(list(laws = out, half = isrd(1, 0, half), y = log(s$obs$soc), i = i[s$obs$profile], mid = (s$obs$top + s$obs$bottom) / 2, used = x$radiocarbon_used, age = a),
          sprintf("dev/output/m5r_clayfill_%d.rds", f))
  cat(f, ": minutes", format(as.numeric(Sys.time() - t0, units = "mins"), digits = 2), "\n")
}

# the horizons of the radiocarbon profiles, by fold; the sites are resampled
o <- RC$obs
site <- paste(round(RC$pedons$lat, 1), round(RC$pedons$lon, 1))[o$profile]
prior <- RC$pedons$age_prior[o$profile]
mid <- (o$top + o$bottom) / 2
GROUP <- cut(prior, c(0, 5e3, 3e4, 1e5, 1e7), labels = c("to 5 kyr", "5-30 kyr", "30-100 kyr", "older"))
sites <- function(id, B = 500) {
  k <- split(seq_along(id), id)
  set.seed(1)
  replicate(B, unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE), simplify = FALSE)
}
ci <- function(v) stats::quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE)

if (part == "where") {
  Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_deepinput_%d.rds", f)))
  used <- vapply(Z, function(z) z$rc_used[o$profile], logical(nrow(o)))
  # mean over the folds that train on the profile (none is held out of them)
  over <- function(v) rowSums(ifelse(used, v, 0)) / rowSums(used)
  C <- over(vapply(Z, function(z) rowSums(z$rc[[1]]$C), numeric(nrow(o))))
  R <- over(vapply(Z, function(z) rowSums(z$rc[[1]]$R), numeric(nrow(o))))
  Cm <- over(vapply(Z, function(z) z$rc[[1]]$C[, "Cm"], numeric(nrow(o))))
  Rm <- over(vapply(Z, function(z) z$rc[[1]]$R[, "Rm"], numeric(nrow(o))))
  ok <- which(is.finite(o$d14c) & is.finite(o$soc) & is.finite(C) & mid > 60)
  cat("Below 60 cm. Delta-14C (per mil) and carbon (kg m-3), means; error: measured less predicted; missing: the measured carbon less the predicted, and its Delta-14C\n")
  one <- function(j) {
    miss <- mean(o$soc[j]) - mean(C[j])
    m14 <- (mean(o$soc[j] * (1 + o$d14c[j] / 1000)) - mean(R[j])) / miss
    c(d14c = mean(o$d14c[j]), error = mean(o$d14c[j] - 1000 * (R[j] / C[j] - 1)), log_carbon = mean(log(o$soc[j] / C[j])), carbon = mean(o$soc[j]), predicted = mean(C[j]),
      missing = miss, missing_d14c = 1000 * (m14 - 1), on_clay = mean(Cm[j]), clay_d14c = 1000 * (sum(Rm[j]) / sum(Cm[j]) - 1))
  }
  dated <- RC$pedons$dated[o$profile]
  G <- list("to 5 kyr" = GROUP == "to 5 kyr", "5-30 kyr" = GROUP == "5-30 kyr", "5-30 kyr, dated" = GROUP == "5-30 kyr" & dated, "5-30 kyr, not dated" = GROUP == "5-30 kyr" & !dated,
            "30-100 kyr" = GROUP == "30-100 kyr", older = GROUP == "older")
  show(do.call(rbind, lapply(names(G), function(k) {
    j <- ok[G[[k]][ok]]
    b <- vapply(sites(site[j]), function(w) one(j[w])[c("error", "log_carbon", "missing_d14c")], numeric(3))
    v <- one(j)
    data.frame(age = k, horizons = length(j), sites = length(unique(site[j])), t(round(v, 2)), error_low = ci(b[1, ])[1], error_high = ci(b[1, ])[2],
               carbon_low = ci(b[2, ])[1], carbon_high = ci(b[2, ])[2])
  })))
  # the error against what differs between the sites, one at a time and together
  j <- ok[GROUP[ok] %in% c("5-30 kyr", "older")]
  P <- RC$pedons[o$profile[j], ]
  e <- o$d14c[j] - 1000 * (R[j] / C[j] - 1)
  V <- data.frame(age = log(prior[j]), rain = log(P$map), temperature = P$mat, clay = log(P$clay0), carbon_error = log(o$soc[j] / C[j]), depth = mid[j])
  V <- as.data.frame(scale(V))
  bt <- sites(site[j])
  all <- vapply(bt, function(w) stats::coef(stats::lm(e[w] ~ ., V[w, ]))[-1], numeric(ncol(V)))
  cat("\nError of the Delta-14C (per mil) for one sd of each, 5-30 kyr and older soils\n")
  show(data.frame(what = names(V), alone = vapply(names(V), function(k) stats::coef(stats::lm(e ~ V[[k]]))[2], 0), together = stats::coef(stats::lm(e ~ ., V))[-1], low = apply(all, 1, ci)[1, ], high = apply(all, 1, ci)[2, ]))
}

if (part == "table") {
  Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_clayfill_%d.rds", f)))
  q <- do.call(rbind, lapply(1:5, function(f) data.frame(fold = f, row = seq_len(nrow(o)))[Z[[f]]$used[o$profile], ]))
  pick <- function(of) {
    v <- lapply(1:5, function(f) {
      z <- of(Z[[f]])
      w <- Z[[f]]$used[o$profile]
      data.frame(e14 = (o$d14c - 1000 * (z$R / z$C - 1))[w], e = log(o$soc / z$C)[w], F = log((1 + o$d14c / 1000) / (z$R / z$C))[w])
    })
    do.call(rbind, v)
  }
  E <- lapply(seq_len(nrow(LAWS)), function(k) pick(function(z) z$laws[[k]]$isrd))
  half <- pick(function(z) z$half)
  # the loss of the fits
  loss <- vapply(E, function(e) rowSums(cbind(e$e / SETTINGS$sigma, e$F / 0.1)^2, na.rm = TRUE), numeric(nrow(q)))
  id <- site[q$row]
  set.seed(1)
  part_of <- stats::setNames(sample(rep_len(1:5, length(unique(id)))), unique(id))[id]
  ref <- which(LAWS$s == 1 & LAWS$tau == 0)
  choose <- function(among) vapply(1:5, function(g) among[which.min(colSums(loss[part_of != g, among]))], 0L)
  put <- function(k) do.call(rbind, lapply(1:5, function(g) cbind(E[[k[g]]][part_of == g, ], row = which(part_of == g))))
  best <- list(reference = rep(ref, 5), control = choose(which(LAWS$tau == 0)), opens = choose(which(LAWS$tau > 0)))
  R <- lapply(best, function(k) {
    v <- put(k)
    v[order(v$row), ]
  })
  R$half <- half
  cat("Chosen on the other sites (s; tau in yr)\n")
  for (k in c("control", "opens")) cat(k, ":", paste0(LAWS$s[best[[k]]], "; ", LAWS$tau[best[[k]]]), sep = "  ", "\n")
  deep <- mid[q$row] > 60
  grp <- GROUP[q$row]
  cat("\nBelow 60 cm, by age: Delta-14C (RMSE, bias, per mil) and carbon (RMSLE, bias); half: the undated profiles at half their age\n")
  show(do.call(rbind, lapply(levels(GROUP), function(a) do.call(rbind, lapply(names(R), function(k) {
    v <- R[[k]][deep & grp == a, ]
    f <- is.finite(v$e14)
    s <- is.finite(v$e)
    data.frame(age = a, law = k, rmse = rms(v$e14[f]), bias = mean(v$e14[f]), rmsle = rms(v$e[s]), carbon_bias = mean(v$e[s]))
  })))))
  cat("\nThe rules: against the control, below 60 cm\n")
  young <- grp == "5-30 kyr"
  old <- grp %in% c("30-100 kyr", "older")
  diff_of <- function(a, b, w, what) {
    w <- which(w & is.finite(R[[a]][[what]]))
    g <- function(j) rms(R[[a]][[what]][j]) - rms(R[[b]][[what]][j])
    x <- ci(vapply(sites(id[w]), function(j) g(w[j]), 0))
    data.frame(law = a, against = b, before = rms(R[[b]][[what]][w]), difference = g(w), low = x[1], high = x[2])
  }
  show(do.call(rbind, lapply(list(c("opens", "control"), c("opens", "reference"), c("control", "reference"), c("half", "reference")), function(k) {
    rbind(cbind(of = "Delta-14C, 5-30 kyr", diff_of(k[1], k[2], deep & young, "e14")), cbind(of = "Delta-14C, older", diff_of(k[1], k[2], deep & old, "e14")),
          cbind(of = "carbon of the profiles", diff_of(k[1], k[2], deep, "e")))
  })))
  # the held-out KSSL pedons under each law
  K <- do.call(rbind, lapply(1:5, function(f) data.frame(i = Z[[f]]$i, mid = Z[[f]]$mid, y = Z[[f]]$y)))
  P <- vapply(seq_len(nrow(LAWS)), function(k) log(unlist(lapply(Z, function(z) z$laws[[k]]$kssl))), numeric(nrow(K)))
  w <- is.finite(K$y) & K$mid > 60
  bt <- sites(d$pedons$block[K$i[w]])
  e0 <- (K$y - P[, ref])[w]
  cat("\nEvery law: s, tau; RMSE of the Delta-14C below 60 cm by age, RMSLE of the carbon of the profiles below 60 cm, loss; RMSLE of the held-out KSSL pedons below 60 cm and its change\n")
  show(do.call(rbind, lapply(seq_len(nrow(LAWS)), function(k) {
    v <- E[[k]]
    at <- function(w, what) rms(v[[what]][which(w & is.finite(v[[what]]))])
    e <- (K$y - P[, k])[w]
    x <- ci(vapply(bt, function(j) rms(e[j]) - rms(e0[j]), 0))
    data.frame(LAWS[k, ], to30 = at(deep & young, "e14"), older = at(deep & old, "e14"), carbon = at(deep, "e"), loss = sum(loss[, k]), kssl = rms(e), change = rms(e) - rms(e0), low = x[1], high = x[2])
  })))
}
