skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
base <- c("weathering", "illuviation", "bioturbation")

test_that("with one mobility the clay is that of the model without the fine clay", {
  g <- pg_grid(1.5, 0.05)
  p <- pg_params(kd = 1e-3, r_kd = 1, fi_par = 0.3, fi_new = 0.3)
  one <- pg_simulate(p, g, years = 2e4, steps = 40, processes = base)
  two <- pg_simulate(p, g, years = 2e4, steps = 40, processes = c(base, "fine_clay"))
  expect_equal(num(two$state$Cl), num(one$state$Cl), tolerance = 1e-12)
  expect_equal(num(two$leached), num(one$leached), tolerance = 1e-12)
  # and nothing tells the fine clay from the rest
  expect_equal(num(two$state$Fi) / num(two$state$Cl), rep(0.3, g$n), tolerance = 1e-10)
  expect_null(one$state$Fi)
})

test_that("fine and coarse clay are those of two runs with their own mobility", {
  g <- pg_grid(1.5, 0.05)
  st <- function(share) pg_initial_state(g, clay = 120 * share, primary = 400)
  f <- pg_forcing(perc = 0.5)
  run <- function(share, new, kd) {
    pg_simulate(pg_params(kd = kd, y = 0.5 * new), g, years = 5e4, steps = 40, forcing = f, state = st(share), processes = base)
  }
  fine <- run(0.4, 0.6, 1e-3)
  coarse <- run(0.6, 0.4, 2e-4)
  two <- pg_simulate(pg_params(kd = 1e-3, y = 0.5, r_kd = 0.2, fi_par = 0.4, fi_new = 0.6), g, years = 5e4, steps = 40,
                     forcing = f, state = st(1), processes = c(base, "fine_clay"))
  expect_equal(num(two$state$Fi), num(fine$state$Cl), tolerance = 1e-10)
  expect_equal(num(two$state$Cl - two$state$Fi), num(coarse$state$Cl), tolerance = 1e-10)
  expect_equal(num(two$leached), num(fine$leached) + num(coarse$leached), tolerance = 1e-10)
  # the fine share falls where clay leaves and rises where it stops
  r <- num(two$state$Fi) / num(two$state$Cl)
  expect_lt(r[1], max(r[10:g$n]) - 0.02)
})

test_that("the fine clay stays a part of the clay with every other process", {
  g <- pg_grid(1.5, 0.05)
  p <- pg_params(kd = 2e-3, r_kd = 0.1, fi_par = 0.7, kk = 2e-5, kgb = 1e-5, cb = 0.3, e_rate = 1e-6)
  pr <- c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite", "illuviation", "biocycling", "leaching",
          "bioturbation", "erosion")
  st <- pg_initial_state(g, clay = 150, primary = 300)
  sim <- pg_simulate(p, g, years = 1e5, steps = 100, state = st, processes = c(pr, "fine_clay"))
  s <- sim$state
  expect_true(all(num(s$Fi) >= 0))
  expect_true(all(num(s$Cl - s$Fi) >= 0))
  expect_true(all(num(s$Cl - s$Kc - s$Gb) > -1e-9))
  expect_true(all(num(pg_cec(s, p) - s$Bx) > -1e-8))
  # the coarse clay stays: less clay leaves the column
  same <- pg_simulate(utils::modifyList(p, pg_params(r_kd = 1)["r_kd"]), g, years = 1e5, steps = 100, state = st, processes = pr)
  expect_gt(num(same$leached), num(sim$leached))
  # gibbsite takes the same share from both clays
  only <- pg_simulate(p, g, years = 1e5, steps = 20, state = st, processes = c("kaolinisation", "gibbsite", "fine_clay"))
  expect_equal(num(only$state$Fi) / num(only$state$Cl), rep(0.7, g$n), tolerance = 1e-10)
  expect_lt(max(num(only$state$Cl)), 150)
})

test_that("a run in two parts and a given state keep the fine clay", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(kd = 1e-3)
  pr <- c(base, "fine_clay")
  full <- pg_simulate(p, g, years = 2e4, steps = 40, processes = pr)
  half <- pg_simulate(p, g, years = 1e4, steps = 20, processes = pr)
  rest <- pg_simulate(p, g, years = 1e4, steps = 20, state = half$state, processes = pr)
  expect_equal(num(rest$state$Fi), num(full$state$Fi), tolerance = 1e-12)
})

test_that("the fine clay is exported and compared with horizons on the log odds", {
  g <- pg_grid(1, 0.1)
  sim <- pg_simulate(pg_params(kd = 1e-3), g, years = 2e4, steps = 40, processes = c(base, "fine_clay"))
  h <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(h$fine_clay_pct, 100 * h$fine_clay / h$clay)
  obs <- data.frame(profile = 1, top = c(0, 40), bottom = c(20, 60), fine_clay_pct = c(30, 40))
  x <- num(pg_observe(sim, pg_obs_design(obs, g))$fine_clay_pct)
  expect_equal(x, c(100 * sum(h$fine_clay[1:2]) / sum(h$clay[1:2]), 100 * sum(h$fine_clay[5:6]) / sum(h$clay[5:6])), tolerance = 1e-10)
  d <- pg_obs_design(obs, g)
  r <- log_residuals(pg_observe(sim, d), d, list(fine_clay_pct = 0.5))
  expect_equal(num(r), (stats::qlogis(x / 100) - stats::qlogis(c(0.3, 0.4))) / 0.5, tolerance = 1e-10)
  obs$fine_clay_pct <- c(100, 40)
  expect_warning(d <- pg_obs_design(obs, g), "at or above 100")
  expect_equal(sum(is.na(num(d$values$fine_clay_pct))), 1)
  no <- pg_simulate(pg_params(), g, years = 1e3, steps = 10, processes = base)
  expect_error(pg_observe(no, d), "fine_clay")
})

test_that("gradients of the fine clay match finite differences", {
  g <- pg_grid(1, 0.1)
  loss_at <- function(raw) {
    sim <- pg_simulate(pg_constrain(raw), g, years = 5e4, steps = 20, processes = c(base, "fine_clay"))
    (sim$state$Fi / sim$state$Cl * grid_tensor(g$mid, sim$state$Cl))$sum() + sim$state$Cl$mean() / 100
  }
  raw <- pg_unconstrain(pg_params(kd = 5e-4))
  nms <- c("fi_par", "fi_new", "r_kd", "kd")
  for (nm in nms) raw[[nm]]$requires_grad_(TRUE)
  loss_at(raw)$backward()
  for (nm in nms) {
    eps <- 1e-5
    at <- function(e) {
      z <- lapply(raw, function(x) x$detach()$clone())
      z[[nm]] <- z[[nm]] + e
      loss_at(z)$item()
    }
    expect_equal(raw[[nm]]$grad$item(), (at(eps) - at(-eps)) / (2 * eps), tolerance = 1e-5)
  }
})

test_that("pg_fit_dpl() learns the two mobilities from the clay and its fine share", {
  skip_on_cran() # long
  g <- pg_grid(1, 0.1)
  B <- 4
  ages <- c(5e3, 2e4, 5e4, 1e5)
  f <- pg_forcing(perc = c(0.2, 0.3, 0.4, 0.5), B = B)
  par0 <- c(0.25, 0.3, 0.35, 0.4)
  pr <- c(base, "fine_clay")
  sim <- pg_simulate(pg_params(kd = 6e-4, r_kd = 0.1, fi_par = par0, B = B), g, years = ages, steps = 20, forcing = f, processes = pr)
  h <- pg_as_horizons(sim, spc = FALSE)
  obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom, clay = h$clay, fine_clay_pct = h$fine_clay_pct)
  m <- pg_fit_dpl(obs, g, age = ages, site = 1:B, covariates = data.frame(x = 1:B), learn = character(), shared = c("kd", "r_kd"),
                  climate = FALSE, fit_initial = character(), forcing = f, steps = 20, iter = 150, lr = 0.05, sigma = 0.05,
                  processes = pr, fixed = list(fi_par = par0))
  expect_equal(m$estimates$kd[1], 6e-4, tolerance = 0.1)
  expect_equal(m$estimates$r_kd[1], 0.1, tolerance = 0.2)
  q <- pg_predict_dpl(m, obs, g, age = ages, covariates = data.frame(x = 1:B), initial_clay = 100, forcing = f,
                      vars = c("clay", "fine_clay_pct"), fixed = list(fi_par = par0))
  expect_lt(max(abs(q$pred_fine_clay_pct - obs$fine_clay_pct)), 1)
})
