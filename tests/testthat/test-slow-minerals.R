skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
base <- c("weathering", "illuviation", "bioturbation")

test_that("the clay is that of the bulk minerals plus that of the slow ones alone", {
  g <- pg_grid(1.5, 0.05)
  f <- pg_forcing(temp = 14, perc = 0.4)
  run <- function(clay, primary, processes, ...) {
    pg_simulate(pg_params(kd = 5e-4, ...), g, years = 3e5, steps = 60, forcing = f,
                state = pg_initial_state(g, clay = clay, primary = primary), processes = processes)
  }
  bulk <- run(80, 350, base, kw = 1e-4)
  alone <- run(0, 600, base, kw = 2e-6)
  both <- run(80, 350, c(base, "slow_minerals"), kw = 1e-4, p_slow = 600, kw_slow = 2e-6)
  expect_equal(num(both$state$Cl), num(bulk$state$Cl + alone$state$Cl), tolerance = 1e-10)
  expect_equal(num(both$state$Ps), num(alone$state$P), tolerance = 1e-10)
  expect_equal(num(both$state$P), num(bulk$state$P), tolerance = 1e-10)
  expect_equal(num(both$dissolved), num(bulk$dissolved + alone$dissolved), tolerance = 1e-10)
  expect_null(bulk$state$Ps)
  # mineral mass: what is left, dissolved and leached
  expect_equal(num(pg_mineral_mass(both)) + num(both$dissolved) + num(both$leached), (80 + 350 + 600) * 1.5, tolerance = 1e-10)
})

test_that("an empty slow stock changes nothing, and the two stocks at one rate are one", {
  g <- pg_grid(1, 0.1)
  run <- function(primary, processes, ...) {
    pg_simulate(pg_params(...), g, years = 5e4, steps = 40, state = pg_initial_state(g, primary = primary), processes = processes)$state
  }
  one <- run(500, base)
  expect_equal(num(run(500, c(base, "slow_minerals"), p_slow = 0)$Cl), num(one$Cl), tolerance = 1e-12)
  two <- run(200, c(base, "slow_minerals"), p_slow = 300, kw = 2e-5, kw_slow = 2e-5)
  expect_equal(num(two$Cl), num(one$Cl), tolerance = 1e-12)
  expect_equal(num(two$P + two$Ps), num(one$P), tolerance = 1e-12)
})

test_that("bases and iron come from both stocks", {
  g <- pg_grid(1, 0.1)
  pr <- c("weathering", "iron_oxides", "leaching", "bioturbation")
  run <- function(processes, primary, ...) {
    pg_simulate(pg_params(kw = 2e-5, ...), g, years = 2e4, steps = 40, state = pg_initial_state(g, primary = primary), processes = processes)
  }
  one <- run(pr, 500)
  two <- run(c(pr, "slow_minerals"), 200, p_slow = 300, kw_slow = 2e-5)
  expect_equal(num(two$bases_released), num(one$bases_released), tolerance = 1e-10)
  expect_equal(num(two$state$Fo), num(one$state$Fo), tolerance = 1e-10)
  expect_equal(num(two$dissolved), num(one$dissolved), tolerance = 1e-10)
})

test_that("erosion and creep count the slow minerals in the mineral mass", {
  g <- pg_grid(1, 0.1)
  sim <- pg_simulate(pg_params(e_rate = 1e-5), g, years = 2e4, steps = 40, processes = c("weathering", "erosion", "slow_minerals"))
  # what enters at the base is the parent material, 1050 kg m-3 with the slow stock
  expect_equal(num(pg_mineral_mass(sim)) + num(sim$dissolved) + num(sim$soil_eroded), 1050 * (1 + 1e-5 * 2e4), tolerance = 1e-8)
  ca <- pg_catena(length = c(20, 20), slope = c(0.1, 0.05))
  same <- function(processes, primary) {
    pg_simulate(pg_params(kw = 2e-5, kw_slow = 2e-5, p_slow = 300, B = 2), g, years = 5e3, steps = 50, catena = ca,
                state = pg_initial_state(g, primary = primary, B = 2), processes = c("weathering", "catena", processes))
  }
  one <- same(NULL, 500)
  two <- same("slow_minerals", 200)
  for (v in c("soil_produced", "soil_buried", "soil_exported")) expect_equal(num(two[[v]]), num(one[[v]]), tolerance = 1e-10)
})

test_that("a run in two parts keeps the slow minerals, and they are exported", {
  g <- pg_grid(1, 0.1)
  pr <- c(base, "slow_minerals")
  full <- pg_simulate(pg_params(), g, years = 2e5, steps = 40, processes = pr)
  half <- pg_simulate(pg_params(), g, years = 1e5, steps = 20, processes = pr)
  rest <- pg_simulate(pg_params(), g, years = 1e5, steps = 20, state = half$state, processes = pr)
  expect_equal(num(rest$state$Ps), num(full$state$Ps), tolerance = 1e-12)
  h <- pg_as_horizons(full, spc = FALSE)
  expect_equal(h$primary_slow, num(full$state$Ps))
  expect_equal(h$primary, num(full$state$P + full$state$Ps))
  d <- pg_obs_design(data.frame(profile = 1, top = 0, bottom = 20, primary = 100), g)
  expect_equal(num(pg_observe(full, d)$primary), mean(h$primary[1:2]))
  expect_error(pg_simulate(pg_params(), g, years = 100, processes = c("carbon", "slow_minerals")), "needs `weathering`")
})

test_that("gradients of the slow minerals match finite differences", {
  g <- pg_grid(1, 0.1)
  loss_at <- function(raw) {
    sim <- pg_simulate(pg_constrain(raw), g, years = 3e5, steps = 20, processes = c(base, "slow_minerals"))
    (sim$state$Cl * grid_tensor(g$mid, sim$state$Cl))$sum() / 100
  }
  raw <- pg_unconstrain(pg_params())
  nms <- c("p_slow", "kw_slow", "kw", "y")
  for (nm in nms) raw[[nm]]$requires_grad_(TRUE)
  loss_at(raw)$backward()
  for (nm in nms) {
    eps <- 1e-5
    at <- function(h) {
      r <- lapply(raw, function(x) x$detach()$clone())
      r[[nm]] <- r[[nm]] + h
      loss_at(r)$item()
    }
    expect_equal(num(raw[[nm]]$grad), (at(eps) - at(-eps)) / (2 * eps), tolerance = 1e-5)
  }
})

test_that("a regional fit holds the slow stock, or finds its rate on old soils", {
  skip_on_cran() # long
  g <- pg_grid(1, 0.1)
  B <- 8
  ages <- rep(c(5e3, 5e4, 3e5, 1e6), 2)
  pr <- c(base, "slow_minerals")
  sim <- pg_simulate(pg_params(kw_slow = 3e-6, p_slow = 500, B = B), g, years = ages, steps = 20,
                     forcing = pg_forcing(B = B), processes = pr)
  h <- pg_as_horizons(sim, spc = FALSE)
  obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom, clay = h$clay)
  fit <- function(shared, start, iter) {
    pg_fit_dpl(obs, g, age = ages, site = 1:B, covariates = data.frame(x = 1:B), learn = character(), shared = shared, start = start,
               fit_initial = character(), climate = FALSE, forcing = pg_forcing(B = B), steps = 20, processes = pr, sigma = 0.05,
               iter = iter, lr = 0.05, verbose = FALSE)
  }
  m <- fit("kw_slow", pg_params(p_slow = 500, B = 1), 80)
  expect_equal(m$estimates$kw_slow[1], 3e-6, tolerance = 0.1)
  held <- fit("kw", pg_params(p_slow = 500, kw_slow = 3e-6, B = 1), 5)
  q <- pg_predict_dpl(held, obs, g, age = ages, covariates = data.frame(x = 1:B), initial_clay = rep(100, B), forcing = pg_forcing(B = B), vars = "clay")
  expect_lt(max(abs(q$pred_clay / obs$clay - 1)), 0.1)
})
