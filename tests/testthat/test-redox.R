skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("the saturated share follows the water table", {
  g <- pg_grid(3, 0.1)
  s <- matrix(num(pg_saturation(pg_forcing(wt = 1, wt_amp = 0.5), g)), 1)
  expect_true(all(s[g$mid < 0.5] == 0))
  expect_true(all(abs(s[g$mid > 1.5] - 1) < 1e-12))
  expect_equal(s[g$mid > 0.99 & g$mid < 1.01], numeric(0)) # no layer centred at 1 m
  mid <- which.min(abs(g$mid - 1.05))
  expect_equal(s[mid], 0.5 + asin(0.05 / 0.5) / pi, tolerance = 1e-12)
  expect_true(all(diff(s[1, ]) >= 0))
  # perched on a slowly permeable layer at 1.2 m: dry below it
  p <- matrix(num(pg_saturation(pg_forcing(wt = 0.6, wt_amp = 0.3, wt_base = 1.2), g)), 1)
  expect_true(all(p[g$top >= 1.2] == 0))
  expect_true(all(abs(p[g$mid > 0.9 & g$bottom <= 1.2] - 1) < 1e-12))
  expect_error(pg_saturation(pg_forcing(), g), "water table")
})

test_that("redox conserves iron, keeps it non-negative and does not depend on the step", {
  g <- pg_grid(2, 0.05)
  B <- 3
  st <- pg_initial_state(g, clay = 150, primary = 400, B = B)
  st$Fo <- torch::torch_full(c(B, g$n), 20, dtype = torch::torch_float64())
  f <- pg_forcing(temp = 12, perc = 0.25, B = B, wt = c(0.5, 1, 5), wt_amp = c(0.3, 0.4, 0.1))
  p <- pg_params(B = B)
  # redox alone: exact over a step, so any number of steps gives the same
  a <- pg_simulate(p, g, years = 5000, steps = 10, forcing = f, state = st,
                   processes = c("iron_oxides", "redox"))
  b <- pg_simulate(p, g, years = 5000, steps = 160, forcing = f, state = st,
                   processes = c("iron_oxides", "redox"))
  expect_equal(num(a$state$Fo), num(b$state$Fo), tolerance = 1e-8)
  # with weathering: what forms stays or leaves the column
  pr <- c("weathering", "iron_oxides", "redox")
  sim <- pg_simulate(p, g, years = 1e4, steps = 50, forcing = f, state = st, processes = pr)
  formed <- num(((sim$initial$P - sim$state$P) * p$yfe$unsqueeze(2))$sum(dim = 2)) * g$dz
  stock0 <- num(st$Fo$sum(dim = 2)) * g$dz
  stock <- num(sim$state$Fo$sum(dim = 2)) * g$dz
  expect_equal(stock + num(sim$iron_lost), stock0 + formed, tolerance = 1e-10)
  fo <- matrix(num(sim$state$Fo), B)
  fm <- matrix(num(sim$state$Fm), B)
  expect_true(all(fo >= -1e-10))
  expect_true(all(fm >= -1e-10))
  expect_true(all(fm <= fo + 1e-8))
  # a deep water table leaves the iron where it is
  expect_lt(max(fm[3, ]), 1e-8)
  expect_lt(abs(num(sim$iron_lost)[3]), 1e-10)
  # a shallow one: concentrations in the zone of fluctuation, a depleted
  # (gleyed) zone where the soil is saturated most of the year
  sat <- matrix(num(pg_saturation(f, g)), B)
  fluct <- sat[1, ] > 0.1 & sat[1, ] < 0.9
  wet <- sat[1, ] > 0.99 & g$mid < 1.2
  expect_gt(max(fm[1, fluct]), 0.5 * max(fo[1, fluct]))
  expect_lt(min(fo[1, wet]), 0.5 * fo[3, which(wet)[1]])
  expect_gt(num(sim$iron_lost)[1], 0)
  expect_error(pg_simulate(p, g, years = 100, forcing = pg_forcing(B = B), state = st, processes = pr),
               "water table")
})

test_that("gradients flow through redox", {
  g <- pg_grid(1.5, 0.1)
  st <- pg_initial_state(g, clay = 150, primary = 400)
  st$Fo <- torch::torch_full(c(1, g$n), 20, dtype = torch::torch_float64())
  f <- pg_forcing(wt = 0.6, wt_amp = 0.3)
  raw <- pg_unconstrain(pg_params())
  run <- function(th) {
    r <- raw
    r$k_red <- th
    sim <- pg_simulate(pg_constrain(r), g, years = 3000, steps = 5, forcing = f, state = st,
                       processes = c("iron_oxides", "redox"))
    (sim$state$Fm * torch::torch_linspace(0, 1, g$n, dtype = torch::torch_float64()))$sum()
  }
  theta <- raw$k_red$clone()$requires_grad_(TRUE)
  run(theta)$backward()
  h <- 1e-5
  fd <- (num(run(theta$detach() + h)) - num(run(theta$detach() - h))) / (2 * h)
  expect_true(is.finite(num(theta$grad)))
  expect_equal(num(theta$grad), fd, tolerance = 1e-4)
})
