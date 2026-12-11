skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("Arrhenius factor is one at the reference temperature", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(kw = 1e-4, zw = 1e9)
  r10 <- num(pg_weathering_rate(p, pg_forcing(temp = 10), g))
  r25 <- num(pg_weathering_rate(p, pg_forcing(temp = 25), g))
  expect_equal(r10, rep(1e-4, g$n), tolerance = 1e-8)
  expect_equal(r25[1] / r10[1], exp(-60 / 8.314462618e-3 * (1 / 298.15 - 1 / 283.15)))
})

test_that("weathering is exact for any time step", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(kw = 5e-4, zw = 0.5, y = 0.4)
  f <- pg_forcing(temp = 10)
  k <- 5e-4 * exp(-g$mid / 0.5)
  for (dt in c(1, 100)) {
    sim <- pg_simulate(p, g, years = 2000, dt = dt, forcing = f, processes = "weathering")
    P_exact <- 300 * exp(-k * 2000)
    expect_equal(num(sim$state$P), P_exact, tolerance = 1e-10)
    expect_equal(num(sim$state$Cl), 100 + 0.4 * (300 - P_exact), tolerance = 1e-10)
  }
})

# Reference implementation: the layer-by-layer recursion of design.md, 4.4.
illuviation_loop <- function(Cl, mobile, phi, dz) {
  s <- exp(-phi * dz)
  out <- Cl
  F_prev <- 0
  for (i in seq_along(Cl)) {
    M <- Cl[i] * mobile[i]
    F_i <- s * (F_prev + M)
    out[i] <- Cl[i] - M + (F_prev + M - F_i)
    F_prev <- F_i
  }
  list(Cl = out, leached = F_prev * dz)
}

test_that("illuviation operator equals the layer-by-layer recursion", {
  g <- pg_grid(1, 0.05)
  p <- pg_params(kd = 2e-3, phi = 4)
  op <- pg_illuviation_operator(p, pg_forcing(perc = 0.5), g, dt = 10)
  set.seed(1)
  cl <- runif(g$n, 50, 200)
  Cl <- torch::torch_tensor(matrix(cl, 1), dtype = torch::torch_float64())
  out <- pg_illuviation_step(Cl, op, g)
  ref <- illuviation_loop(cl, num(op$mobile), phi = 4, dz = g$dz)
  expect_equal(num(out$Cl), ref$Cl, tolerance = 1e-12)
  expect_equal(num(out$leached), ref$leached, tolerance = 1e-12)
})

test_that("mineral mass is conserved by all processes together", {
  g <- pg_grid(2, 0.04)
  p <- pg_params(kw = 1e-4, kd = 1e-3, phi = c(1, 5), B = 2)
  f <- pg_forcing(temp = c(5, 25), perc = c(0.1, 0.8), B = 2)
  sim <- pg_simulate(p, g, years = 5000, dt = 20, forcing = f)
  m0 <- num(pg_mineral_mass(sim$initial, g))
  expect_equal(num(pg_mineral_mass(sim) + sim$dissolved + sim$leached), m0, tolerance = 1e-10)
  expect_true(all(num(sim$state$Cl) >= 0))
  expect_true(all(num(sim$state$P) >= 0))
})

test_that("illuviation forms a textural B horizon and mixing weakens it", {
  g <- pg_grid(2, 0.02)
  run <- function(D0) {
    sim <- pg_simulate(pg_params(D0 = D0), g, years = 10000, dt = 20)
    h <- pg_as_horizons(sim, spc = FALSE)
    list(ratio = num(pg_textural_ratio(sim)), depth_max = h$top[which.max(h$clay)])
  }
  weak <- run(1e-5)
  strong <- run(1e-3)
  expect_gt(weak$ratio, 1.5)
  expect_gt(weak$depth_max, 30)
  expect_lt(strong$ratio, weak$ratio)
})

test_that("more percolation moves clay deeper", {
  g <- pg_grid(2, 0.02)
  depth_of_max <- function(perc) {
    sim <- pg_simulate(pg_params(), g, years = 10000, dt = 20, forcing = pg_forcing(perc = perc))
    h <- pg_as_horizons(sim, spc = FALSE)
    sum(h$clay * h$top) / sum(h$clay)
  }
  expect_gt(depth_of_max(0.8), depth_of_max(0.1))
})
