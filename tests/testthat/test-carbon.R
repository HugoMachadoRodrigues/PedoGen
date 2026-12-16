skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("input profile integrates to one over the column", {
  g <- pg_grid(2, 0.02)
  w <- pg_carbon_input_profile(torch::torch_tensor(c(0.1, 0.5), dtype = torch::torch_float64()), g)
  expect_equal(num(w$sum(dim = 2) * g$dz), c(1, 1), tolerance = 1e-12)
})

test_that("first-order decay is exact without input", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(I_tot = 1e-12, kf = 0.3, ks = 0.01, h = 1e-9)
  w <- pg_carbon_input_profile(p$lambda, g)
  C0 <- torch::torch_ones(1, g$n, dtype = torch::torch_float64())
  out <- pg_carbon_step(C0, C0$clone(), p, w, dt = 7)
  expect_equal(num(out$Cf), rep(exp(-0.3 * 7), g$n), tolerance = 1e-9)
  expect_equal(num(out$Cs), rep(exp(-0.01 * 7), g$n), tolerance = 1e-6)
})

test_that("two-pool steady state is exact for any dt and any mixing", {
  g <- pg_grid(2, 0.05)
  for (dt in c(1, 10, 50)) {
    p <- pg_params(D0 = c(1e-6, 1e-3), B = 2)
    sim <- pg_simulate(p, g, years = 5000, dt = dt)
    I <- 0.3
    expect_equal(num(sim$state$Cf$sum(dim = 2) * g$dz), rep(I / 0.5, 2), tolerance = 1e-8)
    expect_equal(num(sim$state$Cs$sum(dim = 2) * g$dz), rep(0.15 * I / 0.004, 2), tolerance = 1e-6)
  }
})

test_that("mass balance closes: stock = input - respired", {
  g <- pg_grid(1, 0.02)
  p <- pg_params(kf = c(0.2, 1), ks = c(0.001, 0.01), B = 2)
  sim <- pg_simulate(p, g, years = 3000, dt = 10)
  expect_equal(num(pg_stock(sim)), num(sim$input - sim$respired), tolerance = 1e-10)
})

test_that("aggregate-occluded carbon is a part of the slow pool that changes nothing without tillage", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  p <- pg_params(f_ag = 0.4)
  a <- pg_simulate(p, g, years = 2000, steps = 40, processes = c("carbon", "bioturbation"))
  b <- pg_simulate(pg_params(f_ag = 0.1), g, years = 2000, steps = 40,
                   processes = c("carbon", "bioturbation"))
  # the slow pool does not depend on f_ag
  expect_equal(torch::as_array(a$state$Cs), torch::as_array(b$state$Cs), tolerance = 1e-12)
  # its occluded share is f_ag
  ratio <- torch::as_array(a$state$Cp / a$state$Cs)
  expect_equal(ratio, array(0.4, dim(ratio)), tolerance = 1e-9)
})

test_that("the plough releases occluded carbon to the fast pool, conserving carbon", {
  skip_if_no_torch()
  g <- pg_grid(0.6, 0.05)
  p <- pg_params(z_till = 0.25, k_ag = 0.2)
  s <- pg_initial_state(g)
  s$Cf <- s$Cf + 1
  s$Cs <- s$Cs + 10
  s$Cp <- s$Cs * 0.4
  out <- pg_aggregate_release(s, p, g, dt = 1)
  total <- function(x) as.numeric(torch::as_array((x$Cf + x$Cs)$sum()))
  expect_equal(total(out), total(s), tolerance = 1e-12)
  cp <- as.numeric(torch::as_array(out$Cp[1, ]))
  expect_equal(cp[1], 4 * exp(-0.2), tolerance = 1e-12) # inside the plough layer
  expect_equal(cp[6], 4)                                 # below it
  expect_lt(cp[5], 4)                                    # half-ploughed layer
  expect_gt(cp[5], cp[1])
})

test_that("tillage lowers the topsoil carbon faster with occluded carbon, with gradients", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.05)
  proc <- c("carbon", "bioturbation")
  nat <- pg_simulate(pg_params(), g, years = 5000, steps = 50, processes = proc)
  raw <- pg_unconstrain(pg_params(z_till = 0.25))
  raw$k_ag$requires_grad_(TRUE)
  till <- pg_simulate(pg_constrain(raw), g, years = 20, dt = 1, state = nat$state,
                      processes = c(proc, "tillage"))
  no_ag <- pg_simulate(pg_params(z_till = 0.25, f_ag = 1e-6), g, years = 20, dt = 1,
                       state = c(nat$state[c("Cf", "Cs", "P", "Cl")]), processes = c(proc, "tillage"))
  top <- function(x) (x$state$Cf + x$state$Cs)[, 1:6]$sum()
  expect_lt(as.numeric(top(till)), as.numeric(top(no_ag)))
  top(till)$backward()
  expect_lt(as.numeric(raw$k_ag$grad), 0)
})
