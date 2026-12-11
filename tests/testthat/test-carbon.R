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
