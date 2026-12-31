skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
rates <- c("I_tot", "kf", "ks", "D0", "kw", "kd")

test_that("time rescaling reproduces fixed-step simulations", {
  g <- pg_grid(1, 0.05)
  a <- pg_simulate(pg_params(), g, years = 4000, dt = 40)
  b <- pg_simulate(pg_params(), g, years = 4000, steps = 100)
  expect_equal(num(b$state$Cl), num(a$state$Cl), tolerance = 1e-12)
  expect_equal(num(b$state$Cs), num(a$state$Cs), tolerance = 1e-12)
})

test_that("profiles of different ages can share one batch", {
  g <- pg_grid(1, 0.05)
  ages <- c(2000, 6000)
  both <- pg_simulate(pg_params(B = 2), g, years = ages, steps = 60)
  one <- pg_simulate(pg_params(), g, years = 6000, steps = 60)
  expect_equal(num(both$state$Cl[2, ]), num(one$state$Cl[1, ]), tolerance = 1e-12)
  expect_equal(both$times[1, ], ages)
})

test_that("the time-scale symmetry is exact", {
  g <- pg_grid(1, 0.05)
  p <- pg_params()
  p2 <- p
  for (nm in rates) p2[[nm]] <- p[[nm]] * 3
  s1 <- pg_simulate(p, g, years = 9000, steps = 90)
  s2 <- pg_simulate(p2, g, years = 3000, steps = 90)
  for (v in c("Cf", "Cs", "P", "Cl")) {
    expect_equal(num(s2$state[[v]]), num(s1$state[[v]]), tolerance = 1e-10)
  }
})

test_that("gradient with respect to age matches finite differences", {
  g <- pg_grid(1, 0.05)
  loss_at <- function(log_age) {
    sim <- pg_simulate(pg_params(), g, years = torch::torch_exp(log_age), steps = 40)
    (sim$state$Cl[1, 1:4]$sum() + sim$state$Cs$sum())
  }
  la <- torch::torch_tensor(log(5000), dtype = torch::torch_float64(), requires_grad = TRUE)
  loss_at(la)$backward()
  eps <- 1e-6
  fd <- (loss_at(torch::torch_tensor(log(5000) + eps, dtype = torch::torch_float64()))$item() -
    loss_at(torch::torch_tensor(log(5000) - eps, dtype = torch::torch_float64()))$item()) / (2 * eps)
  expect_equal(la$grad$item(), fd, tolerance = 1e-6)
})

test_that("observation operator averages layers over horizons", {
  g <- pg_grid(1, 0.1)
  sim <- pg_simulate(pg_params(B = 2), g, years = 1000, dt = 50)
  obs <- data.frame(profile = c(1, 2, 2), top = c(0, 0, 15), bottom = c(15, 15, 60), clay = NA)
  d <- pg_obs_design(obs, g)
  pred <- num(pg_observe(sim, d)$clay)
  W <- pg_horizon_weights(g, obs$top / 100, obs$bottom / 100)
  cl <- torch::as_array(sim$state$Cl)
  expect_equal(pred, c(sum(W[1, ] * cl[1, ]), sum(W[2, ] * cl[2, ]), sum(W[3, ] * cl[2, ])))
})

test_that("the symmetry direction is in the null space of the Jacobian", {
  g <- pg_grid(1.5, 0.05)
  obs <- data.frame(profile = 1, top = c(0, 10, 25, 45, 70, 100), bottom = c(10, 25, 45, 70, 100, 150))
  S <- pg_sensitivity(pg_params(), obs, g, which = c(rates, "phi", "zd"), age = 10000, steps = 50)
  v <- pg_time_symmetry(colnames(S$jacobian))
  expect_lt(max(abs(S$jacobian %*% v)), 1e-8 * max(abs(S$jacobian)))
  # without age, the same rates are no longer degenerate along v
  S2 <- pg_sensitivity(pg_params(), obs, g, which = c(rates, "phi", "zd"), age = 10000,
                       include_age = FALSE, steps = 50)
  expect_gt(max(abs(S2$jacobian %*% v[colnames(S2$jacobian)])), 1e-3)
})

test_that("pg_fit recovers illuviation parameters when the age is known", {
  skip_on_cran() # long
  g <- pg_grid(1.5, 0.05)
  truth <- pg_params(kd = 5e-4, phi = 4)
  sim <- pg_simulate(truth, g, years = 8000, steps = 40)
  obs <- data.frame(profile = 1, top = c(0, 10, 25, 45, 70, 100), bottom = c(10, 25, 45, 70, 100, 150))
  obs$clay <- num(pg_observe(sim, pg_obs_design(cbind(obs, clay = 1), g))$clay)
  fit <- pg_fit(obs, g, fit = c("kd", "phi"), age = 8000, steps = 40,
                start = pg_params(kd = 2e-4, phi = 2), iter = 250, lr = 0.05, prior_sd = 10)
  expect_equal(fit$estimates$kd, 5e-4, tolerance = 0.03)
  expect_equal(fit$estimates$phi, 4, tolerance = 0.03)
})
