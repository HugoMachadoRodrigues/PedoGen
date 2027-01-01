num <- function(x) as.numeric(torch::as_array(x$detach()))

test_that("the weatherable grains are compared within the profile only", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  g <- pg_grid(1, 0.1)
  sim <- pg_simulate(pg_params(kw = 5e-5, B = 2), g, years = c(5000, 40000), steps = 20, forcing = pg_forcing(B = 2))
  obs <- data.frame(profile = c(1, 1, 2, 2, 2), top = c(0, 60, 0, 30, 60), bottom = c(20, 90, 20, 50, 90))
  obs$weatherable <- c(2, 3, 1, 1.5, 2)
  d <- pg_obs_design(obs, g)
  p <- pg_observe(sim, d)
  expect_equal(num(p$weatherable), num(pg_observe(sim, d, "primary")$primary))
  r <- num(log_residuals(p, d, list(weatherable = 0.5)))
  raw <- (log(num(p$weatherable)) - log(obs$weatherable)) / 0.5
  expect_equal(r, raw - ave(raw, obs$profile))
  # the parent material, a factor of the profile, does not matter
  obs$weatherable <- obs$weatherable * c(7, 7, 0.2, 0.2, 0.2)
  expect_equal(num(log_residuals(p, pg_obs_design(obs, g), list(weatherable = 0.5))), r)
  # missing values are left out of the mean, and one value says nothing
  obs$weatherable[c(1, 4)] <- NA
  s <- num(log_residuals(p, pg_obs_design(obs, g), list(weatherable = 0.5)))
  expect_equal(s, c(0, raw[c(3, 5)] - mean(raw[c(3, 5)])))
})

test_that("the grains tell the weathering rate but not the stock", {
  skip_on_cran() # long
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  g <- pg_grid(1, 0.1)
  obs <- data.frame(profile = rep(1:2, each = 3), top = rep(c(0, 30, 70), 2), bottom = rep(c(20, 50, 90), 2))
  s <- pg_sensitivity(pg_params(kw = 5e-5, B = 2), obs, g, which = c("kw", "y"), age = c(1e4, 3e4), include_age = FALSE,
                      vars = "weatherable", steps = 20)
  expect_gt(s$sensitivity[["kw"]], 0.1)
  expect_lt(s$sensitivity[["y"]], 1e-8)
  expect_equal(as.numeric(tapply(s$jacobian[, "kw"], obs$profile, sum)), c(0, 0), tolerance = 1e-10)

  # and give it back in a fit, from any parent material
  age <- c(1e4, 2e4, 4e4, 8e4)
  f <- pg_forcing(temp = 12, B = 4)
  p <- c("weathering", "bioturbation")
  sim <- pg_simulate(pg_params(kw = 6e-5, B = 4), g, years = age, steps = 20, forcing = f, processes = p)
  o <- data.frame(profile = rep(1:4, each = 4), top = rep(c(0, 20, 45, 80), 4), bottom = rep(c(15, 35, 65, 100), 4))
  o$weatherable <- num(pg_observe(sim, pg_obs_design(transform(o, primary = 1), g))$primary) * rep(c(0.01, 0.2, 3, 0.05), each = 4)
  m <- pg_fit_dpl(o, g, age = age, site = 1:4, covariates = data.frame(x = c(-1, 1, 1, -1)), learn = "kw", shared = character(),
                  climate = FALSE, forcing = f, start = pg_params(kw = 2e-5), steps = 20, sigma = 0.02, processes = p, iter = 150, lr = 0.05)
  expect_equal(m$estimates$kw[1], 6e-5, tolerance = 0.05)
})
