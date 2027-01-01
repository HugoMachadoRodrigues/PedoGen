test_that("harmonisation converts percentages and fills bulk density", {
  h <- data.frame(id = c("a", "a", "b"), oc = c(2, 0.5, 1), cl = c(10, 20, 15), bd = c(1.2, NA, NA))
  out <- pg_harmonize(h, profile = "id", oc = "oc", clay = "cl", bd = "bd")
  expect_equal(out$bd_used, c(1.2, 1.2, 1.2))
  expect_equal(out$bd_filled, c(FALSE, TRUE, TRUE))
  expect_equal(out$soc, c(24, 6, 12))
  expect_equal(out$clay, c(120, 240, 180))
  none <- pg_harmonize(h[, c("id", "oc")], profile = "id", oc = "oc", clay = NULL, bd = "bd")
  expect_equal(none$bd_used, rep(1.4, 3))
})

test_that("Turc percolation behaves sensibly", {
  q <- pg_percolation(map = c(200, 800, 1600), mat = 15)
  expect_true(all(q >= 0))
  expect_true(all(diff(q) > 0))
  expect_gt(pg_percolation(800, 5), pg_percolation(800, 25))
})

skip_if_no_torch()

make_chrono <- function(ages, grid, init = list(clay = 80, primary = 350), noise = 0) {
  B <- length(ages)
  sim <- pg_simulate(pg_params(B = B), grid, years = ages, steps = 20,
                     state = pg_initial_state(grid, clay = init$clay, primary = init$primary, B = B))
  hz <- data.frame(top = c(0, 15, 35, 60), bottom = c(15, 35, 60, 100))
  obs <- do.call(rbind, lapply(seq_len(B), function(b) cbind(profile = b, hz)))
  pr <- pg_observe(sim, pg_obs_design(cbind(obs, soc = 1, clay = 1), grid))
  obs$soc <- as.numeric(torch::as_array(pr$soc)) * exp(stats::rnorm(nrow(obs), 0, noise))
  obs$clay <- as.numeric(torch::as_array(pr$clay)) * exp(stats::rnorm(nrow(obs), 0, noise))
  obs
}

test_that("parent material is recovered when rates are known", {
  skip_on_cran() # long
  g <- pg_grid(1, 0.1)
  ages <- c(1000, 5000, 20000)
  obs <- make_chrono(ages, g)
  fit <- pg_fit(obs, g, fit = character(), age = ages, steps = 20,
                initial = list(clay = 50, primary = 250), fit_initial = c("clay", "primary"),
                prior_sd = 5, iter = 250, lr = 0.05)
  expect_equal(fit$estimates$initial_clay[1], 80, tolerance = 0.02)
  expect_equal(fit$estimates$initial_primary[1], 350, tolerance = 0.05)
})

test_that("predictions with the true fit reproduce held-out profiles", {
  g <- pg_grid(1, 0.1)
  ages <- c(2000, 9000)
  obs <- make_chrono(ages, g)
  fit <- pg_fit(obs[obs$profile == 1, ], g, fit = character(), age = ages[1], steps = 20,
                initial = list(clay = 80, primary = 350), iter = 1)
  test <- obs[obs$profile == 2, ]
  test$profile <- 1L
  pred <- pg_predict_fit(fit, test, g, age = ages[2])
  expect_equal(pred$pred_clay, test$clay, tolerance = 1e-10)
  expect_equal(pred$pred_soc, test$soc, tolerance = 1e-10)
})

test_that("leave-one-profile-out validation returns model and baseline errors", {
  skip_on_cran() # long
  set.seed(3)
  g <- pg_grid(1, 0.1)
  ages <- c(1000, 4000, 15000)
  obs <- make_chrono(ages, g, noise = 0.03)
  cv <- pg_cv_chronosequence(obs, ages, g, fit = c("kd", "kw"), steps = 20,
                             initial = list(clay = 80, primary = 350), iter = 60)
  expect_equal(nrow(cv), 6L)
  expect_true(all(is.finite(cv$rmsle_model)))
  expect_true(all(cv$rmsle_model < 0.2))
})
