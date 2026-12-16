skip_if_no_torch()


test_that("base saturation and pH are observed at horizons, with gradients", {
  g <- pg_grid(1, 0.05)
  p <- pg_params(B = 2, kd = 0)
  p$cb$requires_grad_(TRUE)
  sim <- pg_simulate(p, g, years = c(2e3, 5e4), steps = 40,
                     processes = c("carbon", "weathering", "leaching", "bioturbation"))
  obs <- data.frame(profile = c(1, 1, 2), top = c(0, 30, 0), bottom = c(30, 80, 30),
                    bs = 50, ph = 6, soc = 10)
  d <- pg_obs_design(obs, g)
  expect_setequal(d$vars, c("soc", "bs", "ph"))
  o <- pg_observe(sim, d)
  bs <- as.numeric(torch::as_array(o$bs$detach()))
  expect_true(all(bs > 0 & bs <= 100))
  # horizon base saturation is its bases over its CEC, not the mean of the layers
  w <- pg_horizon_weights(g, 0, 0.3)[1, ]
  bx <- as.numeric(torch::as_array(sim$state$Bx[1]$detach()))
  cec <- as.numeric(torch::as_array(pg_cec(sim)[1]$detach()))
  expect_equal(bs[1], 100 * sum(w * bx) / sum(w * cec), tolerance = 1e-10)
  ph <- as.numeric(torch::as_array(o$ph$detach()))
  expect_true(all(ph > 3 & ph < 9))
  (o$bs$sum() + o$ph$sum())$backward()
  expect_true(is.finite(as.numeric(p$cb$grad$sum()$item())))
  expect_true(abs(as.numeric(p$cb$grad$sum()$item())) > 0)
  # without exchangeable bases, base saturation cannot be observed
  sim0 <- pg_simulate(pg_params(B = 2), g, years = c(2e3, 5e4), steps = 20)
  expect_error(pg_observe(sim0, d), "exchangeable bases")
})

test_that("observations at or below zero are treated as missing", {
  g <- pg_grid(1, 0.05)
  obs <- data.frame(profile = 1, top = c(0, 20), bottom = c(20, 50), clay = c(0, 100))
  expect_warning(d <- pg_obs_design(obs, g), "treated as missing")
  expect_true(is.nan(as.numeric(torch::as_array(d$values$clay))[1]) ||
                is.na(as.numeric(torch::as_array(d$values$clay))[1]))
})
