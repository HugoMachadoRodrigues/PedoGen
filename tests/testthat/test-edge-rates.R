test_that("a pool with a decay rate of zero only accumulates", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  for (pr in list("carbon", c("carbon", "bioturbation"))) {
    s <- pg_simulate(pg_params(ks = 0), g, years = 1000, steps = 10, processes = pr)
    p <- pg_params()
    fast <- as.numeric(p$I_tot / p$kf)
    # all the humified carbon of a millennium stays
    made <- as.numeric(p$h) * (as.numeric(p$I_tot) * 1000 - fast)
    expect_equal(as.numeric(pg_stock(s)), fast + made, tolerance = 1e-8)
  }
  s <- pg_simulate(pg_params(k_doc = 0, f_doc = 0.04), g, years = 1000, steps = 10, processes = "carbon")
  expect_true(all(is.finite(as.numeric(pg_stock(s)))))
})

test_that("a negative erosion rate and a name for the draws are refused", {
  expect_error(pg_land_use_draws("cropland", 2, name = "x"), "cannot be set")
  skip_if_no_torch()
  expect_error(pg_erosion_operator(pg_params(e_rate = -1e-3)$e_rate, pg_grid(1, 0.1), 10), "negative")
})

test_that("a drainage class between two classes is refused, a factor is read by its label", {
  expect_error(pg_drainage_water_table(3.7), "from 1 to 7")
  expect_equal(pg_drainage_water_table(factor(c(7, 3))), c(0.2, 4))
})

test_that("the loss is kept in double precision", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  obs <- data.frame(profile = 1, top = c(0, 20), bottom = c(20, 50), clay = c(150, 180))
  fit <- pg_fit(obs, g, fit = "kd", age = 5000, steps = 5, iter = 1)
  sim <- pg_simulate(pg_params(), g, years = 5000, steps = 5)
  y <- as.numeric(pg_observe(sim, pg_obs_design(obs, g), "clay")$clay)
  expect_equal(fit$loss[1], sum((log(y / obs$clay) / 0.1)^2) / 2, tolerance = 1e-12)
})

test_that("parameters that differ between profiles are not mixed up", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  obs <- data.frame(profile = rep(1:2, each = 2), top = c(0, 20), bottom = c(20, 50), soc = NA, clay = NA)
  p <- pg_params(kw = c(1e-5, 2e-5), B = 2)
  expect_error(pg_sensitivity(p, obs, g, which = c("kw", "kd"), age = 1000, steps = 3), "`kw`")
  fit <- list(params = p, initial = lapply(list(clay = 100, primary = 300), new_tensor), steps = 3,
              processes = c("weathering", "illuviation"))
  expect_warning(pg_predict_fit(fit, obs[1:2, ], g, age = 1000, vars = "clay"), "first profile")
})

test_that("the iron that leaves the column with the clay is in the budget", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  sim <- pg_simulate(pg_params(), g, years = 1e5, steps = 100,
                     processes = c("weathering", "iron_oxides", "illuviation", "bioturbation"))
  mass <- as.numeric(pg_mineral_mass(sim)) + as.numeric(sim$state$Fo$sum()) * g$dz
  gone <- as.numeric(sim$dissolved) + as.numeric(sim$leached) + as.numeric(sim$iron_leached)
  expect_gt(as.numeric(sim$iron_leached), 0)
  expect_equal(mass + gone, as.numeric(pg_mineral_mass(sim$initial, g)), tolerance = 1e-10)
  expect_error(pg_textural_ratio(sim, surface = 1), "below it")
})

test_that("nothing evaporates in the coldest climates", {
  expect_equal(pg_percolation(400, c(-10, -20)), c(0.4, 0.4), tolerance = 1e-6)
  expect_equal(pg_percolation(0, -20), 0)
})

test_that("ages without a class do not hide the onset of the others", {
  tr <- data.frame(age = c(1, 2, 3, 4), sibcs_order = c(NA, NA, "A", "A"))
  o <- pg_onset(tr, by = "sibcs_order")
  expect_equal(o$first_age[which(o$value == "A")], 3)
  expect_equal(o$last_age[is.na(o$value)], 2)
})
