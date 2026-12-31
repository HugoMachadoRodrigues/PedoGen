test_that("capillary salts fall with the depth of the water table and stay above it", {
  skip_if_no_torch()
  g <- pg_grid(2, 0.25)
  p <- pg_params(B = 3)
  f <- pg_forcing(wt = c(0.5, 1, 3), B = 3)
  x <- pg_capillary_input(p, f, g, dt = 100)
  tot <- as.matrix(x$total)
  per_m2 <- rowSums(tot) * 0.25
  q <- as.numeric(p$q_cap) * exp(-c(0.5, 1, 3) / as.numeric(p$z_cap)) * as.numeric(p$c_gw) * 100
  expect_equal(per_m2, q, tolerance = 1e-8)
  expect_true(all(diff(per_m2) < 0))
  # nothing below a water table at 0.5 m
  expect_true(all(tot[1, g$top >= 0.5] == 0))
  expect_equal(as.matrix(x$sodium), tot * as.numeric(p$f_gw), tolerance = 1e-10)
  expect_error(pg_capillary_input(p, pg_forcing(B = 3), g, 1), "water table")
})

test_that("a shallow water table makes a dry soil sodic, a deep one does not", {
  skip_if_no_torch()
  g <- pg_grid(1.5, 0.1)
  procs <- c("carbon", "weathering", "leaching", "carbonates", "sodium", "capillary")
  run <- function(wt, procs) {
    f <- pg_forcing(temp = 16, perc = 0.01, prec = 0.25, wt = wt)
    pg_simulate(pg_params(), g, years = 2000, steps = 40, forcing = f, processes = procs)
  }
  esp <- function(sim) {
    s <- sim$history[[length(sim$history)]]
    100 * mean(as.numeric(s$Na)) / mean(as.numeric(pg_cec(s, pg_params())))
  }
  shallow <- run(0.6, procs)
  deep <- run(5, procs)
  none <- run(0.6, setdiff(procs, "capillary"))
  expect_gt(esp(shallow), 3 * esp(none))
  expect_lt(abs(esp(deep) - esp(none)), 0.2 * esp(none) + 0.1)
  b <- shallow
  expect_gt(as.numeric(b$bases_capillary), 0)
  expect_equal(as.numeric(b$sodium_capillary), as.numeric(b$bases_capillary) * 0.5, tolerance = 1e-8)
  expect_error(pg_simulate(pg_params(), g, years = 100, processes = c("carbon", "capillary")), "capillary")
})

test_that("a seasonal water table averages the capillary flux over the year", {
  skip_if_no_torch()
  g <- pg_grid(2, 0.1)
  p <- pg_params(B = 2)
  per_m2 <- function(f) rowSums(as.matrix(pg_capillary_input(p, f, g, dt = 100)$total)) * 0.1
  # the same depth every month is the mean depth
  expect_equal(per_m2(pg_forcing(wt_months = matrix(c(0.8, 1.6), 2, 12), B = 2)),
               per_m2(pg_forcing(wt = c(0.8, 1.6), B = 2)), tolerance = 1e-10)
  # four wet months at 0.3 m bring up more salt than the mean depth all year
  months <- rep(c(0.3, 3), c(4, 8))
  s <- pg_forcing(wt_months = months, B = 2)
  q <- as.numeric(p$q_cap)[1] * as.numeric(p$c_gw)[1] * 100
  expect_equal(per_m2(s), rep(q * mean(exp(-months / as.numeric(p$z_cap)[1])), 2), tolerance = 1e-8)
  expect_gt(per_m2(s)[1], per_m2(pg_forcing(wt = mean(months), B = 2))[1])
  # wt and wt_amp from the shallowest and deepest months
  expect_equal(as.numeric(s$wt), c(1.65, 1.65))
  expect_equal(as.numeric(s$wt_amp), c(1.35, 1.35))
  expect_equal(dim(s$wt_months), c(2, 12))
  m <- rbind(rep(0.5, 12), months)
  expect_equal(as.matrix(pg_forcing(wt_months = m, B = 2)$wt_months), unname(m))
  # a water table at the surface leaves its salts in the top layer
  top <- as.matrix(pg_capillary_input(p, pg_forcing(wt = 0, B = 2), g, dt = 100)$total)
  expect_equal(rowSums(top) * 0.1, rep(q, 2), tolerance = 1e-8)
  expect_true(all(top[, -1] == 0))
  expect_error(pg_forcing(wt_months = matrix(1, 3, 12), B = 2), "wt_months")
  expect_error(pg_forcing(wt_months = c(-1, 1)), "wt_months")
})

test_that("land uses and trajectories carry a seasonal water table", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  procs <- c("carbon", "weathering", "leaching", "sodium", "capillary")
  f <- pg_forcing(perc = 0.02, prec = 0.3, wt_months = rep(c(0.4, 2), c(4, 8)), B = 2)
  cf <- pg_counterfactual(pg_params(B = 2), g, age = c(500, 1000), forcing = f, horizon = 20,
                          land_use = list(native = pg_land_use("native"), cropland = pg_land_use("cropland")),
                          processes = procs, steps = 10, dt = 10, record_every = 20)
  expect_equal(dim(cf$sim$params$q_cap), 4)
  expect_true(all(as.numeric(cf$sim$bases_capillary) > 0))
  skip_if_not_installed("soilKey", minimum_version = "0.9.310")
  old <- options(soilKey.warn_unrecognised = FALSE)
  on.exit(options(old))
  f1 <- pg_forcing(perc = 0.02, prec = 0.3, wt_months = rep(c(0.4, 2), c(4, 8)))
  tr <- pg_trajectory(pg_params(), g, ages = c(200, 1000), forcing = f1, steps = 10,
                      processes = procs, systems = "wrb2022", static = list(silt_pct = 30))
  expect_equal(tr$age, c(200, 1000))
})

test_that("the drainage class gives a water-table depth", {
  depth <- pg_drainage_water_table(1:7)
  expect_true(all(diff(depth) < 0) && all(depth > 0))
  expect_equal(pg_drainage_water_table(c(7, NA, 1)), c(depth[7], NA, depth[1]))
  expect_error(pg_drainage_water_table(0), "from 1 to 7")
  expect_error(pg_drainage_water_table(c(2, 8)), "from 1 to 7")
})

test_that("the capillary rise needs a water table", {
  skip_if_no_torch()
  expect_error(pg_capillary_input(pg_params(), pg_forcing(), pg_grid(1, 0.1), dt = 10), "no water table")
})
