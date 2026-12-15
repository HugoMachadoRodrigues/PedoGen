skip_if_no_torch()

# Rates fitted to the Merced chronosequence in M4 (dev/m4_run_chrono.R).
merced <- function() {
  list(
    params = pg_params(lambda = 0.8826, ks = 6.031e-3, D0 = 9.997e-6, zb = 0.4383,
                       kw = 1.608e-5, kd = 2.372e-4, phi = 5.426),
    forcing = pg_forcing(temp = 16, perc = 0.3),
    grid = pg_grid(2, 0.05),
    state = function(g) pg_initial_state(g, clay = 48.96, primary = 733.3)
  )
}

test_that("segmentation recovers a step profile", {
  x <- matrix(c(rep(0, 4), rep(5, 6), rep(1, 3)), ncol = 1)
  expect_equal(segment_profile(x, 3L, 1L), c(4L, 10L, 13L))
  expect_equal(segment_profile(x, 1L, 1L), 13L)
  # minimum segment length is respected
  ends <- segment_profile(x, 3L, 4L)
  expect_true(all(diff(c(0L, ends)) >= 4L))
})

test_that("horizons are contiguous, thick enough and conserve mass", {
  m <- merced()
  sim <- pg_simulate(m$params, m$grid, years = 1e5, steps = 50, forcing = m$forcing,
                     state = m$state(m$grid))
  hz <- pg_as_horizons(sim, spc = FALSE)
  h <- pg_horizonate(sim, k = 5, min_thickness = 15)
  expect_equal(nrow(h), 5L)
  expect_equal(h$top[1], 0)
  expect_equal(h$bottom[5], 200)
  expect_equal(h$top[-1], h$bottom[-5])
  expect_true(all(h$bottom - h$top >= 15))
  thick <- h$bottom - h$top
  expect_equal(sum(h$clay * thick), sum(hz$clay * (hz$bottom - hz$top)), tolerance = 1e-10)
  expect_equal(sum(h$soc * thick), sum(hz$soc * (hz$bottom - hz$top)), tolerance = 1e-10)
  expect_equal(unique(h$age), 1e5)
  # the horizon table from pg_as_horizons() gives the same result
  expect_equal(pg_horizonate(hz, k = 5, min_thickness = 15), h)
  # more horizons than the profile can hold are reduced
  expect_equal(nrow(pg_horizonate(sim, k = 50, min_thickness = 25)), 8L)
})

test_that("pedons carry simulated and assumed attributes with their provenance", {
  skip_if_not_installed("soilKey")
  m <- merced()
  sim <- pg_simulate(m$params, m$grid, years = 1e5, steps = 50, forcing = m$forcing,
                     state = m$state(m$grid))
  pd <- pg_as_pedons(sim, k = 4, site = list(soil_moisture_regime = "xeric"),
                     static = list(silt_pct = 30, bs_pct = 60,
                                   cec_cmol = function(h) 0.5 * h$clay_pct))[[1]]
  hz <- pd$horizons
  h <- pg_horizonate(sim, k = 4)
  expect_equal(hz$clay_pct, h$clay_pct)
  expect_equal(hz$oc_pct, h$soc_pct)
  expect_equal(hz$sand_pct, 100 - h$clay_pct - 30)
  expect_equal(hz$cec_cmol, 0.5 * h$clay_pct)
  expect_equal(pd$site$age, 1e5)
  expect_equal(pd$site$soil_moisture_regime, "xeric")
  src <- tapply(pd$provenance$source, pd$provenance$attribute, unique)
  expect_equal(src[["clay_pct"]], "inferred_prior")
  expect_equal(src[["bs_pct"]], "user_assumed")
  expect_equal(src[["sand_pct"]], "user_assumed")
  expect_error(pg_as_pedons(sim, static = list(bs_pct = c(1, 2))), "length 1")
  expect_error(pg_as_pedons(sim, static = list(60)), "named list")
})

test_that("a trajectory shows the argic horizon appearing with age", {
  # the WRB 2022 reading of the argic horizon (transition <= 15 cm) is in
  # soilKey 0.9.310 and later
  skip_if_not_installed("soilKey", minimum_version = "0.9.310")
  m <- merced()
  old <- options(soilKey.warn_unrecognised = FALSE)
  on.exit(options(old))
  tr <- pg_trajectory(m$params, m$grid, ages = c(3e5, 1e3), forcing = m$forcing,
                      state = m$state(m$grid), steps = 50, systems = c("wrb2022", "sibcs"),
                      static = list(silt_pct = 30, ph_h2o = 6, bs_pct = 60,
                                    cec_cmol = function(h) 0.4 * h$clay_pct))
  expect_s3_class(tr, "pg_trajectory")
  expect_equal(tr$age, c(1e3, 3e5))
  expect_equal(tr$argic, c(FALSE, TRUE))
  expect_equal(tr$wrb2022_rsg, c("Regosols", "Luvisols"))
  expect_equal(tr$sibcs_order[2], "Argissolos")
  on <- pg_onset(tr, "wrb2022_rsg")
  expect_equal(on$value, c("Regosols", "Luvisols"))
  expect_equal(on$first_age, c(1e3, 3e5))
  expect_error(pg_onset(tr, "nope"), "No column")
  expect_error(pg_trajectory(pg_params(B = 2), m$grid, ages = 1e3), "one profile")
})
