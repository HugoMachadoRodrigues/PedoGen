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
