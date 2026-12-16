skip_if_no_torch()

test_that("plot.pg_sim draws depth profiles and returns the simulation", {
  g <- pg_grid(0.5, 0.05)
  sim <- pg_simulate(pg_params(B = 2), g, years = c(500, 5000), steps = 20)
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  on.exit({ grDevices::dev.off(); unlink(f) })
  expect_identical(plot(sim, vars = c("soc_pct", "clay_pct")), sim)
  expect_silent(plot(sim, vars = "soc", profiles = 2, legend = FALSE))
  expect_silent(plot(sim, vars = "clay", ylim = c(30, 0)))
  expect_error(plot(sim, vars = "bs_pct"), "Not in the simulation")
})

test_that("ages are labelled in yr, kyr and Myr", {
  expect_equal(format_age(c(500, 2e4, 1.6e6)), c("500 yr", "20 kyr", "1.6 Myr"))
  expect_equal(pg_label("ph_h2o"), "pH (H2O)")
  expect_equal(pg_label("other"), "other")
})
