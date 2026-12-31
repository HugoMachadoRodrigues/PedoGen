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
