
test_that("every parameter has a documented source", {
  s <- pg_param_sources()
  expect_equal(s$name, pg_param_table()$name)
  expect_false(anyNA(s$basis))
  expect_true(all(s$basis %in% c("literature", "measured", "calibrated", "fitted at one site",
                                 "order of magnitude", "off")))
  expect_true(all(nzchar(s$source)))
  expect_true(all(pg_param_sources("off")$basis == "off"))
})
