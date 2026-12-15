test_that("deposition follows the rain and falls with the distance to the coast", {
  d <- pg_deposition(c(1000, 1000, 2000), c(10, 300, 300))
  expect_named(d, c("bdep", "ndep"))
  expect_equal(nrow(d), 3)
  expect_gt(d$ndep[1], 5 * d$ndep[2])
  expect_gt(d$bdep[1], d$bdep[2])
  expect_equal(d$bdep[3], 2 * d$bdep[2], tolerance = 1e-12)
  # 1 m of rain at 1 ueq L-1 deposits 0.001 molc m-2
  far <- pg_deposition(1000, 1e5)
  expect_equal(far$ndep, 1.74e-3, tolerance = 1e-12)
  expect_equal(far$bdep, (1.81 + 0.51 + 0.63) * 1e-3, tolerance = 1e-12)
  # dust and dry deposition add to the wet deposition
  x <- pg_deposition(500, 100, dust = 0.01, dry = 0.5, dry_na = 1)
  w <- pg_deposition(500, 100)
  expect_equal(x$bdep, 1.5 * w$bdep + 0.01, tolerance = 1e-12)
  expect_equal(x$ndep, 2 * w$ndep, tolerance = 1e-12)
  expect_error(pg_deposition(-1, 10), "non-negative")
  expect_error(pg_deposition(500, NA), "non-negative")
})
