test_that("grid layers tile the column", {
  g <- pg_grid(1, 0.1)
  expect_equal(g$n, 10L)
  expect_equal(g$top[1], 0)
  expect_equal(g$bottom[10], 1)
  expect_error(pg_grid(1, 0.3), "multiple")
})

test_that("horizon weights average over the horizon support", {
  g <- pg_grid(1, 0.1)
  W <- pg_horizon_weights(g, top = c(0, 0.15), bottom = c(0.15, 0.6))
  expect_equal(rowSums(W), c(1, 1))
  # 0-15 cm: two thirds in layer 1, one third in layer 2
  expect_equal(W[1, 1:2], c(2 / 3, 1 / 3))
  # layer values are averaged with overlap weights
  x <- seq_len(g$n)
  expect_equal(as.vector(W %*% x), c(2 / 3 * 1 + 1 / 3 * 2, (0.05 * 2 + 0.1 * 3 + 0.1 * 4 + 0.1 * 5 + 0.1 * 6) / 0.45))
  expect_error(pg_horizon_weights(g, 0.5, 1.2), "below")
})
