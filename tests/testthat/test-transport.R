skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
f64 <- function(x) new_tensor(x, dtype = torch::torch_float64())

test_that("implicit diffusion conserves mass exactly", {
  g <- pg_grid(1, 0.02)
  op <- pg_diffusion_operator(f64(c(1e-3, 1e-2)), f64(c(0.2, 5)), g, dt = 100)
  x <- torch::torch_rand(2, g$n, dtype = torch::torch_float64())
  y <- pg_apply_transport(op, x)
  expect_equal(num(y$sum(dim = 2)), num(x$sum(dim = 2)), tolerance = 1e-12)
  expect_true(all(num(y) >= 0))
})

test_that("diffusion converges to a uniform profile", {
  g <- pg_grid(1, 0.05)
  op <- pg_diffusion_operator(f64(1e-2), f64(1e6), g, dt = 1000)
  x <- torch::torch_zeros(1, g$n, dtype = torch::torch_float64())
  x[1, 1] <- 20
  for (i in 1:20) x <- pg_apply_transport(op, x)
  expect_equal(num(x), rep(1, g$n), tolerance = 1e-6)
})

test_that("diffusion matches the analytic decay of a cosine mode", {
  # Constant D, zero-flux boundaries: cos(pi z / L) decays as exp(-D (pi/L)^2 t)
  g <- pg_grid(1, 0.01)
  D <- 1e-3
  t_end <- 50
  dt <- 0.1
  op <- pg_diffusion_operator(f64(D), f64(1e9), g, dt = dt)
  x <- f64(matrix(cos(pi * g$mid / g$depth), 1))
  for (i in seq_len(t_end / dt)) x <- pg_apply_transport(op, x)
  expected <- cos(pi * g$mid / g$depth) * exp(-D * (pi / g$depth)^2 * t_end)
  expect_equal(num(x), expected, tolerance = 1e-3)
})

test_that("tensors built from R matrices own their memory", {
  t <- new_tensor(matrix(c(1, 2, 3, 4), 2))
  junk <- lapply(1:50, function(j) stats::runif(1000))
  invisible(gc())
  expect_equal(torch::as_array(t), matrix(c(1, 2, 3, 4), 2))
  d <- pg_obs_design(data.frame(profile = 1, top = c(0, 10), bottom = c(10, 30), clay = c(1, 2)),
                     pg_grid(0.3, 0.1))
  junk <- lapply(1:50, function(j) stats::runif(1000))
  invisible(gc())
  expect_equal(torch::as_array(d$W),
               pg_horizon_weights(pg_grid(0.3, 0.1), c(0, 0.1), c(0.1, 0.3)), tolerance = 1e-12)
})
