skip_if_no_torch()

test_that("autograd gradients match finite differences", {
  g <- pg_grid(0.6, 0.05)
  W <- new_tensor(
    pg_horizon_weights(g, top = c(0, 0.1, 0.3), bottom = c(0.1, 0.3, 0.6)),
    dtype = torch::torch_float64()
  )
  target <- torch::torch_tensor(c(20, 10, 3), dtype = torch::torch_float64())

  loss_fn <- function(raw) {
    sim <- pg_simulate(pg_constrain(raw), g, years = 300, dt = 10,
                       processes = c("carbon", "bioturbation"))
    soc <- (sim$state$Cf + sim$state$Cs)$squeeze(1)
    ((torch::torch_mv(W, soc) - target)^2)$sum()
  }

  raw0 <- pg_unconstrain(pg_params(D0 = 2e-3))
  raw <- lapply(raw0, function(x) x$clone()$requires_grad_(TRUE))
  loss_fn(raw)$backward()
  check <- c("I_tot", "lambda", "kf", "ks", "h", "D0", "zb")
  grad_ad <- vapply(raw[check], function(x) x$grad$item(), numeric(1))

  eps <- 1e-6
  grad_fd <- vapply(check, function(nm) {
    up <- raw0
    dn <- raw0
    up[[nm]] <- raw0[[nm]] + eps
    dn[[nm]] <- raw0[[nm]] - eps
    (loss_fn(up)$item() - loss_fn(dn)$item()) / (2 * eps)
  }, numeric(1))

  expect_equal(grad_ad, grad_fd, tolerance = 1e-5)
})

test_that("rates can be recovered from a synthetic profile", {
  skip_on_cran() # long
  g <- pg_grid(1, 0.05)
  truth <- pg_params(kf = 0.8, ks = 0.006, lambda = 0.2)
  obs <- pg_simulate(truth, g, years = 1000, dt = 10, processes = c("carbon", "bioturbation"))
  obs_soc <- (obs$state$Cf + obs$state$Cs)$detach()

  start <- pg_unconstrain(truth)
  start$ks <- torch::torch_log(torch::torch_tensor(0.002, dtype = torch::torch_float64()))
  start$lambda <- torch::torch_log(torch::torch_tensor(0.1, dtype = torch::torch_float64()))
  raw <- lapply(start, function(x) x$clone()$requires_grad_(TRUE))
  free <- raw[c("ks", "lambda")]
  opt <- torch::optim_adam(free, lr = 0.05)
  for (i in 1:300) {
    opt$zero_grad()
    sim <- pg_simulate(pg_constrain(raw), g, years = 1000, dt = 10, processes = c("carbon", "bioturbation"))
    loss <- ((torch::torch_log1p(sim$state$Cf + sim$state$Cs) - torch::torch_log1p(obs_soc))^2)$mean()
    loss$backward()
    opt$step()
  }
  est <- pg_constrain(raw)
  expect_equal(est$ks$item(), 0.006, tolerance = 0.02)
  expect_equal(est$lambda$item(), 0.2, tolerance = 0.02)
})

test_that("gradients through weathering and illuviation match finite differences", {
  g <- pg_grid(1, 0.05)
  W <- new_tensor(
    pg_horizon_weights(g, top = c(0, 0.2, 0.5), bottom = c(0.2, 0.5, 1)),
    dtype = torch::torch_float64()
  )
  f <- pg_forcing(temp = 20, perc = 0.5)

  loss_fn <- function(raw) {
    sim <- pg_simulate(pg_constrain(raw), g, years = 500, dt = 25, forcing = f)
    clay <- torch::torch_mv(W, sim$state$Cl$squeeze(1))
    ((clay - torch::torch_tensor(c(80, 140, 110), dtype = torch::torch_float64()))^2)$sum()
  }

  raw0 <- pg_unconstrain(pg_params(kw = 1e-4, kd = 1e-3))
  raw <- lapply(raw0, function(x) x$clone()$requires_grad_(TRUE))
  loss_fn(raw)$backward()
  check <- c("kw", "Ea", "zw", "y", "kd", "zd", "phi", "D0")
  grad_ad <- vapply(raw[check], function(x) x$grad$item(), numeric(1))

  eps <- 1e-6
  grad_fd <- vapply(check, function(nm) {
    up <- raw0
    dn <- raw0
    up[[nm]] <- raw0[[nm]] + eps
    dn[[nm]] <- raw0[[nm]] - eps
    (loss_fn(up)$item() - loss_fn(dn)$item()) / (2 * eps)
  }, numeric(1))

  expect_equal(grad_ad, grad_fd, tolerance = 1e-5)
})
