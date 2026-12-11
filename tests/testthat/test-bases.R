skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
all_proc <- c("carbon", "weathering", "illuviation", "leaching", "bioturbation")

test_that("base cations are conserved by all processes together", {
  g <- pg_grid(1.5, 0.05)
  p <- pg_params(kw = 5e-5, kd = 1e-3, cb = 0.5, B = 2)
  f <- pg_forcing(temp = c(10, 20), perc = c(0.2, 0.6), B = 2)
  sim <- pg_simulate(p, g, years = 5e4, steps = 100, forcing = f, processes = all_proc)
  start <- num(sim$initial$Bx$sum(dim = 2)) * g$dz
  end <- num(sim$state$Bx$sum(dim = 2)) * g$dz
  expect_equal(end + num(sim$bases_leached), start + num(sim$bases_released), tolerance = 1e-10)
  bs <- num(pg_base_saturation(sim))
  expect_true(all(bs >= 0 & bs <= 1 + 1e-12))
  # the initial state is fully saturated
  expect_equal(num(sim$initial$Bx), num(pg_cec(sim$initial, p)), tolerance = 1e-12)
})

test_that("leaching of one layer is backward Euler and converges to the exponential", {
  # the top layer receives nothing from above: it decays on its own
  g <- pg_grid(0.2, 0.1)
  p <- pg_params(cb = 2, a_clay = 40)
  st <- pg_initial_state(g, clay = 100)
  cec <- 0.01 * 40 * 100
  mu <- 0.3 * 2 / (0.1 * cec)
  run <- function(steps) {
    sim <- pg_simulate(p, g, years = 100, steps = steps, state = st, processes = "leaching")
    num(sim$state$Bx)[1]
  }
  expect_equal(run(10), cec * (1 + mu * 10)^-10, tolerance = 1e-12)
  err <- abs(c(run(10), run(100), run(1000)) - cec * exp(-mu * 100))
  expect_true(all(diff(err) < 0))
  expect_lt(err[3], 1e-3 * cec)
})

test_that("a depletion front moves down and weathering feeds the bases", {
  g <- pg_grid(2, 0.05)
  p <- pg_params(cb = 0.5, kw = 1e-5, kd = 1e-4)
  st <- pg_initial_state(g, clay = 150, primary = 500)
  sim <- pg_simulate(p, g, years = 3e5, steps = 100, state = st,
                     processes = all_proc, record_every = 1e5)
  bs <- lapply(sim$history, function(s) num(pg_base_saturation(s, p)))
  # base saturation increases with depth and decreases with time
  expect_lt(bs[[3]][1], bs[[3]][g$n])
  expect_true(all(diff(vapply(bs, function(b) mean(b), numeric(1))) < 0))
  # without weathering the column is poorer in bases
  p0 <- pg_params(cb = 0.5, kw = 1e-12, kd = 1e-4)
  sim0 <- pg_simulate(p0, g, years = 3e5, steps = 100, state = st, processes = all_proc)
  expect_lt(mean(num(pg_base_saturation(sim0))), mean(bs[[3]]))
})

test_that("gradients through leaching match finite differences", {
  g <- pg_grid(1, 0.1)
  st <- pg_initial_state(g, clay = 120, primary = 400)
  loss_at <- function(raw) {
    sim <- pg_simulate(pg_constrain(raw), g, years = 2e4, steps = 20, state = st,
                       processes = all_proc)
    pg_base_saturation(sim)$mean()
  }
  raw <- pg_unconstrain(pg_params(cb = 0.5, kw = 3e-5))
  raw$cb$requires_grad_(TRUE)
  raw$yb$requires_grad_(TRUE)
  loss_at(raw)$backward()
  for (nm in c("cb", "yb")) {
    eps <- 1e-6
    up <- lapply(raw, function(x) x$detach()$clone())
    dn <- lapply(raw, function(x) x$detach()$clone())
    up[[nm]] <- up[[nm]] + eps
    dn[[nm]] <- dn[[nm]] - eps
    fd <- (loss_at(up)$item() - loss_at(dn)$item()) / (2 * eps)
    expect_equal(raw[[nm]]$grad$item(), fd, tolerance = 1e-5)
  }
})

test_that("leaching is opt-in and checked", {
  g <- pg_grid(0.5, 0.1)
  sim <- pg_simulate(pg_params(), g, years = 100)
  expect_null(sim$state$Bx)
  expect_null(sim$bases_leached)
  expect_error(pg_simulate(pg_params(), g, years = 100, processes = "erosion"), "must be among")
  expect_error(pg_base_saturation(sim), "no exchangeable bases")
})

test_that("horizons and pedons carry the simulated CEC and base saturation", {
  g <- pg_grid(2, 0.05)
  p <- pg_params(cb = 0.5)
  sim <- pg_simulate(p, g, years = 1e5, steps = 50, processes = all_proc,
                     state = pg_initial_state(g, clay = 100, primary = 500))
  hz <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(hz$bs_pct, 100 * as.vector(t(torch::as_array(pg_base_saturation(sim)))),
               tolerance = 1e-10)
  h <- pg_horizonate(sim, k = 4)
  thick <- h$bottom - h$top
  expect_equal(sum(h$bases * thick), sum(hz$bases * (hz$bottom - hz$top)), tolerance = 1e-10)
  expect_equal(h$bs_pct, 100 * h$bases / h$cec)
  skip_if_not_installed("soilKey")
  pd <- pg_as_pedons(sim, k = 4)[[1]]
  expect_equal(pd$horizons$bs_pct, h$bs_pct)
  src <- tapply(pd$provenance$source, pd$provenance$attribute, unique)
  expect_equal(src[["bs_pct"]], "inferred_prior")
  # a static value overrides the simulated one
  pd2 <- pg_as_pedons(sim, k = 4, static = list(bs_pct = 50))[[1]]
  expect_equal(pd2$horizons$bs_pct, rep(50, 4))
  expect_equal(unique(pd2$provenance$source[pd2$provenance$attribute == "bs_pct"]), "user_assumed")
})
