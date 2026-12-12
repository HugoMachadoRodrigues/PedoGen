skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("kaolinisation is exact: 2:1 clay decays exponentially", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(kk = 2e-5, zw = 0.5)
  st <- pg_initial_state(g, clay = 200)
  # at 10 degC and reference percolation the rate is kk exp(-z / zw)
  f <- pg_forcing(temp = 10, perc = 0.3)
  run <- function(steps) {
    sim <- pg_simulate(p, g, years = 5e4, steps = steps, forcing = f, state = st,
                       processes = "kaolinisation")
    num(sim$state$Kc)
  }
  ref <- 200 * (1 - exp(-2e-5 * exp(-g$mid / 0.5) * 5e4))
  expect_equal(run(5), ref, tolerance = 1e-10)
  expect_equal(run(50), ref, tolerance = 1e-10)
  # faster when warmer and wetter
  sim_w <- pg_simulate(p, g, years = 5e4, steps = 5, forcing = pg_forcing(temp = 25, perc = 0.9),
                       state = st, processes = "kaolinisation")
  expect_true(all(num(sim_w$state$Kc) > ref))
})

test_that("kaolinite lowers the CEC and moves with the clay", {
  g <- pg_grid(1.5, 0.05)
  p <- pg_params(kd = 2e-3, kk = 1e-20, a_clay = 40, a_kaol = 8)
  st <- pg_initial_state(g, clay = 150)
  expect_equal(num(pg_cec(c(st, list(Kc = st$Cl)), p)), rep(0.08 * 150, g$n), tolerance = 1e-12)
  expect_equal(num(pg_cec(c(st, list(Kc = st$Cl * 0)), p)), rep(0.4 * 150, g$n), tolerance = 1e-12)
  # illuviation keeps a uniform kaolinite fraction uniform, and conserves it
  st$Kc <- st$Cl * 0.3
  sim <- pg_simulate(p, g, years = 5e3, steps = 50, state = st,
                     processes = c("kaolinisation", "illuviation"))
  cl <- num(sim$state$Cl)
  kc <- num(sim$state$Kc)
  expect_gt(max(cl) / min(cl), 1.5)
  expect_equal(kc / cl, rep(0.3, g$n), tolerance = 1e-8)
  leached_k <- 0.3 * num(sim$leached)
  expect_equal(sum(kc) * g$dz + leached_k, 0.3 * 150 * 1.5, tolerance = 1e-8)
})

test_that("with bases, kaolinisation keeps bases conserved and within the CEC", {
  g <- pg_grid(1.5, 0.05)
  p <- pg_params(kw = 5e-5, kd = 1e-3, cb = 0.2, kk = 1e-5, B = 2)
  f <- pg_forcing(temp = c(10, 25), perc = c(0.2, 0.9), B = 2)
  pr <- c("carbon", "weathering", "kaolinisation", "illuviation", "biocycling", "leaching",
          "bioturbation")
  sim <- pg_simulate(p, g, years = 2e5, steps = 100, forcing = f, processes = pr)
  start <- num(sim$initial$Bx$sum(dim = 2)) * g$dz
  end <- num(sim$state$Bx$sum(dim = 2)) * g$dz
  expect_equal(end + num(sim$bases_leached), start + num(sim$bases_released), tolerance = 1e-10)
  bs <- num(pg_base_saturation(sim))
  expect_true(all(bs >= 0 & bs <= 1 + 1e-12))
  kc <- num(sim$state$Kc)
  expect_true(all(kc >= 0 & kc <= num(sim$state$Cl) + 1e-9))
  # the warm, wet profile has more kaolinite
  expect_gt(mean(num(sim$state$Kc[2, ]) / num(sim$state$Cl[2, ])),
            mean(num(sim$state$Kc[1, ]) / num(sim$state$Cl[1, ])))
  hz <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(hz$kaolinite_frac, hz$kaolinite / hz$clay)
  h <- pg_horizonate(sim, k = 4)
  expect_equal(h$kaolinite_frac, h$kaolinite / h$clay)
})

test_that("gradients through kaolinisation match finite differences", {
  g <- pg_grid(1, 0.1)
  st <- pg_initial_state(g, clay = 120, primary = 400)
  pr <- c("carbon", "weathering", "kaolinisation", "illuviation", "leaching")
  loss_at <- function(raw) {
    sim <- pg_simulate(pg_constrain(raw), g, years = 5e4, steps = 20, state = st, processes = pr)
    pg_cec(sim)$mean() + pg_base_saturation(sim)$mean()
  }
  raw <- pg_unconstrain(pg_params(cb = 0.5, kw = 3e-5, kk = 1e-5))
  nms <- c("kk", "a_kaol")
  for (nm in nms) raw[[nm]]$requires_grad_(TRUE)
  loss_at(raw)$backward()
  for (nm in nms) {
    eps <- 1e-6
    up <- lapply(raw, function(x) x$detach()$clone())
    dn <- lapply(raw, function(x) x$detach()$clone())
    up[[nm]] <- up[[nm]] + eps
    dn[[nm]] <- dn[[nm]] - eps
    fd <- (loss_at(up)$item() - loss_at(dn)$item()) / (2 * eps)
    expect_equal(raw[[nm]]$grad$item(), fd, tolerance = 1e-5)
  }
})
