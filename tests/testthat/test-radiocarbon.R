num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("the atmosphere has its bomb peak and is the standard before 1850", {
  a <- pg_atm14c(c(1800, 1850.5, 1950.5, 1963.5, 2000.5, 2015.5))
  expect_equal(a[1], 0)
  expect_equal(a[2], -2.3)
  expect_lt(a[3], -15)                 # fossil carbon dilutes the air
  expect_gt(a[4], 600)                 # the bomb doubles it
  expect_true(all(diff(a[4:6]) < 0))
  # between the record and the projection, linear
  expect_equal(pg_atm14c(2017.75), mean(pg_atm14c(c(2015.5, 2020))), tolerance = 0.5)
  z <- pg_atm14c(1965.5, c("NH", "tropics", "SH"))
  expect_gt(z[1], z[3])
  expect_error(pg_atm14c(2000, "north"))
})

test_that("radiocarbon has the steady state and the decay of a closed pool", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  lam <- 1 / 8267
  sim <- pg_simulate(pg_params(kf = 0.1, ks = 0.002), g, years = 2e5, steps = 400,
                     processes = c("carbon", "radiocarbon"))
  s <- sim$state
  # fed by a modern atmosphere, a pool of rate k holds the fraction k / (k + lam)
  expect_equal(num(s$Rf / s$Cf), rep(0.1 / (0.1 + lam), g$n), tolerance = 1e-8)
  expect_equal(num(s$Rs / s$Cs), rep(0.1 / (0.1 + lam) * 0.002 / (0.002 + lam), g$n), tolerance = 1e-6)
  expect_equal(num(pg_radiocarbon(sim)), (num((s$Rf + s$Rs) / (s$Cf + s$Cs)) - 1) * 1000, tolerance = 1e-10)
  # without input, carbon keeps its share of radiocarbon and loses it to decay
  s0 <- pg_initial_state(g)
  s0$Cf <- s0$Cf + 2
  closed <- pg_simulate(pg_params(I_tot = 0, kf = 1e-4), g, years = 5000, steps = 10, state = s0,
                        processes = c("carbon", "radiocarbon"))
  expect_equal(num(closed$state$Rf / closed$state$Cf), rep(exp(-5000 * lam), g$n), tolerance = 1e-10)
  expect_error(pg_simulate(pg_params(), g, years = 10, processes = c("weathering", "radiocarbon")),
               "radiocarbon")
})

test_that("bomb carbon enters the topsoil, old carbon stays at depth", {
  skip_if_no_torch()
  g <- pg_grid(1.5, 0.1)
  p <- pg_params(kf = 0.1, ks = 0.002, f_doc = 0.04, lambda_doc = 1, k_doc = 2e-4, B = 3)
  procs <- c("carbon", "bioturbation", "radiocarbon")
  run <- function(year) {
    pg_simulate(p, g, years = 1e4, steps = 40, processes = procs,
                forcing = if (!is.null(year)) pg_forcing(year = year, B = 3))
  }
  pre <- run(NULL)
  bomb <- run(c(1900, 1990, 2015))
  d_pre <- as.matrix(pg_radiocarbon(pre))
  d <- as.matrix(pg_radiocarbon(bomb))
  # 1900: the fossil carbon of the air only lowers the topsoil a little
  expect_lt(d[1, 1], d_pre[1, 1])
  expect_gt(d[1, 1], d_pre[1, 1] - 10)
  # 1990 and 2015: bomb carbon in the topsoil, less in 2015 than in 1990
  expect_gt(d[2, 1], d_pre[2, 1] + 20)
  expect_gt(d[2, 1], d[3, 1])
  # the subsoil is older than the topsoil, and barely touched by the bomb
  expect_true(all(d[, g$n] < d[, 1]))
  expect_lt(abs(d[2, g$n] - d_pre[2, g$n]), 0.2 * abs(d[2, 1] - d_pre[2, 1]))
  # the last record is the state with its bomb carbon
  expect_equal(num(bomb$history[[length(bomb$history)]]$Rf), num(bomb$state$Rf))
  # a slower deep pool makes the subsoil older
  slow <- pg_simulate(pg_params(kf = 0.1, ks = 0.002, f_doc = 0.04, lambda_doc = 1, k_doc = 5e-5), g,
                      years = 1e4, steps = 40, processes = procs, forcing = pg_forcing(year = 1990))
  expect_lt(num(pg_radiocarbon(slow))[g$n], d[2, g$n])
  expect_error(pg_forcing(year = c(1990, 2000), B = 3), "year")
  expect_error(pg_forcing(year = 2000, zone = "north"))
})

test_that("Delta-14C is observed as the carbon-weighted mean of a horizon, and differentiable", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  p <- pg_params(kf = 0.1, ks = 0.002, f_doc = 0.05, k_doc = 0.002)
  p$k_doc$requires_grad_(TRUE)
  sim <- pg_simulate(p, g, years = 1e4, steps = 30, forcing = pg_forcing(year = 2010),
                     processes = c("carbon", "bioturbation", "radiocarbon"))
  obs <- data.frame(profile = 1, top = c(0, 30), bottom = c(10, 50), d14c = c(50, -200))
  o <- pg_observe(sim, pg_obs_design(obs, g))$d14c
  s <- sim$state
  R <- num(s$Rf + s$Rs + s$Rd)
  C <- num(s$Cf + s$Cs + s$Cd)
  expect_equal(as.numeric(o$detach()), c(R[1] / C[1] - 1, sum(R[4:5]) / sum(C[4:5]) - 1) * 1000,
               tolerance = 1e-10)
  o$sum()$backward()
  expect_true(is.finite(as.numeric(p$k_doc$grad)) && as.numeric(p$k_doc$grad) != 0)
  expect_warning(d <- pg_obs_design(data.frame(profile = 1, top = 0, bottom = 10, d14c = c(-1000)), g),
                 "d14c")
  expect_true(is.na(as.numeric(d$values$d14c)))
  plain <- pg_simulate(pg_params(), g, years = 100, steps = 5)
  expect_error(pg_observe(plain, pg_obs_design(obs, g)), "radiocarbon")
  h <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(h$d14c, num(pg_radiocarbon(sim)), tolerance = 1e-10)
})

test_that("the plough moves radiocarbon with the carbon it releases", {
  skip_if_no_torch()
  g <- pg_grid(0.6, 0.05)
  p <- pg_params(z_till = 0.25, k_ag = 0.2)
  s <- pg_initial_state(g)
  s$Cf <- s$Cf + 1
  s$Cs <- s$Cs + 10
  s$Cp <- s$Cs * 0.4
  s$Rf <- s$Cf * 1.1
  s$Rs <- s$Cs * 0.7
  out <- pg_aggregate_release(s, p, g, dt = 1)
  released <- num(s$Cs - out$Cs)
  expect_equal(num(out$Rs / out$Cs), rep(0.7, g$n), tolerance = 1e-12)
  expect_equal(num(out$Rf), num(s$Rf) + 0.7 * released, tolerance = 1e-12)
})

test_that("carbon inherited from the parent material decays with its own radiocarbon", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  pr <- c("carbon", "bioturbation", "radiocarbon")
  plain <- pg_simulate(pg_params(), g, years = 1e4, steps = 40, processes = pr)
  expect_null(plain$state$Ci)                       # off by default
  p <- pg_params(c_inh = 3, k_inh = 1e-4, f14_inh = 0.5)
  sim <- pg_simulate(p, g, years = 1e4, steps = 40, processes = pr)
  # exact decay, uniform with depth, and no effect on the other pools
  expect_equal(num(sim$state$Ci[1, ]), rep(3 * exp(-1), g$n), tolerance = 1e-10)
  expect_equal(num(sim$state$Ri / sim$state$Ci), rep(0.5 * exp(-1e4 / 8267), g$n), tolerance = 1e-10)
  expect_equal(num(sim$state$Cs), num(plain$state$Cs), tolerance = 1e-12)
  # the carbon budget closes with the inherited stock at the start
  expect_equal(num(sim$input + 3 * 1 - sim$respired - pg_stock(sim)), 0, tolerance = 1e-9)
  # old carbon makes the subsoil older, more so where the young carbon is scarce
  d_with <- num(pg_radiocarbon(sim))
  d_without <- num(pg_radiocarbon(plain))
  expect_true(all(d_with < d_without))
  expect_lt(d_with[g$n] - d_without[g$n], d_with[1] - d_without[1])
  h <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(h$soc_inherited, num(sim$state$Ci[1, ]), tolerance = 1e-10)
  expect_equal(h$soc, num(sim$state$Cf + sim$state$Cs + sim$state$Ci)[seq_len(g$n)], tolerance = 1e-10)
  # differentiable in its three parameters
  q <- pg_params(c_inh = 2, k_inh = 2e-4, f14_inh = 0.6)
  for (nm in c("c_inh", "k_inh", "f14_inh")) q[[nm]]$requires_grad_(TRUE)
  s2 <- pg_simulate(q, g, years = 5000, steps = 20, forcing = pg_forcing(year = 2000), processes = pr)
  obs <- data.frame(profile = 1, top = c(0, 50), bottom = c(10, 80), soc = c(20, 5), d14c = c(30, -300))
  o <- pg_observe(s2, pg_obs_design(obs, g))
  (o$d14c$sum() + o$soc$sum())$backward()
  for (nm in c("c_inh", "k_inh", "f14_inh")) {
    gr <- as.numeric(q[[nm]]$grad)
    expect_true(is.finite(gr) && gr != 0, info = nm)
  }
})
