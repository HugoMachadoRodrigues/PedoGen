skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("input profile integrates to one over the column", {
  g <- pg_grid(2, 0.02)
  w <- pg_carbon_input_profile(torch::torch_tensor(c(0.1, 0.5), dtype = torch::torch_float64()), g)
  expect_equal(num(w$sum(dim = 2) * g$dz), c(1, 1), tolerance = 1e-12)
})

test_that("first-order decay is exact without input", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(I_tot = 1e-12, kf = 0.3, ks = 0.01, h = 1e-9)
  w <- pg_carbon_input_profile(p$lambda, g)
  C0 <- torch::torch_ones(1, g$n, dtype = torch::torch_float64())
  out <- pg_carbon_step(C0, C0$clone(), p, w, dt = 7)
  expect_equal(num(out$Cf), rep(exp(-0.3 * 7), g$n), tolerance = 1e-9)
  expect_equal(num(out$Cs), rep(exp(-0.01 * 7), g$n), tolerance = 1e-6)
})

test_that("two-pool steady state is exact for any dt and any mixing", {
  skip_on_cran() # long
  g <- pg_grid(2, 0.05)
  for (dt in c(1, 10, 50)) {
    p <- pg_params(D0 = c(1e-6, 1e-3), B = 2)
    sim <- pg_simulate(p, g, years = 5000, dt = dt)
    I <- 0.3
    expect_equal(num(sim$state$Cf$sum(dim = 2) * g$dz), rep(I / 0.5, 2), tolerance = 1e-8)
    expect_equal(num(sim$state$Cs$sum(dim = 2) * g$dz), rep(0.15 * I / 0.004, 2), tolerance = 1e-6)
  }
})

test_that("mass balance closes: stock = input - respired", {
  g <- pg_grid(1, 0.02)
  p <- pg_params(kf = c(0.2, 1), ks = c(0.001, 0.01), B = 2)
  sim <- pg_simulate(p, g, years = 3000, dt = 10)
  expect_equal(num(pg_stock(sim)), num(sim$input - sim$respired), tolerance = 1e-10)
})

test_that("aggregate-occluded carbon is a part of the slow pool that changes nothing without tillage", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  p <- pg_params(f_ag = 0.4)
  a <- pg_simulate(p, g, years = 2000, steps = 40, processes = c("carbon", "bioturbation"))
  b <- pg_simulate(pg_params(f_ag = 0.1), g, years = 2000, steps = 40,
                   processes = c("carbon", "bioturbation"))
  # the slow pool does not depend on f_ag
  expect_equal(torch::as_array(a$state$Cs), torch::as_array(b$state$Cs), tolerance = 1e-12)
  # its occluded share is f_ag
  ratio <- torch::as_array(a$state$Cp / a$state$Cs)
  expect_equal(ratio, array(0.4, dim(ratio)), tolerance = 1e-9)
})

test_that("the plough releases occluded carbon to the fast pool, conserving carbon", {
  skip_if_no_torch()
  g <- pg_grid(0.6, 0.05)
  p <- pg_params(z_till = 0.25, k_ag = 0.2)
  s <- pg_initial_state(g)
  s$Cf <- s$Cf + 1
  s$Cs <- s$Cs + 10
  s$Cp <- s$Cs * 0.4
  out <- pg_aggregate_release(s, p, g, dt = 1)
  total <- function(x) as.numeric(torch::as_array((x$Cf + x$Cs)$sum()))
  expect_equal(total(out), total(s), tolerance = 1e-12)
  cp <- as.numeric(torch::as_array(out$Cp[1, ]))
  expect_equal(cp[1], 4 * exp(-0.2), tolerance = 1e-12) # inside the plough layer
  expect_equal(cp[6], 4)                                 # below it
  expect_lt(cp[5], 4)                                    # half-ploughed layer
  expect_gt(cp[5], cp[1])
})

test_that("tillage lowers the topsoil carbon faster with occluded carbon, with gradients", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.05)
  proc <- c("carbon", "bioturbation")
  nat <- pg_simulate(pg_params(), g, years = 5000, steps = 50, processes = proc)
  raw <- pg_unconstrain(pg_params(z_till = 0.25))
  raw$k_ag$requires_grad_(TRUE)
  till <- pg_simulate(pg_constrain(raw), g, years = 20, dt = 1, state = nat$state,
                      processes = c(proc, "tillage"))
  no_ag <- pg_simulate(pg_params(z_till = 0.25, f_ag = 1e-6), g, years = 20, dt = 1,
                       state = c(nat$state[c("Cf", "Cs", "P", "Cl")]), processes = c(proc, "tillage"))
  top <- function(x) (x$state$Cf + x$state$Cs)[, 1:6]$sum()
  expect_lt(as.numeric(top(till)), as.numeric(top(no_ag)))
  top(till)$backward()
  expect_lt(as.numeric(raw$k_ag$grad), 0)
})

test_that("surface litter and decay slowing with depth reshape the carbon profile", {
  g <- pg_grid(1, 0.1)
  p <- pg_params()
  w0 <- pg_carbon_input_profile(p$lambda, g)
  w1 <- pg_carbon_input_profile(p$lambda, g, f_lit = dpl_tensor(0.4))
  expect_equal(sum(as.numeric(w1)) * g$dz, 1, tolerance = 1e-12)
  expect_gt(as.numeric(w1[1, 1]), as.numeric(w0[1, 1]))
  expect_lt(as.numeric(w1[1, 5]), as.numeric(w0[1, 5]))
  # defaults (f_lit = kz = 0) leave the simulation unchanged
  run <- function(...) {
    q <- pg_params(...)
    as.numeric(torch::as_array(pg_simulate(q, g, years = 2000, steps = 10)$state$Cs[1, ]))
  }
  base <- run()
  expect_equal(run(f_lit = 0, kz = 0), base)
  deep <- run(kz = 2)
  expect_true(all(deep[6:10] / base[6:10] > deep[1] / base[1]))
  lit <- run(f_lit = 0.4)
  expect_gt(lit[1], base[1])
  expect_lt(lit[8], base[8])
  # gradients reach both from their defaults
  q <- pg_params()
  for (nm in c("f_lit", "kz")) q[[nm]]$requires_grad_(TRUE)
  s <- pg_simulate(q, g, years = 2000, steps = 10)$state
  (s$Cs[1, 1] - s$Cs[1, 8])$backward()
  expect_gt(q$f_lit$grad$item(), 0)
  expect_gt(q$kz$grad$abs()$item(), 0)
})

test_that("mineral protection keeps more stable carbon in clayey layers", {
  g <- pg_grid(1, 0.1)
  run <- function(clay, ...) {
    s <- pg_initial_state(g, clay = clay)
    as.numeric(torch::as_array(pg_simulate(pg_params(...), g, years = 3000, steps = 10, state = s,
                                           processes = "carbon")$state$Cs[1, ]))
  }
  expect_equal(run(400, b_clay = 0), run(400))
  ratio <- function(cl) run(cl, b_clay = 0.5)[1] / run(cl)[1]
  expect_gt(ratio(600), 1)
  expect_lt(ratio(50), 1)
  expect_equal(run(200, b_clay = 0.5), run(200), tolerance = 1e-10)
  q <- pg_params()
  q$b_clay$requires_grad_(TRUE)
  s <- pg_simulate(q, g, years = 3000, steps = 10, state = pg_initial_state(g, clay = 500), processes = "carbon")
  s$state$Cs$sum()$backward()
  expect_gt(q$b_clay$grad$item(), 0)
})
