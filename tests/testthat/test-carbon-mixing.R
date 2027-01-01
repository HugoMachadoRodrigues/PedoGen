skip_if_no_torch()

# Decay and bioturbation of the carbon pools solved together
# (pg_carbon_operator(), design.md, section 4.4.1).
num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
pools <- c("Cf", "Cs", "Cd", "Ci", "Cm", "Rf", "Rs", "Rd", "Ri", "Rm")
carbon_only <- c("carbon", "bioturbation", "radiocarbon")
all_pools <- function(B = 1L, ...) pg_params(B = B, f_doc = 0.05, c_inh = 2, f_min = 0.15, ...)

test_that("40 steps give the carbon of short steps", {
  skip_on_cran() # long
  g <- pg_grid(1.5, 0.05)
  p <- all_pools(2L)
  run <- function(steps) {
    torch::with_no_grad(pg_simulate(p, g, years = c(1e4, 3e4), steps = steps, processes = carbon_only))
  }
  long <- run(40)
  short <- run(1500) # steps of 7 and 20 yr
  for (v in pools) {
    ratio <- num(long$state[[v]]) / num(short$state[[v]])
    expect_lt(max(abs(ratio - 1)), 0.01, label = v)
  }
  expect_lt(max(abs(num(pg_radiocarbon(long)) - num(pg_radiocarbon(short)))), 3)
})

test_that("the steady state of decay and mixing does not depend on the step", {
  g <- pg_grid(1, 0.05)
  p <- pg_params(D0 = 5e-4, zb = 0.3, kz = 1)
  sim <- pg_simulate(p, g, years = 1e6, steps = 10, processes = c("carbon", "bioturbation"))
  # (diag(k) + M) C = source, solved here in base R
  n <- g$n
  e <- 5e-4 * exp(-g$bottom[-n] / 0.3) / g$dz^2
  M <- diag(c(0, e) + c(e, 0))
  M[cbind(1:(n - 1), 2:n)] <- -e
  M[cbind(2:n, 1:(n - 1))] <- -e
  slow <- exp(-g$mid)
  source <- num(p$I_tot) * num(pg_carbon_input_profile(p$lambda, g))
  Cf <- solve(diag(num(p$kf) * slow) + M, source)
  Cs <- solve(diag(num(p$ks) * slow) + M, num(p$h) * num(p$kf) * slow * Cf)
  expect_equal(num(sim$state$Cf), Cf, tolerance = 1e-8)
  expect_equal(num(sim$state$Cs), Cs, tolerance = 1e-8)
})

test_that("the coupled step conserves carbon and keeps every loss positive", {
  g <- pg_grid(1, 0.05)
  p <- all_pools(3L, kz = c(0, 2, 5), D0 = c(1e-5, 1e-3, 1e-2))
  sim <- pg_simulate(p, g, years = c(1e3, 1e5, 3e6), steps = 20, processes = carbon_only)
  gained <- num(pg_stock(sim)) - 2 * g$depth
  expect_equal(gained, num(sim$input - sim$respired - sim$doc_leached), tolerance = 1e-10)
  for (v in pools) expect_true(all(num(sim$state[[v]]) >= 0), label = v)
  # a pulse in one layer: what the others hold came by mixing
  op <- pool_operator(torch::torch_full(c(1, g$n), 0.01, dtype = torch::torch_float64()), 100,
                      exchange_matrix(torch::torch_full(c(1, g$n - 1), 0.05, dtype = torch::torch_float64())))
  x <- torch::torch_zeros(1, g$n, dtype = torch::torch_float64())
  x[1, 5] <- 1
  s <- pool_step(x, torch::torch_zeros_like(x), op)
  expect_true(all(num(s$x) > 0) && all(num(s$lost) >= 0))
  expect_equal(sum(num(s$x)), exp(-1), tolerance = 1e-12)
  expect_equal(sum(num(s$x) + num(s$lost)), 1, tolerance = 1e-12)
})

test_that("without mixing the coupled step is the exact decay", {
  g <- pg_grid(1, 0.1)
  p <- all_pools(D0 = 0)
  one <- pg_simulate(p, g, years = 2e3, steps = 4, processes = carbon_only)
  two <- pg_simulate(p, g, years = 2e3, steps = 4, processes = c("carbon", "radiocarbon"))
  for (v in pools) expect_equal(num(one$state[[v]]), num(two$state[[v]]), tolerance = 1e-10, label = v)
})

test_that("a slow rate that follows the clay is solved with the mixing too", {
  g <- pg_grid(1, 0.05)
  p <- all_pools(b_clay = 0.3)
  st <- pg_initial_state(g, clay = 200)
  a <- pg_simulate(p, g, years = 1e4, steps = 40, state = st, processes = carbon_only)
  # at 200 kg m-3 the clay does not change the rate
  b <- pg_simulate(all_pools(), g, years = 1e4, steps = 40, state = st, processes = carbon_only)
  for (v in pools) expect_equal(num(a$state[[v]]), num(b$state[[v]]), tolerance = 1e-10, label = v)
})

test_that("the bomb never takes the soil above the atmosphere", {
  g <- pg_grid(1, 0.05)
  age <- c(1e4, 2e5, 3e6)
  p <- all_pools(3L, D0 = 1e-3)
  sim <- pg_simulate(p, g, years = age, steps = 40, forcing = pg_forcing(B = 3, year = 2005),
                     processes = carbon_only)
  expect_lt(max(num(pg_radiocarbon(sim))), max(pg_atm14c(1950:2005)))
  # a profile sampled before the bomb is left as it was
  year <- c(1850, 2005, 1850)
  some <- pg_simulate(p, g, years = age, steps = 40, forcing = pg_forcing(B = 3, year = year),
                      processes = carbon_only)
  none <- pg_simulate(p, g, years = age, steps = 40, processes = carbon_only)
  expect_equal(num(some$state$Rs[2, ]), num(sim$state$Rs[2, ]), tolerance = 1e-12)
  expect_equal(num(some$state$Rs[c(1, 3), ]), num(none$state$Rs[c(1, 3), ]), tolerance = 1e-12)
})

test_that("gradients pass through the coupled step", {
  g <- pg_grid(1, 0.1)
  loss <- function(D0, ks) {
    p <- all_pools()
    p$D0 <- D0
    p$ks <- ks
    sim <- pg_simulate(p, g, years = 2e4, steps = 10, forcing = pg_forcing(year = 2000), processes = carbon_only)
    soc_of(sim$state)[1, 3] + pg_radiocarbon(sim)[1, 3] * 0.01
  }
  one <- function(x, grad = FALSE) torch::torch_tensor(x, dtype = torch::torch_float64(), requires_grad = grad)
  D0 <- one(2e-4, TRUE)
  ks <- one(3e-3, TRUE)
  loss(D0, ks)$backward()
  d <- function(f, x) (num(f(one(x * 1.0001))) - num(f(one(x * 0.9999)))) / (2e-4 * x)
  expect_equal(num(D0$grad), d(function(x) loss(x, one(3e-3)), 2e-4), tolerance = 1e-5)
  expect_equal(num(ks$grad), d(function(x) loss(one(2e-4), x), 3e-3), tolerance = 1e-5)
})

test_that("the bases are mixed with the leaching that keeps them within the CEC", {
  skip_on_cran() # long
  g <- pg_grid(1.5, 0.05)
  p <- pg_params(B = 2, cb = 0.3, kb = 0.01, bdep = c(0.03, 0))
  f <- pg_forcing(B = 2, perc = c(0.3, 0.6))
  run <- function(steps, extra = NULL) {
    torch::with_no_grad(pg_simulate(p, g, years = 2e4, steps = steps, forcing = f,
      processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation", extra)))
  }
  for (extra in list(NULL, "biocycling")) {
    long <- run(40, extra)
    short <- run(500, extra)
    bs <- num(pg_base_saturation(long))
    expect_true(all(bs >= 0 & bs <= 1 + 1e-12))
    expect_lt(max(abs(bs - num(pg_base_saturation(short)))), 0.01)
    lost <- num(long$bases_leached) - num(long$bases_released) - num(long$bases_deposited)
    kept <- num((long$state$Bx - long$initial$Bx)$sum(dim = 2)) * g$dz
    expect_equal(kept, -lost, tolerance = 1e-9)
  }
})
