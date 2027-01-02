skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("soil CO2 solves steady diffusion with production", {
  g <- pg_grid(1, 0.05)
  # no roots, uniform respiration S (kg C m-3 yr-1): C(z) = S (L z - z^2 / 2) / D
  p <- pg_params(f_root = 1e-20, d_co2 = 20)
  f <- pg_forcing(temp = 10)
  S <- 0.05
  co2 <- num(pg_soil_co2(torch::torch_full(c(1, g$n), S, dtype = torch::torch_float64()), p, f, g))
  n_air <- 101325 / (8.314462618 * 283.15)
  z <- g$mid
  want <- S * 1000 / 12.011 * (g$depth * z - z^2 / 2) / 20 / n_air + 4.2e-4
  expect_equal(co2, want, tolerance = 1e-10)
  # no production: the atmosphere
  zero <- num(pg_soil_co2(torch::torch_zeros(1, g$n, dtype = torch::torch_float64()), p, f, g))
  expect_equal(zero, rep(4.2e-4, g$n), tolerance = 1e-8)
  # solubility: c_cal at 0.4 % CO2 and 10 degC, cube root of pCO2
  sol <- num(pg_calcite_solubility(torch::torch_tensor(matrix(c(0.004, 0.032), 1), dtype = torch::torch_float64()),
                                   pg_params(c_cal = 3), f))
  expect_equal(sol, c(3, 6), tolerance = 1e-12)
})

test_that("the default solubility follows the calcite equilibrium", {
  # molc m-3 at equilibrium: constants of Plummer and Busenberg (1982),
  # activities after Davies, Ca2+ + 2 HCO3- water (design.md, 4.10.3)
  equilibrium <- function(p, t) {
    K <- t + 273.15
    l <- log10(K)
    kh <- 108.3865 + 0.01985076 * K - 6919.53 / K - 40.45154 * l + 669365 / K^2
    k1 <- -356.3094 - 0.06091964 * K + 21834.37 / K + 126.8339 * l - 1684915 / K^2
    k2 <- -107.8871 - 0.03252849 * K + 5151.79 / K + 38.92561 * l - 563713.9 / K^2
    kc <- -171.9065 - 0.077993 * K + 2839.319 / K + 71.595 * l
    m <- 1e-3
    for (i in 1:60) {
      s <- sqrt(3 * m)
      lg <- -(0.4883 + 8.074e-4 * t) * (s / (1 + s) - 0.3 * s^2)
      m <- (10^(kc + kh + k1 - k2 - 6 * lg) * p / 4)^(1 / 3)
    }
    2000 * m
  }
  pco2 <- c(0.0005, 0.001, 0.004, 0.01, 0.03)
  for (t in c(5, 10, 15, 20)) {
    sol <- num(pg_calcite_solubility(torch::torch_tensor(matrix(pco2, 1), dtype = torch::torch_float64()),
                                     pg_params(), pg_forcing(temp = t)))
    expect_lt(max(abs(sol / vapply(pco2, equilibrium, 1, t = t) - 1)), 0.1)
  }
})

test_that("the decalcification front moves down at the rate the water dissolves calcite", {
  g <- pg_grid(2, 0.02)
  # no roots: the water flux is the percolation everywhere
  p <- pg_params(zr = 1e-4, cb = 0.1, c_cal = 3)
  st <- pg_initial_state(g, clay = 100, primary = 0, calcite = 1000)
  f <- pg_forcing(temp = 10, perc = 0.1, prec = 0.1)
  sim <- pg_simulate(p, g, years = 2000, steps = 200, forcing = f, state = st,
                     processes = c("leaching", "carbonates"), record_every = 1000)
  # c q t / Cc0: 0.3 m at 1 kyr, 0.6 m at 2 kyr
  front <- vapply(1:2, function(k) pg_calcite_front(sim, threshold = 1, time = k), numeric(1))
  expect_equal(front, c(30, 60), tolerance = 0.07)
  # bases and calcite are conserved
  bx0 <- num(sim$initial$Bx$sum()) * g$dz
  cc0 <- num(sim$initial$Cc$sum()) * g$dz
  stock <- (num(sim$state$Bx$sum()) + num(sim$state$Cc$sum())) * g$dz
  expect_equal(stock + num(sim$bases_leached), bx0 + cc0 + num(sim$bases_released) + num(sim$bases_deposited),
               tolerance = 1e-8)
})

test_that("soil CO2 speeds decalcification where it is high and conserves bases", {
  g <- pg_grid(2, 0.05)
  B <- 2
  st <- pg_initial_state(g, clay = 150, primary = 400, B = B, calcite = 1400)
  f <- pg_forcing(temp = 10, perc = 0.3, prec = 0.8, B = B)
  # slow diffusion of CO2 (wet, fine soil) keeps more of it in the soil
  p <- pg_params(B = B, cb = 0.1, d_co2 = c(100, 20))
  pr <- c("carbon", "weathering", "leaching", "carbonates", "decalcification", "bioturbation")
  sim <- pg_simulate(p, g, years = 2000, steps = 40, forcing = f, state = st, processes = pr)
  front <- pg_calcite_front(sim)
  expect_gt(front[2], front[1])
  bx0 <- num(sim$initial$Bx$sum(dim = 2)) * g$dz
  cc0 <- num(sim$initial$Cc$sum(dim = 2)) * g$dz
  stock <- (num(sim$state$Bx$sum(dim = 2)) + num(sim$state$Cc$sum(dim = 2))) * g$dz
  expect_equal(stock + num(sim$bases_leached), bx0 + cc0 + num(sim$bases_released), tolerance = 1e-8)
  expect_true(all(num(sim$state$Cc) >= -1e-9))
  expect_error(pg_simulate(p, g, years = 100, forcing = f, state = st,
                           processes = c("leaching", "decalcification")), "carbonates")
})

test_that("gradients flow through decalcification", {
  g <- pg_grid(1.5, 0.1)
  st <- pg_initial_state(g, clay = 150, primary = 400, calcite = 700)
  f <- pg_forcing(temp = 10, perc = 0.3, prec = 0.8)
  raw <- pg_unconstrain(pg_params(cb = 0.1))
  run <- function(th) {
    r <- raw
    r$d_co2 <- th
    sim <- pg_simulate(pg_constrain(r), g, years = 1000, steps = 10, forcing = f, state = st,
                       processes = c("carbon", "leaching", "carbonates", "decalcification"))
    sim$state$Cc$sum()
  }
  theta <- raw$d_co2$clone()$requires_grad_(TRUE)
  run(theta)$backward()
  h <- 1e-5
  fd <- (num(run(theta$detach() + h)) - num(run(theta$detach() - h))) / (2 * h)
  expect_true(is.finite(num(theta$grad)))
  expect_equal(num(theta$grad), fd, tolerance = 1e-4)
})

test_that("the inherited calcite can differ between profiles", {
  g <- pg_grid(0.5, 0.1)
  st <- pg_initial_state(g, B = 3, calcite = c(0, 280, 2800))
  expect_equal(as.numeric(torch::as_array(st$Cc[, 1])), c(0, 280, 2800))
  expect_error(pg_initial_state(g, B = 3, calcite = c(1, 2)), "length 1 or B")
  expect_null(pg_initial_state(g, B = 2)$Cc)
})
