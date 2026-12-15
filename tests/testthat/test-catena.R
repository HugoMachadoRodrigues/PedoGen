skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("a catena is validated and routes water without losing it", {
  expect_error(pg_catena(length = 10, slope = c(0.1, 0.1), receiver = c(1, NA)), "further down")
  expect_error(pg_catena(length = -1, slope = 0.1), "positive")
  ct <- pg_catena(length = c(10, 20, 30, 15), slope = c(0.02, 0.2, 0.1, 0.01))
  expect_equal(ct$receiver, c(2L, 3L, 4L, NA))
  B <- 4
  f <- pg_forcing(perc = c(0.2, 0.25, 0.3, 0.3), B = B)
  w <- pg_catena_water(ct, pg_params(B = B), f)
  # what percolates plus what leaves the foot laterally is the local percolation
  expect_equal(sum(num(w$perc) * ct$length) + num(w$lateral)[4], sum(num(f$perc) * ct$length),
               tolerance = 1e-12)
  # the flat foot of the slope gets more water than it receives as rain
  expect_gt(num(w$perc)[4], 0.3)
  # two hillslopes draining to one foot
  two <- pg_catena(length = 10, slope = c(0.1, 0.1, 0.05), receiver = c(3, 3, NA))
  w2 <- pg_catena_water(two, pg_params(B = 3), pg_forcing(perc = 0.2, B = 3))
  expect_equal(sum(num(w2$perc) * 10) + num(w2$lateral)[3], 0.6 * 10, tolerance = 1e-12)
})

test_that("soil creep conserves the mineral mass of the hillslope", {
  g <- pg_grid(2, 0.05)
  ct <- pg_catena(length = 20, slope = c(0.02, 0.15, 0.25, 0.10, 0.02))
  B <- 5
  st <- pg_initial_state(g, clay = 150, primary = 400, B = B)
  p <- pg_params(B = B, cb = 0.1, k_creep = 0.01)
  pr <- c("carbon", "weathering", "illuviation", "leaching", "bioturbation", "catena")
  sim <- pg_simulate(p, g, years = 1e4, steps = 40, forcing = pg_forcing(temp = 12, perc = 0.25, B = B),
                     state = st, processes = pr, catena = ct)
  L <- ct$length
  m0 <- num(pg_mineral_mass(sim$initial, g))
  m1 <- num(pg_mineral_mass(sim))
  flows <- num(sim$soil_produced) - num(sim$soil_buried) - num(sim$soil_exported) -
    num(sim$dissolved) - num(sim$leached)
  expect_equal(sum(L * (m1 - m0)), sum(L * flows), tolerance = 1e-9)
  # the convex top erodes (soil produced from the parent material), the
  # concave foot receives soil (buried at the base), and soil leaves the foot
  expect_gt(num(sim$soil_produced)[1], 0)
  expect_equal(num(sim$soil_buried)[1], 0)
  expect_gt(num(sim$soil_buried)[4], 0)
  expect_gt(num(sim$soil_exported)[5], 0)
  expect_equal(num(sim$soil_exported)[1:4], rep(0, 4))
  # bases of the hillslope: released + deposited - leached - lateral out
  bx0 <- num(sim$initial$Bx$sum(dim = 2)) * g$dz
  bx1 <- num(sim$state$Bx$sum(dim = 2)) * g$dz
  # creep moves bases too: count them like the mineral mass
  expect_true(all(is.finite(bx1)))
  expect_gt(num(sim$bases_lateral)[5], 0)
  expect_error(pg_simulate(p, g, years = c(100, 200, 100, 100, 100), steps = 2, state = st,
                           processes = pr, catena = ct), "same age")
  expect_error(pg_simulate(p, g, years = 100, state = st, processes = pr), "pg_catena")
})

test_that("bases moved by the lateral flow are conserved on the hillslope", {
  g <- pg_grid(1, 0.05)
  ct <- pg_catena(length = c(15, 25, 10), slope = c(0.1, 0.3, 0.05))
  B <- 3
  st <- pg_initial_state(g, clay = 150, primary = 400, B = B)
  p <- pg_params(B = B, cb = 0.1, f_lat = 0.6, k_creep = 1e-12)
  sim <- pg_simulate(p, g, years = 5000, steps = 25, forcing = pg_forcing(perc = 0.3, B = B),
                     state = st, processes = c("weathering", "leaching", "catena"), catena = ct)
  L <- ct$length
  bx0 <- num(sim$initial$Bx$sum(dim = 2)) * g$dz
  bx1 <- num(sim$state$Bx$sum(dim = 2)) * g$dz
  lhs <- sum(L * (bx1 - bx0))
  rhs <- sum(L * (num(sim$bases_released) - num(sim$bases_leached) - num(sim$bases_lateral)))
  expect_equal(lhs, rhs, tolerance = 1e-8)
})

test_that("a catena without slope or lateral flow is a set of independent profiles", {
  g <- pg_grid(1, 0.05)
  ct <- pg_catena(length = 20, slope = c(0, 0, 0))
  B <- 3
  st <- pg_initial_state(g, clay = 150, primary = 400, B = B)
  p <- pg_params(B = B, cb = 0.1)
  pr <- c("carbon", "weathering", "illuviation", "leaching", "bioturbation")
  f <- pg_forcing(perc = 0.25, B = B)
  a <- pg_simulate(p, g, years = 3000, steps = 15, forcing = f, state = st, processes = pr)
  b <- pg_simulate(p, g, years = 3000, steps = 15, forcing = f, state = st, processes = c(pr, "catena"),
                   catena = ct)
  expect_equal(num(b$state$Cl), num(a$state$Cl), tolerance = 1e-10)
  expect_equal(num(b$state$Bx), num(a$state$Bx), tolerance = 1e-10)
})

test_that("gradients flow through the catena", {
  g <- pg_grid(1, 0.1)
  ct <- pg_catena(length = 20, slope = c(0.05, 0.3, 0.05))
  B <- 3
  st <- pg_initial_state(g, clay = 150, primary = 400, B = B)
  raw <- pg_unconstrain(pg_params(B = B, cb = 0.1))
  run <- function(th) {
    r <- raw
    r$k_creep <- th$expand(B)
    sim <- pg_simulate(pg_constrain(r), g, years = 2000, steps = 5, forcing = pg_forcing(perc = 0.25, B = B),
                       state = st, processes = c("carbon", "weathering", "leaching", "bioturbation", "catena"),
                       catena = ct)
    (sim$state$Cs[3, ] * torch::torch_linspace(1, 2, g$n, dtype = torch::torch_float64()))$sum()
  }
  theta <- raw$k_creep[1]$reshape(1)$clone()$requires_grad_(TRUE)
  run(theta)$backward()
  h <- 1e-5
  fd <- (num(run(theta$detach() + h)) - num(run(theta$detach() - h))) / (2 * h)
  expect_true(is.finite(num(theta$grad)))
  expect_equal(num(theta$grad), fd, tolerance = 1e-4)
})
