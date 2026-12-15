skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("the clamp scan matches the layer-by-layer recursion", {
  set.seed(1)
  n <- 13
  D <- matrix(rnorm(2 * n), 2)
  H <- matrix(runif(2 * n, 0.2, 1.5), 2)
  f64 <- function(m) torch::torch_tensor(m, dtype = torch::torch_float64())
  got <- torch::as_array(PedoGen:::clamp_scan(f64(D), f64(D * 0), f64(H)))
  want <- D * 0
  for (b in 1:2) {
    c0 <- 0
    for (i in 1:n) { c0 <- min(H[b, i], max(0, c0 + D[b, i])); want[b, i] <- c0 }
  }
  expect_equal(got, want, tolerance = 1e-12)
  A <- matrix(runif(2 * n), 2)
  Bm <- matrix(runif(2 * n), 2)
  got <- torch::as_array(PedoGen:::affine_min_scan(f64(A), f64(Bm), f64(H)))
  for (b in 1:2) {
    m0 <- 0
    for (i in 1:n) { m0 <- min(H[b, i], A[b, i] * m0 + Bm[b, i]); want[b, i] <- m0 }
  }
  expect_equal(got, want, tolerance = 1e-12)
})

test_that("calcite settles where the water stops, conserving bases", {
  g <- pg_grid(2, 0.05)
  p <- pg_params(cb = 0.1, bdep = 0.5, c_cal = 3)
  f <- pg_forcing(temp = 15, perc = 0.01, prec = 0.35)
  pr <- c("weathering", "leaching", "carbonates")
  st <- pg_initial_state(g, clay = 150, primary = 600)
  sim <- pg_simulate(p, g, years = 2e4, steps = 100, forcing = f, state = st, processes = pr)
  cc <- num(sim$state$Cc)
  bx0 <- num(sim$initial$Bx$sum()) * g$dz
  stock <- (num(sim$state$Bx$sum()) + sum(cc)) * g$dz
  expect_equal(stock + num(sim$bases_leached),
               bx0 + num(sim$bases_released) + num(sim$bases_deposited), tolerance = 1e-8)
  expect_true(all(cc >= -1e-10))
  expect_gt(sum(cc), 0)
  # washed at the surface, accumulated below
  expect_lt(cc[1], max(cc))
  expect_gt(which.max(cc), 2)
  # calcareous layers tend to ph_cal (8.05)
  ph <- num(pg_ph(sim))
  expect_gt(max(ph), 7.9)
  hz <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(hz$caco3_pct, 100 * cc * 0.05 / 1400, tolerance = 1e-12)
  # a wet climate carries the bases out: no calcite
  wet <- pg_simulate(p, g, years = 2e4, steps = 100, state = st, processes = pr,
                     forcing = pg_forcing(temp = 15, perc = 0.8, prec = 1.4))
  expect_lt(max(num(wet$state$Cc)), 1e-6 * max(cc))
  expect_error(pg_simulate(p, g, years = 100, processes = pr), "precipitation")
})

test_that("sodium leaves first, is conserved, and stays part of the bases", {
  g <- pg_grid(2, 0.05)
  p <- pg_params(cb = 0.1, f_na = 0.3, s_na = 3, kb = 0.01)
  pr <- c("carbon", "weathering", "illuviation", "biocycling", "leaching", "sodium", "bioturbation")
  st <- pg_initial_state(g, clay = 150, primary = 600)
  sim <- pg_simulate(p, g, years = 5e4, steps = 100, forcing = pg_forcing(temp = 15, perc = 0.2),
                     state = st, processes = pr)
  na <- num(sim$state$Na)
  expect_equal(sum(na) * g$dz + num(sim$sodium_leached), num(sim$sodium_released), tolerance = 1e-8)
  expect_true(all(na >= -1e-12))
  expect_true(all(na <= num(sim$state$Bx) + 1e-10))
  # the more mobile sodium is, the less of it stays; with s_na = 1 it moves
  # as the other bases do
  na_left <- function(s) {
    x <- pg_simulate(pg_params(cb = 0.1, f_na = 0.3, s_na = s), g, years = 5e4, steps = 100,
                     forcing = pg_forcing(temp = 15, perc = 0.2), state = st,
                     processes = c("weathering", "leaching", "sodium"))
    num(x$state$Na$sum()) * g$dz / num(x$sodium_released)
  }
  expect_lt(na_left(5), na_left(1))
  hz <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(hz$esp_pct, 100 * hz$na / hz$cec, tolerance = 1e-12)
  # with calcite: sodium salts are part of the calcite pool, sodium conserved
  pc <- pg_params(cb = 0.1, f_na = 0.3, s_na = 3, bdep = 0.5, ndep = 0.05)
  f <- pg_forcing(temp = 15, perc = 0.01, prec = 0.35)
  s2 <- pg_simulate(pc, g, years = 2e4, steps = 100, forcing = f, state = st,
                    processes = c("weathering", "leaching", "carbonates", "sodium"))
  expect_equal((num(s2$state$Na$sum()) + num(s2$state$Ns$sum())) * g$dz + num(s2$sodium_leached),
               num(s2$sodium_released) + num(s2$sodium_deposited), tolerance = 1e-8)
  expect_equal(num(s2$sodium_deposited), 0.05 * 2e4, tolerance = 1e-10)
  expect_equal(num(s2$bases_deposited), 0.55 * 2e4, tolerance = 1e-10)
  expect_true(all(num(s2$state$Ns) <= num(s2$state$Cc) + 1e-10))
  # sodium salts move with their own limit: the more the water carries, the
  # less sodium stays; the calcite does not lose its room to them
  kept <- function(c_na) {
    x <- pg_simulate(pg_params(cb = 0.1, f_na = 0.3, s_na = 3, bdep = 0.5, ndep = 0.05, c_na = c_na),
                     g, years = 2e4, steps = 100, forcing = f, state = st,
                     processes = c("weathering", "leaching", "carbonates", "sodium"))
    c(na = num(x$state$Na$sum() + x$state$Ns$sum()),
      calcite = num((x$state$Cc - x$state$Ns)$sum()))
  }
  lo <- kept(0.5)
  hi <- kept(50)
  expect_lt(hi[["na"]], lo[["na"]])
  expect_gt(hi[["calcite"]], 0)
})

test_that("variable years percolate more and carry calcite deeper", {
  expect_equal(pg_percolation(300, 16, cv = 0), pg_percolation(300, 16))
  expect_gt(pg_percolation(300, 16, cv = 0.35), 3 * pg_percolation(300, 16))
  expect_equal(pg_percolation(1375, 10.6, cv = 0.2), pg_percolation(1375, 10.6), tolerance = 0.01)
  g <- pg_grid(3, 0.05)
  p <- pg_params()
  w0 <- num(pg_water_flux(p, pg_forcing(perc = 0.01, prec = 0.35), g))
  w1 <- num(pg_water_flux(p, pg_forcing(perc = 0.01, prec = 0.35, prec_cv = 0.45), g))
  expect_true(w1[60] > 0.01 && w1[60] < 0.012) # near the percolation at 3 m
  expect_true(all(w1[10:40] > w0[10:40])) # wet years reach deeper
  expect_equal(num(pg_water_flux(p, pg_forcing(perc = 0.01, prec = 0.35, prec_cv = 0), g)), w0, tolerance = 1e-12)
  expect_error(pg_forcing(prec = 0.35, prec_cv = -1), "prec_cv")
})
