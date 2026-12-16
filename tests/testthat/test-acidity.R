skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

state_bs <- function(g, p, bs) {
  st <- pg_initial_state(g, clay = 200)
  st$Bx <- pg_cec(st, p) * torch::torch_tensor(matrix(bs, 1), dtype = torch::torch_float64())
  st
}

test_that("pH follows base saturation and stays within range", {
  g <- pg_grid(0.6, 0.1)
  p <- pg_params(ph50 = 5.4, ph_slope = 0.8)
  bs <- c(0.001, 0.1, 0.5, 0.8, 0.99, 1)
  ph <- num(pg_ph(state_bs(g, p, bs), p))
  expect_equal(ph[3], 5.4, tolerance = 1e-12)
  expect_equal(ph[2], 5.4 + 0.8 * log10(0.1 / 0.9), tolerance = 1e-12)
  expect_true(all(diff(ph) >= 0))
  expect_true(all(ph >= 3.5 & ph <= 7.5))
  # base saturation counts up to 99.5 %: a saturated soil stays below 7.5
  expect_equal(ph[6], 5.4 + 0.8 * log10(0.995 / 0.005), tolerance = 1e-12)
  expect_equal(ph[6], num(pg_ph(state_bs(g, p, rep(0.999, 6)), p))[1], tolerance = 1e-12)
  p2 <- pg_params(ph50 = 6, ph_slope = 1)
  expect_equal(num(pg_ph(state_bs(g, p2, rep(0.999, 6)), p2))[1], 7.5)
})

test_that("exchangeable Al is the acid part of the CEC at low pH only", {
  g <- pg_grid(0.6, 0.1)
  p <- pg_params(ph50 = 5.5, ph_slope = 1)
  bs <- c(0.01, 0.1, 0.3, 0.5, 0.9, 1)
  st <- state_bs(g, p, bs)
  al <- num(pg_exchangeable_al(st, p))
  cec <- num(pg_cec(st, p))
  acidity <- cec * (1 - bs)
  expect_true(all(al >= 0 & al <= acidity + 1e-12))
  expect_gt(al[1] / acidity[1], 0.99) # pH 3.5: acidity is Al
  expect_lt(al[5] / acidity[5], 0.01) # pH 6.5: acidity is H
  expect_equal(al[6], 0)
  expect_true(all(diff(al / pmax(acidity, 1e-12))[1:4] < 0))
})

test_that("gradients of pH and Al match finite differences", {
  g <- pg_grid(1, 0.1)
  st0 <- pg_initial_state(g, clay = 120, primary = 400)
  loss_at <- function(raw) {
    p <- pg_constrain(raw)
    sim <- pg_simulate(p, g, years = 2e4, steps = 20, state = st0,
                       processes = c("carbon", "weathering", "illuviation", "leaching"))
    pg_exchangeable_al(sim)$mean() + pg_ph(sim)$mean()
  }
  raw <- pg_unconstrain(pg_params(cb = 0.5, kw = 3e-5, ph50 = 6))
  nms <- c("ph50", "ph_slope", "ph_al", "cb")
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

test_that("horizons and pedons carry the simulated pH and Al", {
  g <- pg_grid(2, 0.05)
  p <- pg_params(cb = 0.3, kd = 1e-3)
  sim <- pg_simulate(p, g, years = 1e5, steps = 50,
                     processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"),
                     state = pg_initial_state(g, clay = 100, primary = 500))
  hz <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(hz$ph_h2o, as.vector(t(torch::as_array(pg_ph(sim)))))
  expect_equal(hz$al_cmol, 100 * hz$al / 1400)
  h <- pg_horizonate(sim, k = 4)
  # a horizon's pH follows from its own base saturation
  bs <- pmin(h$bs_pct, 99.5)
  expect_equal(h$ph_h2o, pmin(pmax(5.55 + 0.50 * log10(bs / (100 - bs)), 3.5), 7.5),
               tolerance = 1e-10)
  expect_true(all(h$al_cmol <= h$cec_cmol - h$bases_cmol + 1e-10))
  skip_if_not_installed("soilKey")
  pd <- pg_as_pedons(sim, k = 4)[[1]]
  expect_equal(pd$horizons$ph_h2o, h$ph_h2o)
  expect_equal(pd$horizons$al_cmol, h$al_cmol)
  expect_equal(pd$horizons$ca_cmol, h$bases_cmol)
  src <- tapply(pd$provenance$source, pd$provenance$attribute, unique)
  for (v in c("ph_h2o", "al_cmol", "ca_cmol")) expect_equal(src[[v]], "inferred_prior")
  pd2 <- pg_as_pedons(sim, k = 4, static = list(ph_h2o = 6))[[1]]
  expect_equal(pd2$horizons$ph_h2o, rep(6, 4))
})

test_that("exchangeable sodium raises the pH towards ph_na above e_na", {
  g <- pg_grid(0.6, 0.1)
  p <- pg_params()
  st <- state_bs(g, p, rep(0.99, 6))
  ph0 <- num(pg_ph(st, p))
  cec <- pg_cec(st, p)
  st$Na <- cec * torch::torch_tensor(matrix(c(0, 0.05, 0.15, 0.35, 0.7, 1), 1), dtype = torch::torch_float64())
  ph <- num(pg_ph(st, p))
  expect_equal(ph[1], ph0[1], tolerance = 1e-12)
  expect_lt(ph[3] - ph0[3], 0.01) # 15 % barely moves it
  expect_equal(ph[4], (ph0[4] + 10) / 2, tolerance = 1e-9) # halfway at e_na
  expect_gt(ph[6], 9.9)
  expect_true(all(diff(ph) >= 0))
  expect_equal(ph_from_bs(0.99, 5.55, 0.5, esp = 0.35, ph_na = 10, e_na = 0.35), (ph0[4] + 10) / 2, tolerance = 1e-9)
})

test_that("ph_om shifts the pH of the organic exchange sites (tested, off by default)", {
  g <- pg_grid(1, 0.1)
  st <- pg_initial_state(g, clay = 100, primary = 500)
  st$Cf <- st$Cl * 0 + 20
  st$Cs <- st$Cl * 0 + 10
  p0 <- pg_params()
  st$Bx <- pg_cec(st, p0) * 0.5
  expect_equal(num(p0$ph_om), 0)
  f <- num(pg_organic_share(st, p0))
  expect_true(all(f > 0 & f < 1))
  expect_equal(f, rep(300 * 30 / (40 * 100 + 300 * 30), g$n), tolerance = 1e-12)
  p1 <- pg_params(ph_om = 0.4)
  expect_equal(num(pg_ph(st, p1)) - num(pg_ph(st, p0)), 0.4 * f, tolerance = 1e-10)
  # horizons: the same shift from the organic share of their CEC
  expect_equal(ph_from_bs(0.5, 5.55, 0.5, f_om = 0.5, ph_om = 0.4), 5.75, tolerance = 1e-12)
})
