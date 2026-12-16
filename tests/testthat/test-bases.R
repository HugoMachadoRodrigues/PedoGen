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
  expect_error(pg_simulate(pg_params(), g, years = 100, processes = "glaciation"), "must be among")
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

test_that("excess bases cascade down to the first layers with room", {
  cec <- torch::torch_tensor(matrix(c(10, 10, 10, 10, 10, 6, 10, 10, 10, 10), 2, 5, byrow = TRUE),
                             dtype = torch::torch_float64())
  x <- torch::torch_tensor(matrix(c(25, 4, 9, 2, 10, 9, 3, 12, 11, 20), 2, 5, byrow = TRUE),
                           dtype = torch::torch_float64())
  loop <- function(x, c) {
    carry <- 0
    for (i in seq_along(x)) {
      y <- x[i] + carry
      carry <- max(0, y - c[i])
      x[i] <- y - carry
    }
    c(x, carry)
  }
  out <- PedoGen:::pg_cascade_excess(x, cec)
  for (b in 1:2) {
    ref <- loop(num(x[b, ]), num(cec[b, ]))
    expect_equal(c(num(out$Bx[b, ]), num(out$out[b])), ref, tolerance = 1e-12)
  }
  expect_true(all(num(out$Bx) <= num(cec) + 1e-12))
})

all_bio <- c("carbon", "weathering", "illuviation", "biocycling", "leaching", "bioturbation")

test_that("biocycling conserves bases and keeps them within the CEC", {
  g <- pg_grid(1.5, 0.05)
  p <- pg_params(kw = 5e-5, kd = 1e-3, cb = 0.5, kb = 0.05, B = 2)
  f <- pg_forcing(temp = c(10, 20), perc = c(0.2, 0.6), B = 2)
  sim <- pg_simulate(p, g, years = 5e4, steps = 100, forcing = f, processes = all_bio)
  start <- num(sim$initial$Bx$sum(dim = 2)) * g$dz
  end <- num(sim$state$Bx$sum(dim = 2)) * g$dz
  expect_equal(end + num(sim$bases_leached), start + num(sim$bases_released), tolerance = 1e-10)
  expect_true(all(num(sim$bases_cycled) > 0))
  bs <- num(pg_base_saturation(sim))
  expect_true(all(bs >= 0 & bs <= 1 + 1e-12))
  # biocycling alone only redistributes
  st <- pg_initial_state(g, clay = 150)
  st$Bx <- pg_cec(st, pg_params()) * 0.2
  b1 <- pg_simulate(pg_params(kb = 0.05), g, years = 1e3, steps = 10, state = st,
                    processes = "biocycling")
  expect_equal(num(b1$state$Bx$sum()), num(st$Bx$sum()), tolerance = 1e-12)
  expect_equal(num(b1$bases_leached), 0)
})

test_that("biocycling pumps bases from the root zone to the surface", {
  # no saturation (BS stays low) and no leaching: the steady state of
  # dBx_i/dt = -k_i Bx_i + w_i sum_j k_j Bx_j dz, with litter returning to
  # the surface layer, holds every base in that layer
  g <- pg_grid(1, 0.05)
  p <- pg_params(kb = 0.02, zr = 0.3)
  st <- pg_initial_state(g, clay = 150)
  st$Bx <- pg_cec(st, p) * 0.01
  total <- sum(num(st$Bx)) * g$dz
  sim <- pg_simulate(p, g, years = 2e5, steps = 200, state = st, processes = "biocycling")
  bx <- num(sim$state$Bx)
  expect_equal(bx[1], total / g$dz, tolerance = 1e-6)
  expect_lt(max(bx[-1]), 1e-6 * bx[1])
  # one step against the backward Euler formula: (I + dt (diag(k) - w (k dz)^T)) x = b
  dt <- 50
  one <- pg_simulate(p, g, years = dt, steps = 1, state = st, processes = "biocycling")
  k <- 0.02 * exp(-g$mid / 0.3)
  w <- c(1 / g$dz, rep(0, g$n - 1))
  A <- diag(1 + k * dt) - outer(w, k * dt * g$dz)
  expect_equal(num(one$state$Bx), as.numeric(solve(A, num(st$Bx))), tolerance = 1e-10)
})

test_that("gradients through biocycling match finite differences", {
  g <- pg_grid(1, 0.1)
  st <- pg_initial_state(g, clay = 120, primary = 400)
  loss_at <- function(raw) {
    sim <- pg_simulate(pg_constrain(raw), g, years = 2e4, steps = 20, state = st,
                       processes = all_bio)
    (pg_base_saturation(sim) * torch::torch_linspace(1, 2, g$n, dtype = torch::torch_float64()))$mean()
  }
  raw <- pg_unconstrain(pg_params(cb = 0.5, kw = 3e-5, kb = 0.03))
  for (nm in c("kb", "zr", "cb")) raw[[nm]]$requires_grad_(TRUE)
  loss_at(raw)$backward()
  for (nm in c("kb", "zr", "cb")) {
    eps <- 1e-6
    up <- lapply(raw, function(x) x$detach()$clone())
    dn <- lapply(raw, function(x) x$detach()$clone())
    up[[nm]] <- up[[nm]] + eps
    dn[[nm]] <- dn[[nm]] - eps
    fd <- (loss_at(up)$item() - loss_at(dn)$item()) / (2 * eps)
    expect_equal(raw[[nm]]$grad$item(), fd, tolerance = 1e-5)
  }
})

test_that("illuviated clay carries its bases", {
  g <- pg_grid(1.5, 0.05)
  # biocycling with a negligible rate only switches the bases on
  p <- pg_params(kd = 2e-3, kb = 1e-20)
  st <- pg_initial_state(g, clay = 150)
  st$Bx <- pg_cec(st, p) * 0.4
  # without carbon, bases move exactly with the clay: base saturation stays put
  sim <- pg_simulate(p, g, years = 5e3, steps = 50, state = st,
                     processes = c("illuviation", "biocycling"))
  cl <- num(sim$state$Cl)
  expect_gt(max(cl) / min(cl), 1.5)
  expect_equal(num(pg_base_saturation(sim)), rep(0.4, g$n), tolerance = 1e-10)
  start <- num(st$Bx$sum()) * g$dz
  expect_equal(num(sim$state$Bx$sum()) * g$dz + num(sim$bases_leached), start, tolerance = 1e-10)
  # with organic matter, only the clay share moves
  st2 <- st
  st2$Cs <- st$Cl * 0 + 20
  st2$Bx <- pg_cec(st2, p) * 0.4
  sim2 <- pg_simulate(p, g, years = 5e3, steps = 50, state = st2,
                      processes = c("illuviation", "biocycling"))
  bx_clay_moved <- num(st2$Bx) - num(sim2$state$Bx)
  expect_gt(bx_clay_moved[1], 0)
  expect_lt(bx_clay_moved[1], num(st2$Bx)[1] * (1 - num(sim2$state$Cl)[1] / 150) + 1e-9)
})

test_that("atmospheric deposition is conserved and holds a base-saturation floor", {
  g <- pg_grid(1, 0.05)
  # no weathering: without deposition the column empties; with it, the base
  # saturation tends to bdep / (perc cb) wherever it is below saturation
  p <- pg_params(kw = 1e-12, cb = 0.1, bdep = c(0, 0.02), B = 2)
  f <- pg_forcing(perc = 0.8, B = 2)
  sim <- pg_simulate(p, g, years = c(1e6, 1e6), steps = 400, forcing = f,
                     processes = c("weathering", "leaching"))
  start <- num(sim$initial$Bx$sum(dim = 2)) * g$dz
  end <- num(sim$state$Bx$sum(dim = 2)) * g$dz
  expect_equal(end + num(sim$bases_leached),
               start + num(sim$bases_released) + num(sim$bases_deposited), tolerance = 1e-10)
  expect_equal(num(sim$bases_deposited), c(0, 0.02 * 1e6), tolerance = 1e-10)
  bs <- torch::as_array(pg_base_saturation(sim)) # [B, N]
  expect_true(all(bs[1, ] < 0.01))
  expect_equal(bs[2, ], rep(0.02 / (0.8 * 0.1), g$n), tolerance = 1e-3)
  # the default is no deposition
  expect_equal(num(pg_params()$bdep), 0)
})

test_that("the saturated solve is a complementarity solution", {
  g <- pg_grid(1, 0.1)
  n <- g$n
  p <- pg_params(kb = 0.05, B = 2)
  w <- grid_tensor(c(1 / g$dz, rep(0, n - 1)), p$kb)$expand(c(2, n))
  bio <- biocycling_operator(p, w, g, 200)
  a <- torch::torch_full(c(2, n), 0.8, dtype = torch::torch_float64())
  A <- torch::torch_diag_embed(1 + a) - torch::torch_diag_embed(a[, 1:(n - 1)], offset = -1) + bio$M
  room <- torch::torch_full(c(2, n), 10, dtype = torch::torch_float64())
  r <- torch::torch_tensor(rbind(rep(8, n), c(rep(30, 3), rep(2, n - 3))), dtype = torch::torch_float64())
  s <- saturated_solve(A, r, room)
  x <- num(s$x); e <- num(s$e); rm <- num(room)
  expect_true(all(x <= rm + 1e-9) && all(e >= -1e-9))
  expect_true(all(abs(e * (rm - x)) < 1e-8)) # e > 0 only where saturated
  # the equations hold: A x + e - e_{i-1} = r
  ev <- s$e
  lhs <- torch::torch_matmul(A, s$x$unsqueeze(3))$squeeze(3) + ev -
    torch::torch_cat(list(torch::torch_zeros(2, 1, dtype = ev$dtype), ev[, 1:(n - 1)]), dim = 2)
  expect_equal(num(lhs), num(r), tolerance = 1e-10)
  expect_gt(sum(e[c(FALSE, TRUE)]), 0) # the second profile saturates
})

test_that("biocycling with leaching conserves bases and does not depend on the step", {
  g <- pg_grid(2, 0.05)
  st <- pg_initial_state(g, clay = 150, primary = 400)
  p <- pg_params(cb = 0.05, kb = 0.01, kw = 3e-5, f_exp = 0.1)
  f <- pg_forcing(temp = 10, perc = 0.6)
  procs <- c("weathering", "biocycling", "leaching")
  run <- function(steps) pg_simulate(p, g, years = 3e5, steps = steps, forcing = f, state = st,
                                     processes = procs)
  coarse <- run(30)
  fine <- run(600)
  for (sim in list(coarse, fine)) {
    start <- num(sim$initial$Bx$sum(dim = 2)) * g$dz
    end <- num(sim$state$Bx$sum(dim = 2)) * g$dz
    expect_equal(end + num(sim$bases_leached) + num(sim$bases_exported),
                 start + num(sim$bases_released), tolerance = 1e-9)
  }
  bs <- function(sim, i) {
    v <- num(sim$state$Bx)[i] / num(pg_cec(sim))[i]
    100 * v
  }
  expect_lt(abs(bs(coarse, 1:6) - bs(fine, 1:6))[1], 2)
  expect_lt(max(abs(bs(coarse, seq_len(g$n)) - bs(fine, seq_len(g$n)))), 3)
})

test_that("fw lets the water taken up by roots leach the root zone (tested, off by default)", {
  g <- pg_grid(1, 0.05)
  p0 <- pg_params()
  f <- pg_forcing(perc = 0.1, prec = 1)
  expect_equal(num(p0$fw), 0)
  w0 <- pg_leaching_flux(p0, f, g)
  expect_equal(num(w0), rep(0.1, g$n), tolerance = 1e-12)
  p1 <- pg_params(fw = 1)
  w1 <- num(pg_leaching_flux(p1, f, g))
  expect_equal(w1, num(pg_water_flux(p1, f, g)), tolerance = 1e-12)
  expect_gt(w1[1], w1[g$n])
  expect_true(all(w1 >= 0.1))
  # the root zone loses its bases faster; the flux below it is the same
  st <- pg_initial_state(g, clay = 100, primary = 0)
  run <- function(p) pg_simulate(p, g, years = 2000, steps = 50, forcing = f, state = st,
                                 processes = "leaching")
  b0 <- num(run(pg_params(cb = 0.5))$state$Bx)
  b1 <- num(run(pg_params(cb = 0.5, fw = 1))$state$Bx)
  expect_lt(b1[1], b0[1])
})

test_that("mobile anions of the rain lower the deposition floor to bdep / (q cb + adep)", {
  skip_if_no_torch()
  g <- pg_grid(0.5, 0.05)
  q <- 0.004
  floor_bs <- function(adep) {
    p <- pg_params(bdep = 0.0012, adep = adep, cb = 0.0562)
    sim <- pg_simulate(p, g, years = 2e6, steps = 400, forcing = pg_forcing(perc = q),
                       processes = "leaching")
    as.numeric(torch::as_array(pg_base_saturation(sim)))
  }
  # without the anions the floor bdep / (q cb) = 5.3 saturates the column
  expect_equal(floor_bs(0), rep(1, g$n), tolerance = 1e-6)
  bs <- floor_bs(0.0012)
  expect_equal(bs, rep(0.0012 / (q * 0.0562 + 0.0012), g$n), tolerance = 1e-4)
})
