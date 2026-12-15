skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("gibbsite forms from kaolinite exactly, losing silica in solution", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(kgb = 3e-5, zw = 0.5)
  st <- pg_initial_state(g, clay = 200)
  st$Kc <- st$Cl * 0.5
  f <- pg_forcing(temp = 10, perc = 0.3)
  run <- function(steps) {
    pg_simulate(p, g, years = 4e4, steps = steps, forcing = f, state = st, processes = "gibbsite")
  }
  sim <- run(4)
  conv <- 100 * (1 - exp(-3e-5 * exp(-g$mid / 0.5) * 4e4))
  y <- 156.0 / 258.2
  expect_equal(num(sim$state$Kc), 100 - conv, tolerance = 1e-10)
  expect_equal(num(sim$state$Gb), y * conv, tolerance = 1e-10)
  expect_equal(num(sim$state$Cl), 200 - (1 - y) * conv, tolerance = 1e-10)
  expect_equal(num(sim$dissolved), sum((1 - y) * conv) * g$dz, tolerance = 1e-10)
  expect_equal(num(run(40)$state$Gb), num(sim$state$Gb), tolerance = 1e-10)
})

test_that("desilication runs 2:1 clay -> kaolinite -> gibbsite and lowers CEC and Ki", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(kk = 2e-5, kgb = 5e-6, a_gib = 1)
  st <- pg_initial_state(g, clay = 200)
  f <- pg_forcing(temp = 25, perc = 1)
  pr <- c("kaolinisation", "gibbsite")
  sims <- lapply(c(1e4, 1e5, 1e6), function(y) {
    pg_simulate(p, g, years = y, steps = 50, forcing = f, state = st, processes = pr)
  })
  hz <- lapply(sims, function(s) pg_as_horizons(s, spc = FALSE))
  ki <- vapply(hz, function(h) h$ki[1], numeric(1))
  cec <- vapply(sims, function(s) num(pg_cec(s))[1], numeric(1))
  gb <- vapply(hz, function(h) h$gibbsite_pct[1], numeric(1))
  expect_true(all(diff(ki) < 0) && all(diff(cec) < 0) && all(diff(gb) > 0))
  # desilication slows with depth: the deep clay keeps a higher Ki
  expect_true(all(diff(hz[[1]]$ki) > 0))
  expect_lt(ki[3], 1)
  s <- sims[[3]]$state
  expect_true(all(num(s$Kc + s$Gb) <= num(s$Cl) + 1e-9))
  # Ki of pure end members
  expect_equal(PedoGen:::clay_ki(1, 0, 0), 4)
  expect_equal(PedoGen:::clay_ki(0, 1, 0), 2)
  expect_equal(PedoGen:::clay_ki(0, 0, 1), 0)
})

test_that("iron oxides come from weathering, move with clay and redden the soil", {
  g <- pg_grid(1.5, 0.05)
  p <- pg_params(kw = 5e-5, yfe = 0.05, kd = 1e-3)
  st <- pg_initial_state(g, clay = 50, primary = 600)
  pr <- c("weathering", "iron_oxides", "illuviation")
  hot <- pg_forcing(temp = 25, perc = 0.2)
  sim <- pg_simulate(p, g, years = 5e4, steps = 50, forcing = hot, state = st, processes = pr)
  # mass: the iron kept is taken from the dissolved mass (no illuviation, so
  # no iron leaves the column)
  w1 <- pg_simulate(p, g, years = 5e4, steps = 50, forcing = hot, state = st,
                    processes = c("weathering", "iron_oxides"))
  w0 <- pg_simulate(p, g, years = 5e4, steps = 50, forcing = hot, state = st,
                    processes = "weathering")
  expect_equal(num(w1$dissolved) + num(w1$state$Fo$sum()) * g$dz, num(w0$dissolved),
               tolerance = 1e-12)
  expect_equal(num(w1$state$Fo), 0.05 * (600 - num(w0$state$P)), tolerance = 1e-10)
  expect_true(all(num(sim$state$Fo) >= 0))
  # hematite: warm vs cool (defaults: t_hm = 14 degC, no percolation effect)
  expect_gt(num(pg_hematite_fraction(p, pg_forcing(temp = 30, perc = 0.2))), 0.8)
  expect_lt(num(pg_hematite_fraction(p, pg_forcing(temp = 5, perc = 1))), 0.1)
  expect_equal(num(pg_hematite_fraction(p, pg_forcing(temp = 25, perc = 0.01))),
               num(pg_hematite_fraction(p, hot)))
  # with hm_perc > 0, drier soils are redder
  pd <- pg_params(yfe = 0.05, hm_perc = 1)
  expect_gt(num(pg_hematite_fraction(pd, pg_forcing(temp = 15, perc = 0.03))),
            num(pg_hematite_fraction(pd, pg_forcing(temp = 15, perc = 1))))
  hz <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(hz$fe_dcb_pct, 100 * hz$iron / 1400, tolerance = 1e-12)
  expect_true(all(hz$munsell_hue_moist %in% c("10YR", "7.5YR", "5YR", "2.5YR", "10R")))
  # the hue follows hematite plus w_gt (default 0.08) times goethite
  expect_equal(hz$hematite + hz$goethite, hz$iron * PedoGen:::.FE2O3_PER_FE, tolerance = 1e-12)
  expect_equal(hz$redness, hz$hematite + 0.08 * hz$goethite, tolerance = 1e-12)
  # the hematite share ripens with soil age (tau_hm = 3e5 yr)
  f_old <- pg_hematite_fraction(p, hot)
  expect_equal(num(pg_hematite_fraction(p, hot, age = 3e5)), num(f_old) * (1 - exp(-1)), tolerance = 1e-10)
  expect_equal(num(pg_hematite_fraction(p, hot, age = 0)), 0)
  expect_equal(hz$hematite / (hz$iron * PedoGen:::.FE2O3_PER_FE),
               rep(num(f_old) * (1 - exp(-5e4 / 3e5)), nrow(hz)), tolerance = 1e-10)
  expect_equal(PedoGen:::hue_from_hematite(c(0, 0.5, 1, 2, 8)),
               c("10YR", "7.5YR", "5YR", "2.5YR", "10R"))
  cool <- pg_simulate(p, g, years = 5e4, steps = 50, forcing = pg_forcing(temp = 8, perc = 1),
                      state = st, processes = pr)
  hz_c <- pg_as_horizons(cool, spc = FALSE)
  expect_lt(max(hz_c$hematite_pct), max(hz$hematite_pct))
})

test_that("iron oxides illuviate with clay: a uniform Fe / clay ratio stays uniform", {
  g <- pg_grid(1.5, 0.05)
  st <- pg_initial_state(g, clay = 150)
  st$Fo <- st$Cl * 0.1
  run <- function(fmo) {
    pg_simulate(pg_params(kd = 2e-3, fmo = fmo), g, years = 5e3, steps = 50, state = st,
                processes = c("iron_oxides", "illuviation"))$state
  }
  all <- run(1 - 1e-12)
  expect_equal(num(all$Fo) / num(all$Cl), rep(0.1, g$n), tolerance = 1e-8)
  # only a share fmo of the oxides moves with the clay: none, half, all
  none <- run(1e-12)
  half <- run(0.5)
  expect_equal(num(none$Fo), num(st$Fo), tolerance = 1e-8)
  expect_true(all(num(half$Fo)[1:3] > num(all$Fo)[1:3] & num(half$Fo)[1:3] < num(none$Fo)[1:3]))
  # differentiable in fmo (surface oxides)
  loss_at <- function(raw) {
    pg_simulate(pg_constrain(raw), g, years = 5e3, steps = 20, state = st,
                processes = c("iron_oxides", "illuviation"))$state$Fo[1, 1]
  }
  raw <- pg_unconstrain(pg_params(kd = 2e-3, fmo = 0.4))
  raw$fmo$requires_grad_(TRUE)
  loss_at(raw)$backward()
  eps <- 1e-6
  up <- lapply(raw, function(x) x$detach()$clone())
  dn <- lapply(raw, function(x) x$detach()$clone())
  up$fmo <- up$fmo + eps
  dn$fmo <- dn$fmo - eps
  expect_equal(raw$fmo$grad$item(), (loss_at(up)$item() - loss_at(dn)$item()) / (2 * eps), tolerance = 1e-5)
})

test_that("horizons and pedons carry minerals, Ki, iron and hue", {
  g <- pg_grid(2, 0.05)
  p <- pg_params(kw = 3e-5, cb = 0.1, kd = 3e-5, kk = 5e-6, kgb = 1e-6, yfe = 0.05)
  pr <- c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite", "illuviation",
          "leaching", "bioturbation")
  sim <- pg_simulate(p, g, years = 3e5, steps = 60, forcing = pg_forcing(temp = 24, perc = 1),
                     state = pg_initial_state(g, clay = 100, primary = 600), processes = pr)
  h <- pg_horizonate(sim, k = 4)
  expect_equal(h$kaolinite_pct, 100 * h$kaolinite / h$clay)
  expect_equal(h$ki, PedoGen:::clay_ki(h$clay - h$kaolinite - h$gibbsite, h$kaolinite, h$gibbsite))
  expect_equal(h$munsell_hue_moist, PedoGen:::hue_from_hematite(h$redness_pct))
  skip_if_not_installed("soilKey")
  pd <- pg_as_pedons(sim, k = 4)[[1]]
  expect_equal(pd$horizons$sio2_al2o3_clay, h$ki)
  expect_equal(pd$horizons$fe_dcb_pct, h$fe_dcb_pct)
  expect_equal(pd$horizons$munsell_hue_moist, h$munsell_hue_moist)
  expect_equal(pd$horizons$gibbsite_pct, h$gibbsite_pct)
})

test_that("gradients through gibbsite and iron oxides match finite differences", {
  g <- pg_grid(1, 0.1)
  st <- pg_initial_state(g, clay = 120, primary = 400)
  pr <- c("weathering", "iron_oxides", "kaolinisation", "gibbsite", "illuviation", "leaching")
  loss_at <- function(raw) {
    sim <- pg_simulate(pg_constrain(raw), g, years = 5e4, steps = 20, state = st, processes = pr)
    pg_cec(sim)$mean() + sim$state$Fo$mean() + sim$state$Gb$mean()
  }
  raw <- pg_unconstrain(pg_params(kw = 3e-5, kk = 1e-5, kgb = 5e-6))
  nms <- c("kgb", "a_gib", "yfe")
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

test_that("the hematite fraction is differentiable in t_hm and hm_perc", {
  f <- pg_forcing(temp = c(12, 18), perc = c(0.05, 0.6), B = 2)
  loss_at <- function(raw) pg_hematite_fraction(pg_constrain(raw), f)$sum()
  raw <- pg_unconstrain(pg_params(t_hm = 16, hm_perc = 0.4, B = 2))
  expect_equal(num(pg_constrain(raw)$hm_perc), c(0.4, 0.4)) # identity transform
  nms <- c("t_hm", "hm_perc")
  for (nm in nms) raw[[nm]]$requires_grad_(TRUE)
  loss_at(raw)$backward()
  for (nm in nms) {
    eps <- 1e-6
    up <- lapply(raw, function(x) x$detach()$clone())
    dn <- lapply(raw, function(x) x$detach()$clone())
    up[[nm]] <- up[[nm]] + eps
    dn[[nm]] <- dn[[nm]] - eps
    fd <- (loss_at(up)$item() - loss_at(dn)$item()) / (2 * eps)
    expect_equal(raw[[nm]]$grad$sum()$item(), fd, tolerance = 1e-6)
  }
})

test_that("resistant iron turns into oxides at rfe times the weathering rate", {
  g <- pg_grid(1, 0.1)
  st <- pg_initial_state(g, clay = 50, primary = 600)
  st$Fp <- st$Cl * 0 + 20
  hot <- pg_forcing(temp = 20, perc = 0.3)
  run <- function(rfe, pr = c("weathering", "iron_oxides")) {
    pg_simulate(pg_params(kw = 5e-5, yfe = 0.02, rfe = rfe), g, years = 1e5, steps = 50,
                forcing = hot, state = st, processes = pr)
  }
  slow <- run(0.05)
  fast <- run(0.5)
  # iron is conserved: the oxides gain what the resistant minerals lose plus
  # the labile iron of the weathered primary minerals
  for (s in list(slow, fast)) {
    expect_equal(num(s$state$Fo + s$state$Fp), 20 + 0.02 * (600 - num(s$state$P)), tolerance = 1e-10)
  }
  # exact over the step: Fp = Fp0 exp(-rfe w t)
  w <- num(pg_weathering_rate(pg_params(kw = 5e-5), hot, g))
  expect_equal(num(slow$state$Fp), 20 * exp(-0.05 * w * 1e5), tolerance = 1e-10)
  expect_true(all(num(fast$state$Fo) > num(slow$state$Fo)))
  # the dissolved budget loses only the labile iron
  w0 <- pg_simulate(pg_params(kw = 5e-5), g, years = 1e5, steps = 50, forcing = hot, state = st,
                    processes = "weathering")
  expect_equal(num(slow$dissolved) + 0.02 * (600 * g$n - sum(num(slow$state$P))) * g$dz,
               num(w0$dissolved), tolerance = 1e-10)
  # without weathering, nothing is released; without Fp, rfe has no effect
  expect_equal(num(run(0.5, "iron_oxides")$state$Fp), rep(20, g$n))
  st$Fp <- NULL
  a <- pg_simulate(pg_params(kw = 5e-5, rfe = 0.05), g, years = 1e5, steps = 50, forcing = hot,
                   state = st, processes = c("weathering", "iron_oxides"))
  b <- pg_simulate(pg_params(kw = 5e-5, rfe = 0.5), g, years = 1e5, steps = 50, forcing = hot,
                   state = st, processes = c("weathering", "iron_oxides"))
  expect_equal(num(a$state$Fo), num(b$state$Fo))
  # differentiable in rfe
  loss_at <- function(raw) {
    pg_simulate(pg_constrain(raw), g, years = 5e4, steps = 20, forcing = hot,
                state = utils::modifyList(st, list(Fp = st$Cl * 0 + 20)),
                processes = c("weathering", "iron_oxides"))$state$Fo$mean()
  }
  raw <- pg_unconstrain(pg_params(kw = 5e-5, rfe = 0.2))
  raw$rfe$requires_grad_(TRUE)
  loss_at(raw)$backward()
  eps <- 1e-6
  up <- lapply(raw, function(x) x$detach()$clone())
  dn <- lapply(raw, function(x) x$detach()$clone())
  up$rfe <- up$rfe + eps
  dn$rfe <- dn$rfe - eps
  expect_equal(raw$rfe$grad$item(), (loss_at(up)$item() - loss_at(dn)$item()) / (2 * eps), tolerance = 1e-5)
})

test_that("fast iron turns into oxides at rfg times the weathering rate", {
  g <- pg_grid(1, 0.1)
  st <- pg_initial_state(g, clay = 50, primary = 600)
  st$Fp <- st$Cl * 0 + 20
  st$Fg <- st$Cl * 0 + 5
  hot <- pg_forcing(temp = 20, perc = 0.3)
  s <- pg_simulate(pg_params(kw = 5e-5, yfe = 0.02, rfe = 0.05, rfg = 10), g, years = 1e4, steps = 50,
                   forcing = hot, state = st, processes = c("weathering", "iron_oxides"))
  # exact over the step, and iron conserved over the three sources
  w <- num(pg_weathering_rate(pg_params(kw = 5e-5), hot, g))
  expect_equal(num(s$state$Fg), 5 * exp(-10 * w * 1e4), tolerance = 1e-10)
  expect_equal(num(s$state$Fo + s$state$Fp + s$state$Fg), 25 + 0.02 * (600 - num(s$state$P)),
               tolerance = 1e-10)
  # without Fg the result is that of the two other sources
  st$Fg <- NULL
  a <- pg_simulate(pg_params(kw = 5e-5, yfe = 0.02, rfe = 0.05, rfg = 1), g, years = 1e4, steps = 50,
                   forcing = hot, state = st, processes = c("weathering", "iron_oxides"))
  b <- pg_simulate(pg_params(kw = 5e-5, yfe = 0.02, rfe = 0.05, rfg = 30), g, years = 1e4, steps = 50,
                   forcing = hot, state = st, processes = c("weathering", "iron_oxides"))
  expect_equal(num(a$state$Fo), num(b$state$Fo))
  # differentiable in rfg
  loss_at <- function(raw) {
    pg_simulate(pg_constrain(raw), g, years = 1e4, steps = 20, forcing = hot,
                state = utils::modifyList(st, list(Fg = st$Cl * 0 + 5)),
                processes = c("weathering", "iron_oxides"))$state$Fo$mean()
  }
  raw <- pg_unconstrain(pg_params(kw = 5e-5, rfg = 3))
  raw$rfg$requires_grad_(TRUE)
  loss_at(raw)$backward()
  eps <- 1e-6
  up <- lapply(raw, function(x) x$detach()$clone())
  dn <- lapply(raw, function(x) x$detach()$clone())
  up$rfg <- up$rfg + eps
  dn$rfg <- dn$rfg - eps
  expect_equal(raw$rfg$grad$item(), (loss_at(up)$item() - loss_at(dn)$item()) / (2 * eps), tolerance = 1e-5)
})
