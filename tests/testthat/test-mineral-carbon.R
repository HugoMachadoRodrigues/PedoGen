num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

test_that("the carbon held by the clay conserves carbon and makes old subsoils old", {
  skip_if_no_torch()
  g <- pg_grid(2, 0.1)
  pr <- c("carbon", "weathering", "bioturbation", "radiocarbon")
  run <- function(age, ...) {
    pg_simulate(pg_params(kf = 0.1, ks = 0.002, f_doc = 0.03, k_doc = 1e-3, ...), g, years = age,
                steps = 40, forcing = pg_forcing(year = 2000), processes = pr)
  }
  plain <- run(1e5)
  expect_null(plain$state$Cm)                       # off by default
  sim <- run(1e5, f_min = 0.1)
  expect_true(all(num(sim$state$Cm) >= 0))
  # never above the capacity of the clay
  expect_true(all(num(sim$state$Cm) <= num(0.05 * sim$state$Cl) + 1e-9))
  # the budget closes: the clay keeps what would have left as CO2
  bal <- sim$input - pg_stock(sim) - sim$respired - sim$doc_leached
  expect_lt(abs(num(bal)), 1e-8)
  expect_gt(num(pg_stock(sim)), num(pg_stock(plain)))
  # the held carbon is older than the slow pool that feeds it
  expect_true(all(num(sim$state$Rm / sim$state$Cm) < num(sim$state$Rs / sim$state$Cs)))
  # the subsoil of an old soil gets old carbon, that of a young soil much less
  d_old <- num(pg_radiocarbon(sim)) - num(pg_radiocarbon(plain))
  d_young <- num(pg_radiocarbon(run(2000, f_min = 0.1))) - num(pg_radiocarbon(run(2000)))
  expect_lt(d_old[g$n - 1], -200)
  expect_gt(d_young[g$n - 1], d_old[g$n - 1] / 4)
  # the topsoil, where the supply is large, turns its held carbon over fast
  age_m <- -8267 * log(num(sim$state$Rm / sim$state$Cm))
  expect_lt(age_m[1], age_m[g$n - 1])
  h <- pg_as_horizons(sim, spc = FALSE)
  expect_equal(h$soc_mineral, num(sim$state$Cm[1, ]), tolerance = 1e-10)
  expect_equal(h$soc, num(PedoGen:::soc_of(sim$state))[seq_len(g$n)], tolerance = 1e-10)
})

test_that("one step: what the clay gains is taken from the CO2", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  p <- pg_params(f_min = 0.2, q_min = 0.01)
  input <- p$I_tot$unsqueeze(2) * pg_carbon_input_profile(p$lambda, g)
  Cs <- torch::torch_full(c(1, g$n), 10, dtype = torch::torch_float64())
  Cf <- torch::torch_zeros_like(Cs)
  clay <- torch::torch_full_like(Cs, 200)
  without <- pg_carbon_step(Cf, Cs, p, input, dt = 50, clay = clay)
  Cm <- torch::torch_full_like(Cs, 1)
  with <- pg_carbon_step(Cf, Cs, p, input, dt = 50, clay = clay, Cm = Cm)
  expect_equal(num(without$respired - with$respired), num(with$Cm - Cm), tolerance = 1e-12)
  expect_equal(num(with$Cs), num(without$Cs), tolerance = 1e-12)
  # full clay (capacity 2 kg C m-3, holding more): the exchange gives some back
  full <- pg_carbon_step(Cf, Cs, p, input, dt = 50, clay = clay, Cm = Cm * 3)
  expect_true(all(num(full$Cm) < 3))
  expect_error(pg_carbon_step(Cf, Cs, p, input, dt = 50, Cm = Cm), "needs `clay`")
})

test_that("the carbon held by the clay is differentiable in its parameters", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  q <- pg_params(f_doc = 0.03, f_min = 0.1, q_min = 0.05, k_min = 2e-5)
  for (nm in c("f_min", "q_min", "k_min")) q[[nm]]$requires_grad_(TRUE)
  s <- pg_simulate(q, g, years = 3e4, steps = 20, forcing = pg_forcing(year = 2000),
                   processes = c("carbon", "weathering", "radiocarbon"))
  obs <- data.frame(profile = 1, top = c(0, 50), bottom = c(10, 80), soc = c(20, 5), d14c = c(30, -300))
  o <- pg_observe(s, pg_obs_design(obs, g))
  (o$d14c$sum() + o$soc$sum())$backward()
  for (nm in c("f_min", "q_min", "k_min")) {
    gr <- as.numeric(q[[nm]]$grad)
    expect_true(is.finite(gr) && gr != 0, info = nm)
  }
})

test_that("the bomb carbon reaches the carbon held by the clay", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  pr <- c("carbon", "bioturbation", "radiocarbon")
  run <- function(...) {
    pg_simulate(pg_params(f_min = 0.2, q_min = 0.01), g, years = 2000, steps = 40,
                forcing = pg_forcing(...), processes = pr)$state
  }
  before <- run()
  sampled <- run(year = 2000)
  expect_equal(num(sampled$Cm), num(before$Cm), tolerance = 1e-12)
  gain <- num(sampled$Rm - before$Rm)
  # the topsoil, where the clay exchanges its carbon fast, takes the most
  expect_gt(gain[1], 0)
  expect_gt(gain[1] / num(before$Cm[1, 1]), gain[g$n] / num(before$Cm[1, g$n]))
})

test_that("sorption hysteresis keeps the stocks and ages the held carbon", {
  skip_if_no_torch()
  g <- pg_grid(2, 0.1)
  pr <- c("carbon", "weathering", "bioturbation", "radiocarbon")
  run <- function(x) {
    pg_simulate(pg_params(kf = 0.1, ks = 0.002, f_doc = 0.03, k_doc = 1e-3, f_min = 0.1, k_min = 4e-5, x_min = x),
                g, years = 1e5, steps = 40, forcing = pg_forcing(year = 2000), processes = pr)
  }
  exchange <- run(0)
  turned <- run(0.9)
  # the carbon does not depend on it
  for (v in c("Cf", "Cs", "Cd", "Cm")) {
    expect_equal(num(turned$state[[v]]), num(exchange$state[[v]]), tolerance = 1e-12, info = v)
  }
  expect_equal(num(turned$respired), num(exchange$respired), tolerance = 1e-12)
  # what is held is older in every layer, and so is the soil
  expect_true(all(num(turned$state$Rm / turned$state$Cm) < num(exchange$state$Rm / exchange$state$Cm)))
  expect_true(all(num(pg_radiocarbon(turned)) <= num(pg_radiocarbon(exchange)) + 1e-9))
  # all turned away: the held carbon of the subsoil, full, turns over at
  # about k_min, its steady fraction modern k_min / (k_min + 1 / 8267) of
  # what it is supplied
  all_away <- run(1)
  f_m <- num(all_away$state$Rm / all_away$state$Cm)
  expect_lt(f_m[g$n - 1], 0.4)
  expect_gt(f_m[g$n - 1], 4e-5 / (4e-5 + 1 / 8267) * 0.8)
})

test_that("with hysteresis the radiocarbon of the held carbon is exact over a step", {
  skip_if_no_torch()
  p <- pg_params(f_min = 0.2, q_min = 0.01, k_min = 3e-5, x_min = 0.7)
  row <- function(v) new_tensor(v, dtype = torch::torch_float64())$reshape(c(1, length(v)))
  decomposed <- c(0.5, 0.05)
  clay <- c(200, 300)
  Cm0 <- c(0.3, 2.5)
  R0 <- 0.8 * Cm0
  f_in <- 0.95
  for (dt in c(1, 50, 2000, 2e4)) {
    m <- PedoGen:::mineral_rates(p, row(decomposed * dt), row(clay), dt)
    m$occupied <- PedoGen:::mineral_occupied(row(Cm0), m, dt)
    source <- m$supply * f_in * (1 - m$x * m$occupied)
    step <- PedoGen:::pool_step(row(R0), source, PedoGen:::pool_operator(m$r14 + 1 / 8267, dt))$x
    # dR/dt = f_in S (1 - x Cm(t) / Q) - c R, Cm(t) = C* + (Cm0 - C*) exp(-r t)
    S <- 0.2 * decomposed
    Q <- 0.01 * clay
    r <- 3e-5 + S / Q
    k <- 3e-5 + 0.3 * S / Q + 1 / 8267
    steady <- S / r
    a <- f_in * S
    b <- f_in * S * 0.7 / Q
    P <- (a - b * steady) / k
    gap <- (exp(-r * dt) - exp(-k * dt)) / (k - r)
    exact <- R0 * exp(-k * dt) + P * (1 - exp(-k * dt)) - b * (Cm0 - steady) * gap
    expect_equal(num(step), exact, tolerance = 1e-10, info = dt)
  }
})

test_that("sorption hysteresis is differentiable and slows the bomb carbon of the clay", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  q <- pg_params(f_doc = 0.03, f_min = 0.1, q_min = 0.05, k_min = 2e-5, x_min = 0.5)
  q$x_min$requires_grad_(TRUE)
  s <- pg_simulate(q, g, years = 3e4, steps = 20, forcing = pg_forcing(year = 2000),
                   processes = c("carbon", "weathering", "bioturbation", "radiocarbon"))
  obs <- data.frame(profile = 1, top = c(0, 50), bottom = c(10, 80), soc = c(20, 5), d14c = c(30, -300))
  pg_observe(s, pg_obs_design(obs, g))$d14c$sum()$backward()
  gr <- as.numeric(q$x_min$grad)
  expect_true(is.finite(gr) && gr < 0)
  pr <- c("carbon", "bioturbation", "radiocarbon")
  gain <- function(x) {
    run <- function(...) {
      pg_simulate(pg_params(f_min = 0.2, q_min = 0.01, x_min = x), g, years = 2000, steps = 40,
                  forcing = pg_forcing(...), processes = pr)$state
    }
    before <- run()
    num(run(year = 2000)$Rm - before$Rm) / num(before$Cm)
  }
  expect_true(all(gain(0.9) < gain(0)))
  expect_true(all(gain(0.9) > 0))
})

test_that("with n_min the carbon held by the clay follows the input", {
  skip_if_no_torch()
  g <- pg_grid(2, 0.1)
  pr <- c("carbon", "weathering", "bioturbation", "radiocarbon")
  run <- function(input, ...) {
    pg_simulate(pg_params(I_tot = input, f_doc = 0.03, f_min = 0.2, q_min = 0.008, k_min = 5e-5, x_min = 0.9, ...),
                g, years = 2e4, steps = 40, forcing = pg_forcing(year = 1900), processes = pr)
  }
  pools <- c("Cf", "Cs", "Cd", "Cm")
  base <- run(0.3)
  # at the reference input nothing changes, whatever the power
  same <- run(0.3, n_min = 1)
  for (v in c(pools, "Rm")) expect_equal(num(same$state[[v]]), num(base$state[[v]]), tolerance = 1e-12, info = v)
  # a nearly full clay takes up little of twice the input; with n_min = 1
  # every pool is in proportion to it, and the age of the carbon the same
  full <- run(0.6)
  expect_lt(max(num(full$state$Cm / base$state$Cm)[1:10]), 1.2)
  twice <- run(0.6, n_min = 1)
  for (v in pools) expect_equal(num(twice$state[[v]]), 2 * num(base$state[[v]]), tolerance = 1e-9, info = v)
  expect_equal(num(pg_radiocarbon(twice)), num(pg_radiocarbon(base)), tolerance = 1e-9)
  # a power between them, and another reference
  half <- num(run(0.6, n_min = 0.5)$state$Cm)
  expect_true(all(half > num(full$state$Cm) & half < num(twice$state$Cm)))
  expect_equal(num(run(0.6, n_min = 1, I_ref = 0.6)$state$Cm), num(full$state$Cm), tolerance = 1e-12)
  # carbon conserved
  expect_lt(abs(num(twice$input - pg_stock(twice) - twice$respired - twice$doc_leached)), 1e-8)
  # one input per profile, and a gradient in the power and in the input
  p <- pg_params(I_tot = c(0.15, 0.6), f_min = 0.2, q_min = 0.008, n_min = 1, B = 2)
  for (nm in c("I_tot", "n_min")) p[[nm]]$requires_grad_(TRUE)
  s <- pg_simulate(p, g, years = 5000, steps = 10, processes = "carbon")
  s$state$Cm$sum()$backward()
  expect_true(all(is.finite(num(p$n_min$grad)) & num(p$n_min$grad) != 0))
  # a smaller input than the reference makes the capacity smaller, a larger one larger
  expect_equal(sign(num(p$n_min$grad)), c(-1, 1))
  expect_true(all(num(p$I_tot$grad) > 0))
})

test_that("a land use changes the input and not the capacity of the clay", {
  skip_on_cran() # long
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  uses <- list(native = pg_land_use("native"), less = pg_land_use("native", input = 0.3))
  fork <- function(n) {
    p <- pg_params(I_tot = 0.6, f_min = 0.2, q_min = 0.008, n_min = n)
    pg_counterfactual(p, g, age = 5000, horizon = 50, land_use = uses, processes = c("carbon", "weathering"))
  }
  s <- fork(1)$sim$state$Cm
  # what the clay holds falls no faster than its slow turnover
  expect_gt(min(num(s[2, ] / s[1, ])), 0.8)
  # and exactly as with the same capacity given by q_min
  p <- pg_params(I_tot = 0.6, f_min = 0.2, q_min = 0.016)
  same <- pg_counterfactual(p, g, age = 5000, horizon = 50, land_use = uses, processes = c("carbon", "weathering"))
  expect_equal(num(s), num(same$sim$state$Cm), tolerance = 1e-10)
})
