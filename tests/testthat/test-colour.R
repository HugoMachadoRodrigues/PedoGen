skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
f64 <- function(x) torch::torch_tensor(x, dtype = torch::torch_float64())

test_that("value and chroma have their limits and follow carbon and iron", {
  p <- pg_params(B = 1)
  st <- function(oc, fe) {
    rho <- 1400
    list(Cf = f64(matrix(oc * rho / 100, 1)), Cs = f64(matrix(0 * oc, 1)),
         Fo = f64(matrix(fe * rho / 100 / PedoGen:::.FE2O3_PER_FE, 1)))
  }
  # no carbon, no oxides: the light, grey mineral matrix
  def <- function(nm) pg_param_table()$default[pg_param_table()$name == nm]
  m <- pg_munsell(st(c(0, 0), c(0, 0)), p)
  expect_equal(num(m$value), rep(def("v_light"), 2), tolerance = 1e-12)
  expect_equal(num(m$chroma), c(1, 1), tolerance = 1e-12)
  # abundant organic matter: dark, low chroma, whatever the oxides
  m <- pg_munsell(st(c(30, 30), c(0, 5)), p)
  expect_equal(num(m$value), rep(def("v_dark"), 2), tolerance = 1e-6)
  expect_equal(num(m$chroma), rep(def("c_dark"), 2), tolerance = 1e-6)
  # oxides raise the chroma and lower the value; carbon darkens
  m <- pg_munsell(st(c(0.2, 0.2, 2), c(0.5, 3, 3)), p)
  expect_gt(num(m$chroma)[2], num(m$chroma)[1])
  expect_lt(num(m$value)[2], num(m$value)[1])
  expect_lt(num(m$value)[3], num(m$value)[2])
  expect_lt(num(m$chroma)[3], num(m$chroma)[2])
  # hematite (red) gives more chroma than goethite at the same iron
  s <- st(c(0.2, 0.2), c(3, 3))
  yellow <- pg_munsell(s, p, hematite = 0)
  red <- pg_munsell(s, p, hematite = 1)
  expect_gt(num(red$chroma)[1], num(yellow$chroma)[1])
  # the numeric version (horizons) matches the tensor one
  pl <- lapply(p, function(x) x$item())
  fe <- 3
  redness <- fe * (1 + 0 * pl$w_gt)
  nm <- PedoGen:::munsell_from(0.2, fe, redness, pl)
  expect_equal(nm$value, num(red$value)[1], tolerance = 1e-10)
  expect_equal(nm$chroma, num(red$chroma)[1], tolerance = 1e-10)
})

test_that("colour is reported only with the colour process and reaches soilKey", {
  g <- pg_grid(1, 0.05)
  pr <- c("carbon", "weathering", "iron_oxides", "illuviation", "bioturbation")
  plain <- pg_simulate(pg_params(), g, years = 2000, dt = 50, processes = pr)
  expect_false("value_moist" %in% names(pg_as_horizons(plain, spc = FALSE)))
  sim <- pg_simulate(pg_params(), g, years = 2000, dt = 50, processes = c(pr, "colour"))
  # the simulation itself is unchanged: colour is a diagnostic
  expect_equal(num(sim$state$Fo), num(plain$state$Fo))
  h <- pg_as_horizons(sim, spc = FALSE)
  m <- pg_munsell(sim)
  expect_equal(h$value_moist, as.vector(t(torch::as_array(m$value))), tolerance = 1e-10)
  expect_true(all(h$munsell_chroma_moist %in% c(1, 2, 3, 4, 6, 8)))
  expect_true(all(h$munsell_value_moist >= 1 & h$munsell_value_moist <= 8))
  # the topsoil, rich in carbon, is darker than the subsoil
  expect_lt(h$value_moist[1], h$value_moist[nrow(h)])
  hz <- pg_horizonate(sim, k = 3)
  expect_true(all(c("value_moist", "chroma_moist", "munsell_value_moist") %in% names(hz)))
  skip_if_not_installed("soilKey")
  skip_if_not_installed("data.table")
  pd <- pg_as_pedons(sim, k = 3)[[1]]
  expect_true(all(c("munsell_value_moist", "munsell_chroma_moist") %in% names(pd$horizons)))
})

test_that("gradients flow through value and chroma", {
  g <- pg_grid(1, 0.1)
  p <- pg_params()
  raw <- pg_unconstrain(p)
  theta <- raw$oc_v$clone()$requires_grad_(TRUE)
  run <- function(th) {
    r <- raw
    r$oc_v <- th
    q <- pg_constrain(r)
    sim <- pg_simulate(q, g, years = 1000, dt = 50,
                       processes = c("carbon", "weathering", "iron_oxides", "bioturbation", "colour"))
    m <- pg_munsell(sim)
    (m$value + m$chroma)$sum()
  }
  y <- run(theta)
  y$backward()
  h <- 1e-5
  fd <- (num(run(theta$detach() + h)) - num(run(theta$detach() - h))) / (2 * h)
  expect_equal(num(theta$grad), fd, tolerance = 1e-5)
})
