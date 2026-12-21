test_that("the DOC operator conserves what each layer produces", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  M <- torch::as_array(pg_doc_operator(new_tensor(c(0.3, 0.05)), g))
  for (b in 1:2) {
    total <- colSums(M[b, 1:g$n, ]) + M[b, g$n + 1, ] / g$dz
    expect_equal(total, rep(1, g$n), tolerance = 1e-10)
    # nothing moves up
    expect_true(all(M[b, 1:g$n, ][upper.tri(M[b, 1:g$n, ])] == 0))
  }
  # a shorter sorption length keeps more in the source layer, leaks less
  expect_gt(M[2, 1, 1], M[1, 1, 1])
  expect_lt(M[2, g$n + 1, 1], M[1, g$n + 1, 1])
})

test_that("the deep pool conserves carbon and makes the log profile convex", {
  skip_if_no_torch()
  g <- pg_grid(2, 0.05)
  run <- function(fd) pg_simulate(pg_params(B = 1, f_doc = fd), g, years = 1e4, steps = 100,
                                  processes = "carbon")
  off <- run(0)
  on <- run(0.02)
  expect_null(off$state$Cd)
  expect_null(off$doc_leached)
  expect_true(as.numeric(on$state$Cd$sum()) > 0)
  bal <- as.numeric(on$input) - as.numeric(pg_stock(on)) - as.numeric(on$respired) - as.numeric(on$doc_leached)
  expect_lt(abs(bal), 1e-8)
  expect_gt(as.numeric(pg_stock(on)), as.numeric(pg_stock(off)))
  # the log profile: one straight line without, bending with the deep pool
  logsoc <- function(s) log(as.numeric(PedoGen:::soc_of(s$state)))
  i <- c(5, 15, 25, 35)
  slope <- function(x) diff(x[i])
  s_off <- slope(logsoc(off)); s_on <- slope(logsoc(on))
  expect_true(all(abs(diff(s_off)) < 0.05))
  expect_true(all(diff(s_on) > 0))
  # the topsoil barely changes, the subsoil gains
  expect_lt(abs(logsoc(on)[1] - logsoc(off)[1]), 0.1)
  expect_gt(logsoc(on)[30] - logsoc(off)[30], 2)
  # pg_profiles reports the pool
  h <- pg_as_horizons(on)
  expect_true("soc_deep" %in% names(h))
  expect_equal(h$soc, h$soc_fast + h$soc_slow + h$soc_deep)
})

test_that("f_doc gets a gradient from the start at 0 when estimated", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  p <- pg_params(B = 1)
  p$f_doc <- new_tensor(0.01)$requires_grad_(TRUE)
  sim <- pg_simulate(p, g, years = 2000, steps = 20, processes = "carbon")
  pg_stock(sim)$sum()$backward()
  expect_gt(as.numeric(p$f_doc$grad), 0)
})

test_that("parameters that switch a process off at 0 keep a gradient near 0", {
  skip_if_no_torch()
  tab <- pg_param_table()
  tr <- stats::setNames(tab$transform, tab$name)
  expect_equal(unname(tr[c("f_doc", "kz", "b_clay", "c_inh", "q_min", "k_min")]), rep("log", 6))
  expect_equal(unname(tr[c("f_lit", "f_min")]), rep("logit", 2))
  # the default 0 is off; on the unconstrained scale it is -Inf and maps back to 0
  p <- pg_params()
  expect_equal(as.numeric(pg_constrain(pg_unconstrain(p))$f_doc), 0)
  # a fit that drives f_doc towards 0 still has a gradient there, and can come back
  g <- pg_grid(1, 0.1)
  raw <- pg_unconstrain(pg_params(f_doc = 1e-6))
  raw$f_doc$requires_grad_(TRUE)
  sim <- pg_simulate(pg_constrain(raw), g, years = 2000, steps = 20, processes = "carbon")
  pg_stock(sim)$sum()$backward()
  expect_gt(as.numeric(raw$f_doc$grad), 0)
  # an estimated parameter needs a start inside its scale
  obs <- data.frame(profile = 1, top = 0, bottom = 20, soc = 20)
  expect_error(pg_fit(obs, g, fit = "f_doc", age = 1000, steps = 5, iter = 1), "f_doc above 0")
})
