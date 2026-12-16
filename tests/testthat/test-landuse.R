skip_if_no_torch()

num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
f64 <- function(x) new_tensor(x)

test_that("tillage is the identity without ploughing and conserves mass", {
  g <- pg_grid(0.5, 0.05)
  op <- pg_tillage_operator(f64(c(0, 0.2, 0.23)), g)
  expect_equal(num(op[1, , ]), as.numeric(diag(g$n)), tolerance = 1e-14)
  x <- torch::torch_rand(3, g$n, dtype = torch::torch_float64())
  y <- pg_apply_transport(op, x)
  expect_equal(num(y$sum(dim = 2)), num(x$sum(dim = 2)), tolerance = 1e-12)
  # the layers above 0.2 m are homogenised, those below untouched
  y2 <- num(y[2, ])
  expect_equal(y2[1:4], rep(mean(num(x[2, 1:4])), 4), tolerance = 1e-12)
  expect_equal(y2[5:g$n], num(x[2, 5:g$n]), tolerance = 1e-14)
  # a layer cut by the plough depth is mixed in proportion
  y3 <- num(y[3, ])
  expect_false(isTRUE(all.equal(y3[5], num(x[3, 5]))))
  expect_equal(y3[6:g$n], num(x[3, 6:g$n]), tolerance = 1e-14)
})

test_that("harvest export removes bases taken up by plants", {
  g <- pg_grid(1, 0.05)
  st <- pg_initial_state(g, clay = 150)
  run <- function(f_exp) {
    p <- pg_params(kb = 0.05, f_exp = f_exp)
    pg_simulate(p, g, years = 200, dt = 5, state = st, processes = "biocycling")
  }
  s0 <- run(0)
  s1 <- run(0.4)
  start <- num(s1$initial$Bx$sum(dim = 2)) * g$dz
  expect_equal(num(s0$bases_exported), 0)
  expect_gt(num(s1$bases_exported), 0)
  # without leaching or weathering, what is not exported stays or cascades out
  end1 <- num(s1$state$Bx$sum(dim = 2)) * g$dz
  expect_equal(end1 + num(s1$bases_exported) + num(s1$bases_leached), start, tolerance = 1e-10)
  expect_lt(end1, num(s0$state$Bx$sum(dim = 2)) * g$dz)
})

test_that("`start` shifts the recorded times", {
  g <- pg_grid(0.5, 0.05)
  sim <- pg_simulate(pg_params(B = 2), g, years = 100, dt = 10, record_every = 50,
                     start = c(1000, 5000))
  expect_equal(sim$times, cbind(c(1050, 1100), c(5050, 5100)))
  expect_error(pg_simulate(pg_params(B = 2), g, years = 100, start = 1:3), "start")
})

test_that("land uses take presets and overrides and reject bad settings", {
  cr <- pg_land_use("cropland")
  expect_s3_class(cr, "pg_land_use")
  expect_equal(cr$till, 0.25)
  expect_equal(cr$export, 0.19)
  expect_equal(pg_land_use("native")[c("input", "till", "export", "lime")],
               list(input = 1, till = 0, export = 0, lime = 0))
  lc <- pg_land_use("cropland", lime = 0.5, name = "limed")
  expect_equal(lc$name, "limed")
  expect_equal(lc$lime, 0.5)
  expect_error(pg_land_use("cropland", input = -1), "non-negative")
  expect_output(print(cr), "tillage 0.25 m")
})

test_that("counterfactuals fork the native soil into land uses", {
  g <- pg_grid(1, 0.05)
  p <- pg_params(I_tot = 0.4, kf = 0.3, ks = 0.002, kb = 0.02, B = 2)
  procs <- c("carbon", "weathering", "illuviation", "biocycling", "leaching", "bioturbation")
  uses <- list(native = pg_land_use("native"), cropland = pg_land_use("cropland"),
               limed = pg_land_use("cropland", lime = 0.5, name = "limed"))
  cf <- pg_counterfactual(p, g, age = c(3000, 10000), land_use = uses, horizon = 50,
                          processes = procs, steps = 50, dt = 5, record_every = 25)
  expect_s3_class(cf, "pg_counterfactual")
  expect_equal(cf$sim$params$kf$size(1), 6)
  expect_equal(as.character(cf$design$use), rep(names(uses), each = 2))
  expect_equal(cf$sim$times[2, ], rep(c(3050, 10050), 3))
  # the native use continues the native run with the native parameters
  cont <- pg_simulate(p, g, years = 50, dt = 5, state = cf$native$state, processes = procs)
  expect_equal(num(cf$sim$state$Cs[1:2, ]), num(cont$state$Cs), tolerance = 1e-12)
  s <- summary(cf)
  expect_equal(s$soc_top_vs_ref[s$use == "native"], c(0, 0))
  expect_true(all(s$soc_top_vs_ref[s$use == "cropland"] < 0))
  expect_true(all(s$bs_top[s$use == "limed"] > s$bs_top[s$use == "cropland"]))
  expect_equal(nrow(summary(cf, time = 1)), 6)
  expect_output(print(cf), "native, cropland, limed")
})

test_that("counterfactuals are differentiable and warn about missing processes", {
  g <- pg_grid(0.6, 0.05)
  raw <- pg_unconstrain(pg_params(I_tot = 0.4, kf = 0.3, ks = 0.002))
  raw$I_tot$requires_grad_(TRUE)
  cf <- pg_counterfactual(pg_constrain(raw), g, age = 1000, horizon = 20, steps = 20, dt = 5,
                          land_use = pg_land_use("cropland", export = 0, fertiliser = 0, nitrate = 0))
  pg_stock(cf$sim)$sum()$backward()
  expect_gt(num(raw$I_tot$grad), 0)
  expect_warning(pg_counterfactual(pg_params(), g, age = 500, horizon = 10, steps = 10, dt = 5,
                                   land_use = pg_land_use("cropland", fertiliser = 0, nitrate = 0)),
                 "leaching")
})

test_that("the harvest takes its bases from the root zone, at most what is there", {
  g <- pg_grid(1, 0.05)
  procs <- c("leaching")
  run <- function(h) {
    p <- pg_params(h_exp = h, cb = 1e-6, B = length(h))
    pg_simulate(p, g, years = 50, dt = 1, processes = procs)
  }
  s <- run(c(0, 0.2, 1e3))
  ex <- num(s$bases_exported)
  expect_equal(ex[1], 0)
  expect_equal(ex[2], 0.2 * 50, tolerance = 1e-8)
  # bases are conserved: what the harvest takes leaves the exchange complex
  start <- num((s$initial$Bx * g$dz)$sum(dim = 2))
  end <- num((s$state$Bx * g$dz)$sum(dim = 2))
  expect_equal(end + ex + num(s$bases_leached), start + num(s$bases_deposited), tolerance = 1e-8)
  # a demand above the stock empties the root zone and no more
  expect_true(all(num(s$state$Bx[3, ]) >= 0))
  expect_lt(ex[3], start[3] + 1e-8)
  # the roots: the surface gives more than the subsoil
  d <- num(s$initial$Bx[2, ] - s$state$Bx[2, ])
  expect_gt(d[1], d[g$n])
})

test_that("land-use ranges hold the presets and draws stay within them", {
  r <- pg_land_use_ranges()
  expect_setequal(unique(r$use), c("cropland", "pasture"))
  expect_true(all(r$low <= r$central & r$central <= r$high))
  expect_true(all(nzchar(r$source)))
  cr <- pg_land_use("cropland")
  rc <- pg_land_use_ranges("cropland")
  expect_equal(unlist(cr[rc$setting]), stats::setNames(rc$central, rc$setting))
  d <- pg_land_use_draws("cropland", 10, seed = 3, lime = 0.5)
  expect_length(d, 10)
  expect_true(all(vapply(d, inherits, logical(1), "pg_land_use")))
  dec <- vapply(d, `[[`, numeric(1), "decay")
  expect_true(all(dec >= 1 & dec <= 1.29))
  # Latin hypercube: one draw in each tenth of the range
  expect_equal(unname(sort(floor((dec - 1) / 0.29 * 10))), 0:9)
  expect_true(all(vapply(d, `[[`, numeric(1), "lime") == 0.5))
  expect_identical(d, pg_land_use_draws("cropland", 10, seed = 3, lime = 0.5))
})

test_that("erosion lowers the surface, conserving what it moves", {
  g <- pg_grid(1, 0.05)
  e <- torch::torch_tensor(c(0, 1e-3, 0.02), dtype = torch::torch_float64())
  op <- pg_erosion_operator(e, g, dt = 10)
  expect_equal(op$n_sub, 8L) # 0.02 m yr-1 over 10 yr is 4 layers
  x <- torch::torch_tensor(matrix(rep(seq(20, 1), 3), 3, byrow = TRUE), dtype = torch::torch_float64())
  parent <- torch::torch_tensor(c(0, 0, 0), dtype = torch::torch_float64())
  o <- pg_erosion_apply(op, x, parent)
  expect_equal(num(o$x[1, ]), seq(20, 1)) # no erosion, no change
  # a decreasing profile moves up: every layer takes some of the one below
  expect_true(all(num(o$x[2, ]) < seq(20, 1)))
  # what left the surface plus what remains is what was there (parent 0)
  expect_equal(num((x$sum(dim = 2) - o$x$sum(dim = 2)) * 0.05 - o$eroded), c(0, 0, 0), tolerance = 1e-12)
})

test_that("nitrate leaching acidifies, fertiliser and erosion act on the forks", {
  g <- pg_grid(1, 0.05)
  p <- pg_params(I_tot = 0.4, kf = 0.3, ks = 0.002, kb = 1e-4)
  procs <- c("carbon", "weathering", "biocycling", "leaching", "bioturbation")
  lu <- list(native = pg_land_use("native"),
             nitrate = pg_land_use("native", nitrate = 0.4, name = "nitrate"),
             fertilised = pg_land_use("native", nitrate = 0.4, fertiliser = 0.2, name = "fertilised"),
             eroded = pg_land_use("native", erosion = 1.5, name = "eroded"))
  cf <- pg_counterfactual(p, g, age = 2e4, land_use = lu, horizon = 100, steps = 50, dt = 5,
                          processes = procs, spinup = 0)
  s <- summary(cf)
  bs <- stats::setNames(s$bs_top, s$use)
  expect_lt(bs[["nitrate"]], bs[["native"]])
  expect_gt(bs[["fertilised"]], bs[["nitrate"]])
  expect_gt(num(cf$sim$soil_eroded)[4], 0)
  expect_equal(num(cf$sim$soil_eroded)[1:3], c(0, 0, 0))
  soc <- stats::setNames(s$soc_top_vs_ref, s$use)
  expect_lt(soc[["eroded"]], 0)
})

test_that("the nitrate leached is limited by the drainage", {
  g <- pg_grid(1, 0.1)
  p <- pg_params(kb = 1e-4)
  procs <- c("carbon", "weathering", "leaching")
  lu <- list(native = pg_land_use("native"), nitrate = pg_land_use("native", nitrate = 0.4))
  run <- function(perc) {
    cf <- pg_counterfactual(p, g, age = 1e3, land_use = lu, horizon = 10, steps = 10, dt = 1,
                            processes = procs, spinup = 0, forcing = pg_forcing(perc = perc))
    num(cf$sim$params$adep)
  }
  # wet: the published flux; dry (4 mm a year): the drainage times 15.2 mg N L-1
  expect_equal(run(0.5)[2], 0.4, tolerance = 1e-9)
  expect_equal(run(0.004)[2], 0.004 * 15.2 / 14.007, tolerance = 1e-9)
  expect_equal(run(0.004)[1], 0)
})
