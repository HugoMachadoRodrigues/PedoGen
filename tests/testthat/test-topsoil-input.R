test_that("pg_topsoil_input finds the carbon input of a profile from its topsoil", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  ages <- c(3000, 8000, 8000, 5000)
  cov <- data.frame(temp = c(20, 5, 12, 12))
  f <- pg_forcing(temp = cov$temp, B = 4)
  carbon <- function(input) {
    sim <- pg_simulate(pg_params(B = 4L, I_tot = input), g, years = ages, steps = 20, forcing = f,
                       state = pg_initial_state(g, clay = 100, primary = 300, B = 4L))
    h <- pg_as_horizons(sim, spc = FALSE)
    data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom, soc = h$soc)
  }
  same <- carbon(rep(0.3, 4))
  m <- pg_fit_dpl(same, g, age = ages, site = 1:4, covariates = cov, learn = "ks", forcing = f,
                  initial = list(clay = 100, primary = 300), steps = 20, iter = 2, verbose = FALSE)
  base <- pg_predict_dpl(m, same, g, age = ages, covariates = cov, initial_clay = 100, forcing = f, vars = "soc")

  # a topsoil made by the model itself with other inputs, in three profiles
  truth <- c(0.15, 0.6, 0.3, 1.2)
  told <- pg_predict_dpl(m, same, g, age = ages, covariates = cov, initial_clay = 100, forcing = f, vars = "soc",
                         fixed = list(I_tot = truth))
  told$soc <- told$pred_soc
  topsoil <- told[told$bottom <= 20 & told$profile != 4, ]
  find <- function(...) {
    pg_topsoil_input(m, topsoil, g, age = ages, covariates = cov, initial_clay = 100, forcing = f, ...)
  }
  close <- find(sigma = 0.01, input_sd = 2)
  expect_equal(close[1:3], truth[1:3], tolerance = 0.01)
  # without a sample: the input of the fit
  expect_equal(close[4], 0.3)

  # the horizons below follow
  p <- pg_predict_dpl(m, same, g, age = ages, covariates = cov, initial_clay = 100, forcing = f, vars = "soc",
                      fixed = list(I_tot = close))
  below <- p$top >= 20 & p$profile != 4
  expect_equal(p$pred_soc[below], told$soc[below], tolerance = 0.02)
  expect_equal(p$pred_soc[p$profile == 4], base$pred_soc[p$profile == 4])

  # with noise allowed for, part of the way; nearer the prior the smaller its sd
  half <- find(sigma = 0.5, input_sd = 0.5)
  less <- find(sigma = 0.5, input_sd = 0.1)
  expect_true(all(abs(log(half[1:2] / 0.3)) < abs(log(truth[1:2] / 0.3))))
  expect_true(all(abs(log(less[1:2] / 0.3)) < abs(log(half[1:2] / 0.3))))
  expect_true(all(sign(log(half[1:2] / 0.3)) == c(-1, 1)))

  # a known input is the centre of the prior
  expect_equal(find(fixed = list(I_tot = rep(0.5, 4)))[4], 0.5)
  none <- topsoil
  none$soc <- NA
  expect_equal(pg_topsoil_input(m, none, g, age = ages, covariates = cov, initial_clay = 100, forcing = f), rep(0.3, 4))
})

test_that("pg_topsoil_input is told by the lowest horizon of the sample, or by all", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  ages <- c(5000, 5000, 5000)
  cov <- data.frame(temp = c(8, 14, 20))
  f <- pg_forcing(temp = cov$temp, B = 3)
  obs <- data.frame(profile = rep(1:3, each = 3), top = c(0, 10, 50), bottom = c(10, 30, 100), soc = 5)
  m <- pg_fit_dpl(obs, g, age = ages, site = 1:3, covariates = cov, learn = "ks", forcing = f,
                  initial = list(clay = 100, primary = 300), steps = 20, iter = 1, verbose = FALSE)
  say <- function(input) {
    pg_predict_dpl(m, obs, g, age = ages, covariates = cov, initial_clay = 100, forcing = f, vars = "soc",
                   fixed = list(I_tot = input))$pred_soc
  }
  find <- function(sample, ...) {
    pg_topsoil_input(m, sample, g, age = ages, covariates = cov, initial_clay = 100, forcing = f, sigma = 0.01, input_sd = 2, ...)
  }
  # first horizon of an input of 0.6, second of 0.2; the third profile lacks the second
  sample <- obs[obs$top < 50, ]
  sample$soc <- ifelse(sample$top == 0, say(rep(0.6, 3))[obs$top < 50], say(rep(0.2, 3))[obs$top < 50])
  sample$soc[sample$profile == 3 & sample$top == 10] <- NA
  expect_equal(find(sample), c(0.2, 0.2, 0.6), tolerance = 0.01)
  # whatever the order of the rows
  expect_equal(find(sample[rev(seq_len(nrow(sample))), ]), find(sample), tolerance = 1e-6)
  all <- find(sample, horizons = "all")
  expect_true(all(all[1:2] > 0.25 & all[1:2] < 0.55))
  expect_equal(all[3], 0.6, tolerance = 0.01)
  # two analyses of the lowest horizon are both used
  twice <- rbind(sample, transform(sample[sample$top == 10, ], soc = say(rep(0.4, 3))[obs$top == 10]))
  expect_equal(find(twice)[1:2], rep(sqrt(0.2 * 0.4), 2), tolerance = 0.02)
  expect_error(find(sample, horizons = "first"), "should be one of")
})

test_that("pg_topsoil_input refuses a fit it cannot use", {
  m <- structure(list(learn = "I_tot", shared = character(0), processes = "carbon"), class = "pg_dpl")
  obs <- data.frame(profile = 1, top = 0, bottom = 20, soc = 20)
  call <- function(m, ...) pg_topsoil_input(m, obs, pg_grid(1, 0.1), age = 1000, covariates = 1, initial_clay = 100, ...)
  expect_error(call(m), "learned its carbon input")
  m$learn <- "kw"
  m$processes <- "weathering"
  expect_error(call(m), "does not simulate the carbon")
  m$processes <- "carbon"
  expect_error(call(m, sigma = 0), "positive")
  expect_error(call(m, input_sd = NA), "positive")
})

test_that("a clay that follows the input gives the subsoil its part of a larger one", {
  skip_if_no_torch()
  g <- pg_grid(1, 0.1)
  start <- pg_params(I_tot = 0.4, f_doc = 0.03, f_min = 0.2, q_min = 0.008)
  obs <- data.frame(profile = rep(1:2, each = 3), top = c(0, 20, 60), bottom = c(20, 60, 100), soc = 5)
  cov <- data.frame(temp = c(8, 14))
  f <- pg_forcing(temp = cov$temp, B = 2)
  m <- pg_fit_dpl(obs, g, age = c(1e4, 1e4), site = 1:2, covariates = cov, learn = "ks", forcing = f, start = start,
                  processes = c("carbon", "weathering"), initial = list(clay = 200, primary = 300), steps = 20, iter = 1, verbose = FALSE)
  say <- function(fixed = NULL) {
    pg_predict_dpl(m, obs, g, age = c(1e4, 1e4), covariates = cov, initial_clay = 200, forcing = f, vars = "soc", fixed = fixed)$pred_soc
  }
  base <- say()
  # the reference is the input of the fit, not the default of the parameter
  expect_equal(say(list(n_min = 1)), base, tolerance = 1e-10)
  expect_equal(say(list(n_min = 1, I_tot = 0.8)), 2 * base, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(say(list(n_min = 1, I_ref = 0.8)), base)))
  full <- say(list(I_tot = 0.8))
  expect_true(all(full < 2 * base))
  # the input found from a topsoil in proportion to it is the true one
  top <- obs[obs$top == 0, ]
  top$soc <- 2 * base[obs$top == 0]
  input <- pg_topsoil_input(m, top, g, age = c(1e4, 1e4), covariates = cov, initial_clay = 200, forcing = f,
                            fixed = list(n_min = 1), sigma = 0.01, input_sd = 2)
  expect_equal(input, c(0.8, 0.8), tolerance = 1e-3)
})
