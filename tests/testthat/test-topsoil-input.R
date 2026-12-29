test_that("pg_topsoil_input finds the carbon input of a profile from its topsoil", {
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
