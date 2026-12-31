skip_if_no_torch()

dpl_twin <- function(dev = c(0, 0, 0)) {
  g <- pg_grid(1, 0.1)
  cov <- data.frame(mat = c(0, 8, 16))
  true_kw <- log(2e-5) + 0.8 * c(-1, 0, 1) + dev
  ages <- rep(c(2000, 10000, 40000), 3)
  site <- rep(1:3, each = 3)
  B <- 9
  sim <- pg_simulate(pg_params(B = B, kw = exp(true_kw[site])), g, years = ages, steps = 20,
                     forcing = pg_forcing(temp = 10, B = B),
                     state = pg_initial_state(g, clay = 80, primary = 350, B = B))
  hz <- data.frame(top = c(0, 15, 35, 60), bottom = c(15, 35, 60, 100))
  obs <- do.call(rbind, lapply(seq_len(B), function(b) cbind(profile = b, hz)))
  pr <- pg_observe(sim, pg_obs_design(cbind(obs, soc = 1, clay = 1), g))
  obs$soc <- as.numeric(torch::as_array(pr$soc))
  obs$clay <- as.numeric(torch::as_array(pr$clay))
  list(g = g, cov = cov, kw = exp(true_kw), ages = ages, site = site, obs = obs, B = B)
}

test_that("a linear dPL recovers a climate effect and predicts a site", {
  skip_on_cran() # long
  d <- dpl_twin()
  m <- pg_fit_dpl(d$obs, d$g, age = d$ages, site = d$site, covariates = d$cov,
                  learn = "kw", shared = character(), fit_initial = character(),
                  initial = list(clay = 80, primary = 350),
                  forcing = pg_forcing(temp = 10, B = d$B), steps = 20, sigma = 0.05,
                  iter = 200, lr = 0.05)
  expect_s3_class(m, "pg_dpl")
  expect_equal(m$estimates$kw, d$kw, tolerance = 0.03)
  test <- d$obs[d$obs$profile %in% 7:9, ]
  test$profile <- test$profile - 6L
  pd <- pg_predict_dpl(m, test, d$g, age = d$ages[7:9], covariates = d$cov[3, , drop = FALSE],
                       initial_clay = 80, forcing = pg_forcing(temp = 10, B = 3))
  expect_equal(pd$pred_clay, pd$clay, tolerance = 0.01)
})

test_that("site deviations absorb what the covariates do not explain", {
  skip_on_cran() # long
  # the middle site departs from the linear climate trend
  d <- dpl_twin(dev = c(0, 0.6, 0))
  args <- list(obs = d$obs, grid = d$g, age = d$ages, site = d$site, covariates = d$cov,
               learn = "kw", shared = character(), fit_initial = character(),
               initial = list(clay = 80, primary = 350),
               forcing = pg_forcing(temp = 10, B = d$B), steps = 20, sigma = 0.05,
               iter = 250, lr = 0.05)
  m <- do.call(pg_fit_dpl, c(args, list(site_sd = 1)))
  expect_equal(m$estimates$kw, d$kw, tolerance = 0.05)
  expect_equal(dim(m$site_effects), c(3L, 1L))
  expect_gt(m$site_effects$kw[2], 0.2)
  expect_equal(sum(m$site_effects$kw), 0, tolerance = 1e-10)
  m0 <- do.call(pg_fit_dpl, args)
  expect_gt(max(abs(m0$estimates$kw / d$kw - 1)), 0.1)
  # a new site gets the climate trend only, without any site deviation
  test <- d$obs[d$obs$profile == 4L, ]
  test$profile <- 1L
  pd <- pg_predict_dpl(m, test, d$g, age = d$ages[4], covariates = d$cov[2, , drop = FALSE],
                       initial_clay = 80, forcing = pg_forcing(temp = 10, B = 1))
  trend <- exp(m$net$intercept + ((8 - m$centre) / m$scale) * m$net$W[1, 1])
  sim <- pg_simulate(pg_params(B = 1, kw = trend), d$g, years = d$ages[4], steps = 20,
                     forcing = pg_forcing(temp = 10, B = 1),
                     state = pg_initial_state(d$g, clay = 80, primary = 350, B = 1))
  ref <- pg_observe(sim, pg_obs_design(cbind(test[, c("profile", "top", "bottom")], soc = 1, clay = 1), d$g))
  expect_equal(pd$pred_clay, as.numeric(torch::as_array(ref$clay)), tolerance = 1e-8)
  expect_error(do.call(pg_fit_dpl, c(args, list(site_sd = -1))), "positive")
})
test_that("global physics shares rates and a hidden layer runs", {
  d <- dpl_twin()
  args <- list(obs = d$obs, grid = d$g, age = d$ages, site = d$site, covariates = d$cov,
               learn = "kw", shared = "kd", initial = list(clay = 80, primary = 350),
               forcing = pg_forcing(temp = 10, B = d$B), steps = 10, iter = 3)
  m0 <- do.call(pg_fit_dpl, c(args, list(climate = FALSE)))
  expect_length(unique(m0$estimates$kw), 1L)
  expect_null(m0$net$W)
  set.seed(9)
  state <- .Random.seed
  m1 <- do.call(pg_fit_dpl, c(args, list(hidden = 4L)))
  expect_identical(.Random.seed, state) # the user's random numbers go on
  expect_equal(dim(m1$net$W1), c(1L, 4L))
  expect_true(all(is.finite(m1$loss)))
  expect_true(all(c("clay_factor", "primary") %in% names(m1$initial)))
})

test_that("tensors built from R matrices own their memory", {
  x <- sweep(matrix(1:6, 3, 2), 2, c(1, 2))
  t <- dpl_tensor(x)
  rm(x)
  invisible(gc())
  expect_equal(torch::as_array(t), sweep(matrix(1:6, 3, 2), 2, c(1, 2)))
})

test_that("the pooled chronofunction uses age and covariates", {
  ages <- c(1e3, 1e4, 1e5, 1e3, 1e4, 1e5)
  mat <- c(5, 5, 5, 15, 15, 15)
  train <- data.frame(profile = 1:6, top = 0, bottom = 50,
                      clay = exp(1 + 0.3 * log(ages) + 0.05 * mat))
  test <- data.frame(profile = 1, top = 0, bottom = 50)
  p <- chronofunction_pooled_predict(train, ages, data.frame(mat = mat), test, 3e4,
                                     data.frame(mat = 10), "clay")
  expect_equal(p, exp(1 + 0.3 * log(3e4) + 0.05 * 10), tolerance = 1e-8)
})

test_that("a dPL with latent ages moves the ages within their prior", {
  skip_on_cran() # long
  d <- dpl_twin()
  # the prior ages are wrong by a factor of 3 for the oldest profiles
  prior <- d$ages * rep(c(1, 1, 3), 3)
  args <- list(obs = d$obs, grid = d$g, site = d$site, covariates = d$cov,
               learn = "kw", shared = character(), fit_initial = character(),
               initial = list(clay = 80, primary = 350),
               forcing = pg_forcing(temp = 10, B = d$B), steps = 20, sigma = 0.05,
               iter = 150, lr = 0.05)
  m0 <- do.call(pg_fit_dpl, c(args, list(age = prior)))
  expect_equal(m0$age, prior)
  expect_false(m0$fit_age)
  m <- do.call(pg_fit_dpl, c(args, list(age = prior, fit_age = TRUE, age_sd = 1)))
  expect_true(m$fit_age)
  expect_length(m$age, d$B)
  expect_lt(utils::tail(m$loss, 1), utils::tail(m0$loss, 1))
  old <- seq(3, d$B, 3)
  expect_true(all(m$age[old] < prior[old]))
  # a tight prior keeps the ages (to the size of an Adam step, lr = 0.05)
  mt <- do.call(pg_fit_dpl, utils::modifyList(args, list(age = prior, fit_age = TRUE, age_sd = 1e-3, iter = 20)))
  expect_lt(max(abs(log(mt$age / prior))), 0.05)
  expect_gt(max(abs(log(m$age / prior))), 0.2)
  expect_error(do.call(pg_fit_dpl, c(args, list(age = prior, fit_age = TRUE, age_sd = c(1, 2)))), "age_sd")
  # one switch per profile: the held ages stay at their prior exactly, the
  # others move as before
  held <- seq(3, d$B, 3)[-1]
  mh <- do.call(pg_fit_dpl, c(args, list(age = prior, fit_age = !seq_len(d$B) %in% held, age_sd = 1)))
  expect_identical(mh$age[held], prior[held])
  expect_lt(mh$age[3], prior[3])
  expect_error(do.call(pg_fit_dpl, c(args, list(age = prior, fit_age = c(TRUE, FALSE)))), "fit_age")
})

test_that("latent ages tied by group share one shift", {
  skip_on_cran() # long
  d <- dpl_twin()
  old <- seq(3, d$B, 3)
  # the prior of the old group is wrong by a factor of 3, the young profiles
  # are dated
  prior <- d$ages * rep(c(1, 1, 3), 3)
  group <- ifelse(seq_len(d$B) %in% old, "old", NA)
  args <- list(obs = d$obs, grid = d$g, site = d$site, covariates = d$cov, age = prior,
               learn = "kw", shared = character(), fit_initial = character(),
               initial = list(clay = 80, primary = 350),
               forcing = pg_forcing(temp = 10, B = d$B), steps = 20, sigma = 0.05,
               iter = 150, lr = 0.05, fit_age = seq_len(d$B) %in% old, age_sd = 1)
  m <- do.call(pg_fit_dpl, c(args, list(age_group = group)))
  expect_named(m$age_factor, "old")
  expect_equal(m$age[old], prior[old] * m$age_factor[["old"]], tolerance = 1e-6)
  expect_identical(m$age[-old], prior[-old])
  expect_lt(m$age_factor[["old"]], 0.6)
  # one profile per group is one age per profile
  one <- do.call(pg_fit_dpl, c(utils::modifyList(args, list(iter = 20)), list(age_group = seq_len(d$B))))
  free <- do.call(pg_fit_dpl, utils::modifyList(args, list(iter = 20)))
  expect_null(free$age_factor)
  expect_equal(one$age, free$age, tolerance = 1e-6)
  expect_equal(one$loss, free$loss, tolerance = 1e-6)
  expect_error(do.call(pg_fit_dpl, c(args, list(age_group = "old"))), "age_group")
  expect_error(do.call(pg_fit_dpl, c(args, list(age_group = rep(NA, d$B)))), "age_group")
  expect_error(do.call(pg_fit_dpl, c(utils::modifyList(args, list(age_sd = seq_len(d$B))),
                                     list(age_group = group))), "age_sd")
})

test_that("the initial clay of the profiles set to TRUE is estimated", {
  g <- pg_grid(1, 0.1)
  # an old soil keeps no horizon with the clay of its parent material
  ages <- c(2000, 100000, 30000, 1000)
  start <- c(60, 60, 200, 100)
  f <- pg_forcing(temp = 10, B = 4)
  p <- pg_params(kw = 5e-5, B = 4)
  state <- pg_initial_state(g, clay = 100, primary = 300, B = 4)
  state$Cl <- dpl_tensor(matrix(start, 4, g$n))
  sim <- pg_simulate(p, g, years = ages, steps = 20, forcing = f, state = state)
  h <- pg_as_horizons(sim, spc = FALSE)
  obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom, clay = h$clay)
  deepest <- obs[obs$bottom == 100, ]
  expect_gt(deepest$clay[2], 1.5 * start[2])
  cov <- data.frame(temp = c(8, 9, 11, 12))
  fit <- function(iter = 150, ...) {
    pg_fit_dpl(obs, g, age = ages, site = 1:4, covariates = cov, learn = character(), shared = "kw",
               start = pg_params(kw = 5e-5), initial = list(clay = c(100, 100, 100, 100), primary = 300),
               fit_initial = "clay", forcing = f, steps = 20, iter = iter, ...)
  }
  m <- fit(fit_clay = c(TRUE, TRUE, TRUE, FALSE))
  expect_equal(m$clay0[1:3], start[1:3], tolerance = 0.1)
  expect_identical(m$clay0[4], 100) # held: no factor, no covariates
  expect_length(m$net$W_clay, 1)

  # new profiles: from the deepest horizon after its own weathering, and from
  # the covariates without one
  new <- pg_parent_clay(m, deepest[deepest$profile != 4, ], g, age = ages, covariates = cov, forcing = f)
  expect_equal(new[1:3], start[1:3], tolerance = 0.15)
  z <- (cov$temp[4] - m$centre) / m$scale
  expect_equal(new[4], 100 * unname(m$initial$clay_factor * exp(m$net$W_clay * z)), tolerance = 1e-6)
  # the clay given is the clay the profile starts from
  q <- pg_predict_dpl(m, obs, g, age = ages, covariates = cov, initial_clay = m$clay0, forcing = f, vars = "clay")
  expect_lt(sqrt(mean((log(q$pred_clay) - log(obs$clay))^2)), 0.05)

  m0 <- fit(iter = 2)
  expect_null(m0$clay0)
  expect_error(pg_parent_clay(m0, deepest, g, age = ages, covariates = cov, forcing = f), "no latent parent")
  expect_error(fit(iter = 2, fit_clay = c(TRUE, FALSE)), "one per profile")
  expect_error(fit(iter = 2, fit_clay = TRUE, clay_sd = 0), "clay_sd")
})

test_that("pg_fit holds the ages of the profiles set to FALSE", {
  skip_on_cran() # long
  g <- pg_grid(1, 0.1)
  truth <- pg_params(B = 3L, kw = 3e-4)
  ages <- c(2e3, 1e4, 5e4)
  sim <- pg_simulate(truth, g, years = ages, steps = 20,
                     state = pg_initial_state(g, clay = 100, primary = 300, B = 3L))
  obs <- data.frame(profile = 1:3, top = 0, bottom = 30)
  obs$clay <- as.numeric(torch::as_array(pg_observe(sim, pg_obs_design(cbind(obs, clay = 1), g))$clay))
  prior <- ages * c(3, 3, 3)
  f <- pg_fit(obs, g, fit = character(), age = prior, fit_age = c(TRUE, FALSE, TRUE), age_sd = 1,
              start = truth, steps = 20, sigma = 0.05, iter = 60, lr = 0.05)
  expect_identical(f$estimates$age[2], prior[2])
  expect_identical(f$age[2], prior[2])
  expect_gt(abs(log(f$estimates$age[1] / prior[1])), 0.01)
  expect_lt(f$estimates$age[3], prior[3])
})


test_that("parameters fixed per profile reach the simulation", {
  g <- pg_grid(1, 0.1)
  obs <- data.frame(profile = rep(1:2, each = 2), top = c(0, 20, 0, 20), bottom = c(20, 50, 20, 50),
                    soc = 10, clay = 100, bs = 50)
  args <- list(obs = obs, grid = g, age = c(5000, 5000), site = 1:2,
               covariates = data.frame(temp = c(10, 15)), learn = "ks", steps = 10, iter = 2,
               processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"),
               forcing = pg_forcing(temp = c(10, 15), perc = 0.5, B = 2))
  m0 <- do.call(pg_fit_dpl, args)
  m1 <- do.call(pg_fit_dpl, c(args, list(fixed = list(bdep = c(0, 0.05)))))
  p0 <- pg_predict_dpl(m0, obs, g, age = c(5000, 5000), covariates = data.frame(temp = c(10, 15)),
                       initial_clay = 100, forcing = args$forcing, vars = "bs")
  p1 <- pg_predict_dpl(m0, obs, g, age = c(5000, 5000), covariates = data.frame(temp = c(10, 15)),
                       initial_clay = 100, forcing = args$forcing, vars = "bs",
                       fixed = list(bdep = c(0, 0.05)))
  expect_equal(p1$pred_bs[1:2], p0$pred_bs[1:2])
  expect_true(all(p1$pred_bs[3:4] > p0$pred_bs[3:4]))
  expect_false(isTRUE(all.equal(m0$loss, m1$loss)))
  expect_error(do.call(pg_fit_dpl, c(args, list(fixed = list(ks = 0.01)))), "both fixed")
  expect_error(do.call(pg_fit_dpl, c(args, list(fixed = list(nope = 1)))), "Unknown")
  expect_error(do.call(pg_fit_dpl, c(args, list(fixed = list(bdep = c(1, 2, 3))))), "one per profile")
})

test_that("inherited iron oxides start the profiles and iron is fitted", {
  g <- pg_grid(1, 0.1)
  obs <- data.frame(profile = rep(1:2, each = 2), top = c(0, 20, 0, 20), bottom = c(20, 50, 20, 50),
                    soc = 10, clay = 100, iron = c(6, 8, 12, 15))
  procs <- c("carbon", "weathering", "iron_oxides", "illuviation", "bioturbation")
  m <- pg_fit_dpl(obs, g, age = c(5000, 5000), site = 1:2, covariates = data.frame(temp = c(10, 15)),
                  learn = c("ks", "yfe"), steps = 10, iter = 3, processes = procs,
                  initial = list(clay = 100, primary = 300, iron = c(5, 10)),
                  forcing = pg_forcing(temp = c(10, 15), B = 2))
  expect_true(all(is.finite(m$loss)))
  p0 <- pg_predict_dpl(m, obs, g, age = c(5000, 5000), covariates = data.frame(temp = c(10, 15)),
                       initial_clay = 100, forcing = pg_forcing(temp = c(10, 15), B = 2), vars = "iron")
  p1 <- pg_predict_dpl(m, obs, g, age = c(5000, 5000), covariates = data.frame(temp = c(10, 15)),
                       initial_clay = 100, forcing = pg_forcing(temp = c(10, 15), B = 2), vars = "iron",
                       initial_iron = c(5, 10))
  expect_true(all(p1$pred_iron > p0$pred_iron + 4))
  expect_error(pg_predict_dpl(m, obs, g, age = c(5000, 5000), covariates = data.frame(temp = c(10, 15)),
                              initial_clay = 100, vars = "iron", initial_iron = c(-1, 2)), "non-negative")
})

test_that("a fit made before the log scale of kz predicts as it did", {
  d <- dpl_twin()
  m <- pg_fit_dpl(d$obs, d$g, age = d$ages, site = d$site, covariates = d$cov,
                  learn = "kw", shared = "kz", fit_initial = character(),
                  start = pg_params(kz = 0.5), initial = list(clay = 80, primary = 350),
                  forcing = pg_forcing(temp = 10, B = d$B), steps = 20, iter = 2)
  expect_equal(unname(m$transform), c("log", "log"))
  test <- d$obs[d$obs$profile %in% 7:9, ]
  test$profile <- test$profile - 6L
  predict3 <- function(model) {
    pg_predict_dpl(model, test, d$g, age = d$ages[7:9], covariates = d$cov[3, , drop = FALSE],
                   initial_clay = 80, forcing = pg_forcing(temp = 10, B = 3), vars = "soc")$pred_soc
  }
  # the same fit as saved before 2026-12-20: kz stored as it is, no transforms
  old <- m
  old$transform <- NULL
  old$net$shared <- exp(m$net$shared)
  expect_equal(predict3(old), predict3(m), tolerance = 1e-10)
  expect_false(isTRUE(all.equal(predict3(old), predict3(utils::modifyList(old, list(transform = m$transform))))))
})

test_that("the parent material can change with depth", {
  g <- pg_grid(1, 0.1)
  layers <- rbind(rep(c(60, 180), each = 5), rep(c(200, 90), each = 5))
  f <- pg_forcing(temp = 10, B = 2)
  sim <- pg_simulate(pg_params(kw = 1e-4, B = 2), g, years = c(2000, 8000), steps = 20, forcing = f,
                     state = utils::modifyList(pg_initial_state(g, clay = 100, primary = 300, B = 2),
                                               list(Cl = dpl_tensor(layers))))
  hz <- data.frame(top = c(0, 20, 50, 80), bottom = c(20, 50, 80, 100))
  obs <- do.call(rbind, lapply(1:2, function(b) cbind(profile = b, hz)))
  obs$clay <- as.numeric(torch::as_array(pg_observe(sim, pg_obs_design(cbind(obs, clay = 1), g))$clay))
  fit <- function(clay, ...) {
    pg_fit_dpl(obs, g, age = c(2000, 8000), site = 1:2, covariates = data.frame(x = 1:2), learn = character(),
               shared = "kw", climate = FALSE, fit_initial = character(), initial = list(clay = clay, primary = 300),
               forcing = f, steps = 20, iter = 150, ...)
  }
  m <- fit(layers)
  expect_equal(m$estimates$kw[1], 1e-4, tolerance = 0.02)
  predict <- function(clay) {
    pg_predict_dpl(m, obs, g, age = c(2000, 8000), covariates = data.frame(x = 1:2), initial_clay = clay,
                   forcing = f, vars = "clay")$pred_clay
  }
  expect_equal(predict(layers), obs$clay, tolerance = 0.01)
  # one value for the column, as a vector or repeated over the layers
  expect_equal(predict(c(60, 200)), predict(matrix(c(60, 200), 2, g$n)), tolerance = 1e-12)
  expect_error(predict(layers[, -1]), "one column per layer")
  expect_error(predict(-layers), "non-negative")
  expect_error(fit(layers, fit_clay = TRUE), "cannot be combined")
})
