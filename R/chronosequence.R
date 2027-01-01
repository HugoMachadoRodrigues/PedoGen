#' Simulate observed horizons with fitted parameters
#'
#' Runs the model with the shared parameters and parent material of a
#' [pg_fit()] result for new profiles, e.g. a profile held out of the fit,
#' and returns simulated values at its observed horizons.
#'
#' @param fit A `pg_fit` object fitted with shared parameters.
#' @param obs Horizons to predict, see [pg_obs_design()]; `profile` indexes
#'   `age`.
#' @param grid A [pg_grid()].
#' @param age Ages of the profiles in `obs` (yr).
#' @param temp,perc Climate of the new profiles (degC, m yr-1).
#' @param vars Variables to predict.
#' @return `obs` with columns `pred_<var>` added. Parameters fitted for each
#'   profile (`local`) do not carry over: those of the first profile of the
#'   fit are used, with a warning.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_predict_fit.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' truth <- pg_params(kf = 0.3, ks = 0.003, B = 2)
#' sim <- pg_simulate(truth, g, years = c(500, 5000), steps = 20)
#' h <- pg_as_horizons(sim, spc = FALSE)
#' obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
#'                   soc = h$soc)
#' fit <- pg_fit(obs, g, fit = "ks", age = c(500, 5000), steps = 20, iter = 10, verbose = FALSE)
#' new <- data.frame(profile = 1, top = c(0, 20), bottom = c(20, 50), soc = NA)
#' pg_predict_fit(fit, new, g, age = 2000, vars = "soc")
pg_predict_fit <- function(fit, obs, grid, age, temp = 15, perc = 0.3,
                           vars = c("soc", "clay")) {
  B <- length(age)
  varies <- function(x) x$numel() > 1L && !isTRUE(as.logical(torch::torch_allclose(x, x[1]$expand_as(x))))
  own <- names(Filter(varies, fit$params))
  if (length(own)) {
    warning("The fit has values of ", paste0("`", own, "`", collapse = ", "),
            " for each profile; those of its first profile are used.", call. = FALSE)
  }
  first <- function(x) x[1]$item()
  params <- do.call(pg_params, c(lapply(fit$params, first), list(B = B)))
  init <- lapply(fit$initial, function(x) x[1])
  state <- pg_initial_state(grid, clay = init$clay, primary = init$primary, B = B)
  sim <- pg_simulate(params, grid, years = age, steps = fit$steps,
                     forcing = pg_forcing(temp = temp, perc = perc, B = B),
                     state = state, processes = fit$processes)
  probe <- obs[, c("profile", "top", "bottom")]
  for (v in vars) probe[[v]] <- 1
  pred <- pg_observe(sim, pg_obs_design(probe, grid), vars)
  for (v in vars) obs[[paste0("pred_", v)]] <- as.numeric(torch::as_array(pred[[v]]$detach()))
  obs
}

# Classical chronofunction: for each held-out horizon, regress the log value
# of the training profiles at the horizon mid-depth on log age.
chronofunction_predict <- function(train, ages_train, test, age_test, var) {
  mid <- (test$top + test$bottom) / 2
  vapply(mid, function(z) {
    vals <- vapply(seq_along(ages_train), function(b) {
      h <- train[train$profile == b & train$top <= z & train$bottom > z, var]
      if (length(h) && !is.na(h[1]) && h[1] > 0) h[1] else NA_real_
    }, numeric(1))
    ok <- !is.na(vals)
    if (sum(ok) < 2) return(if (sum(ok) == 1) vals[ok] else NA_real_)
    fit <- stats::lm(log(vals[ok]) ~ log(ages_train[ok]))
    exp(sum(stats::coef(fit) * c(1, log(age_test))))
  }, numeric(1))
}

#' Leave-one-profile-out validation on a chronosequence
#'
#' For each profile: fit shared parameters (and parent material) to the
#' other profiles with their known ages, predict the held-out profile at its
#' age, and compare with the classical chronofunction (per-depth regression
#' of log property on log age across the training profiles).
#'
#' @param obs Observed horizons of the chronosequence, see [pg_obs_design()].
#' @param ages Profile ages (yr), indexed by `obs$profile`.
#' @param grid A [pg_grid()].
#' @param temp,perc Climate of the chronosequence (degC, m yr-1).
#' @param vars Variables to evaluate.
#' @param ... Passed to [pg_fit()] (`fit`, `initial`, `fit_initial`,
#'   `steps`, `iter`, ...).
#' @return A data frame with one row per held-out profile and variable:
#'   root mean squared log error of the model and of the chronofunction. A
#'   horizon at a depth where no other profile has a value is left out of
#'   the error of the chronofunction only.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_cv_chronosequence.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' \donttest{
#' g <- pg_grid(1, 0.1)
#' ages <- c(500, 2000, 8000)
#' sim <- pg_simulate(pg_params(B = 3), g, years = ages, steps = 30)
#' h <- pg_as_horizons(sim, spc = FALSE)
#' obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
#'                   soc = h$soc)
#' pg_cv_chronosequence(obs, ages, g, vars = "soc", fit = "ks", steps = 30, iter = 10,
#'                      verbose = FALSE)
#' }
pg_cv_chronosequence <- function(obs, ages, grid, temp = 15, perc = 0.3,
                                 vars = c("soc", "clay"), ...) {
  B <- length(ages)
  rows <- list()
  for (k in seq_len(B)) {
    keep <- setdiff(seq_len(B), k)
    train <- obs[obs$profile %in% keep, ]
    train$profile <- match(train$profile, keep)
    fit <- pg_fit(train, grid, age = ages[keep],
                  forcing = pg_forcing(temp = temp, perc = perc, B = length(keep)), ...)
    test <- obs[obs$profile == k, ]
    test$profile <- 1L
    pred <- pg_predict_fit(fit, test, grid, age = ages[k], temp = temp, perc = perc, vars = vars)
    for (v in vars) {
      ok <- !is.na(test[[v]]) & test[[v]] > 0
      base <- chronofunction_predict(train, ages[keep], test, ages[k], v)
      rmsle <- function(p) sqrt(mean((log(p[ok]) - log(test[[v]][ok]))^2, na.rm = TRUE))
      rows[[length(rows) + 1L]] <- data.frame(
        profile = k, age = ages[k], var = v, n = sum(ok),
        rmsle_model = rmsle(pred[[paste0("pred_", v)]]),
        rmsle_chronofunction = rmsle(base)
      )
    }
  }
  do.call(rbind, rows)
}
