.pg_vars <- c("soc", "clay", "primary", "bs", "ph", "iron", "esp", "d14c", "fine_clay_pct", "weatherable")

# Scale of the errors: log for every variable; log(1 + d14c / 1000), the
# log of the fraction modern (minus the radiocarbon age / 8267 yr), for
# Delta-14C; the log odds for the fine clay, a share of the clay.
obs_scale <- function(v, x) {
  switch(v,
    d14c = torch::torch_log1p(x / 1000),
    fine_clay_pct = torch::torch_log(x) - torch::torch_log(100 - x),
    torch::torch_log(x)
  )
}

# `r` less its mean over each profile, for a variable known up to a factor of
# the profile: the sum of the squares is then that of the residuals with the
# best factor (its likelihood with a flat prior on the log factor). `profile`:
# the profile of each value.
centre_by_profile <- function(r, profile) {
  if (!length(profile)) return(r)
  k <- match(profile, unique(profile))
  M <- matrix(0, max(k), length(k))
  M[cbind(k, seq_along(k))] <- 1 / tabulate(k)[k]
  r - new_tensor(M, dtype = r$dtype, device = r$device)$matmul(r)[k]
}

state_var <- function(state, var) {
  switch(var,
    soc = soc_of(state),
    clay = state$Cl,
    primary = primary_of(state),
    # up to a factor of the profile, see centre_by_profile()
    weatherable = primary_of(state),
    iron = state$Fo,
    stop("Unknown variable: ", var, call. = FALSE)
  )
}

#' Observation design for horizon data
#'
#' Precomputes, for a table of observed horizons, the weights that average
#' the simulated layers over each horizon (see [pg_horizon_weights()]) and
#' the profile each horizon belongs to.
#'
#' @param obs Data frame with columns `profile` (integer, 1 to B), `top` and
#'   `bottom` (cm, as in `aqp`) and one column per observed variable
#'   (`soc`, `clay` or `primary`, kg m-3; `bs`, base saturation, %; `ph`,
#'   pH in water; `iron`, iron of the oxides as Fe, the dithionite-extractable
#'   iron, kg m-3; `esp`, exchangeable sodium, % of the CEC; `d14c`, the
#'   Delta-14C of the organic carbon, per mil; `NA` allowed; values at or
#'   below 0, or for `d14c` at or below -1000, are treated as missing, since
#'   errors are on the log scale, of `1 + d14c / 1000` for `d14c`;
#'   `fine_clay_pct`, fine clay, % of the clay, with errors on the log odds:
#'   values at or above 100 are treated as missing too; `weatherable`, the
#'   weatherable over the resistant grains, a ratio in any unit: only its
#'   changes within a profile are compared with those of the primary
#'   minerals, so that the parent material, a factor of the profile, does not
#'   matter, and a profile with one value says nothing). `bs` and `ph` need
#'   the exchangeable bases of the simulation (processes `"leaching"` or
#'   `"biocycling"`), `iron` its iron oxides (process `"iron_oxides"`), `esp`
#'   its exchangeable sodium (process `"sodium"`), `d14c` its radiocarbon
#'   (process `"radiocarbon"`), `fine_clay_pct` its fine clay (process
#'   `"fine_clay"`).
#' @param grid A [pg_grid()].
#' @param dtype,device Torch dtype and device.
#' @return A list of class `pg_obs_design`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_obs_design.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' obs <- data.frame(profile = c(1, 1, 2), top = c(0, 20, 0), bottom = c(20, 60, 30),
#'                   soc = c(20, 5, 15), clay = c(80, 120, 90))
#' d <- pg_obs_design(obs, g)
#' d$vars
pg_obs_design <- function(obs, grid, dtype = torch::torch_float64(), device = "cpu") {
  stopifnot(all(c("profile", "top", "bottom") %in% names(obs)))
  W <- pg_horizon_weights(grid, obs$top / 100, obs$bottom / 100)
  vars <- intersect(.pg_vars, names(obs))
  values <- lapply(vars, function(v) {
    x <- obs[[v]]
    # errors are on the log scale: a value of 0 or less cannot be compared
    bad <- !is.na(x) & x <= (if (v == "d14c") -1000 else 0)
    if (any(bad)) {
      warning(sum(bad), " value(s) of `", v, "` at or below 0 treated as missing.", call. = FALSE)
      x[bad] <- NA
    }
    over <- v == "fine_clay_pct" & !is.na(x) & x >= 100
    if (any(over)) {
      warning(sum(over), " value(s) of `", v, "` at or above 100 treated as missing.", call. = FALSE)
      x[over] <- NA
    }
    new_tensor(x, dtype = dtype, device = device)
  })
  structure(
    list(
      W = new_tensor(W, dtype = dtype, device = device),
      profile = as.integer(obs$profile),
      n_profiles = max(obs$profile),
      vars = vars,
      values = stats::setNames(values, vars)
    ),
    class = "pg_obs_design"
  )
}

#' Simulated values at observed horizons
#'
#' @param x A `pg_sim` object or a state list.
#' @param design A [pg_obs_design()].
#' @param vars Variables to return.
#' @param params Parameters ([pg_params()]), needed for `bs` and `ph` when `x`
#'   is a state list (a `pg_sim` carries its own).
#' @return A named list of tensors, one value per observed horizon.
#'   Differentiable.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_observe.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(B = 2), g, years = c(1e3, 1e4), steps = 50)
#' obs <- data.frame(profile = c(1, 1, 2), top = c(0, 20, 0), bottom = c(20, 60, 30),
#'                   soc = NA, clay = NA)
#' pg_observe(sim, pg_obs_design(obs, g))
pg_observe <- function(x, design, vars = design$vars, params = NULL) {
  s <- if (inherits(x, "pg_sim")) x$state else x
  if (is.null(params) && inherits(x, "pg_sim")) params <- x$params
  avg <- function(layers) (layers[design$profile, ] * design$W)$sum(dim = 2)
  out <- lapply(vars, function(v) {
    if (v == "esp" && is.null(s$Na)) {
      stop("`esp` needs the exchangeable sodium (`Na`): simulate with \"sodium\".", call. = FALSE)
    }
    if (v %in% c("bs", "ph", "esp")) {
      if (is.null(params)) stop("`params` is required for `", v, "`.", call. = FALSE)
      if (is.null(s$Bx)) stop("`", v, "` needs the exchangeable bases (`Bx`): simulate with ",
                              "\"leaching\" or \"biocycling\".", call. = FALSE)
    }
    if (v == "iron" && is.null(s$Fo)) {
      stop("`iron` needs the iron oxides (`Fo`): simulate with \"iron_oxides\".", call. = FALSE)
    }
    if (v == "d14c" && is.null(s$Rf)) {
      stop("`d14c` needs the radiocarbon (`Rf`, `Rs`): simulate with \"radiocarbon\".", call. = FALSE)
    }
    if (v == "fine_clay_pct" && is.null(s$Fi)) {
      stop("`fine_clay_pct` needs the fine clay (`Fi`): simulate with \"fine_clay\".", call. = FALSE)
    }
    switch(v,
      # fine clay of the horizon over its clay (%)
      fine_clay_pct = avg(s$Fi) / avg(s$Cl)$clamp(min = 1e-12) * 100,
      # base saturation of the horizon: its bases over its CEC (%)
      bs = avg(s$Bx) / avg(pg_cec(s, params))$clamp(min = 1e-12) * 100,
      ph = avg(pg_ph(s, params)),
      # exchangeable sodium percentage of the horizon
      esp = avg(s$Na) / avg(pg_cec(s, params))$clamp(min = 1e-12) * 100,
      # Delta-14C of the carbon of the horizon: its radiocarbon over its carbon
      d14c = (avg(s$Rf + s$Rs + (if (is.null(s$Rd)) 0 else s$Rd) + (if (is.null(s$Ri)) 0 else s$Ri) +
                    (if (is.null(s$Rm)) 0 else s$Rm)) /
                avg(soc_of(s))$clamp(min = 1e-12) - 1) * 1000,
      avg(state_var(s, v))
    )
  })
  stats::setNames(out, vars)
}

# Estimated parameters must start where their unconstrained value is
# finite: above 0 on the log scale, strictly between 0 and 1 on the logit.
check_free_start <- function(raw, nms) {
  ok <- vapply(nms, function(nm) all(is.finite(torch::as_array(raw[[nm]]$detach()))), logical(1))
  if (!all(ok)) {
    stop("Start ", paste(nms[!ok], collapse = ", "), " above 0 (a share below 1): estimated on the ",
         "log or logit scale, ", if (sum(!ok) > 1) "they" else "it", " cannot leave 0 or 1.", call. = FALSE)
  }
  invisible()
}

# Log-scale residuals of simulated vs observed values, NA-masked.
log_residuals <- function(pred, design, sigma) {
  out <- lapply(names(pred), function(v) {
    obs <- design$values[[v]]
    ok <- !torch::torch_isnan(obs)
    r <- (obs_scale(v, pred[[v]][ok]) - obs_scale(v, obs[ok])) / sigma[[v]]
    if (v == "weatherable") centre_by_profile(r, design$profile[as.logical(torch::as_array(ok$cpu()))]) else r
  })
  torch::torch_cat(out)
}

# Expand free and fixed unconstrained parameters to [B] tensors.
assemble_raw <- function(fixed, free, B) {
  out <- fixed
  for (nm in names(free)) {
    x <- free[[nm]]
    out[[nm]] <- if (x$numel() == 1L) x$expand(B) else x
  }
  out
}

#' Fit model parameters to observed profiles
#'
#' Maximum a posteriori estimation by gradient descent (Adam) through the
#' whole simulation. Parameters listed in `fit` are estimated; those also
#' listed in `local` get one value per profile, the others are shared by all
#' profiles. Profile ages are fixed (`fit_age = FALSE`) or estimated, one per
#' profile, around a log-normal prior; `fit_age` may also hold some ages
#' (dated profiles) and estimate the others.
#'
#' Observation errors are Gaussian on the log scale with standard deviation
#' `sigma` (per variable), so `0.1` means about 10 % error. Parameter priors
#' are Gaussian on the unconstrained scale, centred on `start`, with standard
#' deviation `prior_sd` (2 is weak: a factor of `exp(2)` ~ 7).
#'
#' @param obs Observed horizons, see [pg_obs_design()].
#' @param grid A [pg_grid()].
#' @param fit Names of the parameters to estimate.
#' @param local Subset of `fit` estimated separately for each profile.
#' @param age Profile ages (yr), length 1 or B: fixed values, or the prior
#'   median and the starting point when `fit_age = TRUE`.
#' @param fit_age Estimate ages? One value, or one per profile: `FALSE` holds
#'   the age of that profile at `age` exactly.
#' @param age_sd Standard deviation of the log-age prior, length 1 or B. A
#'   tiny value for one profile acts as a dated profile.
#' @param start Starting (and prior centre) parameters, a `pg_params` list
#'   with B profiles. Defaults to the package defaults. An estimated
#'   parameter must start above 0 (a share below 1): parameters are
#'   estimated on the log or logit scale ([pg_param_table()]), so one whose
#'   default of 0 switches a process off (`f_doc`, `c_inh`, `f_min`, ...)
#'   needs a start.
#' @param initial Parent material: named list with `clay` and `primary`
#'   (kg m-3), each of length 1 or B. Fixed values, or the prior median and
#'   starting point of those listed in `fit_initial`.
#' @param fit_initial Parent-material quantities to estimate (`"clay"`,
#'   `"primary"`), shared by all profiles (one parent material per fit), with
#'   a log-normal prior of standard deviation `prior_sd`.
#' @param forcing A [pg_forcing()] list.
#' @param steps Number of time steps of each simulation (time rescaling).
#' @param sigma Log-scale observation error, a named list or a single number.
#' @param prior_sd Prior standard deviation on the unconstrained scale.
#' @param iter,lr Adam iterations and learning rate.
#' @param processes Processes to simulate, see [pg_simulate()].
#' @param verbose Print progress.
#' @return A list of class `pg_fit` with `estimates` (data frame, one row per
#'   profile, physical scale, including estimated parent material), `age`,
#'   the `loss` trace, the final unconstrained `raw` tensors, and `params`
#'   and `initial`, the fitted model inputs ready for [pg_simulate()].
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' # synthetic observations from known parameters, then recover kf and ks
#' g <- pg_grid(1, 0.05)
#' truth <- pg_params(kf = 0.3, ks = 0.003, B = 2)
#' sim <- pg_simulate(truth, g, years = c(500, 5000), steps = 20)
#' h <- pg_as_horizons(sim, spc = FALSE)
#' obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
#'                   soc = h$soc)
#' fit <- pg_fit(obs, g, fit = c("kf", "ks"), age = c(500, 5000), steps = 20, iter = 15,
#'               lr = 0.1, verbose = FALSE)
#' fit
pg_fit <- function(obs, grid, fit, local = character(), age, fit_age = FALSE, age_sd = 1,
                   start = NULL, initial = list(clay = 100, primary = 300),
                   fit_initial = character(), forcing = NULL, steps = 50, sigma = 0.1, prior_sd = 2,
                   iter = 300, lr = 0.05,
                   processes = c("carbon", "weathering", "illuviation", "bioturbation"),
                   verbose = FALSE) {
  design <- pg_obs_design(obs, grid)
  B <- design$n_profiles
  if (is.null(start)) start <- pg_params(B = B)
  if (!all(local %in% fit)) stop("`local` must be a subset of `fit`.", call. = FALSE)
  if (is.numeric(sigma) && length(sigma) == 1L) {
    sigma <- stats::setNames(rep(list(sigma), length(design$vars)), design$vars)
  }

  raw_start <- lapply(pg_unconstrain(start), function(x) x$detach())
  check_free_start(raw_start, fit)
  free <- lapply(stats::setNames(fit, fit), function(nm) {
    x <- raw_start[[nm]]
    x <- if (nm %in% local) x$clone() else x$mean()$reshape(1)
    x$requires_grad_(TRUE)
  })
  prior_centre <- lapply(free, function(x) x$detach()$clone())

  log_age0 <- torch::torch_log(new_tensor(rep_len(age, B)))
  age_sd <- new_tensor(rep_len(age_sd, B))
  latent <- age_mask(fit_age, B)
  log_age <- log_age0$clone()
  if (latent$any) log_age$requires_grad_(TRUE)

  if (!all(fit_initial %in% c("clay", "primary"))) {
    stop("`fit_initial` must be among \"clay\" and \"primary\".", call. = FALSE)
  }
  f64 <- function(x) new_tensor(x)
  log_init0 <- lapply(c(clay = "clay", primary = "primary"), function(v) torch::torch_log(f64(rep_len(initial[[v]], B))))
  log_init <- lapply(names(log_init0), function(v) {
    x <- log_init0[[v]]
    if (v %in% fit_initial) x$mean()$reshape(1)$clone()$requires_grad_(TRUE) else x
  })
  names(log_init) <- names(log_init0)
  make_state <- function() {
    col <- function(v) torch::torch_exp(log_init[[v]])$expand(B)$unsqueeze(2)$expand(c(B, grid$n))
    zero <- torch::torch_zeros(B, grid$n, dtype = torch::torch_float64())
    list(Cf = zero, Cs = zero, P = col("primary"), Cl = col("clay"))
  }

  opt_params <- c(free, if (latent$any) list(log_age), log_init[fit_initial])
  if (!length(opt_params)) iter <- 1L # nothing to estimate: evaluate the loss once
  opt <- if (length(opt_params)) torch::optim_adam(opt_params, lr = lr)
  trace <- numeric(iter)
  for (i in seq_len(iter)) {
    if (!is.null(opt)) opt$zero_grad()
    params <- pg_constrain(assemble_raw(raw_start, free, B))
    la <- latent$log_age(log_age, log_age0)
    sim <- pg_simulate(params, grid, years = torch::torch_exp(la), steps = steps,
                       forcing = forcing, state = make_state(), processes = processes)
    r <- log_residuals(pg_observe(sim, design), design, sigma)
    loss <- (r^2)$sum() * 0.5
    for (v in fit_initial) {
      loss <- loss + (((log_init[[v]] - log_init0[[v]]$mean()) / prior_sd)^2)$sum() * 0.5
    }
    for (nm in names(free)) {
      loss <- loss + (((free[[nm]] - prior_centre[[nm]]) / prior_sd)^2)$sum() * 0.5
    }
    if (latent$any) loss <- loss + (((la - log_age0) / age_sd)^2)$sum() * 0.5
    if (!is.null(opt)) {
      loss$backward()
      opt$step()
    }
    trace[i] <- loss$item()
    if (verbose && (i %% 50 == 0 || i == 1)) message(sprintf("iter %4d  loss %.4f", i, trace[i]))
  }

  final <- lapply(pg_constrain(assemble_raw(raw_start, free, B)), function(x) {
    as.numeric(torch::as_array(x$detach()$cpu()))
  })
  est <- data.frame(row.names = seq_len(B))
  for (nm in fit) est[[nm]] <- final[[nm]]
  age_hat <- as.numeric(torch::as_array(torch::torch_exp(latent$log_age(log_age, log_age0))$detach()$cpu()))
  age_hat[!latent$mask] <- rep_len(age, B)[!latent$mask]
  est$age <- age_hat
  init_hat <- lapply(log_init, function(x) {
    rep_len(as.numeric(torch::as_array(torch::torch_exp(x)$detach()$cpu())), B)
  })
  for (v in fit_initial) est[[paste0("initial_", v)]] <- init_hat[[v]]
  params_hat <- lapply(pg_constrain(assemble_raw(raw_start, free, B)), function(x) x$detach())
  class(params_hat) <- "pg_params"
  structure(
    list(
      estimates = est, age = age_hat, loss = trace, raw = free, fit = fit, local = local,
      params = params_hat, initial = init_hat, steps = steps, processes = processes
    ),
    class = "pg_fit"
  )
}

#' @export
print.pg_fit <- function(x, ...) {
  cat(sprintf("<pg_fit> %d parameter(s), final loss %.4g\n", length(x$fit), utils::tail(x$loss, 1)))
  print(utils::head(x$estimates))
  invisible(x)
}

#' Local identifiability of parameters
#'
#' Computes the Jacobian of the log observations with respect to the
#' unconstrained parameters (shared by all profiles) and, optionally, the log
#' ages (one per profile), at the given parameter values. From it: the Fisher
#' information `J'J / sigma^2`, its eigen-decomposition (eigenvectors with
#' near-zero eigenvalues are non-identifiable combinations), the collinearity
#' index of Brun et al. (2001) and the posterior standard deviations and
#' correlations under a Gaussian prior with standard deviation `prior_sd`.
#'
#' @param params Parameter values, a `pg_params` list with B profiles; the
#'   parameters in `which` must be equal across profiles.
#' @param obs Observed horizons (only `profile`, `top`, `bottom` and the
#'   variable columns' presence are used), see [pg_obs_design()].
#' @param grid A [pg_grid()].
#' @param which Parameters to analyse.
#' @param age Profile ages (yr), length 1 or B.
#' @param include_age Treat log ages as unknowns?
#' @param vars Observed variables.
#' @param sigma Log-scale observation error.
#' @param prior_sd Prior standard deviation on the unconstrained scale
#'   (`Inf` for none).
#' @inheritParams pg_fit
#' @return A list of class `pg_sensitivity`.
#' @references Brun, R., Reichert, P., Kunsch, H. R. (2001). Practical
#'   identifiability analysis of large environmental simulation models.
#'   Water Resources Research 37, 1015-1030.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_sensitivity.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' obs <- data.frame(profile = rep(1:2, each = 3), top = rep(c(0, 20, 50), 2),
#'                   bottom = rep(c(20, 50, 100), 2), soc = 1, clay = 1)
#' s <- pg_sensitivity(pg_params(B = 2), obs, g, which = c("kf", "ks", "I_tot"),
#'                     age = c(1e3, 1e4), steps = 30)
#' s
pg_sensitivity <- function(params, obs, grid, which, age, include_age = TRUE,
                           vars = c("soc", "clay"), sigma = 0.1, prior_sd = Inf,
                           forcing = NULL, steps = 50,
                           processes = c("carbon", "weathering", "illuviation", "bioturbation")) {
  obs <- obs[, c("profile", "top", "bottom")]
  for (v in vars) obs[[v]] <- 1
  design <- pg_obs_design(obs, grid)
  B <- design$n_profiles
  raw <- lapply(pg_unconstrain(params), function(x) x$detach())
  check_free_start(raw, which)
  same <- vapply(raw[which], function(x) all(as.numeric(x) == as.numeric(x[1])), logical(1))
  if (!all(same)) {
    stop("Parameters in `which` must be equal in all profiles: ",
         paste0("`", which[!same], "`", collapse = ", "), ".", call. = FALSE)
  }
  theta <- lapply(stats::setNames(which, which), function(nm) {
    raw[[nm]][1]$reshape(1)$clone()$requires_grad_(TRUE)
  })
  log_age <- torch::torch_log(new_tensor(rep_len(age, B)))
  inputs <- theta
  if (include_age) {
    log_age$requires_grad_(TRUE)
    inputs <- c(inputs, list(log_age = log_age))
  }

  p <- pg_constrain(assemble_raw(raw, theta, B))
  sim <- pg_simulate(p, grid, years = torch::torch_exp(log_age), steps = steps,
                     forcing = forcing, processes = processes)
  pred <- pg_observe(sim, design, vars)
  y <- torch::torch_cat(lapply(names(pred), function(v) {
    r <- obs_scale(v, pred[[v]])
    if (v == "weatherable") centre_by_profile(r, design$profile) else r
  }))

  col_names <- c(which, if (include_age) sprintf("log_age[%d]", seq_len(B)))
  J <- matrix(0, y$numel(), length(col_names), dimnames = list(NULL, col_names))
  for (r in seq_len(y$numel())) {
    g <- torch::autograd_grad(y[r], inputs, retain_graph = TRUE, allow_unused = TRUE)
    row <- unlist(lapply(seq_along(g), function(k) {
      gk <- g[[k]]
      if (gk$numel() == 0L) rep(0, inputs[[k]]$numel()) else as.numeric(torch::as_array(gk))
    }))
    J[r, ] <- row
  }

  fim <- crossprod(J) / sigma^2
  eig <- eigen(fim, symmetric = TRUE)
  rownames(eig$vectors) <- col_names
  norms <- sqrt(colSums(J^2))
  Jn <- sweep(J, 2, ifelse(norms > 0, norms, 1), "/")
  ev_n <- eigen(crossprod(Jn), symmetric = TRUE, only.values = TRUE)$values
  collinearity <- 1 / sqrt(max(min(ev_n), .Machine$double.eps))
  precision <- fim + if (is.finite(prior_sd)) diag(1 / prior_sd^2, ncol(fim)) else 0
  cov <- tryCatch(solve(precision), error = function(e) NULL)
  post_sd <- if (is.null(cov)) rep(NA_real_, ncol(fim)) else sqrt(pmax(diag(cov), 0))
  post_cor <- if (is.null(cov)) NULL else stats::cov2cor(cov)
  dimnames(fim) <- list(col_names, col_names)
  if (!is.null(post_cor)) dimnames(post_cor) <- list(col_names, col_names)

  structure(
    list(
      jacobian = J, fim = fim, eigen = eig, sensitivity = norms / sigma,
      collinearity = collinearity, posterior_sd = stats::setNames(post_sd, col_names),
      posterior_cor = post_cor
    ),
    class = "pg_sensitivity"
  )
}

#' @export
print.pg_sensitivity <- function(x, ...) {
  cat(sprintf("<pg_sensitivity> %d unknowns, collinearity index %.3g\n",
              ncol(x$fim), x$collinearity))
  cat("Smallest eigenvalue of the Fisher information:", signif(min(x$eigen$values), 3), "\n")
  cat("Posterior sd (unconstrained scale):\n")
  print(signif(x$posterior_sd, 3))
  invisible(x)
}

#' Time-scale symmetry direction
#'
#' The direction in unconstrained parameter space along which profiles do
#' not change: the rates of the default processes (`I_tot`, `kf`, `ks`,
#' `D0`, `kw`, `kd`) up by `log(c)`, age down by `log(c)` (see
#' `design/design.md`, section 6.1). The rates of the other processes, such
#' as `kk` of kaolinisation, would have to change too and are not included.
#'
#' @param names Unknowns, as in the columns of `pg_sensitivity()$jacobian`.
#' @return A unit vector named by `names`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_time_symmetry.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' pg_time_symmetry(c("kf", "ks", "lambda", "log_age_1"))
pg_time_symmetry <- function(names) {
  rate <- c("I_tot", "kf", "ks", "D0", "kw", "kd")
  v <- ifelse(names %in% rate, 1, ifelse(grepl("^log_age", names), -1, 0))
  stats::setNames(v / sqrt(sum(v^2)), names)
}

# A switch with one value for all profiles or one per profile, as one per
# profile.
profile_mask <- function(x, B, name) {
  if (!is.logical(x) || anyNA(x) || !length(x) %in% c(1L, B)) {
    stop("`", name, "` must be TRUE or FALSE, one value or one per profile.", call. = FALSE)
  }
  rep_len(x, B)
}

# Which profile ages are latent: `fit_age` is one value or one per profile.
# log_age() gives the log ages of the simulation: the estimated ones where
# latent, exactly the prior elsewhere (no gradient reaches those).
age_mask <- function(fit_age, B) {
  mask <- profile_mask(fit_age, B, "fit_age")
  held <- new_tensor(as.numeric(!mask)) > 0.5
  list(
    any = any(mask), mask = mask,
    log_age = function(log_age, log_age0) {
      if (all(mask) || !any(mask)) log_age else torch::torch_where(held, log_age0, log_age)
    }
  )
}
