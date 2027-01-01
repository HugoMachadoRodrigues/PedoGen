#' Learn rates from soil-forming factors across sites (dPL)
#'
#' Differentiable parameter learning: instead of one parameter set per site,
#' the unconstrained value of each parameter in `learn` is a function of
#' site covariates (e.g. climate),
#' `theta_k(site) = theta_k0 + g_k(x_site)`, where `g` is linear
#' (`hidden = 0`) or a one-hidden-layer tanh network (`hidden > 0`). The
#' function is fitted jointly to all profiles of all sites by gradient
#' descent through the simulator. Parameters in `shared` take one value for
#' all sites. With `climate = FALSE` the learned parameters are shared too
#' (no covariate effect): the "global physics" baseline, in which climate
#' acts only through `forcing`.
#'
#' Hierarchical prior: with `site_sd`, each site also gets its own
#' deviation, `theta_k(site) = theta_k0 + g_k(x_site) + u_k(site)`, with
#' `u_k ~ N(0, site_sd_k^2)`, constrained to sum to zero over sites so that
#' the intercept carries the mean across sites. The deviations absorb site differences that
#' the covariates do not explain (parent material, stratification), so that
#' `g` only has to carry the trend shared across sites. A new site has no
#' deviation (its prior mean, 0) in [pg_predict_dpl()].
#'
#' Parent material: the initial clay of each profile is `initial$clay`
#' (e.g. measured in a young profile of its site) times a global factor;
#' the initial primary-mineral content is global. Both are estimated when
#' listed in `fit_initial`.
#'
#' Latent parent material: the deepest horizon of an old soil has gained clay
#' of its own, so it is no measure of the clay the soil started from, and a
#' soil that starts from it looks young. With `fit_clay = TRUE` the initial
#' clay of each profile is estimated with the rates: its logarithm is that
#' of `initial$clay` times the global factor, plus a linear function of the
#' covariates (weights with prior sd `weight_sd`), plus a deviation of the
#' profile with prior sd `clay_sd`. The horizons of the profile inform it
#' through the simulation, after their own weathering. With one value of
#' `fit_clay` per profile, those set to `FALSE` (the soils of a
#' chronosequence, whose youngest member shows the parent material) start
#' from `initial$clay` exactly. A new profile is predicted from the clay
#' that [pg_parent_clay()] estimates for it.
#'
#' Latent age: with `fit_age = TRUE` the age of each profile is estimated
#' with the rates, with a Gaussian prior on its logarithm centred on `age`
#' (sd `age_sd`), as in [pg_fit()]. Rates and time trade off (design.md,
#' section 6.1), so the prior sets the time scale: a profile whose age is
#' known to a factor of two has `age_sd` = 0.7. With one value of `fit_age`
#' per profile, the ages of the profiles set to `FALSE` (dated, or held at
#' their prior so that one kind of observation does not move them) stay at
#' `age` exactly, and the others are estimated.
#'
#' Ages tied by group: with many undated profiles, an age for each can fit
#' what the model gets wrong in that profile, and the dated profiles do not
#' hold them. With `age_group` (e.g. the landform that gave the prior), the
#' latent ages of a group move together: the log age of a profile is that of
#' `age` plus the shift of its group, whose prior is centred on 0 with sd
#' `age_sd`. The ratios of the ages within a group stay those of `age`. A
#' new profile of the group is predicted at its prior age times the
#' `age_factor` of the group.
#'
#' @param obs Observed horizons of all sites, see [pg_obs_design()];
#'   `profile` runs from 1 to B over all sites.
#' @param grid A [pg_grid()].
#' @param age Profile ages (yr), length B.
#' @param site Site of each profile, integer 1 to S, length B.
#' @param covariates Numeric matrix or data frame of site covariates, one
#'   row per site (S rows). Columns are standardised internally.
#' @param learn Parameters predicted from covariates.
#' @param shared Parameters estimated with one value for all sites.
#' @param hidden Hidden units of `g`; 0 for a linear function.
#' @param climate Use covariates? `FALSE` gives the global-physics baseline.
#' @param initial Parent material: `clay` (length 1 or B; or, for a layered
#'   sediment, a matrix with one row per profile and one column per layer of
#'   `grid`, not with `fit_clay`) and `primary` (length 1), kg m-3, and
#'   optionally `iron` (length 1 or B), the iron oxides inherited from it
#'   (as Fe, kg m-3; not fitted).
#' @param weight_sd Prior standard deviation of the weights of `g` (on the
#'   unconstrained parameter scale per standardised covariate unit).
#' @param site_sd Prior standard deviation of the site deviations (on the
#'   unconstrained scale), one value or one per `learn` parameter. `NULL`
#'   (default) fits no site deviations.
#' @param fit_age Estimate the age of each profile (latent age)? One value,
#'   or one per profile: `FALSE` holds the age of that profile at `age`.
#' @param age_sd Prior standard deviation of the log age, one value or one
#'   per profile (with `fit_age`). With `age_group`, that of the shift of
#'   the group: the same for all latent profiles of a group.
#' @param age_group Group of each profile (length B) whose latent ages share
#'   one shift. `NULL` (default) estimates one age per profile. Groups of
#'   the profiles with `fit_age = FALSE` are not used and may be `NA`.
#' @param fit_clay Estimate the initial clay of each profile (latent parent
#'   material)? One value, or one per profile: `FALSE` starts that profile
#'   from `initial$clay`. `FALSE` for all (default) uses `initial$clay` times
#'   the global factor.
#' @param clay_sd Prior standard deviation of the log initial clay of a
#'   profile around the value given by the covariates (with `fit_clay`).
#' @param seed Seed for the initial weights of a hidden layer (the random
#'   state is restored afterwards).
#' @param fixed Parameters known for each profile, neither learned nor
#'   shared: a named list of values on the physical scale, one value or one
#'   per profile (e.g. the atmospheric deposition `bdep` from the rainfall
#'   and the distance to the coast, [pg_deposition()]).
#' @inheritParams pg_fit
#' @return A list of class `pg_dpl` with the fitted function (`intercept`,
#'   `weights`, covariate `centre` and `scale`), `shared` values,
#'   parent-material factors, per-site parameter `estimates` (physical
#'   scale), the profile ages (`age`; estimated with `fit_age`), with
#'   `age_group` the factor on the prior ages of each group (`age_factor`,
#'   named), with `fit_clay` the initial clay of each profile (`clay0`, kg
#'   m-3), the `loss` trace and the settings needed by [pg_predict_dpl()], among them the
#'   `transform` of each estimated parameter (a fit saved before it was
#'   recorded is read with the transforms of its time).
#' @references Tsai, W.-P., Feng, D., Pan, M., et al. (2021). From
#'   calibration to parameter learning: harnessing the scaling effects of
#'   big data in geoscientific modeling. Nature Communications 12, 5988.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_fit_dpl.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' # two sites with different temperature; learn ks from temperature
#' g <- pg_grid(1, 0.1)
#' ages <- c(2000, 2000)
#' truth <- pg_params(ks = c(0.004, 0.001), B = 2)
#' sim <- pg_simulate(truth, g, years = ages, steps = 20,
#'                    forcing = pg_forcing(temp = c(20, 5), B = 2))
#' h <- pg_as_horizons(sim, spc = FALSE)
#' obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
#'                   soc = h$soc)
#' m <- pg_fit_dpl(obs, g, age = ages, site = 1:2, covariates = data.frame(temp = c(20, 5)),
#'                 learn = "ks", forcing = pg_forcing(temp = c(20, 5), B = 2), steps = 20,
#'                 iter = 10, verbose = FALSE)
#' m
pg_fit_dpl <- function(obs, grid, age, site, covariates,
                       learn = c("ks", "kw", "kd", "D0"),
                       shared = c("lambda", "zb", "phi"),
                       hidden = 0L, climate = TRUE,
                       initial = list(clay = 100, primary = 300),
                       fit_initial = c("clay", "primary"),
                       forcing = NULL, start = NULL, steps = 50, sigma = 0.1,
                       prior_sd = 2, weight_sd = 1, site_sd = NULL, iter = 300, lr = 0.05,
                       processes = c("carbon", "weathering", "illuviation", "bioturbation"),
                       fit_age = FALSE, age_sd = 1, age_group = NULL,
                       fit_clay = FALSE, clay_sd = 1, seed = 1L, fixed = NULL,
                       verbose = FALSE) {
  design <- pg_obs_design(obs, grid)
  B <- design$n_profiles
  dpl_check_fixed(fixed, learn, shared, B)
  if (length(age) != B || length(site) != B) {
    stop("`age` and `site` must have one value per profile.", call. = FALSE)
  }
  if (!length(age_sd) %in% c(1L, B) || any(!is.finite(age_sd) | age_sd <= 0)) {
    stop("`age_sd` must be positive, one value or one per profile.", call. = FALSE)
  }
  if (!is.numeric(clay_sd) || length(clay_sd) != 1L || !is.finite(clay_sd) || clay_sd <= 0) {
    stop("`clay_sd` must be one positive value.", call. = FALSE)
  }
  if (length(intersect(learn, shared))) stop("`learn` and `shared` must not overlap.", call. = FALSE)
  if (!all(fit_initial %in% c("clay", "primary"))) {
    stop("`fit_initial` must be among \"clay\" and \"primary\".", call. = FALSE)
  }
  if (is.null(start)) start <- pg_params(B = 1L)
  if (is.numeric(sigma) && length(sigma) == 1L) {
    sigma <- stats::setNames(rep(list(sigma), length(design$vars)), design$vars)
  }
  X <- as.matrix(covariates)
  centre <- colMeans(X)
  scale <- apply(X, 2, stats::sd)
  scale[!is.finite(scale) | scale == 0] <- 1

  S <- nrow(X)
  if (any(site < 1 | site > S)) stop("`site` must index the rows of `covariates`.", call. = FALSE)
  net <- dpl_init(start, learn, shared, ncol(X), hidden, climate, initial, seed)
  if (!is.null(site_sd)) {
    if (!length(learn)) stop("`site_sd` needs parameters in `learn`.", call. = FALSE)
    if (!length(site_sd) %in% c(1L, length(learn)) || any(site_sd <= 0)) {
      stop("`site_sd` must be positive, one value or one per `learn` parameter.", call. = FALSE)
    }
    if (!is.null(names(site_sd))) site_sd <- site_sd[learn]
    site_sd <- rep_len(as.numeric(site_sd), length(learn))
    net$U <- dpl_tensor(matrix(0, S, length(learn)))
  }
  parent <- profile_mask(fit_clay, B, "fit_clay")
  if (any(parent) && is.matrix(initial$clay)) {
    stop("`initial$clay` by layer cannot be combined with `fit_clay`.", call. = FALSE)
  }
  if (any(parent) && climate) net$W_clay <- dpl_tensor(numeric(ncol(X)))
  prior <- lapply(net, function(x) x$detach()$clone())
  Xt <- dpl_tensor(sweep(sweep(X, 2, centre), 2, scale, "/"))
  site_idx <- as.integer(site)
  log_age0 <- torch::torch_log(dpl_tensor(age))
  latent <- age_mask(fit_age, B)
  tie <- if (latent$any) dpl_age_tie(age_group, latent$mask, rep_len(age_sd, B))
  age_sd_t <- dpl_tensor(if (is.null(tie)) rep_len(age_sd, B) else tie$sd)
  # the estimated log ages, or the shift of each group
  log_age <- if (is.null(tie)) log_age0$clone() else dpl_tensor(numeric(length(tie$sd)))
  log_ages <- function() {
    latent$log_age(if (is.null(tie)) log_age else log_age0 + log_age$index_select(1, tie$index), log_age0)
  }
  clay_obs <- dpl_start_clay(initial$clay, B, grid)
  parent_t <- dpl_tensor(as.numeric(parent))
  clay_dev <- dpl_tensor(numeric(B)) # deviation of the log initial clay
  start_clay <- function() {
    if (!any(parent)) return(clay_obs * torch::torch_exp(net$log_clay))
    clay_obs * torch::torch_exp(parent_t * (dpl_clay_mean(net, Xt[site_idx, , drop = FALSE]) + clay_dev))
  }
  iron0 <- dpl_iron(initial$iron, B)
  free <- c(
    net[c("intercept", "shared")],
    if (climate) net[intersect(c("W", "W1", "b1", "W2"), names(net))],
    net[paste0("log_", fit_initial)],
    net["U"],
    net["W_clay"],
    if (any(parent)) list(clay_dev = clay_dev),
    if (latent$any) list(log_age = log_age)
  )
  free <- free[!vapply(free, function(x) is.null(x) || x$numel() == 0, logical(1))]
  for (x in free) x$requires_grad_(TRUE)

  opt <- torch::optim_adam(free, lr = lr)
  trace <- numeric(iter)
  for (i in seq_len(iter)) {
    opt$zero_grad()
    U <- dpl_centre(net$U)
    params <- dpl_fix(dpl_params(net, start, learn, shared, Xt, site_idx, climate, U), fixed, B)
    state <- dpl_state(net, start_clay(), grid, B, iron0)
    la <- log_ages()
    sim <- pg_simulate(params, grid, years = torch::torch_exp(la), steps = steps, forcing = forcing,
                       state = state, processes = processes)
    r <- log_residuals(pg_observe(sim, design), design, sigma)
    loss <- (r^2)$sum() * 0.5
    if (latent$any) {
      shift <- if (is.null(tie)) la - log_age0 else log_age
      loss <- loss + ((shift / age_sd_t)^2)$sum() * 0.5
    }
    for (nm in c("intercept", "shared", "log_clay", "log_primary")) {
      if (!is.null(net[[nm]]) && net[[nm]]$numel() > 0) {
        loss <- loss + (((net[[nm]] - prior[[nm]]) / prior_sd)^2)$sum() * 0.5
      }
    }
    if (!is.null(net$U)) {
      sd_t <- dpl_tensor(site_sd)$unsqueeze(1)
      loss <- loss + ((U / sd_t)^2)$sum() * 0.5
    }
    if (any(parent)) loss <- loss + ((parent_t * clay_dev / clay_sd)^2)$sum() * 0.5
    if (climate) {
      for (nm in intersect(c("W", "W1", "W2", "W_clay"), names(net))) {
        loss <- loss + ((net[[nm]] / weight_sd)^2)$sum() * 0.5
      }
    }
    loss$backward()
    opt$step()
    trace[i] <- loss$item()
    if (verbose && (i %% 50 == 0 || i == 1)) message(sprintf("iter %4d  loss %.4f", i, trace[i]))
  }

  if (!is.null(net$U)) net$U <- dpl_centre(net$U)$detach()
  values <- lapply(net, function(x) torch::as_array(x$detach()$cpu()))
  age_hat <- as.numeric(torch::as_array(torch::torch_exp(log_ages())$detach()$cpu()))
  age_hat[!latent$mask] <- age[!latent$mask]
  model <- structure(
    list(
      net = values, learn = learn, shared = shared, hidden = hidden, climate = climate,
      site_sd = site_sd,
      centre = centre, scale = scale, start = lapply(start, function(x) x$item()),
      steps = steps, processes = processes, loss = trace,
      transform = fit_transforms(c(learn, shared)),
      age = age_hat, fit_age = fit_age
    ),
    class = "pg_dpl"
  )
  if (!is.null(tie)) {
    model$age_factor <- stats::setNames(exp(as.numeric(torch::as_array(log_age$detach()$cpu()))), tie$groups)
  }
  if (any(parent)) {
    model$clay0 <- as.numeric(torch::as_array(start_clay()$detach()$cpu()))
    model$clay0[!parent] <- rep_len(initial$clay, B)[!parent]
    model$fit_clay <- fit_clay
    model$clay_sd <- clay_sd
    model$clay_reference <- exp(mean(log(rep_len(initial$clay, B)[parent])))
  }
  site_params <- dpl_params(net, start, learn, shared, Xt, seq_len(S), climate, net$U)
  est <- data.frame(site = seq_len(S), X, check.names = FALSE)
  for (nm in c(learn, shared)) est[[nm]] <- as.numeric(torch::as_array(site_params[[nm]]$detach()))
  model$estimates <- est
  if (!is.null(net$U)) {
    model$site_effects <- stats::setNames(as.data.frame(values$U), learn)
  }
  model$initial <- list(
    clay_factor = exp(values$log_clay),
    primary = exp(values$log_primary)
  )
  model
}

#' Predict profiles at new sites with a fitted dPL model
#'
#' The network of the fit gives each site its parameters from its covariates,
#' and the profiles are simulated to their ages with them.
#'
#' The exchangeable sodium (`esp`) predicted for a new site is not to be used
#' to tell sodic soils from others under the same rain. On 1003 pedons of
#' California, Oregon and Washington left out of the fits it did no better
#' than chance between neighbours, and added nothing to a prediction from the
#' rain alone (`design/m5-regional-results.md`, section 47).
#'
#' @param model A [pg_fit_dpl()] result.
#' @param obs Horizons to predict, see [pg_obs_design()]; `profile` indexes
#'   `age`.
#' @param grid A [pg_grid()].
#' @param age Profile ages (yr).
#' @param covariates Covariates of each profile's site: a matrix or data
#'   frame with one row per profile, columns as in the fit.
#' @param initial_clay Parent-material clay of each profile (kg m-3), before
#'   the fitted factor: one value or one per profile, or a matrix with one
#'   row per profile and one column per layer of `grid` for parent material
#'   that changes with depth (a layered sediment). For a fit with
#'   `fit_clay`, the clay each profile starts from, with no factor: known,
#'   or from [pg_parent_clay()].
#' @param forcing A [pg_forcing()] list for the profiles.
#' @param vars Variables to predict.
#' @param fixed Parameters known for each profile, as in [pg_fit_dpl()]; the
#'   carbon input `I_tot` from [pg_topsoil_input()] where a topsoil was
#'   sampled, with `n_min = 1` for a clay whose carbon follows it (`I_ref` is
#'   then the input of the fit unless given).
#' @param initial_iron Iron oxides inherited from the parent material of each
#'   profile (as Fe, kg m-3), as `initial$iron` in [pg_fit_dpl()]; `NULL`
#'   for none.
#' @return `obs` with columns `pred_<var>` added.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_predict_dpl.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' ages <- c(2000, 2000)
#' truth <- pg_params(ks = c(0.004, 0.001), B = 2)
#' sim <- pg_simulate(truth, g, years = ages, steps = 20,
#'                    forcing = pg_forcing(temp = c(20, 5), B = 2))
#' h <- pg_as_horizons(sim, spc = FALSE)
#' obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top, bottom = h$bottom,
#'                   soc = h$soc)
#' m <- pg_fit_dpl(obs, g, age = ages, site = 1:2, covariates = data.frame(temp = c(20, 5)),
#'                 learn = "ks", forcing = pg_forcing(temp = c(20, 5), B = 2), steps = 20,
#'                 iter = 10, verbose = FALSE)
#' new <- data.frame(profile = 1, top = c(0, 20), bottom = c(20, 50), soc = NA)
#' pg_predict_dpl(m, new, g, age = 2000, covariates = data.frame(temp = 12),
#'                initial_clay = 100, forcing = pg_forcing(temp = 12), vars = "soc")
pg_predict_dpl <- function(model, obs, grid, age, covariates, initial_clay, forcing = NULL,
                           vars = c("soc", "clay"), fixed = NULL, initial_iron = NULL) {
  B <- length(age)
  dpl_check_fixed(fixed, model$learn, model$shared, B)
  # the capacity of the clay is that of the fit at the input of the fit
  if (!is.null(fixed$n_min) && is.null(fixed$I_ref) && !any(c("I_tot", "I_ref") %in% c(model$learn, model$shared))) {
    fixed$I_ref <- model$start$I_tot
  }
  X <- as.matrix(covariates)
  if (nrow(X) == 1L && B > 1L) X <- X[rep(1L, B), , drop = FALSE]
  Xt <- dpl_tensor(sweep(sweep(X, 2, model$centre), 2, model$scale, "/"))
  net <- lapply(model$net[setdiff(names(model$net), "U")], dpl_tensor)
  start <- do.call(pg_params, c(model$start, list(B = 1L)))
  tr <- fit_transforms(c(model$learn, model$shared), model$transform, legacy = TRUE)
  params <- dpl_fix(dpl_params(net, start, model$learn, model$shared, Xt, seq_len(B), model$climate,
                               transform = tr),
                    fixed, B)
  clay <- dpl_start_clay(initial_clay, B, grid)
  if (is.null(model$clay0)) clay <- clay * torch::torch_exp(net$log_clay)
  state <- dpl_state(net, clay, grid, B, dpl_iron(initial_iron, B))
  sim <- pg_simulate(params, grid, years = dpl_tensor(age), steps = model$steps,
                     forcing = forcing, state = state, processes = model$processes)
  probe <- obs[, c("profile", "top", "bottom")]
  for (v in vars) probe[[v]] <- 1
  pred <- pg_observe(sim, pg_obs_design(probe, grid), vars)
  for (v in vars) obs[[paste0("pred_", v)]] <- as.numeric(torch::as_array(pred[[v]]$detach()))
  obs
}

#' Clay of the parent material of new profiles
#'
#' For a [pg_fit_dpl()] fit with latent parent material (`fit_clay`), the
#' clay a new profile started from: the most probable value given its
#' covariates (the prior, with sd `clay_sd` of the log) and the clay of some
#' of its horizons, which the simulation weathers and moves for the age of
#' the profile. With the deepest horizon alone, the rest of the profile stays
#' a prediction. The estimate is by Gauss-Newton steps, one value per
#' profile.
#'
#' @inheritParams pg_predict_dpl
#' @param obs Horizons that inform the estimate, with `clay` (kg m-3);
#'   `profile` indexes `age`. A profile without clay gets the value of its
#'   covariates.
#' @param sigma Standard deviation of the log clay of a horizon around the
#'   simulated one. It says how closely the start follows the horizons given.
#'   The fit informs the start of its own profiles with all their horizons; a
#'   single horizon is a poorer witness, and a larger value (0.5 on the
#'   regional KSSL fits) predicts the rest of the profile better. Choose it on
#'   the training profiles.
#' @param reference The `initial$clay` of the fit (kg m-3). `NULL`: the
#'   geometric mean of its latent profiles.
#' @param iter Steps.
#' @return The initial clay of each profile (kg m-3), for `initial_clay` of
#'   [pg_predict_dpl()].
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_parent_clay.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' ages <- c(2000, 20000)
#' cov <- data.frame(temp = c(20, 5))
#' f <- pg_forcing(temp = cov$temp, B = 2)
#' sim <- pg_simulate(pg_params(B = 2), g, years = ages, steps = 20, forcing = f)
#' h <- pg_as_horizons(sim, spc = FALSE)
#' obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top,
#'                   bottom = h$bottom, clay = h$clay)
#' m <- pg_fit_dpl(obs, g, age = ages, site = 1:2, covariates = cov, learn = "kw", forcing = f,
#'                 fit_clay = TRUE, steps = 20, iter = 10)
#' deepest <- obs[obs$bottom == 100, ]
#' pg_parent_clay(m, deepest, g, age = ages, covariates = cov, forcing = f)
pg_parent_clay <- function(model, obs, grid, age, covariates, forcing = NULL, fixed = NULL,
                           sigma = 0.15, reference = NULL, iter = 10) {
  if (is.null(model$clay0)) stop("`model` has no latent parent material (`fit_clay`).", call. = FALSE)
  B <- length(age)
  X <- as.matrix(covariates)
  if (nrow(X) == 1L && B > 1L) X <- X[rep(1L, B), , drop = FALSE]
  Xt <- dpl_tensor(sweep(sweep(X, 2, model$centre), 2, model$scale, "/"))
  net <- lapply(model$net[intersect(c("log_clay", "W_clay"), names(model$net))], dpl_tensor)
  if (is.null(reference)) reference <- model$clay_reference
  prior <- log(reference) + as.numeric(torch::as_array(dpl_clay_mean(net, Xt)$cpu()))
  obs <- obs[!is.na(obs$clay) & obs$clay > 0, ]
  if (!nrow(obs)) return(exp(prior))
  # log misfit of each horizon at the log initial clay `y`
  miss <- function(y) {
    p <- pg_predict_dpl(model, obs, grid, age = age, covariates = X, initial_clay = exp(y), forcing = forcing,
                        vars = "clay", fixed = fixed)$pred_clay
    log(p) - log(obs$clay)
  }
  exp(dpl_profile_value(miss, prior, model$clay_sd, sigma, obs$profile, iter))
}

#' Carbon input of new profiles from their measured carbon
#'
#' The regional factors of a [pg_fit_dpl()] fit do not tell all of the carbon
#' of a soil: much of what they miss is common to the whole profile, as an
#' input that differs from soil to soil would make it. Given the carbon of some
#' horizons of a profile, a topsoil sample as a rule, this is the most probable
#' carbon input of the profile, with which [pg_predict_dpl()] predicts the
#' horizons below.
#'
#' The input has a log-normal prior around that of the fit, with sd `input_sd`,
#' and each horizon a log-normal error `sigma`. With `n` horizons, about
#' `input_sd^2 / (input_sd^2 + sigma^2 / n)` of their mean error is given to the
#' input and the rest is taken as noise. The estimate is by Gauss-Newton steps,
#' one value per profile. An input is the simplest reading of such an error and
#' not a measurement of it: the bulk density or the laboratory can also raise
#' the carbon of a whole profile.
#'
#' Only the lowest horizon with carbon of each profile is used
#' (`horizons = "lowest"`): it is the nearest to the horizons to be predicted
#' and tells more of them than those above it. On KSSL pedons left out of the
#' regional fits this gave a smaller error below the sample than all horizons
#' with the same weight, for samples down to 30 and to 60 cm. The horizons above
#' the lowest are then simulated with a larger error: keep their measured
#' carbon, or use `horizons = "all"` for an input that suits the whole sample.
#'
#' Where the fit has carbon held by the clay (`f_min`), its capacity came from
#' soils that were all given one input, and a full clay takes up nothing of a
#' larger one: the subsoil then follows the topsoil too little. With
#' `fixed = list(n_min = 1)`, here and in [pg_predict_dpl()], the capacity
#' follows the input of the profile.
#'
#' @inheritParams pg_predict_dpl
#' @param obs Horizons that inform the estimate, with `soc` (kg m-3);
#'   `profile` indexes `age`. A profile without carbon keeps the input of the
#'   fit.
#' @param horizons Which of the horizons of `obs` with carbon inform the input:
#'   the `"lowest"` of each profile, or `"all"` of them with the same weight.
#' @param fixed Parameters known for each profile, as in [pg_fit_dpl()]. An
#'   `I_tot` given here is the centre of the prior instead of that of the fit.
#' @param sigma Standard deviation of the log carbon of a horizon around the
#'   simulated one.
#' @param input_sd Prior standard deviation of the log input.
#' @param iter Steps.
#' @return The carbon input of each profile (kg C m-2 yr-1), for
#'   `fixed = list(I_tot = )` of [pg_predict_dpl()].
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_topsoil_input.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' ages <- c(2000, 8000)
#' cov <- data.frame(temp = c(20, 5))
#' f <- pg_forcing(temp = cov$temp, B = 2)
#' sim <- pg_simulate(pg_params(B = 2), g, years = ages, steps = 20, forcing = f)
#' h <- pg_as_horizons(sim, spc = FALSE)
#' obs <- data.frame(profile = match(h$id, unique(h$id)), top = h$top,
#'                   bottom = h$bottom, soc = h$soc)
#' m <- pg_fit_dpl(obs, g, age = ages, site = 1:2, covariates = cov, learn = "ks", forcing = f,
#'                 steps = 20, iter = 10)
#' # a new soil at 12 degrees, sampled to 20 cm
#' new <- data.frame(profile = 1, top = c(0, 20, 50), bottom = c(20, 50, 100), soc = c(40, NA, NA))
#' forcing <- pg_forcing(temp = 12)
#' input <- pg_topsoil_input(m, new, g, age = 5000, covariates = data.frame(temp = 12),
#'                           initial_clay = 100, forcing = forcing)
#' pg_predict_dpl(m, new, g, age = 5000, covariates = data.frame(temp = 12), initial_clay = 100,
#'                forcing = forcing, vars = "soc", fixed = list(I_tot = input))
pg_topsoil_input <- function(model, obs, grid, age, covariates, initial_clay, forcing = NULL, fixed = NULL,
                             horizons = c("lowest", "all"), sigma = 0.5, input_sd = 0.7, iter = 10) {
  horizons <- match.arg(horizons)
  if ("I_tot" %in% c(model$learn, model$shared)) {
    stop("`model` learned its carbon input (`I_tot`): it cannot be set by profile.", call. = FALSE)
  }
  if (!"carbon" %in% model$processes) stop("`model` does not simulate the carbon.", call. = FALSE)
  if (!all(is.finite(c(sigma, input_sd))) || sigma <= 0 || input_sd <= 0) {
    stop("`sigma` and `input_sd` must be positive.", call. = FALSE)
  }
  B <- length(age)
  prior <- log(rep_len(if (is.null(fixed$I_tot)) model$start$I_tot else as.numeric(fixed$I_tot), B))
  obs <- obs[!is.na(obs$soc) & obs$soc > 0, ]
  if (!nrow(obs)) return(exp(prior))
  if (horizons == "lowest") {
    mid <- (obs$top + obs$bottom) / 2
    obs <- obs[mid == stats::ave(mid, obs$profile, FUN = max), ]
  }
  # log misfit of each horizon at the log input `y`
  miss <- function(y) {
    fixed$I_tot <- exp(y)
    p <- pg_predict_dpl(model, obs, grid, age = age, covariates = covariates, initial_clay = initial_clay,
                        forcing = forcing, vars = "soc", fixed = fixed)$pred_soc
    log(p) - log(obs$soc)
  }
  exp(dpl_profile_value(miss, prior, input_sd, sigma, obs$profile, iter))
}

#' @export
print.pg_dpl <- function(x, ...) {
  type <- if (!x$climate) "global physics" else if (x$hidden > 0) sprintf("network (%d hidden)", x$hidden) else "linear"
  if (!is.null(x$site_sd)) type <- paste(type, "+ site deviations")
  cat(sprintf("<pg_dpl> %s; learned: %s; shared: %s; final loss %.4g\n", type,
              paste(x$learn, collapse = ", "), paste(x$shared, collapse = ", "),
              utils::tail(x$loss, 1)))
  print(x$estimates)
  invisible(x)
}

# ---- internals --------------------------------------------------------------

# Most probable value of one unknown per profile, by damped Gauss-Newton steps:
# prior N(`prior`, `prior_sd`), and an error N(0, `sigma`) of the horizons,
# whose misfit at `y` (one value per profile) is `miss(y)`.
dpl_profile_value <- function(miss, prior, prior_sd, sigma, profile, iter) {
  B <- length(prior)
  id <- factor(profile, seq_len(B))
  by_profile <- function(x) {
    out <- as.numeric(tapply(x, id, sum))
    ifelse(is.na(out), 0, out)
  }
  loss <- function(y, r) by_profile(r^2) / sigma^2 + ((y - prior) / prior_sd)^2
  y <- prior
  r <- miss(y)
  best <- loss(y, r)
  damp <- rep(1, B) # halved in a profile whose step made its loss worse
  h <- 0.05
  for (i in seq_len(iter)) {
    J <- (miss(y + h) - r) / h
    step <- -(by_profile(J * r) / sigma^2 + (y - prior) / prior_sd^2) /
      (by_profile(J^2) / sigma^2 + 1 / prior_sd^2)
    if (max(abs(step)) < 1e-3) break
    y_new <- y + damp * pmin(pmax(step, -2), 2)
    r_new <- miss(y_new)
    l <- loss(y_new, r_new)
    better <- is.finite(l) & l <= best
    y[better] <- y_new[better]
    best[better] <- l[better]
    j <- better[profile]
    r[j] <- r_new[j]
    damp <- ifelse(better, 1, damp / 2)
  }
  y
}

# Copy R data into a new float64 tensor (never share R memory: the R object
# may be garbage-collected while the tensor is alive).
dpl_tensor <- function(x) {
  d <- dim(x)
  t <- torch::torch_tensor(as.numeric(x), dtype = torch::torch_float64())$clone()
  if (length(d) == 2L) t <- t$reshape(c(d[2], d[1]))$t()$contiguous()
  t
}

dpl_init <- function(start, learn, shared, p, hidden, climate, initial, seed) {
  raw <- pg_unconstrain(start)
  check_free_start(raw, c(learn, shared))
  get <- function(nms) {
    if (!length(nms)) return(dpl_tensor(numeric(0)))
    dpl_tensor(vapply(nms, function(nm) raw[[nm]][1]$item(), numeric(1)))
  }
  K <- length(learn)
  net <- list(intercept = get(learn), shared = get(shared))
  if (climate) {
    if (hidden > 0) {
      old <- random_state()
      on.exit(restore_random_state(old), add = TRUE)
      set.seed(seed)
      net$W1 <- dpl_tensor(matrix(stats::rnorm(p * hidden, 0, 1 / sqrt(p)), p, hidden))
      net$b1 <- dpl_tensor(rep(0, hidden))
      net$W2 <- dpl_tensor(matrix(0, hidden, K))
    } else {
      net$W <- dpl_tensor(matrix(0, p, K))
    }
  }
  net$log_clay <- dpl_tensor(0)
  net$log_primary <- dpl_tensor(log(initial$primary[1]))
  net
}

# Unconstrained parameters per profile, then constrained. `U` (sites x
# learn): site deviations, or NULL.
dpl_params <- function(net, start, learn, shared, Xt, site, climate, U = NULL, transform = NULL) {
  B <- length(site)
  raw <- lapply(pg_unconstrain(start), function(x) x$detach()[1]$expand(B))
  if (length(learn)) {
    eff <- if (!climate) {
      net$intercept$unsqueeze(1)$expand(c(B, length(learn)))
    } else {
      xs <- Xt[site, , drop = FALSE]
      g <- if (!is.null(net$W)) xs$matmul(net$W) else torch::torch_tanh(xs$matmul(net$W1) + net$b1)$matmul(net$W2)
      net$intercept$unsqueeze(1) + g
    }
    if (!is.null(U)) eff <- eff + U[site, , drop = FALSE]
    for (k in seq_along(learn)) raw[[learn[k]]] <- eff[, k]
  }
  for (k in seq_along(shared)) raw[[shared[k]]] <- net$shared[k]$expand(B)
  constrain_as(raw, transform)
}

# Parameters known per profile replace the start values.
dpl_fix <- function(params, fixed, B) {
  for (nm in names(fixed)) params[[nm]] <- dpl_tensor(rep_len(as.numeric(fixed[[nm]]), B))
  params
}

dpl_check_fixed <- function(fixed, learn, shared, B) {
  if (is.null(fixed)) return(invisible())
  nm <- names(fixed)
  if (!is.list(fixed) || is.null(nm) || any(!nzchar(nm))) {
    stop("`fixed` must be a named list.", call. = FALSE)
  }
  bad <- setdiff(nm, names(pg_params(B = 1L)))
  if (length(bad)) stop("Unknown parameter(s) in `fixed`: ", paste(bad, collapse = ", "), call. = FALSE)
  both <- intersect(nm, c(learn, shared))
  if (length(both)) {
    stop("Parameter(s) both fixed and learned or shared: ", paste(both, collapse = ", "), call. = FALSE)
  }
  for (k in nm) {
    v <- fixed[[k]]
    if (!is.numeric(v) || !length(v) %in% c(1L, B) || any(!is.finite(v))) {
      stop("`fixed$", k, "` must be finite, one value or one per profile.", call. = FALSE)
    }
  }
  invisible()
}

# Site deviations constrained to sum to zero over sites (rows).
dpl_centre <- function(U) {
  if (is.null(U)) return(NULL)
  U - U$mean(dim = 1L, keepdim = TRUE)
}

# Clay of the parent material: one value per profile (a vector), or per
# profile and layer (a matrix).
dpl_start_clay <- function(clay, B, grid) {
  if (!is.matrix(clay)) return(dpl_tensor(rep_len(clay, B)))
  if (!is.numeric(clay) || nrow(clay) != B || ncol(clay) != grid$n || any(!is.finite(clay) | clay < 0)) {
    stop("The initial clay by layer must be a finite, non-negative matrix with one row per profile and ",
         "one column per layer of `grid`.", call. = FALSE)
  }
  dpl_tensor(unname(clay))
}

dpl_state <- function(net, clay, grid, B, iron = NULL) {
  col <- function(x) if (x$dim() == 2) x else x$unsqueeze(2)$expand(c(B, grid$n))
  zero <- torch::torch_zeros(B, grid$n, dtype = torch::torch_float64())
  out <- list(
    Cf = zero, Cs = zero,
    P = col(torch::torch_exp(net$log_primary)$expand(B)),
    Cl = col(clay)
  )
  if (!is.null(iron)) out$Fo <- col(iron)$clone()
  out
}

# Log initial clay over its reference, from the global factor and the
# covariates of each profile (latent parent material).
dpl_clay_mean <- function(net, x) {
  if (is.null(net$W_clay)) return(net$log_clay$expand(x$shape[1]))
  net$log_clay + x$matmul(net$W_clay)
}

# Inherited iron oxides per profile, or NULL.
dpl_iron <- function(iron, B) {
  if (is.null(iron)) return(NULL)
  if (!is.numeric(iron) || !length(iron) %in% c(1L, B) || any(!is.finite(iron) | iron < 0)) {
    stop("The inherited iron must be finite and non-negative, one value or one per profile.", call. = FALSE)
  }
  dpl_tensor(rep_len(iron, B))
}

# Pooled chronofunction across sites: for each held-out horizon, regress the
# log value of the training profiles at its mid-depth on log age and the
# covariates (log age only where the covariates are not estimable). Internal
# baseline for leave-one-site-out validation.
chronofunction_pooled_predict <- function(train, ages_train, cov_train, test, age_test, cov_test, var) {
  mid <- (test$top + test$bottom) / 2
  cov_train <- as.matrix(cov_train)
  cov_test <- as.matrix(cov_test)
  vapply(seq_along(mid), function(j) {
    z <- mid[j]
    vals <- vapply(seq_along(ages_train), function(b) {
      h <- train[train$profile == b & train$top <= z & train$bottom > z, var]
      if (length(h) && !is.na(h[1]) && h[1] > 0) h[1] else NA_real_
    }, numeric(1))
    ok <- !is.na(vals)
    k <- ncol(cov_train)
    if (sum(ok) < k + 3) return(NA_real_)
    d <- data.frame(y = log(vals[ok]), la = log(ages_train[ok]), cov_train[ok, , drop = FALSE])
    f <- stats::lm(y ~ ., data = d)
    # covariates not estimable at this depth (too few sites): age only
    if (anyNA(stats::coef(f))) f <- stats::lm(y ~ la, data = d)
    nd <- data.frame(la = log(age_test[j]), cov_test[j, , drop = FALSE])
    names(nd) <- names(d)[-1]
    exp(stats::predict(f, newdata = nd))
  }, numeric(1))
}

# Latent ages tied by group: the groups of the latent profiles, the group of
# each profile (index_select() position; 1 for the held ones, which do not
# read it) and the prior sd of the shift of each group. NULL without groups.
dpl_age_tie <- function(age_group, mask, age_sd) {
  if (is.null(age_group)) return(NULL)
  if (length(age_group) != length(mask) || anyNA(age_group[mask])) {
    stop("`age_group` must have one value per profile, not NA where the age is estimated.", call. = FALSE)
  }
  age_group <- as.character(age_group)
  groups <- sort(unique(age_group[mask]))
  sds <- lapply(groups, function(g) unique(age_sd[mask & age_group == g]))
  if (any(lengths(sds) > 1L)) {
    stop("`age_sd` must be the same for all latent profiles of an `age_group`.", call. = FALSE)
  }
  index <- match(age_group, groups)
  index[!mask] <- 1L
  list(groups = groups, index = torch::torch_tensor(index, dtype = torch::torch_long())$clone(), sd = unlist(sds))
}
