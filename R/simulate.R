#' Simulate soil profile formation
#'
#' Runs the column model forward in time for a batch of profiles. Each step
#' applies, in order: carbon input and decay (exact), weathering (exact), clay
#' illuviation (exact filtering operator), base-cation leaching (implicit,
#' when requested) and bioturbation (implicit mixing of every state
#' variable). Every operation is a torch operation, so gradients
#' of any function of the output with respect to the parameters are available
#' with `$backward()`.
#'
#' @param params A `pg_params` list (physical scale), one value per profile.
#' @param grid A [pg_grid()].
#' @param years Simulated duration (yr). With `steps = NULL`, a single
#'   number rounded to a whole number of steps of length `dt`. With `steps`,
#'   one age per profile (length 1 or `B`), possibly a tensor that requires
#'   gradient: the age is then a differentiable input.
#' @param dt Time step (yr), used when `steps` is `NULL`.
#' @param steps Number of steps. When given, each profile is integrated in
#'   exactly `steps` steps of length `years / steps` (time rescaling, see
#'   `design/design.md`, section 6.1).
#' @param forcing A [pg_forcing()] list. Defaults to 15 degC and 0.3 m yr-1
#'   of percolation for every profile.
#' @param state Optional initial state, a list of `[B, N]` tensors (`Cf`,
#'   `Cs`, `P`, `Cl`, and `Bx` for leaching). Missing variables are taken
#'   from [pg_initial_state()] (fresh parent material without carbon); a
#'   missing `Bx` is the CEC of the initial state (full base saturation).
#' @param processes Processes to run: any of `"carbon"`, `"weathering"`,
#'   `"illuviation"`, `"leaching"`, `"bioturbation"`. Leaching of base
#'   cations (`design/design.md`, section 4.5) is not run by default.
#' @param record_every Record the state every this many years (`NULL`: only
#'   the final state). With `steps`, measured on the oldest profile.
#' @return A list of class `pg_sim` with the final `state`, the recorded
#'   `history` (list of states) and `times`, and cumulative mass budgets per
#'   profile: `input` and `respired` carbon (kg C m-2), `dissolved` mineral
#'   mass lost by weathering and clay `leached` below the column (kg m-2);
#'   with leaching, `bases_released` by weathering and `bases_leached`
#'   below the column (molc m-2). `params` keeps the parameters.
#' @export
#' @examples
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(), g, years = 500, record_every = 100)
#' sim
pg_simulate <- function(params, grid, years, dt = 10, steps = NULL, forcing = NULL, state = NULL,
                        processes = c("carbon", "weathering", "illuviation", "bioturbation"),
                        record_every = NULL) {
  all_processes <- c("carbon", "weathering", "illuviation", "leaching", "bioturbation")
  if (!length(processes) || !all(processes %in% all_processes)) {
    stop("`processes` must be among ", paste(all_processes, collapse = ", "), ".", call. = FALSE)
  }
  ref <- params$kf
  B <- ref$size(1)
  if (is.null(steps)) {
    if (inherits(years, "torch_tensor") || length(years) != 1L) {
      stop("Per-profile or tensor `years` need `steps`.", call. = FALSE)
    }
    n_steps <- as.integer(round(years / dt))
    if (n_steps < 1L) stop("`years` must be at least one `dt`.", call. = FALSE)
    dt_step <- dt
    years_t <- torch::torch_full(B, n_steps * dt, dtype = ref$dtype, device = ref$device)
  } else {
    n_steps <- as.integer(steps)
    if (n_steps < 1L) stop("`steps` must be positive.", call. = FALSE)
    years_t <- if (inherits(years, "torch_tensor")) years else
      new_tensor(years, dtype = ref$dtype, device = ref$device)
    if (years_t$numel() == 1L) years_t <- years_t$reshape(1)$expand(B)
    if (years_t$numel() != B) stop("`years` must have length 1 or B.", call. = FALSE)
    dt_step <- (years_t / n_steps)$unsqueeze(2)
  }
  years_num <- as.numeric(torch::as_array(years_t$detach()$cpu()))
  dt_num <- years_num / n_steps
  if (is.null(forcing)) forcing <- pg_forcing(B = B, dtype = ref$dtype, device = ref$device)
  init <- pg_initial_state(grid, B = B, dtype = ref$dtype, device = ref$device)
  state <- utils::modifyList(init, as.list(state))
  run <- stats::setNames(all_processes %in% processes, all_processes)
  # exchangeable bases: fully saturated parent material unless given
  if (run[["leaching"]] && is.null(state$Bx)) state$Bx <- pg_cec(state, params)
  initial <- state
  if (run[["carbon"]]) input_w <- pg_carbon_input_profile(params$lambda, grid)
  if (run[["weathering"]]) w_rate <- pg_weathering_rate(params, forcing, grid)
  if (run[["illuviation"]]) illu <- pg_illuviation_operator(params, forcing, grid, dt_step)
  if (run[["bioturbation"]]) mix <- pg_diffusion_operator(params$D0, params$zb, grid, dt_step)

  every <- if (is.null(record_every)) n_steps else
    max(1L, as.integer(round(record_every / max(dt_num))))
  history <- list()
  recorded <- integer()
  zero_b <- torch::torch_zeros_like(ref)
  budget <- list(respired = zero_b, dissolved = zero_b, leached = zero_b)
  if (run[["leaching"]]) {
    budget$bases_released <- zero_b
    budget$bases_leached <- zero_b
  }

  for (i in seq_len(n_steps)) {
    if (run[["carbon"]]) {
      out <- pg_carbon_step(state$Cf, state$Cs, params, input_w, dt_step)
      state$Cf <- out$Cf
      state$Cs <- out$Cs
      budget$respired <- budget$respired + out$respired$sum(dim = 2) * grid$dz
    }
    released <- NULL
    if (run[["weathering"]]) {
      out <- pg_weathering_step(state$P, state$Cl, w_rate, params, dt_step)
      state$P <- out$P
      state$Cl <- out$Cl
      budget$dissolved <- budget$dissolved + out$dissolved$sum(dim = 2) * grid$dz
      if (run[["leaching"]]) released <- params$yb$unsqueeze(2) * out$weathered
    }
    if (run[["illuviation"]]) {
      out <- pg_illuviation_step(state$Cl, illu, grid)
      state$Cl <- out$Cl
      budget$leached <- budget$leached + out$leached
    }
    if (run[["leaching"]]) {
      if (is.null(released)) released <- torch::torch_zeros_like(state$Bx)
      out <- pg_leaching_step(state$Bx, released, pg_cec(state, params), params, forcing,
                              grid, dt_step)
      state$Bx <- out$Bx
      budget$bases_released <- budget$bases_released + released$sum(dim = 2) * grid$dz
      budget$bases_leached <- budget$bases_leached + out$leached
    }
    if (run[["bioturbation"]]) {
      state <- lapply(state, function(x) pg_apply_transport(mix, x))
    }
    if (i %% every == 0L || i == n_steps) {
      history[[length(history) + 1L]] <- state
      recorded <- c(recorded, i)
    }
  }

  input <- if (run[["carbon"]]) params$I_tot * years_t else zero_b
  # recorded times: one row per record, one column per profile (yr)
  times <- outer(recorded / n_steps, years_num)
  structure(
    c(
      list(
        state = state, history = history, times = times, grid = grid,
        dt = dt_num, steps = n_steps, years = years_t,
        initial = initial, input = input, params = params
      ),
      budget
    ),
    class = "pg_sim"
  )
}

#' Mineral mass of simulated profiles
#'
#' @inheritParams pg_stock
#' @return Tensor of length `B`: primary minerals plus clay (kg m-2).
#' @export
pg_mineral_mass <- function(x, grid = x$grid) {
  s <- if (inherits(x, "pg_sim")) x$state else x
  (s$P + s$Cl)$sum(dim = 2) * grid$dz
}

#' Carbon stock of simulated profiles
#'
#' @param x A `pg_sim` object or a state list.
#' @param grid Grid, needed when `x` is a state list.
#' @return Tensor of length `B`: total SOC stock (kg C m-2).
#' @export
pg_stock <- function(x, grid = x$grid) {
  s <- if (inherits(x, "pg_sim")) x$state else x
  (s$Cf + s$Cs)$sum(dim = 2) * grid$dz
}

#' @export
print.pg_sim <- function(x, ...) {
  stock <- as.numeric(torch::as_array(pg_stock(x)$detach()$cpu()))
  age <- x$times[nrow(x$times), ]
  cat(sprintf(
    "<pg_sim> %d profile(s), %s yr in %d steps of %s yr, %d recorded time(s)\n",
    length(stock), paste(unique(signif(range(age), 4)), collapse = "-"), x$steps,
    paste(unique(signif(range(x$dt), 3)), collapse = "-"), nrow(x$times)
  ))
  cat("SOC stock (kg C m-2):", format(signif(stock, 4)), "\n")
  invisible(x)
}
