#' Simulate soil profile formation
#'
#' Runs the column model forward in time for a batch of profiles. Each step
#' applies, in order: carbon input and decay (exact), weathering (exact), clay
#' illuviation (exact filtering operator) and bioturbation (implicit mixing of
#' every state variable). Every operation is a torch operation, so gradients
#' of any function of the output with respect to the parameters are available
#' with `$backward()`.
#'
#' @param params A `pg_params` list (physical scale), one value per profile.
#' @param grid A [pg_grid()].
#' @param years Simulated duration (yr); rounded to a whole number of steps.
#' @param dt Time step (yr).
#' @param forcing A [pg_forcing()] list. Defaults to 15 degC and 0.3 m yr-1
#'   of percolation for every profile.
#' @param state Optional initial state, a list of `[B, N]` tensors (`Cf`,
#'   `Cs`, `P`, `Cl`). Missing variables are taken from
#'   [pg_initial_state()] (fresh parent material without carbon).
#' @param processes Processes to run: any of `"carbon"`, `"weathering"`,
#'   `"illuviation"`, `"bioturbation"`.
#' @param record_every Record the state every this many years (`NULL`: only
#'   the final state).
#' @return A list of class `pg_sim` with the final `state`, the recorded
#'   `history` (list of states) and `times`, and cumulative mass budgets per
#'   profile: `input` and `respired` carbon (kg C m-2), `dissolved` mineral
#'   mass lost by weathering and clay `leached` below the column (kg m-2).
#' @export
#' @examples
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(), g, years = 500, record_every = 100)
#' sim
pg_simulate <- function(params, grid, years, dt = 10, forcing = NULL, state = NULL,
                        processes = c("carbon", "weathering", "illuviation", "bioturbation"),
                        record_every = NULL) {
  processes <- match.arg(processes, several.ok = TRUE)
  n_steps <- as.integer(round(years / dt))
  if (n_steps < 1L) stop("`years` must be at least one `dt`.", call. = FALSE)
  ref <- params$kf
  B <- ref$size(1)
  if (is.null(forcing)) forcing <- pg_forcing(B = B, dtype = ref$dtype, device = ref$device)
  init <- pg_initial_state(grid, B = B, dtype = ref$dtype, device = ref$device)
  state <- utils::modifyList(init, as.list(state))
  initial <- state

  run <- stats::setNames(
    c("carbon", "weathering", "illuviation", "bioturbation") %in% processes,
    c("carbon", "weathering", "illuviation", "bioturbation")
  )
  if (run[["carbon"]]) input_w <- pg_carbon_input_profile(params$lambda, grid)
  if (run[["weathering"]]) w_rate <- pg_weathering_rate(params, forcing, grid)
  if (run[["illuviation"]]) illu <- pg_illuviation_operator(params, forcing, grid, dt)
  if (run[["bioturbation"]]) mix <- pg_diffusion_operator(params$D0, params$zb, grid, dt)

  every <- if (is.null(record_every)) n_steps else max(1L, as.integer(round(record_every / dt)))
  history <- list()
  times <- numeric()
  zero_b <- torch::torch_zeros_like(ref)
  budget <- list(respired = zero_b, dissolved = zero_b, leached = zero_b)

  for (i in seq_len(n_steps)) {
    if (run[["carbon"]]) {
      out <- pg_carbon_step(state$Cf, state$Cs, params, input_w, dt)
      state$Cf <- out$Cf
      state$Cs <- out$Cs
      budget$respired <- budget$respired + out$respired$sum(dim = 2) * grid$dz
    }
    if (run[["weathering"]]) {
      out <- pg_weathering_step(state$P, state$Cl, w_rate, params, dt)
      state$P <- out$P
      state$Cl <- out$Cl
      budget$dissolved <- budget$dissolved + out$dissolved$sum(dim = 2) * grid$dz
    }
    if (run[["illuviation"]]) {
      out <- pg_illuviation_step(state$Cl, illu, grid)
      state$Cl <- out$Cl
      budget$leached <- budget$leached + out$leached
    }
    if (run[["bioturbation"]]) {
      state <- lapply(state, function(x) pg_apply_transport(mix, x))
    }
    if (i %% every == 0L || i == n_steps) {
      history[[length(history) + 1L]] <- state
      times <- c(times, i * dt)
    }
  }

  input <- if (run[["carbon"]]) params$I_tot * (n_steps * dt) else zero_b
  structure(
    c(
      list(
        state = state, history = history, times = times, grid = grid, dt = dt,
        initial = initial, input = input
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
  cat(sprintf(
    "<pg_sim> %d profile(s), %g yr in steps of %g yr, %d recorded time(s)\n",
    length(stock), max(x$times), x$dt, length(x$times)
  ))
  cat("SOC stock (kg C m-2):", format(signif(stock, 4)), "\n")
  invisible(x)
}
