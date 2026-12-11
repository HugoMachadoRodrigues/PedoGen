#' Simulate soil profile formation
#'
#' Runs the column model forward in time for a batch of profiles. Each step
#' applies, in order: carbon input and decay (exact), then bioturbation
#' (implicit). Every operation is a torch operation, so gradients of any
#' function of the output with respect to the parameters are available with
#' `$backward()`.
#'
#' @param params A `pg_params` list (physical scale), one value per profile.
#' @param grid A [pg_grid()].
#' @param years Simulated duration (yr); rounded to a whole number of steps.
#' @param dt Time step (yr).
#' @param state Optional initial state: a list with `Cf` and `Cs`, `[B, N]`.
#'   Defaults to a carbon-free column (fresh parent material).
#' @param record_every Record the state every this many years (`NULL`: only
#'   the final state).
#' @return A list of class `pg_sim` with the final `state`, the recorded
#'   `history` (list of states) and `times`, and the cumulative mass budget
#'   per profile (`input`, `respired`, in kg C m-2).
#' @export
#' @examples
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(), g, years = 500, record_every = 100)
#' sim
pg_simulate <- function(params, grid, years, dt = 10, state = NULL, record_every = NULL) {
  n_steps <- as.integer(round(years / dt))
  if (n_steps < 1L) stop("`years` must be at least one `dt`.", call. = FALSE)
  ref <- params$kf
  B <- ref$size(1)
  if (is.null(state)) {
    zeros <- torch::torch_zeros(B, grid$n, dtype = ref$dtype, device = ref$device)
    state <- list(Cf = zeros, Cs = zeros$clone())
  }
  input_w <- pg_carbon_input_profile(params$lambda, grid)
  mix <- pg_diffusion_operator(params$D0, params$zb, grid, dt)

  every <- if (is.null(record_every)) n_steps else max(1L, as.integer(round(record_every / dt)))
  history <- list()
  times <- numeric()
  cum_resp <- torch::torch_zeros_like(ref)

  for (i in seq_len(n_steps)) {
    out <- pg_carbon_step(state$Cf, state$Cs, params, input_w, dt)
    cum_resp <- cum_resp + out$respired$sum(dim = 2) * grid$dz
    state <- list(
      Cf = pg_apply_transport(mix, out$Cf),
      Cs = pg_apply_transport(mix, out$Cs)
    )
    if (i %% every == 0L || i == n_steps) {
      history[[length(history) + 1L]] <- state
      times <- c(times, i * dt)
    }
  }

  structure(
    list(
      state = state, history = history, times = times, grid = grid, dt = dt,
      input = params$I_tot * (n_steps * dt), respired = cum_resp
    ),
    class = "pg_sim"
  )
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
