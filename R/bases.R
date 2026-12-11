#' Cation exchange capacity of simulated layers
#'
#' `CEC = 0.01 (a_clay Cl + a_om C)`, with clay `Cl` and organic carbon `C`
#' (fast plus slow pool) in kg m-3, and the exchange capacity per kg of
#' clay (`a_clay`) and of organic carbon (`a_om`) in cmolc kg-1. See
#' `design/design.md`, section 4.5.
#'
#' @param state A state list (`Cf`, `Cs`, `Cl`, `[B, N]` tensors) or a
#'   `pg_sim` object (its final state).
#' @param params A [pg_params()] list; taken from the simulation when
#'   `state` is a `pg_sim`.
#' @return A `[B, N]` tensor, molc m-3.
#' @export
pg_cec <- function(state, params = NULL) {
  if (inherits(state, "pg_sim")) {
    if (is.null(params)) params <- state$params
    state <- state$state
  }
  if (is.null(params)) stop("`params` is required.", call. = FALSE)
  # tensor first: torch for R casts a left-hand R scalar to float32
  (params$a_clay$unsqueeze(2) * state$Cl +
     params$a_om$unsqueeze(2) * (state$Cf + state$Cs)) * 0.01
}

#' Base saturation of simulated layers
#'
#' Exchangeable base cations (`Bx`, simulated with the `"leaching"`
#' process) over the cation exchange capacity ([pg_cec()]).
#'
#' @inheritParams pg_cec
#' @return A `[B, N]` tensor, fraction between 0 and 1.
#' @export
pg_base_saturation <- function(state, params = NULL) {
  if (inherits(state, "pg_sim")) {
    if (is.null(params)) params <- state$params
    state <- state$state
  }
  if (is.null(state$Bx)) stop("The state has no exchangeable bases (`Bx`).", call. = FALSE)
  state$Bx / pg_cec(state, params)$clamp(min = 1e-12)
}

# One step of base-cation leaching (design.md, section 4.5).
# Bases released by weathering are added to the exchange complex; then
# each layer loses F_i = q cb BS_i (molc m-2 yr-1) to the layer below, which
# gains it: dBx_i/dt = (F_{i-1} - F_i) / dz. Backward Euler with the CEC of
# the start of the step gives a lower bidiagonal system, solved exactly for
# the whole batch. Bases above the CEC (saturation) leave the column.
pg_leaching_step <- function(Bx, released, cec, p, forcing, grid, dt) {
  n <- grid$n
  cec <- cec$clamp(min = 1e-9)
  mu <- (forcing$perc * p$cb)$unsqueeze(2) / (cec * grid$dz) # yr-1
  a <- mu * dt
  A <- torch::torch_diag_embed(1 + a) -
    torch::torch_diag_embed(a[, 1:(n - 1), drop = FALSE], offset = -1)
  rhs <- (Bx + released)$unsqueeze(3)
  x <- torch::linalg_solve_triangular(A, rhs, upper = FALSE)$squeeze(3)
  bottom <- a[, n] * x[, n] * grid$dz # leaves the base of the column, molc m-2
  excess <- torch::nnf_relu(x - cec)
  list(Bx = x - excess, leached = bottom + excess$sum(dim = 2) * grid$dz)
}
