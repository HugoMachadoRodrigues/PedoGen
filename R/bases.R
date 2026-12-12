#' Cation exchange capacity of simulated layers
#'
#' `CEC = 0.01 (a_clay Cl + a_om C)`, with clay `Cl` and organic carbon `C`
#' (fast plus slow pool) in kg m-3, and the exchange capacity per kg of
#' clay (`a_clay`) and of organic carbon (`a_om`) in cmolc kg-1. With
#' kaolinisation, the kaolinite part of the clay (`Kc`) counts at `a_kaol`,
#' and with gibbsite (`Gb`) at `a_gib`:
#' `CEC = 0.01 (a_clay (Cl - Kc - Gb) + a_kaol Kc + a_gib Gb + a_om C)`. See
#' `design/design.md`, sections 4.4.3, 4.4.4 and 4.5.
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
  (clay_cec(state, params) + params$a_om$unsqueeze(2) * (state$Cf + state$Cs)) * 0.01
}

# Exchange capacity held by the clay, cmolc m-3 x 100: 2:1 clay at a_clay,
# kaolinite (state Kc) at a_kaol and gibbsite (state Gb), when simulated.
clay_cec <- function(state, params) {
  out <- params$a_clay$unsqueeze(2) * state$Cl
  if (!is.null(state$Kc)) out <- out + (params$a_kaol - params$a_clay)$unsqueeze(2) * state$Kc
  if (!is.null(state$Gb)) out <- out + (params$a_gib - params$a_clay)$unsqueeze(2) * state$Gb
  out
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
# the whole batch. Bases above the CEC (saturation) move down to the first
# layers with room (pg_cascade_excess()); what is left leaves the column.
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
  out <- pg_cascade_excess(x, cec)
  list(Bx = out$Bx, leached = bottom + out$out * grid$dz)
}

# Bases above the CEC of a layer pass to the layer below, down to the first
# layers with room. The carry out of layer i obeys the Lindley recursion
# c_i = max(0, c_{i-1} + x_i - cec_i), whose solution is
# c_i = S_i - min(0, S_1, ..., S_i) with S the cumulative sum of x - cec:
# vectorised (cummin) and differentiable. Returns the new Bx and the carry
# out of the bottom layer (molc m-3, times dz for molc m-2).
pg_cascade_excess <- function(x, cec) {
  n <- x$size(2)
  S <- torch::torch_cumsum(x - cec, dim = 2)
  zero <- torch::torch_zeros_like(S[, 1:1, drop = FALSE])
  m <- torch::torch_cummin(torch::torch_cat(list(zero, S), dim = 2), dim = 2)[[1]]
  carry <- S - m[, 2:(n + 1), drop = FALSE]
  carry_in <- torch::torch_cat(list(zero, carry[, 1:(n - 1), drop = FALSE]), dim = 2)
  list(Bx = x + carry_in - carry, out = carry[, n])
}

# One step of base biocycling (design.md, section 4.6). Roots take up
# exchangeable bases at u_i = kb exp(-z_i / zr) Bx_i (molc m-3 yr-1) and
# litterfall returns the total with the profile w (m-1; the surface layer
# in pg_simulate()):
# dBx_i/dt = -k_i Bx_i + w_i sum_j k_j Bx_j dz. Backward Euler: the matrix
# I + dt (diag(k) - w (k dz)^T) has unit column sums (weighted by dz), so
# the step conserves bases exactly, and it is an M-matrix, so it keeps them
# non-negative. Returns the new Bx and the bases taken up (molc m-2).
pg_biocycling_step <- function(Bx, p, w, grid, dt) {
  z <- grid_tensor(grid$mid, p$kb)
  k <- p$kb$unsqueeze(2) * torch::torch_exp(-z / p$zr$unsqueeze(2)) # [B, N] yr-1
  kdt <- k * dt
  A <- torch::torch_diag_embed(1 + kdt) - w$unsqueeze(3) * (kdt * grid$dz)$unsqueeze(2)
  x <- torch::linalg_solve(A, Bx$unsqueeze(3))$squeeze(3)
  list(Bx = x, uptake = (kdt * x)$sum(dim = 2) * grid$dz)
}

# Exchangeable bases carried by illuviated clay (design.md, section 4.5).
# The bases of a layer sit on clay and organic matter in proportion to their
# shares of the CEC; the clay share moves with the clay mobilised in the
# step (fraction `op$mobile`) and is deposited with it. Returns the new Bx
# and the bases leaving the base of the column (molc m-2).
pg_bases_with_clay <- function(Bx, state, p, op, grid) {
  on_clay <- clay_cec(state, p)
  total <- on_clay + p$a_om$unsqueeze(2) * (state$Cf + state$Cs)
  M <- Bx * on_clay / total$clamp(min = 1e-12) * op$mobile
  out <- pg_route_mobile(M, op, grid)
  list(Bx = Bx - M + out$deposited, out = out$out)
}
