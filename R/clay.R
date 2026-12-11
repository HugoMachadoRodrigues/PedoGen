.R_GAS <- 8.314462618e-3 # kJ mol-1 K-1
.T_REF <- 283.15 # K (10 degC)
.Q_REF <- 0.3 # m yr-1

grid_tensor <- function(x, like) {
  new_tensor(x, dtype = like$dtype, device = like$device)$unsqueeze(1)
}

#' Weathering rate of primary minerals in each layer
#'
#' `kw(z, T) = kw * exp(-Ea / R * (1 / T - 1 / Tref)) * exp(-z / zw)`, with
#' `Tref = 10 degC`.
#'
#' @param p A `pg_params` list.
#' @param forcing A [pg_forcing()] list.
#' @param grid A [pg_grid()].
#' @return A `[B, N]` tensor of rates (yr-1).
#' @export
pg_weathering_rate <- function(p, forcing, grid) {
  temp_k <- forcing$temp + 273.15
  arrhenius <- torch::torch_exp(-p$Ea / .R_GAS * (1 / temp_k - 1 / .T_REF))
  z <- grid_tensor(grid$mid, p$kw)
  (p$kw * arrhenius)$unsqueeze(2) * torch::torch_exp(-z / p$zw$unsqueeze(2))
}

#' One time step of weathering
#'
#' Primary minerals decay exactly over the step; a fraction `y` of the
#' weathered mass becomes clay and the rest leaves the column in solution.
#'
#' @param P,Cl Primary minerals and clay, `[B, N]` (kg m-3).
#' @param rate `[B, N]` rates from [pg_weathering_rate()].
#' @param p A `pg_params` list.
#' @param dt Time step (yr).
#' @return A list with the new `P`, `Cl`, and `dissolved`, the mass lost in
#'   solution during the step, `[B, N]` (kg m-3).
#' @export
pg_weathering_step <- function(P, Cl, rate, p, dt) {
  P_new <- P * torch::torch_exp(-rate * dt)
  weathered <- P - P_new
  y <- p$y$unsqueeze(2)
  list(P = P_new, Cl = Cl + y * weathered, dissolved = (1 - y) * weathered,
       weathered = weathered)
}

#' Clay illuviation operators
#'
#' Builds the two pieces of the illuviation step that do not change in time:
#' the fraction of clay mobilised in each layer during one step, and the
#' lower-triangular filtering operator `T` that routes mobilised clay down the
#' column (`F = T M`, see `design/design.md`, section 4.4).
#'
#' @param p A `pg_params` list.
#' @param forcing A [pg_forcing()] list.
#' @param grid A [pg_grid()].
#' @param dt Time step (yr).
#' @return A list with `mobile` (`[B, N]`, fraction of clay mobilised per
#'   step) and `route` (`[B, N, N]`, flux leaving each layer per unit of clay
#'   mobilised in each layer above or at it).
#' @export
pg_illuviation_operator <- function(p, forcing, grid, dt) {
  n <- grid$n
  z <- grid_tensor(grid$mid, p$kd)
  kd <- (p$kd * forcing$perc / .Q_REF)$unsqueeze(2) * torch::torch_exp(-z / p$zd$unsqueeze(2))
  mobile <- 1 - torch::torch_exp(-kd * dt)

  # T_ij = s^(i - j + 1) for j <= i, with log s = -phi dz
  idx <- seq_len(n)
  lag <- outer(idx, idx, "-") + 1 # i - j + 1
  lower <- grid_tensor(lag > 0, p$phi)$squeeze(1)
  lag_t <- grid_tensor(pmax(lag, 0), p$phi)$squeeze(1)
  log_s <- (-p$phi * grid$dz)$view(c(-1, 1, 1))
  route <- torch::torch_exp(log_s * lag_t$unsqueeze(1)) * lower$unsqueeze(1)
  list(mobile = mobile, route = route)
}

#' One time step of clay illuviation
#'
#' @param Cl Clay, `[B, N]` (kg m-3).
#' @param op Operators from [pg_illuviation_operator()].
#' @param grid A [pg_grid()].
#' @return A list with the new `Cl` and `leached`, the clay mass leaving the
#'   base of the column during the step, length `B` (kg m-2).
#' @export
pg_illuviation_step <- function(Cl, op, grid) {
  M <- Cl * op$mobile
  flux <- torch::torch_bmm(op$route, M$unsqueeze(3))$squeeze(3) # F_i, per layer volume
  n <- grid$n
  flux_in <- torch::torch_cat(
    list(torch::torch_zeros_like(flux[, 1, drop = FALSE]), flux[, 1:(n - 1)]),
    dim = 2
  )
  deposited <- flux_in + M - flux
  list(Cl = Cl - M + deposited, leached = flux[, n] * grid$dz)
}
