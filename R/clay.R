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
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_weathering_rate.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' f <- pg_forcing(temp = c(5, 25), perc = 0.3, B = 2)
#' pg_weathering_rate(pg_params(B = 2), f, g)[, 1]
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
#'   solution during the step, and `weathered`, the mass of primary minerals
#'   weathered, `[B, N]` (kg m-3).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_weathering_step.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' p <- pg_params()
#' s <- pg_initial_state(g, clay = 50, primary = 400)
#' rate <- pg_weathering_rate(p, pg_forcing(), g)
#' w <- pg_weathering_step(s$P, s$Cl, rate, p, dt = 1000)
#' w$Cl[1, 1:3]
pg_weathering_step <- function(P, Cl, rate, p, dt) {
  P_new <- P * torch::torch_exp(-rate * dt)
  weathered <- P - P_new
  y <- p$y$unsqueeze(2)
  list(P = P_new, Cl = Cl + y * weathered, dissolved = (1 - y) * weathered,
       weathered = weathered)
}

# Primary minerals of the state: the bulk stock and, with "slow_minerals", the
# slow one (design.md, section 4.4.7).
primary_of <- function(s) if (is.null(s$Ps)) s$P else s$P + s$Ps

# Weathering of both stocks over a step: the slow one has its own rate and the
# yield, the temperature and the depth dependence of the bulk one.
pg_slow_weathering_step <- function(out, Ps, rate, p, dt) {
  slow <- pg_weathering_step(Ps, out$Cl, rate, p, dt)
  list(P = out$P, Ps = slow$P, Cl = slow$Cl, dissolved = out$dissolved + slow$dissolved,
       weathered = out$weathered + slow$weathered)
}

# Desilication of clay (design.md, sections 4.4.3 and 4.4.4): 2:1 clay
# turns into kaolinite (Kc, part of Cl), and kaolinite into gibbsite (Gb,
# part of Cl), at rates k exp(-Ea/R (1/T - 1/Tref)) (q / q_ref) exp(-z / zw):
# the temperature and depth dependence of weathering and the leaching
# dependence of silica removal. Each is exact over a step.
pg_desilication_rate <- function(k, p, forcing, grid) {
  temp_k <- forcing$temp + 273.15
  arrhenius <- torch::torch_exp(-p$Ea / .R_GAS * (1 / temp_k - 1 / .T_REF))
  z <- grid_tensor(grid$mid, k)
  (k * arrhenius * forcing$perc / .Q_REF)$unsqueeze(2) * torch::torch_exp(-z / p$zw$unsqueeze(2))
}
pg_kaolinisation_rate <- function(p, forcing, grid) pg_desilication_rate(p$kk, p, forcing, grid)

# 2:1 clay is Cl - Kc - Gb; clay mass is unchanged.
pg_kaolinisation_step <- function(Kc, Cl, rate, dt, Gb = NULL) {
  other <- if (is.null(Gb)) Kc else Kc + Gb
  Kc + (Cl - other)$clamp(min = 0) * (1 - torch::torch_exp(-rate * dt))
}

# Al2Si2O5(OH)4 (258 g mol-1) -> 2 Al(OH)3 (2 x 78 g mol-1): the silica and
# water lost leave the column in solution.
.GIBBSITE_YIELD <- 156.0 / 258.2

# Returns the new Kc, Gb, Cl and the mass dissolved (kg m-3).
pg_gibbsite_step <- function(Kc, Gb, Cl, rate, dt) {
  conv <- Kc * (1 - torch::torch_exp(-rate * dt))
  lost <- conv * (1 - .GIBBSITE_YIELD)
  list(Kc = Kc - conv, Gb = Gb + conv * .GIBBSITE_YIELD, Cl = Cl - lost, dissolved = lost)
}

# Share of the iron oxides that is hematite (design.md, section 4.4.5):
# hematite is favoured by warmth and dryness, goethite by cool, wet soils,
# f = 1 / (1 + exp(-((T - t_hm) / 3 - hm_perc log(q / q_ref)))); given the
# soil age (yr, length B), it ripens towards f as ferrihydrite and goethite
# give way to hematite: f (1 - exp(-age / tau_hm)). Length B.
pg_hematite_fraction <- function(p, forcing, age = NULL) {
  f <- torch::torch_sigmoid((forcing$temp - p$t_hm) / 3 - p$hm_perc * torch::torch_log(forcing$perc / .Q_REF))
  if (is.null(age)) return(f)
  f * (1 - torch::torch_exp(-new_tensor(age, dtype = p$tau_hm$dtype, device = p$tau_hm$device) / p$tau_hm))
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
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_illuviation_operator.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' op <- pg_illuviation_operator(pg_params(), pg_forcing(), g, dt = 10)
#' dim(op$route)
pg_illuviation_operator <- function(p, forcing, grid, dt) {
  n <- grid$n
  mobile <- 1 - torch::torch_exp(-mobilisation_rate(p, forcing, grid) * dt)

  # T_ij = s^(i - j + 1) for j <= i, with log s = -phi dz
  idx <- seq_len(n)
  lag <- outer(idx, idx, "-") + 1 # i - j + 1
  lower <- grid_tensor(lag > 0, p$phi)$squeeze(1)
  lag_t <- grid_tensor(pmax(lag, 0), p$phi)$squeeze(1)
  log_s <- (-p$phi * grid$dz)$view(c(-1, 1, 1))
  route <- torch::torch_exp(log_s * lag_t$unsqueeze(1)) * lower$unsqueeze(1)
  list(mobile = mobile, route = route)
}

# Rate at which the percolating water mobilises the clay of each layer (yr-1).
mobilisation_rate <- function(p, forcing, grid) {
  z <- grid_tensor(grid$mid, p$kd)
  (p$kd * forcing$perc / .Q_REF)$unsqueeze(2) * torch::torch_exp(-z / p$zd$unsqueeze(2))
}

# Fraction of the whole clay mobilised in a step when the fine clay (state Fi,
# part of Cl) moves at kd and the coarse clay at r_kd times it (design.md,
# section 4.4.6): `fine` and `coarse` are their own fractions. What is held on
# the clay moves with this one.
mixed_mobility <- function(state, fine, coarse) {
  coarse + (fine - coarse) * state$Fi / state$Cl$clamp(min = 1e-12)
}

#' One time step of clay illuviation
#'
#' @param Cl Clay, `[B, N]` (kg m-3).
#' @param op Operators from [pg_illuviation_operator()].
#' @param grid A [pg_grid()].
#' @return A list with the new `Cl` and `leached`, the clay mass leaving the
#'   base of the column during the step, length `B` (kg m-2).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_illuviation_step.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' op <- pg_illuviation_operator(pg_params(), pg_forcing(perc = 0.5), g, dt = 10)
#' s <- pg_initial_state(g, clay = 100)
#' for (i in 1:100) s$Cl <- pg_illuviation_step(s$Cl, op, g)$Cl
#' round(as.numeric(s$Cl), 1)
pg_illuviation_step <- function(Cl, op, grid) {
  M <- Cl * op$mobile
  out <- pg_route_mobile(M, op, grid)
  list(Cl = Cl - M + out$deposited, leached = out$out)
}

# Routes a mobilised quantity M ([B, N], per layer volume) down the profile
# with the illuviation operator: returns what is deposited in each layer
# (per layer volume) and what leaves the base of the column (per m2).
# Linear in M, so the same routing carries the bases held on the clay.
pg_route_mobile <- function(M, op, grid) {
  flux <- torch::torch_bmm(op$route, M$unsqueeze(3))$squeeze(3) # F_i, per layer volume
  n <- grid$n
  flux_in <- torch::torch_cat(
    list(torch::torch_zeros_like(flux[, 1, drop = FALSE]), flux[, 1:(n - 1)]),
    dim = 2
  )
  list(deposited = flux_in + M - flux, out = flux[, n] * grid$dz)
}
