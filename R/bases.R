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
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_cec.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' sim <- pg_simulate(pg_params(), g, years = 5000, dt = 50,
#'                    processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"))
#' pg_cec(sim)[1, 1:4]
pg_cec <- function(state, params = NULL) {
  if (inherits(state, "pg_sim")) {
    if (is.null(params)) params <- state$params
    state <- state$state
  }
  if (is.null(params)) stop("`params` is required.", call. = FALSE)
  # tensor first: torch for R casts a left-hand R scalar to float32
  (clay_cec(state, params) + params$a_om$unsqueeze(2) * soc_of(state)) * 0.01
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
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_base_saturation.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' sim <- pg_simulate(pg_params(), g, years = 2e4, steps = 100, forcing = pg_forcing(perc = 0.6),
#'                    processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"))
#' round(as.numeric(pg_base_saturation(sim)), 2)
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
pg_leaching_step <- function(Bx, released, cec, p, forcing, grid, dt,
                             Cc = NULL, Na = NULL, Ns = NULL, na_released = NULL, cap = NULL,
                             bio = NULL, wflux = NULL, mixing = NULL) {
  n <- grid$n
  cec <- cec$clamp(min = 1e-9)
  # water leaving each layer (m yr-1): the percolation, or with fw the
  # root-zone water flux (pg_leaching_flux())
  if (is.null(wflux)) wflux <- forcing$perc$unsqueeze(2)
  # the water carries cb at full saturation (bicarbonate and organic anions)
  # and, as their counter-ions, the mobile anions deposited with the rain
  # (adep), which leave with it whatever the evapotranspiration concentrates
  anions <- wflux * p$cb$unsqueeze(2)
  if (!is.null(p$adep)) anions <- anions + p$adep$unsqueeze(2)
  mu <- anions / (cec * grid$dz) # yr-1
  a <- mu * dt
  A <- torch::torch_diag_embed(1 + a) -
    torch::torch_diag_embed(a[, 1:(n - 1), drop = FALSE], offset = -1)
  if (!is.null(bio) || !is.null(mixing)) {
    return(leach_together(Bx, released, cec, p, grid, A, a, bio, mixing, Cc, Na, Ns, na_released, cap))
  }
  if (!is.null(Na)) {
    # sodium and the other bases as two pools: the water carries sodium at
    # s_na times their concentration (it is held far more weakly)
    na_rel <- if (is.null(na_released)) torch::torch_zeros_like(Na) else na_released
    rest <- torch::linalg_solve_triangular(A, (Bx - Na + released - na_rel)$unsqueeze(3), upper = FALSE)$squeeze(3)
    an <- a * p$s_na$unsqueeze(2)
    An <- torch::torch_diag_embed(1 + an) -
      torch::torch_diag_embed(an[, 1:(n - 1), drop = FALSE], offset = -1)
    Na <- torch::linalg_solve_triangular(An, (Na + na_rel)$unsqueeze(3), upper = FALSE)$squeeze(3)
    x <- rest + Na
    na_bottom <- an[, n] * Na[, n] * grid$dz
    bottom <- a[, n] * rest[, n] * grid$dz + na_bottom
  } else {
    rhs <- (Bx + released)$unsqueeze(3)
    x <- torch::linalg_solve_triangular(A, rhs, upper = FALSE)$squeeze(3)
    bottom <- a[, n] * x[, n] * grid$dz # leaves the base of the column, molc m-2
  }
  if (is.null(Cc) && is.null(Na)) {
    out <- pg_cascade_excess(x, cec)
    return(list(Bx = out$Bx, leached = bottom + out$out * grid$dz))
  }
  res <- list()
  if (!is.null(Na)) res$na_leached <- na_bottom
  na_cap <- if (is.null(cap) || is.null(p$c_na)) NULL else cap * (p$c_na / p$c_cal)$unsqueeze(2)
  out <- pg_settle_excess(x, cec, Cc, Na, Ns, cap, p$s_na, na_cap, na_ref(a, cec, p))
  res$Bx <- out$Bx
  res$leached <- bottom + out$out * grid$dz
  if (!is.null(Cc)) res$Cc <- out$Cc
  if (!is.null(Na)) {
    res$Na <- out$Na
    res$Ns <- out$Ns
    res$na_leached <- res$na_leached + out$na_out * grid$dz
  }
  res
}

# e-folding depth of the uptake of bases by roots ([B, 1], m): zr, the depth
# of the water uptake, times zb_zr (default 1).
base_uptake_depth <- function(p) {
  zb <- p$zr$unsqueeze(2)
  if (is.null(p$zb_zr)) zb else zb * p$zb_zr$unsqueeze(2)
}

# Leaching with biocycling and bioturbation (design.md, sections 4.4.1, 4.5
# and 4.6). The water, the roots (`bio`) and the mixing of the soil
# (`mixing`, the exchange matrix of a step) act on the bases other than
# sodium together, in one backward-Euler step with saturation inside it
# (saturated_solve()): a
# saturated layer keeps its CEC, is leached and taken up at it, and passes
# its excess down within the step. Split apart, or with the cascade after
# the step, a step as long as the residence of the bases in the root zone
# emptied its lower layers into the surface during the step, so that they
# were hardly leached: the base saturation depended on the step (Honcut, 1.6
# Myr, topsoil: 50 % with 200 steps, 94 % with 3200). Mixed after the
# step, the bases left the carbon that holds them: its CEC stays near the
# surface (pg_carbon_operator()). Sodium, not taken up by plants, is leached
# and mixed on its own first; the other bases fill the CEC left.
# The excess passed down is handed back to the layers it came from, so that
# pg_settle_excess() routes it with the calcite and sodium limits.
leach_together <- function(Bx, released, cec, p, grid, A, a, bio, mixing, Cc, Na, Ns, na_released, cap) {
  n <- grid$n
  res <- list()
  room <- cec
  if (is.null(Na)) {
    r <- Bx + released
  } else {
    na_rel <- if (is.null(na_released)) torch::torch_zeros_like(Na) else na_released
    r <- Bx - Na + released - na_rel
    an <- a * p$s_na$unsqueeze(2)
    An <- torch::torch_diag_embed(1 + an) -
      torch::torch_diag_embed(an[, 1:(n - 1), drop = FALSE], offset = -1)
    Na <- if (is.null(mixing)) {
      torch::linalg_solve_triangular(An, (Na + na_rel)$unsqueeze(3), upper = FALSE)$squeeze(3)
    } else {
      torch::linalg_solve(An + mixing, (Na + na_rel)$unsqueeze(3))$squeeze(3)
    }
    res$na_leached <- an[, n] * Na[, n] * grid$dz
    room <- (cec - Na)$clamp(min = 0)
  }
  if (!is.null(bio)) A <- A + bio$M
  if (!is.null(mixing)) A <- A + mixing
  sol <- saturated_solve(A, r, room)
  if (!is.null(bio)) res[c("uptake", "exported")] <- biocycling_fluxes(bio, sol$x, grid)
  bottom <- a[, n] * sol$x[, n] * grid$dz
  # the excess goes back to where it came from, for the routing below
  zero <- torch::torch_zeros_like(sol$e[, 1:1, drop = FALSE])
  x <- sol$x + sol$e - torch::torch_cat(list(zero, sol$e[, 1:(n - 1), drop = FALSE]), dim = 2)
  if (!is.null(Na)) x <- x + Na
  if (is.null(Cc) && is.null(Na)) {
    out <- pg_cascade_excess(x, cec)
    return(c(res, list(Bx = out$Bx, leached = bottom + out$out * grid$dz)))
  }
  na_cap <- if (is.null(cap) || is.null(p$c_na)) NULL else cap * (p$c_na / p$c_cal)$unsqueeze(2)
  out <- pg_settle_excess(x, cec, Cc, Na, Ns, cap, p$s_na, na_cap, na_ref(a, cec, p))
  res$Bx <- out$Bx
  res$leached <- bottom + (if (is.null(Na)) 0 else res$na_leached) + out$out * grid$dz
  if (!is.null(Cc)) res$Cc <- out$Cc
  if (!is.null(Na)) {
    res$Na <- out$Na
    res$Ns <- out$Ns
    res$na_leached <- res$na_leached + out$na_out * grid$dz
  }
  res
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
# `mixing`: bioturbation solved with it (the exchange matrix of a step).
pg_biocycling_step <- function(Bx, p, w, grid, dt, mixing = NULL) {
  bio <- biocycling_operator(p, w, grid, dt)
  A <- torch::torch_diag_embed(torch::torch_ones_like(Bx)) + bio$M
  if (!is.null(mixing)) A <- A + mixing
  x <- torch::linalg_solve(A, Bx$unsqueeze(3))$squeeze(3)
  c(list(Bx = x), biocycling_fluxes(bio, x, grid))
}

# The biocycling part of a backward-Euler step, dt (diag(k) - w (back dz)^T),
# with back = (1 - f_exp) k dt the share the litter returns. Alone it is
# pg_biocycling_step(); with leaching the two are solved together
# (pg_leaching_step(bio = ), design.md, section 4.6).
biocycling_operator <- function(p, w, grid, dt) {
  z <- grid_tensor(grid$mid, p$kb)
  k <- p$kb$unsqueeze(2) * torch::torch_exp(-z / base_uptake_depth(p)) # [B, N] yr-1
  kdt <- k * dt
  # the harvest takes a share f_exp of the uptake; the litter returns the rest
  back <- if (is.null(p$f_exp)) kdt else kdt * (1 - p$f_exp)$unsqueeze(2)
  list(M = torch::torch_diag_embed(kdt) - w$unsqueeze(3) * (back * grid$dz)$unsqueeze(2),
       kdt = kdt, back = back)
}

# Bases taken up and exported in a step, from the end-of-step bases x.
biocycling_fluxes <- function(bio, x, grid) {
  uptake <- (bio$kdt * x)$sum(dim = 2) * grid$dz
  list(uptake = uptake, exported = uptake - (bio$back * x)$sum(dim = 2) * grid$dz)
}

# Backward-Euler step A x = r with x at most `room` (molc m-3): a layer that
# would hold more stays at room and passes the excess e (>= 0) down to the
# next layer within the step, A x + e - e_{i-1} = r; e = 0 where x < room.
# A linear complementarity problem with an M-matrix A, solved by active set
# (a layer joins the saturated set when x > room and leaves it when e < 0;
# finite, usually 2-4 solves). Returns x and e (e[, n] leaves the column).
saturated_solve <- function(A, r, room) {
  n <- r$size(2)
  E <- torch::torch_diag_embed(torch::torch_ones_like(r)) -
    torch::torch_diag_embed(torch::torch_ones_like(r)[, 1:(n - 1), drop = FALSE], offset = -1)
  solve <- function(m) {
    cols <- m$unsqueeze(2)
    Am <- A * (1 - cols) + E * cols
    rhs <- r - torch::torch_matmul(A * cols, (room * m)$unsqueeze(3))$squeeze(3)
    y <- torch::linalg_solve(Am, rhs$unsqueeze(3))$squeeze(3)
    list(x = (1 - m) * y + m * room, e = m * y)
  }
  m <- (torch::linalg_solve(A, r$unsqueeze(3))$squeeze(3) > room)$to(dtype = r$dtype)$detach()
  for (it in seq_len(2L * n)) {
    out <- solve(m)
    tol <- 1e-10 * (room$abs() + 1)
    up <- (1 - m) * (out$x > room + tol)$to(dtype = r$dtype)
    down <- m * (out$e < -tol)$to(dtype = r$dtype)
    if (as.numeric((up + down)$sum()$item()) == 0) break
    m <- (m + up - down)$detach()
  }
  out
}

# Exchangeable bases carried by illuviated clay (design.md, section 4.5).
# The bases of a layer sit on clay and organic matter in proportion to their
# shares of the CEC; the clay share moves with the clay mobilised in the
# step (fraction `op$mobile`) and is deposited with it. Returns the new Bx
# and the bases leaving the base of the column (molc m-2).
pg_bases_with_clay <- function(Bx, state, p, op, grid, Na = NULL) {
  on_clay <- clay_cec(state, p)
  total <- on_clay + p$a_om$unsqueeze(2) * soc_of(state)
  share <- on_clay / total$clamp(min = 1e-12) * op$mobile
  M <- Bx * share
  out <- pg_route_mobile(M, op, grid)
  res <- list(Bx = Bx - M + out$deposited, out = out$out)
  if (!is.null(Na)) { # exchangeable sodium moves in the same proportion
    M_na <- Na * share
    o <- pg_route_mobile(M_na, op, grid)
    res$Na <- Na - M_na + o$deposited
    res$na_out <- o$out
  }
  res
}

# ---- carbonates and sodium (design.md, sections 4.8 and 4.9) ----------------

# Prefix composition of the clamps f_i(c) = min(H_i, max(L_i, c + D_i)),
# applied in order down the column, evaluated at c = 0: c_i = f_i(c_{i-1}).
# Clamps compose into clamps (g o f has D = Df + Dg, L = clamp(Lf + Dg, Lg,
# Hg), H = clamp(Hf + Dg, Lg, Hg)), so a log-step scan gives every c_i
# without a loop over layers; differentiable almost everywhere.
clamp_scan <- function(D, L, H) {
  n <- D$size(2)
  clamp <- function(v, lo, hi) torch::torch_minimum(torch::torch_maximum(v, lo), hi)
  k <- 1L
  while (k < n) {
    i0 <- seq_len(n - k)
    i1 <- (k + 1L):n
    Dg <- D[, i1, drop = FALSE]; Lg <- L[, i1, drop = FALSE]; Hg <- H[, i1, drop = FALSE]
    nD <- D[, i0, drop = FALSE] + Dg
    nL <- clamp(L[, i0, drop = FALSE] + Dg, Lg, Hg)
    nH <- clamp(H[, i0, drop = FALSE] + Dg, Lg, Hg)
    keep <- seq_len(k)
    D <- torch::torch_cat(list(D[, keep, drop = FALSE], nD), dim = 2)
    L <- torch::torch_cat(list(L[, keep, drop = FALSE], nL), dim = 2)
    H <- torch::torch_cat(list(H[, keep, drop = FALSE], nH), dim = 2)
    k <- 2L * k
  }
  clamp(D, L, H)
}

.UNBOUNDED <- 1e30

# Prefix composition of f_i(m) = min(H_i, A_i m + B_i) with A_i >= 0, at
# m = 0 (g o f: A = Ag Af, B = Ag Bf + Bg, H = min(Hg, Ag Hf + Bg)).
affine_min_scan <- function(A, B, H) {
  n <- A$size(2)
  k <- 1L
  while (k < n) {
    i0 <- seq_len(n - k)
    i1 <- (k + 1L):n
    Ag <- A[, i1, drop = FALSE]; Bg <- B[, i1, drop = FALSE]
    nA <- A[, i0, drop = FALSE] * Ag
    nB <- Ag * B[, i0, drop = FALSE] + Bg
    nH <- torch::torch_minimum(H[, i1, drop = FALSE], Ag * H[, i0, drop = FALSE] + Bg)
    keep <- seq_len(k)
    A <- torch::torch_cat(list(A[, keep, drop = FALSE], nA), dim = 2)
    B <- torch::torch_cat(list(B[, keep, drop = FALSE], nB), dim = 2)
    H <- torch::torch_cat(list(H[, keep, drop = FALSE], nH), dim = 2)
    k <- 2L * k
  }
  torch::torch_minimum(H, B)
}

# Sodium mobility in the water that carries the excess (pg_settle_excess()):
# NULL without g_na (g_na = 0: s_na at any concentration). Gapon exchange,
# ESP / (1 - ESP) = K_G SAR with SAR = Na / sqrt(Ca / 2) in mmol L-1, makes the share of
# sodium in the water at a given exchangeable sodium fall as the square root
# of the salt concentration: dilute water strips sodium from the exchange
# complex, salt-laden water leaves it there (valence dilution). s_na holds
# for the water at the leaching concentration cb, whose carry per step is
# ref = a cec (molc m-3, a = w cb dt / (cec dz)); water carrying an excess
# c on top of it holds the concentration cb (ref + c) / ref, and sodium is
# carried at s_na (ref / (ref + c))^g_na, g_na = 0.5 for Gapon.
na_ref <- function(a, cec, p) {
  if (is.null(p$g_na)) return(NULL)
  list(ref = a * cec, g = p$g_na$unsqueeze(2))
}

# Bases above the CEC, with calcite and sodium. In each layer the bases on
# the exchange complex (x), its calcite (Cc, molc m-3) and what arrives from
# above (c_{i-1}) fill the CEC; the rest r_i goes down with the water, which
# carries at most cap_i (calcite solubility times the water leaving the
# layer, per layer volume): c_i = min(cap_i, max(0, c_{i-1} + x_i + Cc_i -
# cec_i)). What the water cannot carry precipitates as calcite (r_i - c_i):
# where the water flux falls with depth (roots take it up) bases accumulate
# as a calcic horizon, and the upper layers are washed of it. Sodium (Na,
# part of x) is held more weakly than Ca and Mg: the excess carries sodium
# at s_na times its share of the exchange complex (see below), at most
# na_cap_i (its own limit, c_na times the water flux: sodium salts are
# soluble and do not take the room of calcite). What stays takes the exchange sites first, up to the
# CEC, the rest is sodium salts (Ns, part of Cc); the other bases fill the
# rest of the CEC and settle with the calcite limit. Without cap
# and calcite this is pg_cascade_excess(). Returns Bx, Cc, Na, Ns and what
# leaves the bottom (out, na_out; molc m-3, times dz for molc m-2).
pg_settle_excess <- function(x, cec, Cc = NULL, Na = NULL, Ns = NULL, cap = NULL, s_na = NULL,
                             na_cap = NULL, conc = NULL) {
  n <- x$size(2)
  zero <- torch::torch_zeros_like(x[, 1:1, drop = FALSE])
  shift <- function(v) torch::torch_cat(list(zero, v[, 1:(n - 1), drop = FALSE]), dim = 2)
  cc <- if (is.null(Cc)) torch::torch_zeros_like(x) else Cc
  hi <- if (is.null(cap)) torch::torch_full_like(x, .UNBOUNDED) else cap
  carry <- clamp_scan(x + cc - cec, torch::torch_zeros_like(x), hi)
  if (is.null(Na)) {
    total <- x + cc + shift(carry)
    Bx <- torch::torch_minimum(total, cec)
    return(list(Bx = Bx, Cc = total - Bx - carry, out = carry[, n]))
  }
  # sodium: its salts are soluble, so the water takes its share of the
  # excess without the calcite limit; the share follows the excess the water
  # carries (carry) and the weaker hold of sodium (s_na)
  ns <- if (is.null(Ns)) torch::torch_zeros_like(x) else Ns
  s <- s_na$unsqueeze(2)
  if (!is.null(conc)) { # the salt-laden water holds sodium back (na_ref())
    ref <- conc$ref$clamp(min = 1e-30)
    s <- (s * (ref / (ref + carry))$pow(conc$g))$clamp(min = 1)
  }
  # the excess c_i flows through the layer during the step and leaves with
  # sodium at the share y = s ESP / (1 + (s - 1) ESP) of its cations: dN/dt
  # = (m_{i-1} - c_i s' N / cec) per step, s' = s / (1 + (s - 1) ESP0) at
  # the sodium of the start of the step (ESP0). Solved exactly over the step,
  # the sodium leaving is m_i = (1 - (1 - e^-k) / k) m_{i-1} + (1 - e^-k)
  # (Na_i + Ns_i), k = c_i s' / cec_i: affine in m_{i-1}. The sodium kept
  # does not depend on the step; a share of the pool (at most all of it)
  # emptied every layer the excess passed through (Merced at 250 kyr: 0 %).
  nt <- Na + ns
  e0 <- (nt / cec$clamp(min = 1e-12))$clamp(min = 0, max = 1)
  k <- (carry * s / (cec * (1 + (s - 1) * e0))$clamp(min = 1e-12))$clamp(max = 1e4)
  ek <- 1 - torch::torch_exp(-k)
  pass <- torch::torch_where(k < 1e-4, k * 0.5 - k$square() / 6, 1 - ek / k$clamp(min = 1e-4))
  m <- affine_min_scan(pass, ek * nt,
                       if (is.null(na_cap)) torch::torch_full_like(x, .UNBOUNDED) else na_cap)
  left <- Na + ns + shift(m) - m # sodium kept in each layer
  na_ex <- torch::torch_minimum(left, cec)
  # the other bases fill the rest of the CEC; what is above it goes down at
  # most at the calcite solubility
  xr <- x - Na
  ccr <- cc - ns
  room <- cec - na_ex
  cr <- clamp_scan(xr + ccr - room, torch::torch_zeros_like(x), hi)
  totr <- xr + ccr + shift(cr)
  Br <- torch::torch_minimum(totr, room)
  list(Bx = Br + na_ex, Cc = totr - Br - cr + left - na_ex, out = cr[, n] + m[, n],
       Na = na_ex, Ns = left - na_ex, na_out = m[, n])
}

# Harvest removal of base cations (Ca, Mg, K; design.md, section 6.5): h_exp
# molc m-2 yr-1 taken from the layers in proportion to the roots, exp(-z /
# zr) normalised over the column, as molc m-3 per step; NULL when no profile
# of the batch is harvested. A layer gives at most its bases (the crop
# yields less where the soil is exhausted).
pg_harvest_demand <- function(p, grid, dt) {
  if (is.null(p$h_exp) || as.numeric(p$h_exp$max()$item()) <= 0) return(NULL)
  z <- grid_tensor(grid$mid, p$zr)
  r <- torch::torch_exp(-z / base_uptake_depth(p))
  r <- r / r$sum(dim = 2, keepdim = TRUE) # share of each layer
  p$h_exp$unsqueeze(2) * r * dt / grid$dz
}

# Water that carries the bases out of each layer (m yr-1, [B, N] or [B, 1]):
# the percolation below the root zone, plus a share fw of the water that
# roots take up on its way down (pg_water_flux()). The water a root takes up
# in a layer first passed through the layers above it, so with fw = 1 the
# upper layers are flushed by the whole infiltration and only the layers
# below the root zone by the percolation; the bases the roots do not take
# up stay where the water was removed. The flux out of the column is
# unchanged (the bottom layer is below the root zone).
pg_leaching_flux <- function(p, forcing, grid) {
  perc <- forcing$perc$unsqueeze(2)
  if (is.null(forcing$prec) || is.null(p$fw)) return(perc)
  perc + p$fw$unsqueeze(2) * (pg_water_flux(p, forcing, grid) - perc)
}

# Water leaving each layer (m yr-1): precipitation enters at the surface,
# roots take it up with depth (e-folding zr) down to the percolation below
# the root zone. With interannual variability of the precipitation
# (forcing$prec_cv, the coefficient of variation of the annual total), a
# year with m times the mean precipitation wets the soil m times deeper:
# the flux is the mean over a lognormal m (mean 1), by Gauss-Hermite
# quadrature, w(z) = perc + E[(m prec - perc)+ exp(-z / (m zr))].
pg_water_flux <- function(p, forcing, grid) {
  z <- grid_tensor(grid$bottom, p$zr)
  perc <- forcing$perc$unsqueeze(2)
  prec <- forcing$prec$unsqueeze(2)
  zr <- p$zr$unsqueeze(2)
  if (is.null(forcing$prec_cv)) return(perc + (prec - perc) * torch::torch_exp(-z / zr))
  s2 <- torch::torch_log1p(forcing$prec_cv$square())$unsqueeze(2)
  s <- s2$sqrt()
  w <- torch::torch_zeros_like(perc * z)
  for (k in seq_along(.GH_NODES)) {
    m <- torch::torch_exp(s * .GH_NODES[k] - s2 / 2)
    w <- w + ((prec * m - perc)$clamp(min = 0) * torch::torch_exp(-z / (zr * m))) * .GH_WEIGHTS[k]
  }
  perc + w
}

# Gauss-Hermite rule for a standard normal variable (7 nodes)
.GH_NODES <- c(-3.750439717725742, -2.366759410734541, -1.154405394739968, 0,
               1.154405394739968, 2.366759410734541, 3.750439717725742)
.GH_WEIGHTS <- c(0.0005482688559722184, 0.03075712396758654, 0.2401231786050126, 0.4571428571428571,
                 0.2401231786050126, 0.03075712396758654, 0.0005482688559722184)
