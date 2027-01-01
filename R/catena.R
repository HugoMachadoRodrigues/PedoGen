# Lateral transport on hillslopes: catenas of chained profiles
# (design.md, section 4.10.4).

#' A hillslope of chained profiles (catena)
#'
#' Describes how the profiles of a batch are chained down a hillslope, per
#' unit width of contour: each profile stands for a segment of horizontal
#' length `length` and gradient `slope`, and passes water, solutes and soil
#' to the profile `receiver` below it. Profiles must be ordered from the top
#' of each hillslope down (`receiver` greater than the profile's own index);
#' a profile without receiver (`NA`) is the foot of its hillslope, from which
#' water, solutes and soil leave (to a stream). Several hillslopes can share
#' a batch, and several profiles may drain to one.
#'
#' @param length Horizontal length of each segment (m), length 1 or `B`.
#' @param slope Gradient of each segment (m m-1), length `B`.
#' @param receiver Index of the profile downslope of each profile, `NA` at
#'   the foot. Default: one hillslope, profiles in order from the top.
#' @return A list of class `pg_catena`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_catena.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' pg_catena(length = 20, slope = c(0.02, 0.15, 0.25, 0.1, 0.02))
pg_catena <- function(length, slope, receiver = NULL) {
  B <- length(slope)
  if (is.null(receiver)) receiver <- c(seq_len(B)[-1], NA)
  if (!length(length) %in% c(1L, B) || length(receiver) != B) {
    stop("`length` must have length 1 or B, `receiver` length B.", call. = FALSE)
  }
  length <- rep_len(length, B)
  if (any(length <= 0) || any(slope < 0)) stop("`length` must be positive and `slope` non-negative.", call. = FALSE)
  r <- as.integer(receiver)
  if (any(!is.na(r) & (r <= seq_len(B) | r > B))) {
    stop("Each `receiver` must be a profile further down (a larger index), or NA.", call. = FALSE)
  }
  structure(list(length = length, slope = slope, receiver = r, B = B), class = "pg_catena")
}

#' @export
print.pg_catena <- function(x, ...) {
  cat(sprintf("<pg_catena> %d profile(s), %d foot(s)\n", x$B, sum(is.na(x$receiver))))
  print(data.frame(profile = seq_len(x$B), length = x$length, slope = x$slope, receiver = x$receiver))
  invisible(x)
}

# [B, B] matrix R with R[b, d] = 1 when profile d drains to profile b.
catena_receive <- function(catena, like) {
  B <- catena$B
  R <- matrix(0, B, B)
  d <- which(!is.na(catena$receiver))
  R[cbind(catena$receiver[d], d)] <- 1
  new_tensor(R, dtype = like$dtype, device = like$device)
}

#' Water routed down a catena
#'
#' Of the water that enters a profile, the local percolation (`perc` of the
#' forcing, per m2) and what comes from upslope, a share `f_b` flows on
#' laterally to the profile below, the rest percolates down: per unit width
#' of contour, `W_b = q_b L_b + sum_d Q_d` (`d` draining to `b`),
#' `Q_b = f_b W_b` and the vertical percolation is `(1 - f_b) W_b / L_b`.
#' The lateral share grows with the gradient (Darcy flow along the slope),
#' `f_b = f_lat S_b / (S_b + 0.1)`: half of `f_lat` on a 10 % slope, little
#' on flat summits and toeslopes, where the water from upslope percolates.
#' Profiles at the foot of the slope then get more water than the rain
#' gives them.
#'
#' @param catena A [pg_catena()].
#' @param p A `pg_params` list (`f_lat`).
#' @param forcing A [pg_forcing()] list: local percolation.
#' @return A list of two tensors of length `B`: `perc` (vertical
#'   percolation, m yr-1) and `lateral` (lateral flow leaving each profile,
#'   m2 yr-1 per m of contour).
#' @examplesIf torch::torch_is_installed()
#' ct <- pg_catena(length = 20, slope = c(0.02, 0.15, 0.25, 0.1, 0.02))
#' w <- pg_catena_water(ct, pg_params(B = 5), pg_forcing(perc = 0.25, B = 5))
#' round(as.numeric(w$perc), 3)    # vertical percolation, m yr-1
#' round(as.numeric(w$lateral), 3) # lateral flow leaving each profile
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_catena_water.html>
#' @export
pg_catena_water <- function(catena, p, forcing) {
  q <- forcing$perc
  L <- new_tensor(catena$length, dtype = q$dtype, device = q$device)
  R <- catena_receive(catena, q)
  S <- new_tensor(catena$slope, dtype = q$dtype, device = q$device)
  f <- p$f_lat * S / (S + .S_LAT)
  # (I - diag(f) R) Q = f q L, lower triangular (receivers further down)
  A <- torch::torch_eye(catena$B, dtype = q$dtype, device = q$device) - f$unsqueeze(2) * R
  Q <- torch::linalg_solve_triangular(A, (f * q * L)$unsqueeze(2), upper = FALSE)$squeeze(2)
  W <- q * L + torch::torch_matmul(R, Q)
  list(perc = W * (1 - f) / L, lateral = Q)
}

.S_LAT <- 0.1 # gradient at which half of f_lat flows laterally

# Lateral transport of exchangeable bases with the lateral flow (before
# leaching, design.md, section 4.10.4): each layer of profile b loses
# Q_b l_i cb BS_i / L_b (molc m-3 yr-1) to the same layer of its receiver
# (l: depth distribution of the lateral flow, exp(-z / z_lat), sum l dz =
# 1). Backward Euler, one lower triangular system per layer across the
# profiles; sodium moves s_na times faster. Returns the new Bx (and Na)
# and what leaves the foot of each hillslope (molc m-2 of the foot profile).
catena_bases_step <- function(Bx, cec, Na, p, cw, catena, grid, dt) {
  B <- catena$B
  n <- grid$n
  z <- grid_tensor(grid$mid, Bx)
  l <- torch::torch_exp(-z / p$z_lat$unsqueeze(2))
  l <- l / (l$sum(dim = 2, keepdim = TRUE) * grid$dz)
  L <- new_tensor(catena$length, dtype = Bx$dtype, device = Bx$device)
  R <- catena_receive(catena, Bx)
  foot <- new_tensor(as.numeric(is.na(catena$receiver)), dtype = Bx$dtype, device = Bx$device)
  rate <- (cw$lateral * p$cb / L)$unsqueeze(2) * l / cec$clamp(min = 1e-9) # [B, N], yr-1
  dt_n <- if (inherits(dt, "torch_tensor")) dt[1, 1] else dt
  solve <- function(x, a) {
    adt <- (a * dt_n)$t() # [N, B]
    # row b: x_b (1 + a_b dt) - sum_d R[b, d] a_d dt L_d / L_b x_d = x_b(old)
    M <- torch::torch_diag_embed(adt + 1) -
      R$unsqueeze(1) * (adt * L)$unsqueeze(2) / L$view(c(1, -1, 1))
    y <- torch::linalg_solve_triangular(M, x$t()$unsqueeze(3), upper = FALSE)$squeeze(3)$t()
    list(x = y, out = ((a * y)$sum(dim = 2) * grid$dz * dt_n) * foot)
  }
  if (is.null(Na)) {
    s <- solve(Bx, rate)
    return(list(Bx = s$x, out = s$out))
  }
  rest <- solve(Bx - Na, rate)
  na <- solve(Na, rate * p$s_na$unsqueeze(2))
  list(Bx = rest$x + na$x, Na = na$x, out = rest$out + na$out, na_out = na$out)
}

# Soil creep between the profiles of a catena (design.md, section 4.10.4).
# The soil flux leaving profile b is k_creep S_b (m2 yr-1 per m of contour),
# with velocity decreasing with depth as exp(-z / z_creep). In a (sub)step
# layer i of profile b passes a share phi_bi = v_bi dt / L_b of its volume to
# the same layer of its receiver and gains the material of the layers of the
# profiles above. Each layer's material then has thickness h_i = (1 - phi_i
# + gains_i) dz; the column is remapped on the fixed grid (conservative
# overlap), parent material filling the base where the column has thinned
# (soil production, under erosion) and material below the column leaving it
# where it has thickened (burial, under deposition). Built once per
# simulation; sub-steps keep phi below 1/2.
pg_creep_operator <- function(p, catena, grid, dt) {
  B <- catena$B
  n <- grid$n
  dz <- grid$dz
  like <- p$k_creep
  z <- grid_tensor(grid$mid, like)
  u <- torch::torch_exp(-z / p$z_creep$unsqueeze(2))
  u <- u / (u$sum(dim = 2, keepdim = TRUE) * dz) # sum u dz = 1
  S <- new_tensor(catena$slope, dtype = like$dtype, device = like$device)
  L <- new_tensor(catena$length, dtype = like$dtype, device = like$device)
  v <- (p$k_creep * S)$unsqueeze(2) * u # [B, N], m yr-1
  dt_n <- if (inherits(dt, "torch_tensor")) dt[1, 1] else dt
  dt_val <- if (inherits(dt_n, "torch_tensor")) dt_n$item() else dt_n
  phi_max <- as.numeric(torch::as_array((v / L$unsqueeze(2))$max()$detach()$cpu())) * dt_val
  n_sub <- max(1L, as.integer(ceiling(phi_max / 0.5)))
  dts <- dt_n / n_sub
  R <- catena_receive(catena, like)
  out <- v * dts / L$unsqueeze(2) # share of each layer leaving
  gain_vol <- torch::torch_matmul(R, v) * dts / L$unsqueeze(2) # volume gained per layer volume
  h <- (1 - out + gain_vol) * dz # [B, N]
  Z <- h$cumsum(dim = 2)
  Z0 <- torch::torch_cat(list(torch::torch_zeros_like(Z[, 1:1, drop = FALSE]), Z[, 1:(n - 1), drop = FALSE]), dim = 2)
  top <- grid_tensor(grid$top, like)$unsqueeze(3) # grid layer j (rows)
  bot <- grid_tensor(grid$bottom, like)$unsqueeze(3)
  ov <- (torch::torch_minimum(Z$unsqueeze(2), bot) - torch::torch_maximum(Z0$unsqueeze(2), top))$clamp(min = 0)
  W <- ov / h$unsqueeze(2) # [B, N (grid), N (material)]
  ZN <- Z[, n:n, drop = FALSE] # [B, 1]
  fill <- ((grid_tensor(grid$bottom, like) - torch::torch_maximum(ZN, grid_tensor(grid$top, like))) / dz)$clamp(min = 0)
  buried <- ((Z - Z0$clamp(min = grid$depth)) / h)$clamp(min = 0)
  foot <- new_tensor(as.numeric(is.na(catena$receiver)), dtype = like$dtype, device = like$device)
  list(W = W, fill = fill, buried = buried, out = out, v = v, R = R, L = L, dts = dts,
       n_sub = n_sub, foot = foot, dz_ = dz)
}

# Applies the creep operator to one state variable x ([B, N]) with parent
# material `parent` ([B]); returns the new x and, per profile, the amount
# that entered at the base (`produced`), left at the base (`buried`) and
# left the foot of the hillslope (`exported`), per m2 of the profile.
pg_creep_apply <- function(op, x, parent) {
  zero <- torch::torch_zeros_like(x[, 1])
  produced <- buried <- exported <- zero
  for (k in seq_len(op$n_sub)) {
    leave <- x * op$out
    y <- x - leave + torch::torch_matmul(op$R, op$v * x) * op$dts / op$L$unsqueeze(2)
    exported <- exported + leave$sum(dim = 2) * op$foot * op$dz_
    buried <- buried + (y * op$buried)$sum(dim = 2) * op$dz_
    add <- op$fill * parent$unsqueeze(2)
    produced <- produced + add$sum(dim = 2) * op$dz_
    x <- torch::torch_bmm(op$W, y$unsqueeze(3))$squeeze(3) + add
  }
  list(x = x, produced = produced, buried = buried, exported = exported)
}
