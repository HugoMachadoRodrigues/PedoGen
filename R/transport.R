#' Implicit operator for vertical diffusion (bioturbation)
#'
#' Builds the backward-Euler operator for
#' `dC/dt = d/dz (D(z) dC/dz)` with `D(z) = D0 exp(-z / zb)` and zero flux at
#' the surface and the base of the column. The finite-volume operator `L` is
#' symmetric with columns summing to zero, so `A = I - dt L` conserves mass
#' exactly and is stable for any `dt`. The inverse is formed once per
#' simulation because `D` does not change in time.
#'
#' @param D0,zb Tensors of length `B` (m2 yr-1, m).
#' @param grid A [pg_grid()].
#' @param dt Time step (yr).
#' @return A `[B, N, N]` tensor `A^-1`; apply with [pg_apply_transport()].
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_diffusion_operator.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' op <- pg_diffusion_operator(torch::torch_tensor(1e-3, dtype = torch::torch_float64()),
#'                             torch::torch_tensor(0.3, dtype = torch::torch_float64()), g, dt = 100)
#' x <- torch::torch_zeros(1, g$n, dtype = torch::torch_float64())
#' x[1, 1] <- 1
#' y <- pg_apply_transport(op, x)
#' # mass is conserved
#' c(before = as.numeric(x$sum()), after = as.numeric(y$sum()))
pg_diffusion_operator <- function(D0, zb, grid, dt) {
  k <- interface_diffusivity(D0, zb, grid) * (dt / grid$dz^2)
  one <- torch::torch_ones(D0$size(1), grid$n, dtype = D0$dtype, device = D0$device)
  torch::linalg_inv(torch::torch_diag_embed(one) + exchange_matrix(k))
}

# D at the N - 1 interfaces between layers (m2 yr-1), [B, N - 1].
interface_diffusivity <- function(D0, zb, grid) {
  z_int <- new_tensor(grid$bottom[-grid$n], dtype = D0$dtype, device = D0$device)
  D0$unsqueeze(2) * torch::torch_exp(-z_int$unsqueeze(1) / zb$unsqueeze(2))
}

# Exchange between neighbouring layers at the rates `k`, [B, N - 1], one per
# interface: the matrix M, [B, N, N], symmetric with rows and columns that
# sum to zero, whose product M x is what each layer loses to its neighbours.
exchange_matrix <- function(k) {
  zero <- torch::torch_zeros(k$size(1), 1, dtype = k$dtype, device = k$device)
  k_up <- torch::torch_cat(list(zero, k), dim = 2) # interface above each layer
  k_dn <- torch::torch_cat(list(k, zero), dim = 2) # interface below each layer
  torch::torch_diag_embed(k_up + k_dn) -
    torch::torch_diag_embed(k, offset = 1) -
    torch::torch_diag_embed(k, offset = -1)
}

#' Apply a transport operator to a batched state
#'
#' @param op Operator from [pg_diffusion_operator()], `[B, N, N]`.
#' @param x State, `[B, N]`.
#' @return The transported state, `[B, N]`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_apply_transport.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(0.5, 0.05)
#' op <- pg_tillage_operator(torch::torch_tensor(0.2, dtype = torch::torch_float64()), g)
#' x <- torch::torch_tensor(matrix(seq_len(g$n), 1), dtype = torch::torch_float64())
#' pg_apply_transport(op, x)
pg_apply_transport <- function(op, x) {
  torch::torch_bmm(op, x$unsqueeze(3))$squeeze(3)
}

#' Operator for tillage (mixing of the ploughed layer)
#'
#' Ploughing homogenises the layer above `z_till` once a step. Each layer
#' takes the share `s_i` of its thickness that lies above `z_till` (0 to 1)
#' from the mean of the ploughed layer and keeps the rest:
#' `x_i' = (1 - s_i) x_i + s_i sum_j s_j x_j / sum_j s_j`. The columns of the
#' operator sum to one, so mass is conserved, and it is piecewise linear in
#' `z_till`. With `z_till = 0` it is the identity. See `design/design.md`,
#' section 6.5.
#'
#' @param z_till Tensor of length `B`: depth of the ploughed layer (m).
#' @param grid A [pg_grid()].
#' @return A `[B, N, N]` tensor; apply with [pg_apply_transport()].
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_tillage_operator.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(0.5, 0.05)
#' op <- pg_tillage_operator(torch::torch_tensor(0.2, dtype = torch::torch_float64()), g)
pg_tillage_operator <- function(z_till, grid) {
  top <- grid_tensor(grid$top, z_till)
  s <- ((z_till$unsqueeze(2) - top) / grid$dz)$clamp(min = 0, max = 1) # [B, N]
  S <- s$sum(dim = 2, keepdim = TRUE)$clamp(min = 1e-12)
  torch::torch_diag_embed(1 - s) + s$unsqueeze(3) * (s / S)$unsqueeze(2)
}

#' Surface erosion operator
#'
#' Erosion lowers the soil surface at `e_rate` (m yr-1): on the fixed grid,
#' measured from the surface, the column moves up by `e_rate dt` in a step,
#' the top of the surface layer leaves and parent material enters at the
#' base. Each layer takes the share `f = e_rate dt / dz` of the layer below
#' (upwind, conservative): `x_i' = (1 - f) x_i + f x_{i+1}`, with the parent
#' material below the last layer; sub-steps keep `f` at most 1/2. See
#' `design/design.md`, section 6.5.
#'
#' @param e_rate Tensor of length `B`: erosion rate (m yr-1).
#' @param grid A [pg_grid()].
#' @param dt Step (yr), a number or a `[B, 1]` tensor.
#' @return A list for [pg_erosion_apply()].
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_erosion_operator.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' e <- torch::torch_tensor(1e-3, dtype = torch::torch_float64())
#' op <- pg_erosion_operator(e, g, dt = 10)
#' x <- torch::torch_tensor(matrix(seq(20, 1), 1), dtype = torch::torch_float64())
#' pg_erosion_apply(op, x, parent = torch::torch_zeros(1, dtype = torch::torch_float64()))$x
pg_erosion_operator <- function(e_rate, grid, dt) {
  f <- e_rate$unsqueeze(2) * dt / grid$dz # [B, 1] (or [B, 1] from a [B, 1] dt)
  if (isTRUE(as.numeric(torch::as_array(f$min()$detach()$cpu())) < 0)) {
    stop("The erosion rate `e_rate` must not be negative.", call. = FALSE)
  }
  f_max <- as.numeric(torch::as_array(f$max()$detach()$cpu()))
  n_sub <- max(1L, as.integer(ceiling(f_max / 0.5)))
  list(f = f / n_sub, n_sub = n_sub, dz = grid$dz)
}

#' Applies a surface erosion operator
#'
#' @param op A [pg_erosion_operator()].
#' @param x `[B, N]` tensor of a state variable (per m3).
#' @param parent Tensor of length `B`: its value in the parent material.
#' @return A list: the new `x` and `eroded`, the amount that left the
#'   surface (per m2).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_erosion_apply.html>
#' @export
#' @rdname pg_erosion_operator
pg_erosion_apply <- function(op, x, parent) {
  n <- x$size(2)
  eroded <- torch::torch_zeros_like(x[, 1])
  for (k in seq_len(op$n_sub)) {
    eroded <- eroded + (x[, 1:1, drop = FALSE] * op$f)$squeeze(2) * op$dz
    below <- torch::torch_cat(list(x[, 2:n, drop = FALSE], parent$unsqueeze(2)), dim = 2)
    x <- x + (below - x) * op$f
  }
  list(x = x, eroded = eroded)
}
