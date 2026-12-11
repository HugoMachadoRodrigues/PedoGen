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
#' @export
pg_diffusion_operator <- function(D0, zb, grid, dt) {
  n <- grid$n
  dz <- grid$dz
  z_int <- torch::torch_tensor(grid$bottom[-n], dtype = D0$dtype, device = D0$device)
  # D at the N - 1 interfaces between layers: [B, N - 1]
  D <- D0$unsqueeze(2) * torch::torch_exp(-z_int$unsqueeze(1) / zb$unsqueeze(2))
  k <- D * (dt / dz^2)
  B <- D0$size(1)
  zero <- torch::torch_zeros(B, 1, dtype = D0$dtype, device = D0$device)
  k_up <- torch::torch_cat(list(zero, k), dim = 2) # interface above each layer
  k_dn <- torch::torch_cat(list(k, zero), dim = 2) # interface below each layer
  A <- torch::torch_diag_embed(1 + k_up + k_dn) -
    torch::torch_diag_embed(k, offset = 1) -
    torch::torch_diag_embed(k, offset = -1)
  torch::linalg_inv(A)
}

#' Apply a transport operator to a batched state
#'
#' @param op Operator from [pg_diffusion_operator()], `[B, N, N]`.
#' @param x State, `[B, N]`.
#' @return The transported state, `[B, N]`.
#' @export
pg_apply_transport <- function(op, x) {
  torch::torch_bmm(op, x$unsqueeze(3))$squeeze(3)
}
