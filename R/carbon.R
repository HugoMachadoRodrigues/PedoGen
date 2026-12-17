#' Vertical distribution of carbon input
#'
#' Share of the total input received by each layer, per unit volume, for an
#' exponential root/litter profile with e-folding depth `lambda`, integrated
#' exactly over each layer and normalised over the column, so that
#' `sum(w) * dz = 1`.
#'
#' With `f_lit`, that share of the input enters the surface layer instead,
#' as aboveground litter, and the rest follows the roots.
#'
#' @param lambda Tensor of length `B` (m).
#' @param grid A [pg_grid()].
#' @param f_lit Optional tensor of length `B`: share of the input entering
#'   the surface layer as litter (kept within 0-1).
#' @return A `[B, N]` tensor (m-1).
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' w <- pg_carbon_input_profile(torch::torch_tensor(0.15, dtype = torch::torch_float64()), g)
#' # the shares integrate to one over the column
#' sum(as.numeric(w)) * g$dz
pg_carbon_input_profile <- function(lambda, grid, f_lit = NULL) {
  opts <- list(dtype = lambda$dtype, device = lambda$device)
  top <- do.call(torch::torch_tensor, c(list(grid$top), opts))$unsqueeze(1)
  bot <- do.call(torch::torch_tensor, c(list(grid$bottom), opts))$unsqueeze(1)
  l <- lambda$unsqueeze(2)
  share <- torch::torch_exp(-top / l) - torch::torch_exp(-bot / l)
  w <- share / share$sum(dim = 2, keepdim = TRUE) / grid$dz
  if (is.null(f_lit)) return(w)
  f <- f_lit$clamp(0, 1)$unsqueeze(2)
  surface <- do.call(torch::torch_tensor, c(list(c(1 / grid$dz, rep(0, grid$n - 1L))), opts))$unsqueeze(1)
  w * (1 - f) + surface * f
}

# TRUE when an optional parameter is set: non-zero, or being estimated.
uses <- function(x) !is.null(x) && (x$requires_grad || as.numeric(x$abs()$max()$item()) > 0)

# Decay rates relative to the surface, exp(-kz z) at the layer midpoints,
# or NULL when kz is 0 everywhere.
carbon_depth_factor <- function(p, grid) {
  if (is.null(p$kz)) return(NULL)
  kz <- p$kz$clamp(min = 0)
  if (!kz$requires_grad && as.numeric(kz$max()$item()) == 0) return(NULL)
  mid <- grid_tensor((grid$top + grid$bottom) / 2, kz)
  torch::torch_exp(-kz$unsqueeze(2) * mid)
}

#' One time step of the two-pool carbon model
#'
#' Integrates, layer by layer,
#' `dCf/dt = I(z) - kf Cf` exactly, and
#' `dCs/dt = S - ks Cs` exactly, where `S = h * (decay of Cf) / dt` is the
#' mean transfer rate from the fast pool during the step. The scheme is stable
#' for any `dt`, conserves mass by construction, and has the exact steady
#' state (`Cf = I / kf`, `Cs = h I / ks`).
#'
#' With `Cp`, the part of the slow pool occluded in aggregates is followed
#' too: it receives the share `f_ag` of the transfer and decays at `ks`
#' like the rest of the slow pool (`dCp/dt = f_ag S - ks Cp`), so the slow
#' pool as a whole is unchanged. See [pg_aggregate_release()] for what the
#' plough does to it.
#'
#' @param Cf,Cs States, `[B, N]` (kg C m-3).
#' @param Cp Optional state: aggregate-occluded carbon, a part of `Cs`,
#'   `[B, N]` (kg C m-3).
#' @param p A `pg_params` list.
#' @param input `[B, N]` input profile from [pg_carbon_input_profile()].
#' @param dt Time step (yr).
#' @param depth Optional `[B, N]` multiplier of both decay rates by layer
#'   (decay slowing with depth, see the parameter `kz`).
#' @param clay Optional `[B, N]` clay (kg m-3): with the parameter `b_clay`,
#'   the slow decay rate is `ks (clay / 200)^-b_clay` in each layer (mineral
#'   protection).
#' @return A list with the new `Cf`, `Cs` (and `Cp` when given) and
#'   `respired`, the carbon lost as CO2 during the step, `[B, N]` (kg C m-3).
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' p <- pg_params()
#' input <- p$I_tot$unsqueeze(2) * pg_carbon_input_profile(p$lambda, g)
#' s <- pg_initial_state(g)
#' step <- pg_carbon_step(s$Cf, s$Cs, p, input, dt = 10)
#' step$Cf[1, 1:3]
pg_carbon_step <- function(Cf, Cs, p, input, dt, Cp = NULL, depth = NULL, clay = NULL) {
  I <- p$I_tot$unsqueeze(2) * input
  kf <- p$kf$unsqueeze(2)
  ks <- p$ks$unsqueeze(2)
  if (!is.null(depth)) {
    kf <- kf * depth
    ks <- ks * depth
  }
  if (!is.null(clay) && uses(p$b_clay)) {
    ks <- ks * (clay$clamp(min = 1) / 200)$pow(-p$b_clay$clamp(min = 0)$unsqueeze(2))
  }
  h <- p$h$unsqueeze(2)

  ef <- torch::torch_exp(-kf * dt)
  Cf_new <- Cf * ef + I / kf * (1 - ef)
  decayed_f <- Cf + I * dt - Cf_new

  S <- h * decayed_f / dt
  es <- torch::torch_exp(-ks * dt)
  Cs_new <- Cs * es + S / ks * (1 - es)
  decayed_s <- Cs + S * dt - Cs_new

  out <- list(Cf = Cf_new, Cs = Cs_new, respired = (1 - h) * decayed_f + decayed_s)
  if (!is.null(Cp)) out$Cp <- Cp * es + p$f_ag$unsqueeze(2) * S / ks * (1 - es)
  out
}

#' Release of aggregate-occluded carbon by the plough
#'
#' Ploughing breaks the aggregates of the ploughed layer and exposes the
#' particulate carbon they occlude, which then decays like fresh residues.
#' In the layer share `s` above the plough depth `z_till`, the occluded
#' carbon `Cp` (a part of the slow pool `Cs`) is released to the fast pool
#' at the rate `k_ag`, exactly over the step:
#' `released = Cp (1 - exp(-k_ag s dt))`. Without tillage nothing changes.
#' See `design/design.md`, section 4.1.
#'
#' @param state A state list with `Cf`, `Cs` and `Cp`, `[B, N]` tensors.
#' @param p A `pg_params` list (`z_till`, `k_ag`).
#' @param grid A [pg_grid()].
#' @param dt Time step (yr).
#' @return The state with `Cf`, `Cs` and `Cp` updated.
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(0.6, 0.05)
#' p <- pg_params(z_till = 0.25)
#' s <- pg_initial_state(g)
#' s$Cs <- s$Cs + 10
#' s$Cp <- s$Cs * 0.4
#' out <- pg_aggregate_release(s, p, g, dt = 1)
#' as.numeric(out$Cp[1, ])
pg_aggregate_release <- function(state, p, grid, dt) {
  top <- grid_tensor(grid$top, p$z_till)
  s <- ((p$z_till$unsqueeze(2) - top) / grid$dz)$clamp(min = 0, max = 1)
  released <- state$Cp * (1 - torch::torch_exp(-p$k_ag$unsqueeze(2) * s * dt))
  state$Cp <- state$Cp - released
  state$Cs <- state$Cs - released
  state$Cf <- state$Cf + released
  state
}
