#' Vertical distribution of carbon input
#'
#' Share of the total input received by each layer, per unit volume, for an
#' exponential root/litter profile with e-folding depth `lambda`, integrated
#' exactly over each layer and normalised over the column, so that
#' `sum(w) * dz = 1`.
#'
#' @param lambda Tensor of length `B` (m).
#' @param grid A [pg_grid()].
#' @return A `[B, N]` tensor (m-1).
#' @export
#' @examples
#' g <- pg_grid(1, 0.05)
#' w <- pg_carbon_input_profile(torch::torch_tensor(0.15, dtype = torch::torch_float64()), g)
#' # the shares integrate to one over the column
#' sum(as.numeric(w)) * g$dz
pg_carbon_input_profile <- function(lambda, grid) {
  opts <- list(dtype = lambda$dtype, device = lambda$device)
  top <- do.call(torch::torch_tensor, c(list(grid$top), opts))$unsqueeze(1)
  bot <- do.call(torch::torch_tensor, c(list(grid$bottom), opts))$unsqueeze(1)
  l <- lambda$unsqueeze(2)
  share <- torch::torch_exp(-top / l) - torch::torch_exp(-bot / l)
  share / share$sum(dim = 2, keepdim = TRUE) / grid$dz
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
#' @param Cf,Cs States, `[B, N]` (kg C m-3).
#' @param p A `pg_params` list.
#' @param input `[B, N]` input profile from [pg_carbon_input_profile()].
#' @param dt Time step (yr).
#' @return A list with the new `Cf`, `Cs` and `respired`, the carbon lost as
#'   CO2 during the step, `[B, N]` (kg C m-3).
#' @export
#' @examples
#' g <- pg_grid(1, 0.1)
#' p <- pg_params()
#' input <- p$I_tot$unsqueeze(2) * pg_carbon_input_profile(p$lambda, g)
#' s <- pg_initial_state(g)
#' step <- pg_carbon_step(s$Cf, s$Cs, p, input, dt = 10)
#' step$Cf[1, 1:3]
pg_carbon_step <- function(Cf, Cs, p, input, dt) {
  I <- p$I_tot$unsqueeze(2) * input
  kf <- p$kf$unsqueeze(2)
  ks <- p$ks$unsqueeze(2)
  h <- p$h$unsqueeze(2)

  ef <- torch::torch_exp(-kf * dt)
  Cf_new <- Cf * ef + I / kf * (1 - ef)
  decayed_f <- Cf + I * dt - Cf_new

  S <- h * decayed_f / dt
  es <- torch::torch_exp(-ks * dt)
  Cs_new <- Cs * es + S / ks * (1 - es)
  decayed_s <- Cs + S * dt - Cs_new

  list(Cf = Cf_new, Cs = Cs_new, respired = (1 - h) * decayed_f + decayed_s)
}
