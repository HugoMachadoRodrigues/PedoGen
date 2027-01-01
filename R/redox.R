# Redox and iron redistribution (design.md, section 4.10.2).

#' Share of the year each layer is saturated
#'
#' The water table oscillates over the year around its mean depth `wt`
#' with half-range `wt_amp` (a sinusoid), so a layer at depth `z` is below
#' it for a share `1/2 + asin((z - wt) / wt_amp) / pi` of the year (0 above
#' `wt - wt_amp`, 1 below `wt + wt_amp`). A perched water table stands on a
#' slowly permeable layer at depth `wt_base`: below it the soil is not
#' saturated (for groundwater, `wt_base` is infinite). See
#' `design/design.md`, section 4.10.2.
#'
#' @param forcing A [pg_forcing()] list with `wt` (and optionally `wt_amp`,
#'   `wt_base`).
#' @param grid A [pg_grid()].
#' @return A `[B, N]` tensor of shares between 0 and 1.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_saturation.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' f <- pg_forcing(wt = 0.8, wt_amp = 0.4)
#' round(as.numeric(pg_saturation(f, pg_grid(2, 0.2))), 2)
pg_saturation <- function(forcing, grid) {
  if (is.null(forcing$wt)) stop("The forcing has no water table (`pg_forcing(wt = )`).", call. = FALSE)
  z <- grid_tensor(grid$mid, forcing$wt)
  wt <- forcing$wt$unsqueeze(2)
  amp <- (if (is.null(forcing$wt_amp)) torch::torch_zeros_like(forcing$wt) else forcing$wt_amp)$clamp(min = 1e-3)$unsqueeze(2)
  f <- torch::torch_asin(((z - wt) / amp)$clamp(min = -1, max = 1)) / pi + 0.5
  if (!is.null(forcing$wt_base)) {
    # share of the layer above the slowly permeable layer
    top <- grid_tensor(grid$top, forcing$wt)
    f <- f * ((forcing$wt_base$unsqueeze(2) - top) / grid$dz)$clamp(min = 0, max = 1)
  }
  f
}

#' Redox operators: reduction and redistribution of iron oxides
#'
#' In the saturated part of the year, microbes that respire the fresh
#' organic matter reduce iron oxides: a layer loses its oxides at the rate
#' `k_red A(T) s g` (written `r` below), with `s` the saturated share of the year
#' ([pg_saturation()]), `A(T)` the Arrhenius factor of weathering and
#' `g = I / (I + oc_red)` the supply of fresh carbon (`I`, the carbon input
#' of the layer, kg C m-3 yr-1). Ferrous iron is mobile: it moves down with
#' the percolating water (velocity `q / r_fe`), spreads by dispersion
#' (`d_fe`), is oxidised where the soil is aerated (rate `k_ox (1 - s)`),
#' where it precipitates as redox concentrations (mottles), and leaves the
#' column with flowing groundwater (rate `k_lat s`) or through the base.
#' Within a step this transport is at steady state (Fe(II) lives for days to
#' months): a source `M` gives `K c = M`, with `K` the transport and
#' reaction operator, and redeposits `diag(k_ox (1 - s)) K^-1 M`. The oxides
#' then follow the linear system `dFo/dt = Q Fo`,
#' `Q = (diag(k_ox (1 - s)) K^-1 - I) diag(r)`, integrated exactly over a
#' step (`exp(Q dt)`, built once per simulation): the result does not
#' depend on the step length, and `Q` is a Metzler matrix, so the oxides
#' stay non-negative. Oxides of the matrix are reduced at the rate `r`
#' alone (`exp(-r dt)`); what is redeposited goes to the redox
#' concentrations (`Fm`).
#'
#' @param p A `pg_params` list.
#' @param forcing A [pg_forcing()] list with a water table.
#' @param grid A [pg_grid()].
#' @param dt Time step (yr): a number or a `[B, 1]` tensor.
#' @return A list with `E` (`[B, N, N]`, the oxides after a step per unit of
#'   oxides at its start), `keep` (`[B, N]`, `exp(-r dt)`, the share of the
#'   matrix oxides left unreduced), `rate` (`r`, yr-1) and `saturation`.
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' op <- pg_redox_operator(pg_params(), pg_forcing(wt = 0.5, wt_amp = 0.3), g, dt = 50)
#' round(as.numeric(op$keep[1, ]), 3) # matrix oxides left unreduced after 50 yr
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_redox_operator.html>
#' @export
pg_redox_operator <- function(p, forcing, grid, dt) {
  n <- grid$n
  dz <- grid$dz
  sat <- pg_saturation(forcing, grid)
  temp_k <- forcing$temp + 273.15
  arrhenius <- torch::torch_exp(-p$Ea / .R_GAS * (1 / temp_k - 1 / .T_REF))
  supply <- p$I_tot$unsqueeze(2) * pg_carbon_input_profile(p$lambda, grid) # kg C m-3 yr-1
  g <- supply / (supply + p$oc_red$unsqueeze(2))
  rate <- (p$k_red * arrhenius)$unsqueeze(2) * sat * g
  ox <- p$k_ox$unsqueeze(2) * (1 - sat)
  lat <- p$k_lat$unsqueeze(2) * sat
  # transport of Fe(II): dispersion (zero flux at the surface and the base)
  # and advection down with the water, out through the base (upwind)
  B <- sat$size(1)
  k <- (p$d_fe / dz^2)$unsqueeze(2)$expand(c(B, n - 1))
  v <- (forcing$perc / p$r_fe / dz)$unsqueeze(2)
  zero <- torch::torch_zeros(B, 1, dtype = sat$dtype, device = sat$device)
  k_up <- torch::torch_cat(list(zero, k), dim = 2)
  k_dn <- torch::torch_cat(list(k, zero), dim = 2)
  K <- torch::torch_diag_embed(ox + lat + k_up + k_dn + v + 1e-12) -
    torch::torch_diag_embed(k, offset = 1) -
    torch::torch_diag_embed(k + v$expand(c(B, n - 1)), offset = -1)
  redeposit <- ox$unsqueeze(3) * torch::linalg_inv(K) # [B, N, N]
  eye <- torch::torch_eye(n, dtype = sat$dtype, device = sat$device)$unsqueeze(1)
  Q <- (redeposit - eye) * rate$unsqueeze(2)
  dt_t <- if (inherits(dt, "torch_tensor")) dt$reshape(c(-1, 1, 1)) else dt
  list(E = torch::torch_matrix_exp(Q * dt_t), keep = torch::torch_exp(-rate * dt),
       rate = rate, saturation = sat)
}

# One step of redox (design.md, section 4.10.2): the oxides Fo are reduced,
# moved as Fe(II) and redeposited as redox concentrations (Fm, part of Fo).
# Returns the new Fo and Fm and the iron that left the column (kg Fe m-2).
pg_redox_step <- function(Fo, Fm, op, grid) {
  Fo_new <- torch::torch_bmm(op$E, Fo$unsqueeze(3))$squeeze(3)
  matrix_new <- (Fo - Fm) * op$keep
  list(Fo = Fo_new, Fm = (Fo_new - matrix_new)$clamp(min = 0),
       lost = (Fo - Fo_new)$sum(dim = 2) * grid$dz)
}
