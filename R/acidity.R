# Soil reaction and exchangeable aluminium, derived from the exchange
# complex (design.md, section 4.7). Not state variables: functions of the
# simulated bases and CEC, differentiable in the parameters.

.PH_RANGE <- c(3.5, 7.5) # non-calcareous soils
.AL_WIDTH <- 0.25 # pH units over which Al replaces H on the exchange complex

#' pH of simulated layers
#'
#' pH (H2O) from base saturation with a Henderson-Hasselbalch-type relation,
#' `pH = ph50 + ph_slope * log10(BS / (1 - BS))`, limited to 3.5-7.5
#' (non-calcareous soils). Needs exchangeable bases (`"leaching"` or
#' `"biocycling"` in [pg_simulate()]).
#'
#' @inheritParams pg_cec
#' @return A `[B, N]` tensor.
#' @export
pg_ph <- function(state, params = NULL) {
  if (inherits(state, "pg_sim")) {
    if (is.null(params)) params <- state$params
    state <- state$state
  }
  bs <- pg_base_saturation(state, params)$clamp(min = 1e-6, max = 1 - 1e-6)
  ph <- params$ph50$unsqueeze(2) + params$ph_slope$unsqueeze(2) * torch::torch_log10(bs / (1 - bs))
  ph$clamp(min = .PH_RANGE[1], max = .PH_RANGE[2])
}

#' Exchangeable aluminium of simulated layers
#'
#' The exchangeable acidity (CEC minus exchangeable bases) is shared between
#' aluminium and hydrogen; the aluminium fraction rises from 0 to 1 as the
#' pH ([pg_ph()]) falls below `ph_al`:
#' `Al = (CEC - Bx) / (1 + exp((pH - ph_al) / 0.25))`.
#'
#' @inheritParams pg_cec
#' @return A `[B, N]` tensor, molc m-3.
#' @export
pg_exchangeable_al <- function(state, params = NULL) {
  if (inherits(state, "pg_sim")) {
    if (is.null(params)) params <- state$params
    state <- state$state
  }
  acidity <- (pg_cec(state, params) - state$Bx)$clamp(min = 0)
  acidity * torch::torch_sigmoid((params$ph_al$unsqueeze(2) - pg_ph(state, params)) / .AL_WIDTH)
}

# The same relations on plain numbers (horizons): bs a fraction.
ph_from_bs <- function(bs, ph50, slope) {
  bs <- pmin(pmax(bs, 1e-6), 1 - 1e-6)
  pmin(pmax(ph50 + slope * log10(bs / (1 - bs)), .PH_RANGE[1]), .PH_RANGE[2])
}
al_from_acidity <- function(acidity, ph, ph_al) {
  pmax(acidity, 0) * stats::plogis((ph_al - ph) / .AL_WIDTH)
}
