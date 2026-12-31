# Soil reaction and exchangeable aluminium, derived from the exchange
# complex (design.md, section 4.7). Not state variables: functions of the
# simulated bases and CEC, differentiable in the parameters.

.PH_RANGE <- c(3.5, 7.5) # non-calcareous soils
# Base saturation enters the pH relation up to 99.5 %: base saturation by sum
# of cations does not resolve the last half per cent, and the relation is
# calibrated with measured values limited there (dev/m6_calibrate.R), which
# keeps the pH of a fully saturated, non-calcareous soil near
# ph50 + 2.3 ph_slope (6.7 with the defaults) instead of the 7.5 limit.
.BS_MAX_PH <- 0.995
# Calcite buffers the pH: a layer with calcite (Cc, molc m-3) tends to ph_cal,
# with weight 1 - exp(-Cc / .CAL_REF); .CAL_REF is 0.1 % CaCO3 at 1400 kg m-3
# (1.4 kg m-3, 28 molc m-3), so a few per mille, the content at which a soil
# effervesces, set the pH.
.CAL_REF <- 28
.CACO3_PER_MOLC <- 0.05 # kg CaCO3 per molc
# Exchangeable sodium raises the pH towards ph_na (sodium carbonate in the
# soil solution) with weight ESP^q / (ESP^q + e_na^q): the sodium of a
# horizon barely moves its pH below e_na and sets it above. q is fitted with
# e_na and ph_na on the measured horizons (dev/m6_sodium_ph.R).
.NA_EXP <- 8
.AL_WIDTH <- 0.25 # pH units over which Al replaces H on the exchange complex

#' pH of simulated layers
#'
#' pH (H2O) from base saturation with a Henderson-Hasselbalch-type relation,
#' `pH = ph50 + ph_slope * log10(BS / (1 - BS))`, with BS up to 99.5 %
#' and pH limited to 3.5-7.5 (non-calcareous soils); with calcite (`Cc`,
#' process `"carbonates"`) it tends to `ph_cal`, with weight
#' `1 - exp(-Cc / 28)` (Cc in molc m-3; 28 is 0.1 % CaCO3); with
#' exchangeable sodium (process `"sodium"`) it then tends to `ph_na`, with
#' weight `ESP^8 / (ESP^8 + e_na^8)` (ESP, the sodium share of the CEC).
#' The parameter `ph_om` (default 0) times the organic share of the CEC is
#' added to `ph50`.
#' Needs exchangeable bases (`"leaching"` or `"biocycling"` in
#' [pg_simulate()]).
#'
#' @inheritParams pg_cec
#' @return A `[B, N]` tensor.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_ph.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' sim <- pg_simulate(pg_params(), g, years = 2e4, steps = 100, forcing = pg_forcing(perc = 0.6),
#'                    processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"))
#' round(as.numeric(pg_ph(sim)), 2)
pg_ph <- function(state, params = NULL) {
  if (inherits(state, "pg_sim")) {
    if (is.null(params)) params <- state$params
    state <- state$state
  }
  bs <- pg_base_saturation(state, params)$clamp(min = 1e-6, max = .BS_MAX_PH)
  ph50 <- params$ph50$unsqueeze(2)
  if (!is.null(params$ph_om)) ph50 <- ph50 + params$ph_om$unsqueeze(2) * pg_organic_share(state, params)
  ph <- ph50 + params$ph_slope$unsqueeze(2) * torch::torch_log10(bs / (1 - bs))
  ph <- ph$clamp(min = .PH_RANGE[1], max = .PH_RANGE[2])
  if (!is.null(state$Cc) && !is.null(params$ph_cal)) {
    w <- 1 - torch::torch_exp(-state$Cc / .CAL_REF)
    ph <- ph + w * (params$ph_cal$unsqueeze(2) - ph)
  }
  if (is.null(state$Na) || is.null(params$ph_na)) return(ph)
  esp <- (state$Na / pg_cec(state, params)$clamp(min = 1e-9))$clamp(min = 0)
  r <- (esp / params$e_na$unsqueeze(2))$pow(.NA_EXP)
  ph + r / (1 + r) * (params$ph_na$unsqueeze(2) - ph)
}

# Share of the CEC held by organic matter (0-1), [B, N].
pg_organic_share <- function(state, params) {
  om <- params$a_om$unsqueeze(2) * soc_of(state)
  om / (clay_cec(state, params) + om)$clamp(min = 1e-12)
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
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_exchangeable_al.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' sim <- pg_simulate(pg_params(), g, years = 1e5, steps = 100, forcing = pg_forcing(perc = 0.8),
#'                    processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation"))
#' round(as.numeric(pg_exchangeable_al(sim)), 1)
pg_exchangeable_al <- function(state, params = NULL) {
  if (inherits(state, "pg_sim")) {
    if (is.null(params)) params <- state$params
    state <- state$state
  }
  acidity <- (pg_cec(state, params) - state$Bx)$clamp(min = 0)
  acidity * torch::torch_sigmoid((params$ph_al$unsqueeze(2) - pg_ph(state, params)) / .AL_WIDTH)
}

# The same relations on plain numbers (horizons): bs a fraction.
ph_from_bs <- function(bs, ph50, slope, cc = 0, ph_cal = NA, esp = 0, ph_na = NA, e_na = NA,
                       f_om = 0, ph_om = 0) {
  bs <- pmin(pmax(bs, 1e-6), .BS_MAX_PH)
  ph50 <- ph50 + ph_om * f_om
  ph <- pmin(pmax(ph50 + slope * log10(bs / (1 - bs)), .PH_RANGE[1]), .PH_RANGE[2])
  if (!is.na(ph_cal)) ph <- ph + (1 - exp(-cc / .CAL_REF)) * (ph_cal - ph)
  if (is.na(ph_na)) return(ph)
  r <- (pmax(esp, 0) / e_na)^.NA_EXP
  ph + r / (1 + r) * (ph_na - ph)
}
al_from_acidity <- function(acidity, ph, ph_al) {
  pmax(acidity, 0) * stats::plogis((ph_al - ph) / .AL_WIDTH)
}
