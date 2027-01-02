# Decalcification (design.md, section 4.10.3): the solubility of calcite
# follows the CO2 of the soil air, produced by roots and microbes.

.PCO2_ATM <- 4.2e-4 # atm
.PCO2_REF <- 0.004 # atm: the soil CO2 at which c_cal is the solubility
.CAL_T_COEF <- 0.015 # K-1: calcite is less soluble in warm water
.MOL_C <- 1000 / 12.011 # mol C per kg C

#' CO2 of the soil air
#'
#' Roots and microbes produce CO2 in each layer, which diffuses out at the
#' surface (zero flux at the base of the column). At steady state the
#' upward flux at depth `z` is the production below it, and
#' `pCO2(z) = pCO2_atm + (1 / (n_air D)) int_0^z F(z') dz'`, with `D` the
#' effective diffusivity of CO2 in the soil (`d_co2`) and `n_air` the molar
#' density of air. Production is the heterotrophic respiration of the step
#' plus the respiration of roots, `f_root` times the carbon input
#' distributed like it. Exact for production constant within each layer.
#' See `design/design.md`, section 4.10.3.
#'
#' @param respired Heterotrophic respiration, `[B, N]` (kg C m-3 yr-1).
#' @param p A `pg_params` list.
#' @param forcing A [pg_forcing()] list (temperature, for the density of
#'   air).
#' @param grid A [pg_grid()].
#' @return A `[B, N]` tensor: pCO2 at the middle of each layer (atm).
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' # respiration decreasing with depth (kg C m-3 yr-1)
#' respired <- torch::torch_tensor(matrix(0.2 * exp(-g$mid / 0.2), 1), dtype = torch::torch_float64())
#' round(as.numeric(pg_soil_co2(respired, pg_params(), pg_forcing(), g)), 4)
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_soil_co2.html>
#' @export
pg_soil_co2 <- function(respired, p, forcing, grid) {
  dz <- grid$dz
  roots <- (p$f_root * p$I_tot)$unsqueeze(2) * pg_carbon_input_profile(p$lambda, grid)
  prod <- (respired + roots) * .MOL_C # mol CO2 m-3 yr-1
  # upward flux through the base of each layer: production below it
  below <- prod$flip(2)$cumsum(dim = 2)$flip(2) * dz - prod * dz
  # rise of the CO2 concentration from the surface to the middle of each
  # layer: whole layers above, then half of this one
  across <- (below * dz + prod * (dz^2 / 2)) / p$d_co2$unsqueeze(2)
  above <- across$cumsum(dim = 2) - across
  mid <- above + (below * (dz / 2) + prod * (3 * dz^2 / 8)) / p$d_co2$unsqueeze(2)
  n_air <- ((forcing$temp + 273.15) * 8.314462618)$reciprocal() * 101325 # mol m-3
  mid / n_air$unsqueeze(2) + .PCO2_ATM
}

#' Solubility of calcite in the soil water
#'
#' Calcium carried by water in equilibrium with calcite and the soil air
#' rises with the cube root of pCO2 and falls with temperature:
#' `c = c_cal (pCO2 / 0.004)^(1/3) exp(-0.015 (T - 10))` (molc m-3 of water),
#' `c_cal` being the solubility at 0.4 % CO2, usual in soil air, and 10 degC.
#' With the default of 3 it follows the equilibrium of Plummer and Busenberg
#' (1982) within a few per cent.
#'
#' @param pco2 `[B, N]` soil CO2 (atm), from [pg_soil_co2()].
#' @param p A `pg_params` list.
#' @param forcing A [pg_forcing()] list.
#' @return A `[B, N]` tensor (molc m-3).
#' @examplesIf torch::torch_is_installed()
#' # atmospheric, reference and high soil CO2 (atm), at 10 degC
#' pco2 <- torch::torch_tensor(matrix(c(0.0004, 0.004, 0.05), 1), dtype = torch::torch_float64())
#' round(as.numeric(pg_calcite_solubility(pco2, pg_params(), pg_forcing(temp = 10))), 2)
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_calcite_solubility.html>
#' @export
pg_calcite_solubility <- function(pco2, p, forcing) {
  t_fac <- torch::torch_exp((forcing$temp - 10) * (-.CAL_T_COEF))
  (p$c_cal * t_fac)$unsqueeze(2) * torch::torch_exp(torch::torch_log(pco2 / .PCO2_REF) / 3)
}

#' Depth of the decalcification front
#'
#' Depth (cm) of the top of the first layer whose calcite (with any sodium
#' salts) reaches `threshold` % CaCO3 of the fine earth, the content at
#' which a soil effervesces; `NA` where no layer does.
#'
#' @param sim A `pg_sim` object with calcite.
#' @param threshold CaCO3 (%).
#' @param time Recorded time (row of `sim$times`).
#' @param rho Fine-earth density (kg m-3).
#' @return A numeric vector, one depth per profile (cm).
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(2, 0.1)
#' sim <- pg_simulate(pg_params(), g, years = 2000, steps = 20,
#'                    forcing = pg_forcing(temp = 10, perc = 0.3, prec = 0.8),
#'                    state = pg_initial_state(g, calcite = 1400),
#'                    processes = c("carbon", "leaching", "carbonates", "decalcification"))
#' pg_calcite_front(sim) # cm
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_calcite_front.html>
#' @export
pg_calcite_front <- function(sim, threshold = 0.5, time = nrow(sim$times), rho = 1400) {
  cc <- sim$history[[time]]$Cc
  if (is.null(cc)) stop("The simulation has no calcite.", call. = FALSE)
  pct <- torch::as_array(cc$detach()$cpu()) * (100 * .CACO3_PER_MOLC / rho)
  pct <- matrix(pct, nrow = cc$size(1))
  apply(pct, 1, function(x) {
    i <- which(x >= threshold)
    if (length(i)) 100 * sim$grid$top[i[1]] else NA_real_
  })
}
