# Munsell value and chroma (moist) of simulated layers (design.md, section
# 4.10.1). Diagnostic, like the hue (section 4.4.5): functions of the
# simulated organic carbon and iron oxides, differentiable in the parameters.

#' Munsell value and chroma of simulated layers
#'
#' Organic matter darkens a soil and masks the colour of its iron oxides;
#' iron oxides darken it a little and give it its chroma, hematite more than
#' goethite. With organic carbon `OC` (% of the fine earth) and iron oxides
#' `Fe` (% Fe2O3 of the fine earth):
#'
#' `value = v_dark + (v_light - v_dark) exp(-OC / oc_v) exp(-Fe / fe_v)`
#'
#' `chroma = c_dark + (c_grey + c_fe (1 - exp(-Fe / fe_c)) (1 + a_red red) - c_dark) exp(-OC / oc_c)`
#'
#' where `red` (0 to 1) is the form of the oxides, from the redness `R`
#' (hematite plus `w_gt` times goethite, % Fe2O3, as for the hue):
#' `red = clamp(log(R / 0.3) / log(5 / 0.3), 0, 1)`, 0 at 10YR and 1 at
#' 10R. Without iron oxides and organic matter the matrix is grey
#' (`c_grey`, a gleyed matrix); with abundant organic matter the chroma tends
#' to `c_dark` and the value to `v_dark`. The parameters are calibrated on
#' measured horizons (`dev/v2_run.R`, `design/design.md`, section
#' 4.10.1). With redox (process `"redox"`), the colour of the matrix uses the
#' oxides of the matrix (`Fo - Fm`), not those in redox concentrations.
#'
#' @param state A state list (`Cf`, `Cs`, and with iron oxides `Fo`) or a
#'   `pg_sim` object (its final state).
#' @param params A [pg_params()] list; taken from the simulation when `state`
#'   is a `pg_sim`.
#' @param hematite Share of the iron oxides that is hematite, length `B`
#'   (it grows with the temperature and the age); taken from the simulation (with the
#'   soil age) when `state` is a `pg_sim`, else 0.
#' @param rho Fine-earth density used for percentages (kg m-3).
#' @return A list of two `[B, N]` tensors, `value` and `chroma`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_munsell.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(), g, years = 2000, dt = 20)
#' col <- pg_munsell(sim)
#' round(as.numeric(col$value[1, 1:4]), 2)
pg_munsell <- function(state, params = NULL, hematite = NULL, rho = 1400) {
  if (inherits(state, "pg_sim")) {
    sim <- state
    if (is.null(params)) params <- sim$params
    state <- sim$state
    if (is.null(hematite) && !is.null(state$Fo)) {
      age <- if (is.null(params$tau_hm)) NULL else as.numeric(sim$times[nrow(sim$times), ])
      hematite <- pg_hematite_fraction(params, sim$forcing, age = age)
    }
  }
  if (is.null(params)) stop("`params` is required.", call. = FALSE)
  col <- function(nm) params[[nm]]$unsqueeze(2)
  oc <- soc_of(state) * (100 / rho)
  fe <- if (is.null(state$Fo)) torch::torch_zeros_like(oc) else matrix_iron(state) * (100 * .FE2O3_PER_FE / rho)
  red <- torch::torch_zeros_like(oc)
  if (!is.null(state$Fo)) {
    f_hm <- if (is.null(hematite)) torch::torch_zeros_like(params$c_fe) else hematite
    if (!inherits(f_hm, "torch_tensor")) f_hm <- new_tensor(rep_len(f_hm, oc$size(1)), dtype = oc$dtype, device = oc$device)
    w_gt <- if (is.null(params$w_gt)) 0 else col("w_gt")
    redness <- fe * (f_hm$unsqueeze(2) + (1 - f_hm$unsqueeze(2)) * w_gt)
    red <- oxide_redness(redness)
  }
  om_v <- torch::torch_exp(-oc / col("oc_v"))
  value <- col("v_dark") + (col("v_light") - col("v_dark")) * om_v * torch::torch_exp(-fe / col("fe_v"))
  pigment <- col("c_fe") * (1 - torch::torch_exp(-fe / col("fe_c"))) * (red * col("a_red") + 1)
  chroma <- col("c_dark") + (col("c_grey") + pigment - col("c_dark")) * torch::torch_exp(-oc / col("oc_c"))
  list(value = value, chroma = chroma)
}

# Form of the iron oxides for the chroma, from the redness R (% Fe2O3):
# 0 below 0.3 % (10YR), 1 above 5 % (10R), log-linear between (tensor).
oxide_redness <- function(R) {
  (torch::torch_log(R$clamp(min = 1e-12) / 0.3) / log(5 / 0.3))$clamp(min = 0, max = 1)
}

# Iron oxides of the matrix: all of them, less those in redox concentrations
# (Fm) when redox is simulated.
matrix_iron <- function(state) {
  if (is.null(state$Fm)) state$Fo else (state$Fo - state$Fm)$clamp(min = 0)
}

# The same relations on plain numbers (horizons): oc and fe in % (fe as
# Fe2O3), redness in % Fe2O3, p a list of numbers (one profile).
munsell_from <- function(oc, fe, redness, p) {
  red <- pmin(pmax(log(pmax(redness, 1e-12) / 0.3) / log(5 / 0.3), 0), 1)
  value <- p$v_dark + (p$v_light - p$v_dark) * exp(-oc / p$oc_v) * exp(-fe / p$fe_v)
  pigment <- p$c_fe * (1 - exp(-fe / p$fe_c)) * (1 + p$a_red * red)
  chroma <- p$c_dark + (p$c_grey + pigment - p$c_dark) * exp(-oc / p$oc_c)
  list(value = value, chroma = chroma)
}

# Munsell notation: value to the nearest half unit below 4 and whole unit
# above (as recorded in soil descriptions), chroma to the chips of the
# charts (1, 2, 3, 4, 6, 8).
munsell_round <- function(value, chroma) {
  v <- ifelse(value < 4, round(2 * value) / 2, round(value))
  chips <- c(1, 2, 3, 4, 6, 8)
  ch <- vapply(chroma, function(x) if (is.na(x)) NA_real_ else chips[which.min(abs(chips - x))], numeric(1))
  list(value = pmin(pmax(v, 1), 8), chroma = ch)
}

.COLOUR_PARAMS <- c("v_dark", "v_light", "oc_v", "fe_v", "c_grey", "c_dark", "c_fe", "fe_c", "oc_c", "a_red")

# Colour parameters of each profile of a simulation, one row per profile id.
colour_params <- function(params) {
  num <- function(v) as.numeric(torch::as_array(v$detach()$cpu()))
  out <- as.data.frame(lapply(params[.COLOUR_PARAMS], num))
  cbind(id = sprintf("p%03d", seq_len(nrow(out))), out, stringsAsFactors = FALSE)
}

# Munsell value and chroma of the rows of a horizon (or layer) table, from
# its organic carbon, the iron oxides of its matrix and their redness.
colour_columns <- function(h, cp) {
  p <- cp[match(h$id, cp$id), , drop = FALSE]
  pct <- h$clay_pct / pmax(h$clay, 1e-12) # 100 / rho
  fe <- if (is.null(h$iron)) 0 else
    pmax(h$iron - (if (is.null(h$iron_conc)) 0 else h$iron_conc), 0) * pct * .FE2O3_PER_FE
  redness <- if (is.null(h$redness_pct)) 0 * pct else h$redness_pct
  col <- munsell_from(h$soc_pct, fe, redness, p)
  h$value_moist <- col$value
  h$chroma_moist <- col$chroma
  m <- munsell_round(col$value, col$chroma)
  h$munsell_value_moist <- m$value
  h$munsell_chroma_moist <- m$chroma
  h
}
