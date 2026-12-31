#' Convert a simulation to horizon data
#'
#' Returns the simulated layers as a horizon table with depths in
#' centimetres, the convention of `aqp`. When `aqp` is installed and
#' `spc = TRUE`, the result is promoted to a `SoilProfileCollection`.
#'
#' Concentrations are converted to mass percentages with a constant
#' fine-earth density `rho` (see `design/design.md`, section 4.4.2).
#'
#' @param sim A `pg_sim` object.
#' @param time Which recorded time to use (row of `sim$times`); defaults
#'   to the last one.
#' @param rho Fine-earth density used for percentages (kg m-3).
#' @param spc Return a `SoilProfileCollection` (requires `aqp`).
#' @return A data frame or a `SoilProfileCollection` with columns `id`, `top`,
#'   `bottom` (cm), `soc_fast`, `soc_slow`, `soc_deep` (with the deep pool), `soc_inherited` (with the inherited carbon), `soc_mineral` (with the carbon held by the clay), `soc`, `d14c` (Delta-14C, per mil, with the radiocarbon), `primary`, `clay`
#'   (kg m-3), `soc_pct`, `clay_pct` (%) and `age` (yr); with the slow
#'   minerals `primary_slow` (kg m-3, part of `primary`); with the fine clay
#'   `fine_clay` (kg m-3) and `fine_clay_pct` (% of the clay); with kaolinisation
#'   and gibbsite `kaolinite`, `gibbsite` (kg m-3), `kaolinite_frac` (of the
#'   clay), `kaolinite_pct` (% of the clay), `gibbsite_pct` (% of the fine
#'   earth) and `ki` (molar SiO2 / Al2O3 of the clay); with iron oxides
#'   `iron` (Fe), `hematite` (its share ripening with the soil age, see
#'   `tau_hm`), `goethite` and `redness` (Fe2O3; hematite plus `w_gt` times
#'   goethite) (kg m-3), `fe_dcb_pct` (Fe, %),
#'   `hematite_pct`, `goethite_pct`, `redness_pct` (%) and
#'   `munsell_hue_moist` (from the redness); with base-cation
#'   exchangeable bases (leaching or biocycling) also `bases`, `cec` and
#'   `al` (molc m-3), `bases_cmol`, `cec_cmol` and `al_cmol` (cmolc kg-1),
#'   `cec_om` (the part of `cec` on organic carbon, molc m-3),
#'   `bs_pct` (base saturation, %) and `ph_h2o` ([pg_ph()],
#'   [pg_exchangeable_al()]); with calcite `calcite` (molc m-3) and
#'   `caco3_pct` (CaCO3, %, sodium salts included); with sodium `na` (molc
#'   m-3), `na_cmol` (cmolc kg-1) and `esp_pct` (exchangeable sodium, % of
#'   the CEC). With redox (`Fm`), `iron_conc` (Fe in redox concentrations,
#'   kg m-3) and `redox_conc_pct` (its share of the oxides, a proxy of the
#'   area of redoximorphic features), and the redness and hue are those of
#'   the matrix. With the `"colour"` process, `value_moist` and
#'   `chroma_moist` ([pg_munsell()]) and, in Munsell notation,
#'   `munsell_value_moist` and `munsell_chroma_moist`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_as_horizons.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' sim <- pg_simulate(pg_params(), g, years = 5000, dt = 50)
#' head(pg_as_horizons(sim, spc = FALSE))
pg_as_horizons <- function(sim, time = nrow(sim$times), rho = 1400,
                           spc = requireNamespace("aqp", quietly = TRUE)) {
  s <- sim$history[[time]]
  as_vec <- function(x) as.vector(t(torch::as_array(x$detach()$cpu())))
  B <- s$Cf$size(1)
  g <- sim$grid
  h <- data.frame(
    id = rep(sprintf("p%03d", seq_len(B)), each = g$n),
    top = rep(g$top * 100, B),
    bottom = rep(g$bottom * 100, B),
    soc_fast = as_vec(s$Cf),
    soc_slow = as_vec(s$Cs),
    primary = as_vec(primary_of(s)),
    clay = as_vec(s$Cl),
    age = rep(sim$times[time, ], each = g$n)
  )
  h$soc <- h$soc_fast + h$soc_slow
  if (!is.null(s$Cd)) {
    h$soc_deep <- as_vec(s$Cd)
    h$soc <- h$soc + h$soc_deep
  }
  if (!is.null(s$Ci)) {
    h$soc_inherited <- as_vec(s$Ci)
    h$soc <- h$soc + h$soc_inherited
  }
  if (!is.null(s$Cm)) {
    h$soc_mineral <- as_vec(s$Cm)
    h$soc <- h$soc + h$soc_mineral
  }
  if (!is.null(s$Rf)) h$d14c <- as_vec(pg_radiocarbon(s))
  h$soc_pct <- 100 * h$soc / rho
  h$clay_pct <- 100 * h$clay / rho
  if (!is.null(s$Ps)) h$primary_slow <- as_vec(s$Ps)
  if (!is.null(s$Fi)) h$fine_clay <- as_vec(s$Fi)
  if (!is.null(s$Kc)) h$kaolinite <- as_vec(s$Kc)
  if (!is.null(s$Gb)) h$gibbsite <- as_vec(s$Gb)
  if (!is.null(s$Fo)) {
    h$iron <- as_vec(s$Fo)
    f_hm <- as.numeric(torch::as_array(pg_hematite_fraction(sim$params, sim$forcing,
                                                        age = if (is.null(sim$params$tau_hm)) NULL else as.numeric(sim$times[time, ]))$detach()$cpu()))
    h$hematite <- h$iron * .FE2O3_PER_FE * rep(f_hm, each = g$n)
    w_gt <- if (is.null(sim$params$w_gt)) 0 else as.numeric(torch::as_array(sim$params$w_gt$detach()$cpu()))
    h$goethite <- h$iron * .FE2O3_PER_FE * rep(1 - f_hm, each = g$n)
    h$redness <- h$hematite + h$goethite * rep(rep_len(w_gt, length(f_hm)), each = g$n)
    if (!is.null(s$Fm)) { # the hue is that of the matrix, without the concentrations
      h$iron_conc <- as_vec(s$Fm)
      h$redness <- h$redness * pmax(h$iron - h$iron_conc, 0) / pmax(h$iron, 1e-12)
    }
  }
  h <- mineral_columns(h)
  if ("colour" %in% sim$processes) h <- colour_columns(h, colour_params(sim$params))
  if (!is.null(s$Bx) && !is.null(sim$params)) {
    h$bases <- as_vec(s$Bx)
    h$cec <- as_vec(pg_cec(s, sim$params))
    h$cec_cmol <- 100 * h$cec / rho
    h$bases_cmol <- 100 * h$bases / rho
    h$bs_pct <- 100 * h$bases / pmax(h$cec, 1e-12)
    # CEC held by organic matter (molc m-3): the pH relation reads its share
    h$cec_om <- 0.01 * rep(as.numeric(torch::as_array(sim$params$a_om$detach()$cpu())), each = g$n) * h$soc
    if (!is.null(s$Cc)) {
      h$calcite <- as_vec(s$Cc)
      h$caco3_pct <- 100 * h$calcite * .CACO3_PER_MOLC / rho
    }
    if (!is.null(s$Na)) {
      h$na <- as_vec(s$Na)
      h$na_cmol <- 100 * h$na / rho
      h$esp_pct <- 100 * h$na / pmax(h$cec, 1e-12)
    }
    h$ph_h2o <- as_vec(pg_ph(s, sim$params))
    h$al <- as_vec(pg_exchangeable_al(s, sim$params))
    h$al_cmol <- 100 * h$al / rho
  }
  if (isTRUE(spc)) {
    if (!requireNamespace("aqp", quietly = TRUE)) stop("Package 'aqp' is required.", call. = FALSE)
    aqp::depths(h) <- id ~ top + bottom
  }
  h
}

#' Textural gradient of simulated profiles
#'
#' Ratio between the maximum clay content below the eluvial zone and the
#' mean clay content of the surface layer. Values above about 1.2-1.8
#' (depending on clay content and classification system) indicate a textural
#' B horizon (argic / B textural).
#'
#' @param x A `pg_sim` object or a state list.
#' @param grid Grid, needed when `x` is a state list.
#' @param surface Thickness of the surface layer (m).
#' @return Tensor of length `B`, differentiable.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_textural_ratio.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1.5, 0.05)
#' sim <- pg_simulate(pg_params(B = 2), g, years = c(1e3, 1e5), steps = 100,
#'                    forcing = pg_forcing(perc = 0.5))
#' pg_textural_ratio(sim)
pg_textural_ratio <- function(x, grid = x$grid, surface = 0.2) {
  s <- if (inherits(x, "pg_sim")) x$state else x
  k <- max(1L, as.integer(round(surface / grid$dz)))
  if (k >= grid$n) stop("`surface` must leave at least one layer below it.", call. = FALSE)
  top <- s$Cl[, 1:k]$mean(dim = 2)
  sub <- s$Cl[, (k + 1):grid$n]$max(dim = 2)[[1]]
  sub / top
}

# Mineral columns derived from the simulated masses (kg m-3) of a horizon
# table: shares of the clay, percentages of the fine earth (with the density
# implied by clay and clay_pct), Ki, iron and hue (design.md, 4.4.3-4.4.5).
.FE2O3_PER_FE <- 159.69 / (2 * 55.845)
mineral_columns <- function(h) {
  pct <- h$clay_pct / pmax(h$clay, 1e-12) # 100 / rho
  kc <- if (is.null(h$kaolinite)) 0 else h$kaolinite
  gb <- if (is.null(h$gibbsite)) 0 else h$gibbsite
  if (!is.null(h$kaolinite) || !is.null(h$gibbsite)) {
    h$kaolinite_frac <- kc / pmax(h$clay, 1e-12)
    h$kaolinite_pct <- 100 * h$kaolinite_frac
    h$ki <- clay_ki(pmax(h$clay - kc - gb, 0), kc, gb)
  }
  if (!is.null(h$fine_clay)) h$fine_clay_pct <- 100 * h$fine_clay / pmax(h$clay, 1e-12)
  if (!is.null(h$gibbsite)) h$gibbsite_pct <- h$gibbsite * pct
  if (!is.null(h$iron)) {
    h$fe_dcb_pct <- h$iron * pct
    if (!is.null(h$iron_conc)) h$redox_conc_pct <- 100 * h$iron_conc / pmax(h$iron, 1e-12)
    h$hematite_pct <- h$hematite * pct
    if (!is.null(h$goethite)) h$goethite_pct <- h$goethite * pct
    h$redness_pct <- if (is.null(h$redness)) h$hematite_pct else h$redness * pct
    h$munsell_hue_moist <- hue_from_hematite(h$redness_pct)
  }
  h
}

# Molar SiO2 / Al2O3 of the clay: 2:1 clay about 4 (8 and 2 mol kg-1),
# kaolinite 2 (7.75 and 3.875 mol kg-1), gibbsite 0 (6.41 mol Al2O3 kg-1).
clay_ki <- function(s21, kc, gb) {
  (8 * s21 + 7.75 * kc) / pmax(2 * s21 + 3.875 * kc + 6.41 * gb, 1e-12)
}

# Munsell hue (moist) from hematite content (% Fe2O3 of the fine earth): a
# few per mille of hematite redden a soil past 7.5YR and about 1.5 % gives
# 2.5YR (Torrent et al. 1983). pg_as_horizons() passes the redness, hematite
# plus w_gt times goethite: goethite alone gives 10YR, and 7.5YR when the
# oxides are abundant.
hue_from_hematite <- function(hm) {
  as.character(cut(hm, c(-Inf, 0.3, 0.7, 1.5, 5, Inf),
                   labels = c("10YR", "7.5YR", "5YR", "2.5YR", "10R"), right = FALSE))
}
