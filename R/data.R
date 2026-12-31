#' Harmonise horizon data to model units
#'
#' Converts mass percentages to concentrations per volume of soil, the
#' units of the model: `x [kg m-3] = x [%] / 100 * BD [g cm-3] * 1000`,
#' times the fine-earth volume fraction `1 - coarse / 100` when a
#' coarse-fragment column is given (missing values count as no fragments).
#' Missing bulk density is filled with the median of the profile, then with
#' the median of all profiles, then with `bd_default`; filled values are
#' flagged in `bd_filled`.
#'
#' @param horizons Data frame of horizons.
#' @param profile,oc,clay,bd Column names: profile identifier, organic
#'   carbon (%), clay (%), bulk density (g cm-3). `oc` or `clay` may be
#'   `NULL` when not observed.
#' @param coarse Optional column of coarse fragments (% of volume).
#' @param bd_default Bulk density used when no value is available (g cm-3).
#' @return `horizons` with added columns `soc` and/or `clay` (kg m-3),
#'   `bd_used` and `bd_filled`. An existing `clay` column is replaced.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_harmonize.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' h <- data.frame(id = c("a", "a", "b"), oc = c(2, 0.5, 1), clay_pct = c(10, 20, 15),
#'                 bd = c(1.2, NA, NA))
#' pg_harmonize(h, profile = "id", oc = "oc", clay = "clay_pct", bd = "bd")
pg_harmonize <- function(horizons, profile = "profile", oc = "oc_pct", clay = "clay_pct",
                         bd = "bd", coarse = NULL, bd_default = 1.4) {
  bd_raw <- if (bd %in% names(horizons)) horizons[[bd]] else rep(NA_real_, nrow(horizons))
  by_profile <- stats::ave(bd_raw, horizons[[profile]], FUN = function(x) {
    if (all(is.na(x))) x else replace(x, is.na(x), stats::median(x, na.rm = TRUE))
  })
  overall <- if (all(is.na(bd_raw))) bd_default else stats::median(bd_raw, na.rm = TRUE)
  bd_used <- ifelse(is.na(by_profile), overall, by_profile)
  horizons$bd_filled <- is.na(bd_raw)
  horizons$bd_used <- bd_used
  fine <- if (is.null(coarse)) 1 else 1 - ifelse(is.na(horizons[[coarse]]), 0, horizons[[coarse]]) / 100
  if (!is.null(oc)) horizons$soc <- horizons[[oc]] / 100 * bd_used * 1000 * fine
  if (!is.null(clay)) horizons$clay <- horizons[[clay]] / 100 * bd_used * 1000 * fine
  horizons
}

#' Annual percolation from climate
#'
#' Precipitation minus Turc's actual evapotranspiration,
#' `AET = P / sqrt(0.9 + P^2 / L^2)` with `L = 300 + 25 T + 0.05 T^3`
#' (Turc 1954), a classic estimate from annual means only. Below -10 degC
#' `L` is 0: nothing evaporates.
#'
#' With `cv` > 0 the annual precipitation varies between years (lognormal,
#' coefficient of variation `cv`) and the percolation is the mean over the
#' years, by Gauss-Hermite quadrature: wet years percolate far more than the
#' mean year where precipitation barely exceeds evapotranspiration.
#'
#' @param map Mean annual precipitation (mm).
#' @param mat Mean annual temperature (degC).
#' @param cv Coefficient of variation of the annual precipitation between
#'   years (0, the default: every year is the mean year).
#' @return Percolation (m yr-1), never negative.
#' @references Turc, L. (1954). Le bilan d'eau des sols: relations entre
#'   les precipitations, l'evaporation et l'ecoulement. Annales
#'   Agronomiques 5, 491-596.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_percolation.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' pg_percolation(map = c(300, 800, 1500), mat = c(15, 15, 22))
pg_percolation <- function(map, mat, cv = 0) {
  L <- pmax(300 + 25 * mat + 0.05 * mat^3, 1e-6)
  turc <- function(p) pmax(p - p / sqrt(0.9 + p^2 / L^2), 0) / 1000
  if (all(cv == 0)) return(turc(map))
  s <- sqrt(log1p(cv^2))
  Reduce(`+`, lapply(seq_along(.GH_NODES), function(k) .GH_WEIGHTS[k] * turc(map * exp(s * .GH_NODES[k] - s^2 / 2))))
}
