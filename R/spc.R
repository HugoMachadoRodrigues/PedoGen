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
#'   `bottom` (cm), `soc_fast`, `soc_slow`, `soc`, `primary`, `clay`
#'   (kg m-3), `soc_pct`, `clay_pct` (%) and `age` (yr); with base-cation
#'   leaching also `bases` and `cec` (molc m-3), `cec_cmol` (cmolc kg-1)
#'   and `bs_pct` (base saturation, %).
#' @export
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
    primary = as_vec(s$P),
    clay = as_vec(s$Cl),
    age = rep(sim$times[time, ], each = g$n)
  )
  h$soc <- h$soc_fast + h$soc_slow
  h$soc_pct <- 100 * h$soc / rho
  h$clay_pct <- 100 * h$clay / rho
  if (!is.null(s$Bx) && !is.null(sim$params)) {
    h$bases <- as_vec(s$Bx)
    h$cec <- as_vec(pg_cec(s, sim$params))
    h$cec_cmol <- 100 * h$cec / rho
    h$bs_pct <- 100 * h$bases / pmax(h$cec, 1e-12)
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
#' @export
pg_textural_ratio <- function(x, grid = x$grid, surface = 0.2) {
  s <- if (inherits(x, "pg_sim")) x$state else x
  k <- max(1L, as.integer(round(surface / grid$dz)))
  top <- s$Cl[, 1:k]$mean(dim = 2)
  sub <- s$Cl[, (k + 1):grid$n]$max(dim = 2)[[1]]
  sub / top
}
