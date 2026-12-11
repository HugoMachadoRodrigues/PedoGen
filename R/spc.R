#' Convert a simulation to horizon data
#'
#' Returns the simulated layers as a horizon table with depths in
#' centimetres, the convention of `aqp`. When `aqp` is installed and
#' `spc = TRUE`, the result is promoted to a `SoilProfileCollection`.
#'
#' @param sim A `pg_sim` object.
#' @param time Which recorded time to use (index into `sim$times`); defaults
#'   to the last one.
#' @param spc Return a `SoilProfileCollection` (requires `aqp`).
#' @return A data frame or a `SoilProfileCollection` with columns `id`, `top`,
#'   `bottom` (cm), `soc_fast`, `soc_slow`, `soc` (kg C m-3) and `age` (yr).
#' @export
pg_as_horizons <- function(sim, time = length(sim$times), spc = requireNamespace("aqp", quietly = TRUE)) {
  s <- sim$history[[time]]
  as_mat <- function(x) torch::as_array(x$detach()$cpu())
  Cf <- as_mat(s$Cf)
  Cs <- as_mat(s$Cs)
  B <- nrow(Cf)
  g <- sim$grid
  h <- data.frame(
    id = rep(sprintf("p%03d", seq_len(B)), each = g$n),
    top = rep(g$top * 100, B),
    bottom = rep(g$bottom * 100, B),
    soc_fast = as.vector(t(Cf)),
    soc_slow = as.vector(t(Cs)),
    age = sim$times[time]
  )
  h$soc <- h$soc_fast + h$soc_slow
  if (isTRUE(spc)) {
    if (!requireNamespace("aqp", quietly = TRUE)) stop("Package 'aqp' is required.", call. = FALSE)
    aqp::depths(h) <- id ~ top + bottom
  }
  h
}
