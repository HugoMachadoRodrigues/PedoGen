#' Salts brought up from a shallow water table
#'
#' Groundwater rises by capillarity from the water table and is taken up by
#' roots or evaporates; its salts stay where the water leaves. The upward
#' flux falls steeply with the depth of the water table `wt` (Gardner 1958):
#' `q = q_cap exp(-wt / z_cap)` (m yr-1). The water carries `c_gw` molc m-3
#' of cations, a share `f_gw` of them sodium; they are left in the layers
#' above the water table in proportion to the root water uptake,
#' `exp(-z / zr)`. Percolation then carries them down again with the other
#' bases ([pg_simulate()], process `"capillary"`), so salts build up where
#' the water table is shallow and the rain too little to wash them out: the
#' saline and sodic soils of valley floors and basins. See
#' `design/design.md`, section 4.9.
#'
#' @param p A `pg_params` list.
#' @param forcing A [pg_forcing()] list with a water table (`wt`).
#' @param grid A [pg_grid()].
#' @param dt Time step (yr): a number or a `[B, 1]` tensor.
#' @return A list of `[B, N]` tensors, molc m-3 added in one step: `total`
#'   (all cations, sodium included) and `sodium`.
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(2, 0.25)
#' # water table at 0.5, 1 and 3 m
#' f <- pg_forcing(wt = c(0.5, 1, 3), B = 3)
#' x <- pg_capillary_input(pg_params(B = 3), f, g, dt = 100)
#' round(as.numeric(x$total$sum(dim = 2)) * 0.25, 2) # molc m-2 per 100 yr
#' @export
pg_capillary_input <- function(p, forcing, grid, dt) {
  if (is.null(forcing$wt)) stop("The forcing has no water table (`pg_forcing(wt = )`).", call. = FALSE)
  wt <- forcing$wt$clamp(min = 0)$unsqueeze(2)
  q <- p$q_cap$unsqueeze(2) * torch::torch_exp(-wt / p$z_cap$unsqueeze(2)) # m yr-1
  salts <- q * p$c_gw$unsqueeze(2) * dt # molc m-2 per step
  # the water leaves above the water table, where roots take it up
  z <- grid_tensor(grid$mid, forcing$wt)
  top <- grid_tensor(grid$top, forcing$wt)
  above <- ((wt - top) / grid$dz)$clamp(min = 0, max = 1)
  w <- torch::torch_exp(-z / p$zr$unsqueeze(2)) * above
  w <- w / (w$sum(dim = 2, keepdim = TRUE) * grid$dz)$clamp(min = 1e-12)
  total <- salts * w # molc m-3
  list(total = total, sodium = total * p$f_gw$unsqueeze(2))
}

#' Water-table depth from the drainage class
#'
#' A mean depth (m) of the water table for each natural drainage class of
#' the Soil Survey Manual (Soil Science Division Staff 2017, chapter 3),
#' coded 1 (excessively drained) to 7 (very poorly drained), for
#' [pg_forcing()] (`wt`) when the water table was not measured. The
#' classes describe how long and how near the surface the soil is wet:
#' very poorly drained soils have free water at or near the surface most of
#' the growing season, poorly drained ones near it for long periods,
#' somewhat poorly drained ones at shallow depth for significant periods,
#' moderately well drained ones within the rooting depth only for short
#' periods; the others are not wet within 1.5 m. The depths are a coarse
#' reading of these descriptions, not measurements: with [pg_capillary_input()],
#' `z_cap` fitted on soils described this way absorbs their scale.
#'
#' @param class Drainage class, 1 to 7 (`NA` gives `NA`).
#' @return Water-table depth (m), one per class.
#' @examples
#' pg_drainage_water_table(1:7)
#' @export
pg_drainage_water_table <- function(class) {
  depth <- c(6, 5, 4, 1.5, 1, 0.5, 0.2)
  class <- as.integer(class)
  if (any(!is.na(class) & (class < 1L | class > 7L))) {
    stop("`class` must be a drainage class from 1 to 7.", call. = FALSE)
  }
  depth[class]
}
