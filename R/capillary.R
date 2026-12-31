#' Salts brought up from a shallow water table
#'
#' Groundwater rises by capillarity from the water table and is taken up by
#' roots or evaporates; its salts stay where the water leaves. The upward
#' flux falls steeply with the depth of the water table `wt` (Gardner 1958):
#' `q = q_cap exp(-wt / z_cap)` (m yr-1). A seasonal water table
#' ([pg_forcing()], `wt_months`) gives the mean of the flux over the
#' periods of the year, each with its depth: a water table near the surface
#' for a few months brings up more salt than one at its mean depth all
#' year. The water carries `c_gw` molc m-3
#' of cations, a share `f_gw` of them sodium; they are left in the layers
#' above the water table in proportion to the root water uptake,
#' `exp(-z / zr)`. Percolation then carries them down again with the other
#' bases ([pg_simulate()], process `"capillary"`), so salts build up where
#' the water table is shallow and the rain too little to wash them out: the
#' saline and sodic soils of valley floors and basins. See
#' `design/design.md`, section 4.9.
#'
#' The rise is the same for all textures. With water tables and salts read
#' from maps and wells the simulated sodium does not tell which soils of a
#' region are sodic: see [pg_predict_dpl()].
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
#' # at 0.3 m from January to April, at 3 m the rest of the year
#' s <- pg_forcing(wt_months = rep(c(0.3, 3), c(4, 8)))
#' round(as.numeric(pg_capillary_input(pg_params(), s, g, dt = 100)$total$sum()) * 0.25, 2)
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_capillary_input.html>
#' @export
pg_capillary_input <- function(p, forcing, grid, dt) {
  if (is.null(forcing$wt)) stop("The forcing has no water table (`pg_forcing(wt = )`).", call. = FALSE)
  # depth of the water table in each period of the year, [B, M]: the
  # seasonal depths when given, else the mean depth
  D <- (if (is.null(forcing$wt_months)) forcing$wt$unsqueeze(2) else forcing$wt_months)$clamp(min = 0)
  q <- p$q_cap$unsqueeze(2) * torch::torch_exp(-D / p$z_cap$unsqueeze(2)) # m yr-1
  # the water leaves above the water table, where roots take it up; a water
  # table at the surface leaves its salts in the top layer
  z <- grid_tensor(grid$mid, forcing$wt)$unsqueeze(1)
  top <- grid_tensor(grid$top, forcing$wt)$unsqueeze(1)
  above <- ((D$clamp(min = grid$dz)$unsqueeze(3) - top) / grid$dz)$clamp(min = 0, max = 1)
  w <- torch::torch_exp(-z / p$zr$unsqueeze(2)$unsqueeze(3)) * above
  w <- w / (w$sum(dim = 3, keepdim = TRUE) * grid$dz)$clamp(min = 1e-12)
  # mean over the periods, molc m-3 per step
  total <- (q$unsqueeze(3) * w)$mean(dim = 2) * p$c_gw$unsqueeze(2) * dt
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
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_drainage_water_table.html>
#' @export
pg_drainage_water_table <- function(class) {
  depth <- c(6, 5, 4, 1.5, 1, 0.5, 0.2)
  if (is.factor(class)) class <- as.character(class)
  class <- as.numeric(class)
  if (any(!is.na(class) & !(class %in% 1:7))) {
    stop("`class` must be a drainage class from 1 to 7.", call. = FALSE)
  }
  depth[class]
}
