#' Vertical grid of a simulated soil column
#'
#' Divides the column into `N` layers of constant thickness. Layer `i` spans
#' `[(i - 1) * dz, i * dz]` metres below the surface.
#'
#' @param depth Column depth (m).
#' @param dz Layer thickness (m).
#' @return A list of class `pg_grid` with `dz`, `n`, `depth` and numeric
#'   vectors `top`, `bottom`, `mid` (m).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_grid.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(depth = 1, dz = 0.05)
#' g$n
pg_grid <- function(depth = 2, dz = 0.02) {
  n <- as.integer(round(depth / dz))
  if (n < 2L || abs(n * dz - depth) > 1e-9) {
    stop("`depth` must be a multiple of `dz` with at least two layers.", call. = FALSE)
  }
  top <- (seq_len(n) - 1) * dz
  structure(
    list(dz = dz, n = n, depth = depth, top = top, bottom = top + dz, mid = top + dz / 2),
    class = "pg_grid"
  )
}

#' @export
print.pg_grid <- function(x, ...) {
  cat(sprintf("<pg_grid> %d layers of %g m, 0-%g m\n", x$n, x$dz, x$depth))
  invisible(x)
}

#' Weights that average grid layers over observed horizons
#'
#' Observed horizons have arbitrary limits; the model works on a fixed grid.
#' Each row of the returned matrix holds the share of a horizon that falls in
#' each layer, so `W %*% state` gives the horizon means of a simulated
#' variable. Because the operator is linear it is differentiable and respects
#' the measurement support of each horizon.
#'
#' @param grid A [pg_grid()].
#' @param top,bottom Horizon limits (m), same length.
#' @return A `length(top)` x `grid$n` matrix whose rows sum to one (for
#'   horizons inside the column).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_horizon_weights.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' pg_horizon_weights(g, top = c(0, 0.15), bottom = c(0.15, 0.6))
pg_horizon_weights <- function(grid, top, bottom) {
  stopifnot(length(top) == length(bottom), all(bottom > top))
  if (any(bottom > grid$depth + 1e-9)) {
    stop("Horizons extend below the simulated column.", call. = FALSE)
  }
  overlap <- outer(bottom, grid$bottom, pmin) - outer(top, grid$top, pmax)
  overlap[overlap < 0] <- 0
  overlap / (bottom - top)
}
