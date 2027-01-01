#' Plot simulated depth profiles
#'
#' Draws one panel per variable with depth increasing downwards and one line
#' per simulated profile (layers drawn as steps), from the horizon table of
#' [pg_as_horizons()]. Colours follow the Okabe-Ito palette, which stays
#' distinguishable for colour-blind readers.
#'
#' @param x A `pg_sim` object.
#' @param vars Columns of [pg_as_horizons()] to plot, e.g. `"soc_pct"`,
#'   `"clay_pct"`, `"bs_pct"`, `"ph_h2o"`, `"fe_dcb_pct"`.
#' @param time Recorded time to plot (row of `x$times`); defaults to the
#'   last one.
#' @param profiles Profiles to draw (indices); defaults to all.
#' @param labels Legend labels, one per drawn profile; defaults to the
#'   profile ages.
#' @param col Line colours, one per drawn profile.
#' @param lty Line types, one per drawn profile (recycled).
#' @param legend Draw a legend in the first panel?
#' @param ... Passed to [graphics::plot()] for every panel, e.g. `ylim =
#'   c(100, 0)` to show the upper metre (depth in cm, surface last).
#' @return `x`, invisibly.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/plot.pg_sim.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(B = 2), g, years = c(1e3, 1e4), steps = 50)
#' plot(sim, vars = c("soc_pct", "clay_pct"))
plot.pg_sim <- function(x, vars = c("soc_pct", "clay_pct"), time = nrow(x$times), profiles = NULL,
                        labels = NULL, col = NULL, lty = 1, legend = TRUE, ...) {
  h <- pg_as_horizons(x, time = time, spc = FALSE)
  ids <- unique(h$id)
  if (is.null(profiles)) profiles <- seq_along(ids)
  missing <- setdiff(vars, names(h))
  if (length(missing)) {
    stop("Not in the simulation: ", paste(missing, collapse = ", "),
         ". Run the processes that produce them (see ?pg_as_horizons).", call. = FALSE)
  }
  if (is.null(col)) col <- rep_len(pg_palette(), length(profiles))
  if (is.null(labels)) labels <- format_age(x$times[time, profiles])
  lty <- rep_len(lty, length(profiles))
  old <- graphics::par(mfrow = c(1, length(vars)), mar = c(4.2, 4.2, 1.5, 0.8), mgp = c(2.4, 0.7, 0),
                       las = 1, tcl = -0.3)
  on.exit(graphics::par(old))
  dots <- list(...)
  ylim <- if (is.null(dots$ylim)) c(max(h$bottom), 0) else dots$ylim
  dots$ylim <- NULL
  for (v in seq_along(vars)) {
    rng <- range(h[h$id %in% ids[profiles], vars[v]], na.rm = TRUE)
    if (diff(rng) == 0) rng <- rng + c(-0.5, 0.5)
    do.call(graphics::plot, c(list(NA, xlim = rng, ylim = ylim, xlab = pg_label(vars[v]),
                                   ylab = if (v == 1) "Depth (cm)" else "", frame.plot = FALSE),
                              dots))
    graphics::grid(col = "grey90", lty = 1)
    for (k in seq_along(profiles)) {
      d <- h[h$id == ids[profiles[k]], ]
      graphics::lines(rep(d[[vars[v]]], each = 2), as.vector(rbind(d$top, d$bottom)),
                      col = col[k], lty = lty[k], lwd = 2)
    }
    if (legend && v == 1 && length(profiles) > 1) {
      graphics::legend("bottomright", legend = labels, col = col, lty = lty, lwd = 2, bty = "n",
                       cex = 0.85)
    }
  }
  invisible(x)
}

# Okabe-Ito palette (without black), for lines of several profiles
pg_palette <- function() {
  c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442")
}

format_age <- function(a) {
  ifelse(a >= 1e6, paste(signif(a / 1e6, 3), "Myr"),
         ifelse(a >= 1e3, paste(signif(a / 1e3, 3), "kyr"), paste(signif(a, 3), "yr")))
}

# axis labels of the horizon-table columns
pg_label <- function(v) {
  labs <- c(soc_pct = "Organic carbon (%)", soc_fast = "Fast carbon (kg m-3)",
            soc_slow = "Slow carbon (kg m-3)", clay_pct = "Clay (%)", soc = "Organic carbon (kg m-3)",
            clay = "Clay (kg m-3)", primary = "Primary minerals (kg m-3)",
            primary_slow = "Slow primary minerals (kg m-3)",
            bs_pct = "Base saturation (%)", ph_h2o = "pH (H2O)", cec_cmol = "CEC (cmolc kg-1)",
            al_cmol = "Exchangeable Al (cmolc kg-1)", bases_cmol = "Exchangeable bases (cmolc kg-1)",
            fe_dcb_pct = "Dithionite Fe (%)", kaolinite_pct = "Kaolinite (% of clay)",
            fine_clay = "Fine clay (kg m-3)", fine_clay_pct = "Fine clay (% of clay)",
            gibbsite_pct = "Gibbsite (%)", caco3_pct = "CaCO3 (%)", esp_pct = "Exchangeable Na (% of CEC)",
            redness_pct = "Redness, Fe2O3 (%)", hematite_pct = "Hematite (%)", goethite_pct = "Goethite (%)",
            value_moist = "Moist value", chroma_moist = "Moist chroma",
            redox_conc_pct = "Oxides in concentrations (%)", iron_conc = "Fe in concentrations (kg m-3)")
  if (v %in% names(labs)) labs[[v]] else v
}
