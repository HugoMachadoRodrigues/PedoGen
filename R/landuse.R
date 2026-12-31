# Land-use counterfactuals (design.md, section 6.5).

# Nitrate concentration of the drainage of fertilised maize (molc m-3):
# 15.2 mg N L-1, the 3-year flow-weighted mean in the tile drainage of
# fertilised continuous maize (Tan et al. 2002, Agriculture, Ecosystems and
# Environment 93: 121-130). Caps the nitrate leached by the drainage: with it
# the 57.4 kg N ha-1 yr-1 of Zhou and Butterbach-Bahl (2014) needs 380 mm.
.pg_nitrate_conc <- 15.2 / 14.007

# Presets: changes relative to the native vegetation, from published values
# (pg_land_use_ranges() gives each with its range and source). Carbon input
# and decay, soil fauna and percolation are multipliers; tillage depth (m),
# harvest export (Ca, Mg and K removed, molc m-2 yr-1), liming and fertiliser
# bases (molc m-2 yr-1, added to the base deposition), nitrate leached
# (molc m-2 yr-1, mobile anions that carry bases out) and erosion (mm yr-1)
# are values.
.pg_land_use_settings <- c("input", "input_depth", "decay", "fauna", "perc", "till", "export", "lime",
                           "fertiliser", "nitrate", "erosion")
.pg_land_use_table <- data.frame(
  use = c(rep("cropland", 11), rep("pasture", 11)),
  setting = rep(.pg_land_use_settings, 2),
  central = c(0.8, 1, 1.21, 0.4, 1.3, 0.25, 0.19, 0, 0.12, 0.41, 0,
              0.8, 1, 1, 1, 1.3, 0, 0, 0, 0, 0, 0),
  low = c(0.6, 1, 1, 0.34, 1, 0.2, 0.07, 0, 0, 0.21, 0,
          0.6, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0),
  high = c(1, 1, 1.29, 0.85, 2, 0.3, 0.26, 0, 0.19, 0.41, 1.54,
           1, 1, 1, 1, 2, 0, 0, 0, 0, 0, 0.082),
  unit = rep(c("x", "x", "x", "x", "x", "m", "molc m-2 yr-1", "molc m-2 yr-1", "molc m-2 yr-1",
               "molc m-2 yr-1", "mm yr-1"), 2),
  source = c(
    "Soil carbon input of arable land equal to grassland (Jacobs et al. 2020) to 0.6 with the grain removed (harvest index 0.4-0.5, roots 20 % of NPP of annual crops; Bolinder et al. 2007)",
    "No published multiplier; the plough mixes the input (till)",
    "Soil CO2 emission +21 % under tillage, +29 % in sandy low-carbon soils, about 0 in clayey carbon-rich ones (Abdalla et al. 2016)",
    "Earthworm biomass under the plough 0.34 and abundance 0.42 of no-till (Briones and Schmidt 2017); arable land 0.85 of undisturbed land (Betancur-Corredor et al. 2024)",
    "Drainage under crops and grass 1.0 (same plant-available water as grassland) to 1.8-2.0 of forest (Zhang et al. 2001; Farley et al. 2005)",
    "Mouldboard ploughing 20-30 cm (extension guidance; dominant class of the DESIRE field survey)",
    "Ca + Mg + K in harvested grain (Feedipedia): maize 10 t ha-1 0.19 (0.15-0.26), wheat 6 t ha-1 0.13; 0.07 with the K returned as fertiliser (wheat Ca + Mg)",
    "No lime (pg_land_use(lime = ) adds it)",
    "Potassium fertiliser replacing the K of the grain: 0.12 (maize 10 t ha-1: 0.19 of Ca + Mg + K less 0.07 of Ca + Mg; Feedipedia); 0 without it, 0.19 replacing all the bases exported",
    "Nitrate leached from fertilised fields: maize 57.4 kg N ha-1 yr-1 (0.41 molc m-2 yr-1), wheat 29.0 (0.21), means of 20 and 12 studies (Zhou and Butterbach-Bahl 2014); it leaves with bases or acidity, at most the drainage times 15.2 mg N L-1 (Tan et al. 2002)",
    "Level fields 0; conventionally tilled fields erode at a median 1.54 mm yr-1 (448 measurements), conservation agriculture 0.082, native vegetation 0.013 (Montgomery 2007)",
    "Grazing lowers total plant biomass by 21 % (aboveground 39 %, belowground 15 %; Cao et al. 2023)",
    "No published multiplier",
    "No tillage",
    "Earthworms at least as abundant as on undisturbed land (Betancur-Corredor et al. 2024; sign only)",
    "As cropland",
    "No tillage",
    "Grazing animals return most of the bases they eat in their excreta; not quantified",
    "No lime",
    "No fertiliser",
    "Not fertilised with nitrogen",
    "Level fields 0; perennial cover erodes like conservation agriculture, median 0.082 mm yr-1 (Montgomery 2007)"
  ),
  stringsAsFactors = FALSE
)
.pg_land_use_presets <- c(
  list(native = list(input = 1, input_depth = 1, decay = 1, fauna = 1, perc = 1,
                     till = 0, export = 0, lime = 0, fertiliser = 0, nitrate = 0, erosion = 0)),
  lapply(split(.pg_land_use_table, .pg_land_use_table$use), function(d) {
    as.list(stats::setNames(d$central, d$setting))
  })
)

#' Published ranges of the land-use settings
#'
#' The central value, range and source of each setting of the `cropland`
#' and `pasture` presets of [pg_land_use()]: meta-analyses of paired sites
#' and of tillage experiments, crop composition and yields, catchment water
#' balances. Settings without a published value keep the native one, with
#' no range. See `design/design.md`, section 6.5.
#'
#' @param use `"cropland"`, `"pasture"` or both.
#' @return A data frame: `use`, `setting`, `central`, `low`, `high`, `unit`
#'   and `source`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use_ranges.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' pg_land_use_ranges("cropland")[, 1:6]
pg_land_use_ranges <- function(use = c("cropland", "pasture")) {
  use <- match.arg(use, several.ok = TRUE)
  out <- .pg_land_use_table[.pg_land_use_table$use %in% use, ]
  rownames(out) <- NULL
  out
}

#' Land uses drawn within the published ranges
#'
#' `n` land uses whose settings are drawn within the ranges of
#' [pg_land_use_ranges()], by Latin hypercube sampling (each range cut in `n`
#' equal parts, one draw in each, the parts of different settings paired at
#' random), to carry the uncertainty of the settings through
#' [pg_counterfactual()].
#'
#' @param use `"cropland"` or `"pasture"`.
#' @param n Number of land uses.
#' @param seed Optional seed (the random state is restored afterwards).
#' @param ... Settings to fix (passed to [pg_land_use()]), e.g. `lime`.
#' @return A named list of `n` [pg_land_use()] objects (`<use>_1`, ...).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use_draws.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' d <- pg_land_use_draws("cropland", 5, seed = 1)
#' vapply(d, `[[`, numeric(1), "decay")
pg_land_use_draws <- function(use = c("cropland", "pasture"), n = 20, seed = NULL, ...) {
  use <- match.arg(use)
  if (!is.numeric(n) || length(n) != 1L || n < 1) stop("`n` must be a positive number.", call. = FALSE)
  if ("name" %in% names(list(...))) stop("The draws are named by `use` and a number; `name` cannot be set.", call. = FALSE)
  n <- as.integer(n)
  if (!is.null(seed)) {
    old <- random_state()
    on.exit(restore_random_state(old), add = TRUE)
    set.seed(seed)
  }
  r <- pg_land_use_ranges(use)
  draws <- lapply(seq_len(nrow(r)), function(j) {
    u <- (sample.int(n) - stats::runif(n)) / n
    r$low[j] + u * (r$high[j] - r$low[j])
  })
  names(draws) <- r$setting
  fixed <- list(...)
  out <- lapply(seq_len(n), function(i) {
    a <- lapply(draws, `[[`, i)
    a[names(fixed)] <- fixed
    do.call(pg_land_use, c(list(use = use, name = paste0(use, "_", i)), a))
  })
  stats::setNames(out, paste0(use, "_", seq_len(n)))
}

#' Land use of a counterfactual
#'
#' Describes a land use by how it changes the processes relative to the
#' native vegetation the soil formed under. The presets take published
#' values, listed with their ranges and sources by [pg_land_use_ranges()]
#' (`design/design.md`, section 6.5); any of them can be overridden.
#'
#' @param use Preset: `"native"` (no change), `"cropland"` (annual crops,
#'   ploughed) or `"pasture"` (grazed grassland).
#' @param input Multiplier of the carbon input (`I_tot`). The clay keeps the
#'   capacity for carbon the soil formed with (`n_min`).
#' @param input_depth Multiplier of the depth of the carbon input
#'   (`lambda`).
#' @param decay Multiplier of the decay rates of both carbon pools (`kf`,
#'   `ks`).
#' @param fauna Multiplier of the bioturbation diffusivity (`D0`).
#' @param perc Multiplier of the percolation (forcing): annual crops and
#'   grasses transpire less than trees.
#' @param till Depth of the ploughed layer (m), mixed every step (`z_till`;
#'   0: no tillage).
#' @param export Base cations (Ca, Mg, K) removed with the harvest (molc
#'   m-2 yr-1, `h_exp`), taken from the root zone; needs `"leaching"`.
#' @param lime Liming (molc m-2 yr-1), added to the base deposition
#'   (`bdep`); needs `"leaching"`.
#' @param fertiliser Base cations added with fertiliser, potassium mostly
#'   (molc m-2 yr-1), added to the base deposition (`bdep`); needs
#'   `"leaching"`.
#' @param nitrate Nitrate leached where the drainage allows it (molc m-2
#'   yr-1): mobile anions that leave with the percolating water and carry
#'   bases out (`adep`, section 4.5 of `design/design.md`). The flux is at
#'   most the percolation times the nitrate concentration of the drainage
#'   of fertilised maize (15.2 mg N L-1, 1.09 molc m-3; Tan et al. 2002), so it falls where
#'   little water drains; needs `"leaching"`.
#' @param erosion Erosion rate (mm yr-1): the surface is lowered, the
#'   column moves up and parent material enters at its base (`e_rate`,
#'   process `"erosion"`).
#' @param name Label of the land use; defaults to `use`.
#' @return A list of class `pg_land_use`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_land_use.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' pg_land_use("cropland")
#' pg_land_use("cropland", lime = 0.5, name = "limed cropland")
pg_land_use <- function(use = c("native", "cropland", "pasture"), input = NULL, input_depth = NULL,
                        decay = NULL, fauna = NULL, perc = NULL, till = NULL, export = NULL,
                        lime = NULL, fertiliser = NULL, nitrate = NULL, erosion = NULL, name = use) {
  use <- match.arg(use)
  out <- .pg_land_use_presets[[use]]
  given <- list(input = input, input_depth = input_depth, decay = decay, fauna = fauna,
                perc = perc, till = till, export = export, lime = lime, fertiliser = fertiliser,
                nitrate = nitrate, erosion = erosion)
  given <- given[!vapply(given, is.null, logical(1))]
  out[names(given)] <- given
  ok <- vapply(out, function(v) is.numeric(v) && length(v) == 1L && is.finite(v) && v >= 0,
               logical(1))
  if (!all(ok)) stop("Land-use settings must be single non-negative numbers.", call. = FALSE)
  structure(c(list(name = as.character(name)), out), class = "pg_land_use")
}

#' @export
print.pg_land_use <- function(x, ...) {
  cat(sprintf("<pg_land_use> %s\n", x$name))
  cat(sprintf(
    "  carbon input x%g (depth x%g), decay x%g, fauna x%g, percolation x%g\n",
    x$input, x$input_depth, x$decay, x$fauna, x$perc
  ))
  cat(sprintf("  tillage %g m, erosion %g mm yr-1\n", x$till, x$erosion))
  cat(sprintf("  harvest export %g, lime %g, fertiliser %g and nitrate leached %g molc m-2 yr-1\n",
              x$export, x$lime, x$fertiliser, x$nitrate))
  invisible(x)
}

#' Land-use counterfactuals
#'
#' Simulates soils under their native vegetation up to the age of
#' conversion, then continues each one under several land uses from the same
#' state, in one batch: what the soil would be after `horizon` years of each
#' use. See `design/design.md`, section 6.5.
#'
#' @param params A `pg_params` list for `B` profiles (native vegetation).
#' @param grid A [pg_grid()].
#' @param age Age of the soil at conversion (yr), length 1 or `B`.
#' @param land_use A named list of [pg_land_use()] objects (or a single
#'   one). Include `native` to compare with the soil left as it was.
#' @param horizon Years under each land use after conversion.
#' @param forcing A [pg_forcing()] for the `B` profiles (native
#'   vegetation); each land use scales its percolation.
#' @param state Optional initial state (parent material), see
#'   [pg_simulate()].
#' @param processes Processes, see [pg_simulate()]. `"tillage"` is added
#'   after conversion when a land use ploughs.
#' @param steps Steps of the native run (time rescaling, see
#'   [pg_simulate()]).
#' @param dt Time step after conversion (yr).
#' @param spinup Years before conversion simulated with the step `dt`
#'   (at most half the age): the soil at conversion is then the one the short
#'   step gives, and the native fork does not drift because of the change
#'   of step.
#' @param record_every Record the state every this many years after
#'   conversion (`NULL`: only the final state).
#' @return A list of class `pg_counterfactual`: `native`, the `pg_sim` up to
#'   conversion (its spin-up part); `sim`, the `pg_sim` after it, with `B * L` profiles (land
#'   use by land use); `design`, a data frame giving the `profile` and `use`
#'   of each; `age` and `horizon`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_counterfactual.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' p <- pg_params(I_tot = 0.4, kf = 0.3, ks = 0.002)
#' cf <- pg_counterfactual(p, g, age = 2000, horizon = 50,
#'                         land_use = list(native = pg_land_use("native"),
#'                                         cropland = pg_land_use("cropland")),
#'                         processes = c("carbon", "weathering", "illuviation", "biocycling",
#'                                       "leaching", "bioturbation", "tillage"),
#'                         steps = 50, dt = 5)
#' summary(cf)
pg_counterfactual <- function(params, grid, age, land_use = list(
                                native = pg_land_use("native"),
                                cropland = pg_land_use("cropland"),
                                pasture = pg_land_use("pasture")),
                              horizon = 100, forcing = NULL, state = NULL,
                              processes = c("carbon", "weathering", "illuviation", "bioturbation"),
                              steps = 200L, dt = 1, spinup = 500, record_every = NULL) {
  if (inherits(land_use, "pg_land_use")) land_use <- stats::setNames(list(land_use), land_use$name)
  if (!length(land_use) || !all(vapply(land_use, inherits, logical(1), "pg_land_use"))) {
    stop("`land_use` must be a list of `pg_land_use()` objects.", call. = FALSE)
  }
  if (is.null(names(land_use)) || any(!nzchar(names(land_use)))) {
    names(land_use) <- vapply(land_use, `[[`, character(1), "name")
  }
  if (anyDuplicated(names(land_use))) stop("Land-use names must be unique.", call. = FALSE)
  if (!is.numeric(horizon) || length(horizon) != 1L || horizon <= 0) {
    stop("`horizon` must be a single positive number.", call. = FALSE)
  }
  ref <- params$kf
  B <- ref$size(1)
  L <- length(land_use)
  age <- as.numeric(age)
  if (!length(age) %in% c(1L, B) || any(age <= 0)) {
    stop("`age` must be positive, of length 1 or B.", call. = FALSE)
  }
  age <- rep_len(age, B)
  if (is.null(forcing)) forcing <- pg_forcing(B = B, dtype = ref$dtype, device = ref$device)
  setting <- function(what) vapply(land_use, `[[`, numeric(1), what)
  if (any(setting("export") > 0) && !"leaching" %in% processes) {
    warning("Harvest export needs the `leaching` process; it has no effect.", call. = FALSE)
  }
  for (what in c("lime", "fertiliser", "nitrate")) {
    if (any(setting(what) > 0) && !"leaching" %in% processes) {
      warning(sprintf("`%s` needs the `leaching` process; it has no effect.", what), call. = FALSE)
    }
  }

  # the last `spinup` years before conversion run with the step of the forks:
  # with long steps the exchange complex is not converged (design.md, 6.5),
  # and the forks would start by relaxing from it
  spin <- pmin(spinup, age / 2)
  native <- pg_simulate(params, grid, years = age - spin, steps = steps, forcing = forcing,
                        state = state, processes = processes)
  if (max(spin) > 0) {
    native <- pg_simulate(params, grid, years = spin, steps = max(1L, ceiling(max(spin) / dt)),
                          forcing = forcing, state = native$state, processes = processes,
                          start = age - spin)
  }

  # B profiles, L land uses: repeat the batch L times, land use by land use
  per_use <- function(what) {
    new_tensor(rep(setting(what), each = B), dtype = ref$dtype, device = ref$device)
  }
  rep_b <- function(x) if (x$dim() == 2L) x$`repeat`(c(L, 1L)) else x$`repeat`(L)
  p2 <- structure(lapply(params, rep_b), class = class(params))
  p2$I_tot <- p2$I_tot * per_use("input")
  # the clay keeps the capacity the soil formed with (n_min): that it follows
  # the input was found between soils, not within one as its input changes
  if (!is.null(p2$I_ref)) p2$I_ref <- p2$I_ref * per_use("input")
  p2$lambda <- p2$lambda * per_use("input_depth")
  p2$kf <- p2$kf * per_use("decay")
  p2$ks <- p2$ks * per_use("decay")
  p2$D0 <- p2$D0 * per_use("fauna")
  p2$z_till <- per_use("till")
  p2$h_exp <- per_use("export")
  p2$bdep <- p2$bdep + per_use("lime") + per_use("fertiliser")
  p2$e_rate <- per_use("erosion") * 0.001 # mm to m
  f2 <- structure(lapply(forcing, rep_b), class = class(forcing))
  f2$perc <- f2$perc * per_use("perc")
  # nitrate leaves with the water that drains: at most the drainage times the
  # nitrate concentration of the drainage of fertilised maize (15.2 mg N L-1)
  p2$adep <- p2$adep + torch::torch_minimum(per_use("nitrate"), f2$perc * .pg_nitrate_conc)
  if (!is.null(f2$prec)) f2$prec <- torch::torch_maximum(f2$prec, f2$perc)
  s2 <- lapply(native$state, function(x) x$`repeat`(c(L, 1L)))
  proc2 <- processes
  if (any(setting("till") > 0)) proc2 <- union(proc2, "tillage")
  if (any(setting("erosion") > 0)) proc2 <- union(proc2, "erosion")

  sim <- pg_simulate(p2, grid, years = horizon, dt = dt, forcing = f2, state = s2,
                     processes = proc2, record_every = record_every, start = rep(age, L))
  structure(
    list(
      native = native, sim = sim,
      design = data.frame(profile = rep(seq_len(B), L),
                          use = factor(rep(names(land_use), each = B), levels = names(land_use))),
      land_use = land_use, age = age, horizon = horizon
    ),
    class = "pg_counterfactual"
  )
}

#' @export
print.pg_counterfactual <- function(x, ...) {
  cat(sprintf(
    "<pg_counterfactual> %d profile(s) converted at %s yr, %g yr under: %s\n",
    max(x$design$profile), paste(unique(signif(range(x$age), 4)), collapse = "-"),
    x$horizon, paste(levels(x$design$use), collapse = ", ")
  ))
  invisible(x)
}

#' Summarise land-use counterfactuals
#'
#' Soil properties of each profile under each land use at the end of the
#' horizon (or at another recorded time), with the change relative to the
#' soil at conversion and, when a `native` land use is included, relative
#' to the soil left under native vegetation.
#'
#' @param object A [pg_counterfactual()] result.
#' @param time Recorded time after conversion (row of `object$sim$times`);
#'   defaults to the last.
#' @param top Depth of the topsoil (m) for the carbon stock, base saturation
#'   and pH.
#' @param reference Land use the changes are measured against.
#' @param ... Unused.
#' @return A data frame, one row per profile and land use: `profile`, `use`,
#'   `age` (yr), `soc_top` and `soc_total` (kg C m-2), with bases
#'   `bs_top` (%, the bases over the exchange capacity of the topsoil) and
#'   `ph_top` (mean of the layers), `soc_top_change` (% of the stock at
#'   conversion), with bases `bs_top_change` and `ph_top_change`
#'   (differences from conversion) and, with a reference, `soc_top_vs_ref` (%) and
#'   `bs_top_vs_ref`, `ph_top_vs_ref` (differences).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/summary.pg_counterfactual.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' p <- pg_params(I_tot = 0.4, kf = 0.3, ks = 0.002)
#' cf <- pg_counterfactual(p, g, age = 2000, horizon = 50,
#'                         land_use = list(native = pg_land_use("native"),
#'                                         cropland = pg_land_use("cropland")),
#'                         processes = c("carbon", "weathering", "illuviation", "biocycling",
#'                                       "leaching", "bioturbation", "tillage"),
#'                         steps = 50, dt = 5)
#' summary(cf)[, c("use", "soc_top", "soc_top_change", "soc_top_vs_ref")]
summary.pg_counterfactual <- function(object, time = nrow(object$sim$times), top = 0.3,
                                      reference = "native", ...) {
  g <- object$sim$grid
  w <- pg_horizon_weights(g, 0, top)[1, ] * top # layer thickness above `top` (m)
  num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))
  topsum <- function(m) as.numeric(m %*% w)
  arr <- function(x) matrix(num(x), nrow = x$size(1))
  st <- object$sim$history[[time]]
  pr <- object$sim$params
  out <- object$design
  out$age <- object$sim$times[time, ]
  out$soc_top <- topsum(arr(soc_of(st)))
  out$soc_total <- num(pg_stock(st, g))
  s0 <- object$native$state
  soc0 <- rep(topsum(arr(soc_of(s0))), length(levels(out$use)))
  out$soc_top_change <- 100 * (out$soc_top / soc0 - 1)
  if (!is.null(st$Bx)) {
    out$bs_top <- 100 * topsum(arr(st$Bx)) / topsum(arr(pg_cec(st, pr)))
    out$ph_top <- topsum(arr(pg_ph(st, pr))) / top
    p0 <- object$native$params
    L <- length(levels(out$use))
    out$bs_top_change <- out$bs_top - rep(100 * topsum(arr(s0$Bx)) / topsum(arr(pg_cec(s0, p0))), L)
    out$ph_top_change <- out$ph_top - rep(topsum(arr(pg_ph(s0, p0))) / top, L)
  }
  if (reference %in% levels(out$use)) {
    ref <- out[out$use == reference, ]
    i <- match(out$profile, ref$profile)
    out$soc_top_vs_ref <- 100 * (out$soc_top / ref$soc_top[i] - 1)
    if (!is.null(st$Bx)) {
      out$bs_top_vs_ref <- out$bs_top - ref$bs_top[i]
      out$ph_top_vs_ref <- out$ph_top - ref$ph_top[i]
    }
  }
  out
}
