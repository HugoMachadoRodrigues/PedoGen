#' Describe simulated profiles as genetic horizons
#'
#' A simulation has thin, equal layers; a soil description has a few
#' genetic horizons. Classification keys compare horizons (e.g. the clay
#' increase of an argic horizon is tested across at most 15 cm of
#' transition), so a smooth simulated gradient cut into 5 cm layers can fail
#' a test that the same profile passes when described by horizons. This
#' function segments each profile into `k` contiguous horizons by optimal
#' one-dimensional segmentation (dynamic programming, least squares) of the
#' standardised log clay and log organic carbon contents, then averages
#' each horizon.
#'
#' @param x A `pg_sim` object, or a horizon table from
#'   [pg_as_horizons()] (`spc = FALSE`).
#' @param k Number of horizons per profile.
#' @param min_thickness Minimum horizon thickness (cm).
#' @param time Recorded time used when `x` is a `pg_sim`, see
#'   [pg_as_horizons()].
#' @return A data frame with one row per horizon: `id`, `horizon` (1 to
#'   `k`), `top`, `bottom` (cm), the mean concentrations of the layers
#'   (`soc`, `primary`, `clay` in kg m-3, `soc_pct`, `clay_pct`; with
#'   exchangeable bases `bases`, `cec`, `cec_cmol`, `bases_cmol`, `bs_pct`,
#'   `ph_h2o`, `al` and `al_cmol`; with clay minerals and iron oxides their
#'   masses and the columns of [pg_as_horizons()] derived from them), and
#'   `age`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_horizonate.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(), g, years = 5000, dt = 50)
#' pg_horizonate(sim, k = 4)
pg_horizonate <- function(x, k = 5L, min_thickness = 10, time = NULL) {
  hz <- if (inherits(x, "pg_sim")) {
    pg_as_horizons(x, time = if (is.null(time)) nrow(x$times) else time, spc = FALSE)
  } else {
    as.data.frame(x)
  }
  need <- c("id", "top", "bottom", "clay_pct", "soc_pct")
  if (!all(need %in% names(hz))) {
    stop("`x` must be a `pg_sim` or have columns ", paste(need, collapse = ", "), ".", call. = FALSE)
  }
  k <- as.integer(k)
  if (k < 1L) stop("`k` must be at least 1.", call. = FALSE)
  avg <- intersect(c("soc", "primary", "clay", "soc_pct", "clay_pct", "bases", "cec", "cec_om",
                     "cec_cmol", "bases_cmol", "kaolinite", "gibbsite", "iron", "hematite",
                     "goethite", "redness", "calcite", "na", "iron_conc", "age"), names(hz))
  # pH and Al of a horizon follow from its own base saturation and acidity
  # (the relations are not linear, so layer values are not averaged)
  acid <- NULL
  if (inherits(x, "pg_sim") && all(c("bases", "cec") %in% avg) && !is.null(x$params$ph50)) {
    num <- function(v) as.numeric(torch::as_array(v$detach()$cpu()))
    acid <- data.frame(id = sprintf("p%03d", seq_along(num(x$params$ph50))),
                       ph50 = num(x$params$ph50), slope = num(x$params$ph_slope),
                       ph_al = num(x$params$ph_al),
                       ph_cal = if (is.null(x$params$ph_cal)) NA else num(x$params$ph_cal),
                       ph_na = if (is.null(x$params$ph_na)) NA else num(x$params$ph_na),
                       e_na = if (is.null(x$params$e_na)) NA else num(x$params$e_na),
                       ph_om = if (is.null(x$params$ph_om)) 0 else num(x$params$ph_om))
  } else {
    avg <- c(avg, intersect(c("ph_h2o", "al", "al_cmol"), names(hz)))
  }
  # Munsell value and chroma of a horizon follow from its own carbon and
  # iron oxides (not averaged)
  colour <- if (inherits(x, "pg_sim") && "colour" %in% x$processes) colour_params(x$params)
  if (is.null(colour)) avg <- c(avg, intersect(c("value_moist", "chroma_moist"), names(hz)))
  out <- lapply(split(hz, factor(hz$id, levels = unique(hz$id))), function(p) {
    p <- p[order(p$top), ]
    n <- nrow(p)
    n_min <- max(1L, as.integer(ceiling(min_thickness / stats::median(p$bottom - p$top) - 1e-9)))
    kk <- min(k, n %/% n_min)
    X <- cbind(log(pmax(p$clay_pct, 1e-6)), log(pmax(p$soc_pct, 1e-6)))
    X <- apply(X, 2, function(v) if (stats::sd(v) > 0) (v - mean(v)) / stats::sd(v) else v * 0)
    ends <- segment_profile(matrix(X, n), kk, n_min)
    starts <- c(1L, utils::head(ends, -1) + 1L)
    res <- data.frame(id = p$id[1], horizon = seq_along(ends), top = p$top[starts],
                      bottom = p$bottom[ends])
    for (v in avg) res[[v]] <- mapply(function(i, j) mean(p[[v]][i:j]), starts, ends)
    # base saturation of a horizon: its bases over its CEC
    if (all(c("bases", "cec") %in% avg)) res$bs_pct <- 100 * res$bases / pmax(res$cec, 1e-12)
    if ("calcite" %in% avg) res$caco3_pct <- res$calcite * .CACO3_PER_MOLC * res$clay_pct / pmax(res$clay, 1e-12)
    if ("na" %in% avg) {
      res$na_cmol <- res$na * res$clay_pct / pmax(res$clay, 1e-12)
      res$esp_pct <- 100 * res$na / pmax(res$cec, 1e-12)
    }
    res <- mineral_columns(res)
    if (!is.null(colour)) res <- colour_columns(res, colour[colour$id == p$id[1], ])
    if (!is.null(acid)) {
      a <- acid[acid$id == p$id[1], ]
      res$ph_h2o <- ph_from_bs(res$bs_pct / 100, a$ph50, a$slope,
                               cc = if ("calcite" %in% avg) res$calcite else 0,
                               ph_cal = if ("calcite" %in% avg) a$ph_cal else NA,
                               esp = if ("na" %in% avg) res$esp_pct / 100 else 0,
                               ph_na = if ("na" %in% avg) a$ph_na else NA, e_na = a$e_na,
                               f_om = if ("cec_om" %in% avg) res$cec_om / pmax(res$cec, 1e-12) else 0,
                               ph_om = a$ph_om)
      res$al <- al_from_acidity(res$cec - res$bases, res$ph_h2o, a$ph_al)
      res$al_cmol <- res$al * res$cec_cmol / pmax(res$cec, 1e-12)
    }
    res
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# Optimal segmentation of the rows of X into k contiguous segments of at
# least n_min rows, minimising the within-segment sum of squares. Returns the
# last row of each segment.
segment_profile <- function(X, k, n_min) {
  n <- nrow(X)
  if (k <= 1L) return(n)
  cs <- rbind(0, apply(X, 2, cumsum))
  cs2 <- rbind(0, apply(X^2, 2, cumsum))
  cost <- function(i, j) {
    s <- cs[j + 1L, ] - cs[i, ]
    sum(cs2[j + 1L, ] - cs2[i, ] - s^2 / (j - i + 1L))
  }
  D <- matrix(Inf, k, n)
  P <- matrix(0L, k, n)
  for (j in n_min:n) D[1L, j] <- cost(1L, j)
  for (m in 2:k) {
    for (j in (m * n_min):n) {
      for (i in ((m - 1L) * n_min):(j - n_min)) {
        v <- D[m - 1L, i] + cost(i + 1L, j)
        if (v < D[m, j]) {
          D[m, j] <- v
          P[m, j] <- i
        }
      }
    }
  }
  ends <- integer(k)
  j <- n
  for (m in k:1) {
    ends[m] <- j
    j <- P[m, j]
  }
  ends
}

#' Simulated profiles as soilKey pedons
#'
#' Converts simulated profiles, described as genetic horizons by
#' [pg_horizonate()], into `soilKey::PedonRecord` objects ready for the
#' WRB, SiBCS and USDA keys. Clay and organic carbon come from the
#' simulation and are recorded with provenance `inferred_prior`, and so do,
#' when the simulation has exchangeable bases (leaching or biocycling), the
#' CEC, base saturation, pH (H2O), exchangeable Al and the sum of
#' exchangeable bases, reported as `ca_cmol` with Mg, K and Na set to 0;
#' with clay minerals and iron oxides, `kaolinite_pct` (of the clay),
#' `gibbsite_pct`, `sio2_al2o3_clay` (Ki), `fe_dcb_pct` and
#' `munsell_hue_moist` (unless `static` gives them). The model does not simulate the other
#' attributes that the keys read (colour, structure...): give them in
#' `static`; they
#' are recorded as `user_assumed`, so that the evidence grade of every
#' classification says that they were assumed.
#'
#' Some keys need morphology as evidence: the USDA argillic horizon of a
#' profile without horizon designations needs clay films, for instance. A
#' function in `static` can tie such an attribute to the simulation, e.g.
#' `clay_films_amount = function(h) ifelse(h$clay_pct > 1.2 * h$clay_pct[1],
#' "common", NA)`; it is still an assumption and is recorded as one.
#'
#' @param x A `pg_sim` object, a horizon table from [pg_as_horizons()], or
#'   the result of [pg_horizonate()] (used as is).
#' @param static Named list of soilKey horizon attributes (see
#'   `soilKey::horizon_column_spec()`), each a single value, a vector with
#'   one value per horizon, or a function of the horizon table (columns of
#'   [pg_horizonate()]) returning one. When `silt_pct` is given and
#'   `sand_pct` is not, sand is the remainder to 100 %.
#' @param site Named list of soilKey site attributes added to every pedon,
#'   e.g. `soil_moisture_regime` and `soil_temperature_regime`, which the
#'   USDA key reads.
#' @param k,min_thickness,time Passed to [pg_horizonate()].
#' @return A list of `soilKey::PedonRecord`, one per profile, named by
#'   profile id. The site of each records its `age` (yr).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_as_pedons.html>
#' @export
#' @examplesIf torch::torch_is_installed() && requireNamespace("soilKey", quietly = TRUE)
#' g <- pg_grid(1.5, 0.05)
#' sim <- pg_simulate(pg_params(), g, years = 2e4, steps = 100, forcing = pg_forcing(perc = 0.5))
#' peds <- pg_as_pedons(sim, static = list(silt_pct = 30), k = 4)
#' peds[[1]]
pg_as_pedons <- function(x, static = list(), site = list(), k = 5L, min_thickness = 10,
                         time = NULL) {
  if (!requireNamespace("soilKey", quietly = TRUE)) {
    stop("Package 'soilKey' is required.", call. = FALSE)
  }
  hz <- if (is.data.frame(x) && "horizon" %in% names(x)) x else
    pg_horizonate(x, k = k, min_thickness = min_thickness, time = time)
  if (length(static) && (is.null(names(static)) || any(!nzchar(names(static))))) {
    stop("`static` must be a named list.", call. = FALSE)
  }
  pedons <- lapply(split(hz, factor(hz$id, levels = unique(hz$id))), function(h) {
    n <- nrow(h)
    tab <- data.frame(top_cm = h$top, bottom_cm = h$bottom, clay_pct = h$clay_pct,
                      oc_pct = h$soc_pct)
    for (v in c("cec_cmol", "bs_pct", "ph_h2o", "al_cmol", "kaolinite_pct", "gibbsite_pct",
                "fe_dcb_pct", "munsell_hue_moist", "munsell_value_moist",
                "munsell_chroma_moist", "caco3_pct")) {
      if (v %in% names(h)) tab[[v]] <- h[[v]]
    }
    if ("ki" %in% names(h)) tab$sio2_al2o3_clay <- h$ki
    if ("redox_conc_pct" %in% names(h)) tab$redoximorphic_features_pct <- h$redox_conc_pct
    # the simulated sum of exchangeable bases, reported as Ca (soilKey keys
    # compare the sum Ca + Mg + K + Na with Al)
    if ("bases_cmol" %in% names(h)) {
      na <- if ("na_cmol" %in% names(h)) h$na_cmol else 0
      tab$ca_cmol <- h$bases_cmol - na
      tab$mg_cmol <- tab$k_cmol <- 0
      tab$na_cmol <- na
    }
    simulated <- setdiff(names(tab)[-(1:2)], names(static))
    for (nm in names(static)) {
      v <- static[[nm]]
      if (is.function(v)) v <- v(h)
      if (!length(v) %in% c(1L, n)) {
        stop(sprintf("`static$%s` must have length 1 or one value per horizon.", nm), call. = FALSE)
      }
      tab[[nm]] <- rep_len(v, n)
    }
    assumed <- names(static)
    if ("silt_pct" %in% names(tab) && !"sand_pct" %in% names(tab)) {
      tab$sand_pct <- pmax(0, 100 - tab$clay_pct - tab$silt_pct)
      assumed <- c(assumed, "sand_pct")
    }
    prov <- rbind(
      data.frame(horizon_idx = rep(seq_len(n), each = length(simulated)),
                 attribute = rep(simulated, n), source = "inferred_prior",
                 confidence = 1, notes = "PedoGen simulation"),
      if (length(assumed)) {
        data.frame(horizon_idx = rep(seq_len(n), each = length(assumed)),
                   attribute = rep(assumed, n), source = "user_assumed",
                   confidence = 1, notes = "PedoGen static attribute")
      }
    )
    pd <- soilKey::PedonRecord$new(
      site = utils::modifyList(list(id = h$id[1]), site),
      horizons = data.table::as.data.table(tab),
      provenance = data.table::as.data.table(prov)
    )
    # the age is ours, not a soilKey site attribute: set after construction
    # so that soilKey does not warn about it
    pd$site$age <- if ("age" %in% names(h)) h$age[1] else NA_real_
    pd
  })
  pedons
}

#' Classify simulated profiles
#'
#' Runs the soilKey keys on each simulated profile, described as genetic
#' horizons ([pg_horizonate()]) with the attributes the model does not
#' simulate taken from `static` (see [pg_as_pedons()]).
#'
#' @inheritParams pg_as_pedons
#' @param systems Any of `"wrb2022"`, `"sibcs"`, `"usda"`.
#' @param diagnostics Names of soilKey diagnostic functions to report
#'   (e.g. `"argic"`, `"B_textural"`, `"cambic"`), each called on the pedon.
#' @param on_missing Passed to the soilKey classifiers.
#' @return A data frame with one row per profile: `id`, `age`, for each
#'   system the full `name`, the top level (`wrb2022_rsg`, `sibcs_order`,
#'   `usda_order`) and the evidence grade, and one logical column per
#'   diagnostic.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_classify.html>
#' @export
#' @examplesIf torch::torch_is_installed() && requireNamespace("soilKey", quietly = TRUE)
#' g <- pg_grid(1.5, 0.05)
#' sim <- pg_simulate(pg_params(B = 2), g, years = c(500, 5e4), steps = 100,
#'                    forcing = pg_forcing(perc = 0.5))
#' pg_classify(sim, systems = "wrb2022", diagnostics = "argic", static = list(silt_pct = 30))
pg_classify <- function(x, systems = c("wrb2022", "sibcs", "usda"),
                        diagnostics = c("argic", "B_textural"), static = list(),
                        site = list(), k = 5L, min_thickness = 10, time = NULL,
                        on_missing = "silent") {
  systems <- match.arg(systems, several.ok = TRUE)
  pedons <- pg_as_pedons(x, static = static, site = site, k = k,
                         min_thickness = min_thickness, time = time)
  keys <- list(
    wrb2022 = list(fun = "classify_wrb2022", top = "wrb2022_rsg"),
    sibcs = list(fun = "classify_sibcs", top = "sibcs_order"),
    usda = list(fun = "classify_usda", top = "usda_order")
  )
  rows <- lapply(pedons, function(pd) {
    row <- data.frame(id = pd$site$id, age = pd$site$age)
    for (s in systems) {
      res <- getExportedValue("soilKey", keys[[s]]$fun)(pd, on_missing = on_missing)
      row[[s]] <- as.character(res$name)
      row[[keys[[s]]$top]] <- na_if_null(res$rsg_or_order)
      row[[paste0(s, "_grade")]] <- na_if_null(res$evidence_grade)
    }
    for (d in diagnostics) {
      row[[d]] <- isTRUE(getExportedValue("soilKey", d)(pd)$passed)
    }
    row
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Taxonomic trajectory of a profile
#'
#' Simulates one profile at each of `ages` (one batch, each age integrated
#' in `steps` steps) and classifies every state with [pg_classify()]: the
#' sequence of classes a profile passes through as it forms, e.g. from a
#' Regosol to a Luvisol when the argic horizon appears.
#'
#' @param params A [pg_params()] list for one profile (`B = 1`).
#' @param grid A [pg_grid()].
#' @param ages Ages (yr) at which to classify the profile.
#' @param forcing A [pg_forcing()] list for one profile.
#' @param state Initial state for one profile, see [pg_simulate()].
#' @param steps Steps per simulated age.
#' @param processes Processes to run, see [pg_simulate()].
#' @param ... Passed to [pg_classify()] (`systems`, `diagnostics`,
#'   `static`, `site`, `k`, `min_thickness`, `on_missing`).
#' @return The [pg_classify()] data frame, one row per age, of class
#'   `pg_trajectory`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_trajectory.html>
#' @export
#' @examplesIf torch::torch_is_installed() && requireNamespace("soilKey", quietly = TRUE)
#' g <- pg_grid(1.5, 0.05)
#' tr <- pg_trajectory(pg_params(), g, ages = c(500, 5e3, 5e4), forcing = pg_forcing(perc = 0.5),
#'                     steps = 60, systems = "wrb2022", static = list(silt_pct = 30))
#' tr[, c("age", "wrb2022_rsg")]
pg_trajectory <- function(params, grid, ages, forcing = NULL, state = NULL, steps = 200L,
                          processes = c("carbon", "weathering", "illuviation", "bioturbation"),
                          ...) {
  ages <- sort(as.numeric(ages))
  A <- length(ages)
  one <- function(x, what) {
    # a seasonal water table is one row of periods
    if (x$dim() == 2L && x$size(1) == 1L) return(x$expand(c(A, -1L))$contiguous())
    if (x$numel() != 1L) stop(sprintf("`%s` must describe one profile.", what), call. = FALSE)
    x$reshape(1)$expand(A)$contiguous()
  }
  params <- lapply(params, one, what = "params")
  if (!is.null(forcing)) forcing <- structure(lapply(forcing, one, what = "forcing"), class = class(forcing))
  if (!is.null(state)) {
    state <- lapply(state, function(x) {
      if (x$size(1) != 1L) stop("`state` must describe one profile.", call. = FALSE)
      x$expand(c(A, grid$n))$contiguous()
    })
  }
  sim <- pg_simulate(params, grid, years = ages, steps = steps, forcing = forcing,
                     state = state, processes = processes)
  out <- pg_classify(sim, ...)
  class(out) <- c("pg_trajectory", class(out))
  out
}

#' Age range of each class along a trajectory
#'
#' @param trajectory A [pg_trajectory()] result.
#' @param by Column to summarise, e.g. `"wrb2022_rsg"`, `"sibcs_order"`,
#'   `"argic"`.
#' @return A data frame with one row per value of `by`, in order of first
#'   appearance: the youngest (`first_age`) and oldest (`last_age`) age with
#'   that value.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_onset.html>
#' @export
#' @examplesIf torch::torch_is_installed() && requireNamespace("soilKey", quietly = TRUE)
#' g <- pg_grid(1.5, 0.05)
#' tr <- pg_trajectory(pg_params(), g, ages = c(500, 5e3, 5e4), forcing = pg_forcing(perc = 0.5),
#'                     steps = 60, systems = "wrb2022", static = list(silt_pct = 30))
#' pg_onset(tr, by = "wrb2022_rsg")
pg_onset <- function(trajectory, by = "wrb2022_rsg") {
  if (!by %in% names(trajectory)) stop(sprintf("No column `%s`.", by), call. = FALSE)
  tr <- trajectory[order(trajectory$age), ]
  v <- as.character(tr[[by]])
  vals <- unique(v)
  data.frame(
    value = vals,
    first_age = vapply(vals, function(x) min(tr$age[v %in% x]), numeric(1)),
    last_age = vapply(vals, function(x) max(tr$age[v %in% x]), numeric(1)),
    row.names = NULL
  )
}

na_if_null <- function(x) if (is.null(x) || !length(x)) NA_character_ else as.character(x[1])
