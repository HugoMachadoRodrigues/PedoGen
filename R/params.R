# Parameter table: name, transform to the physical scale, default, unit, meaning.
# Positive quantities are stored as logs; fractions as logits; quantities of
# either sign as they are ("identity"). A process switched off by a default
# of 0 (f_doc, c_inh, f_min, ...) has its parameter on the log or logit scale
# too: a fit started above 0 keeps a gradient as the value nears 0, where a
# clamp at 0 would stop it. Keeping the
# stored ("raw") values unconstrained lets gradient descent and, later, the
# parameter network work without constraints.
.pg_param_spec <- data.frame(
  name = c(
    "I_tot", "lambda", "kf", "ks", "h", "D0", "zb",
    "kw", "Ea", "zw", "y", "kd", "zd", "phi",
    "yb", "cb", "a_clay", "a_om", "kb", "zr",
    "ph50", "ph_slope", "ph_al", "kk", "a_kaol",
    "kgb", "a_gib", "yfe", "rfe", "rfg", "fmo", "t_hm", "hm_perc", "bdep", "w_gt", "tau_hm",
    "c_cal", "ph_cal", "f_na", "s_na", "ndep", "c_na", "ph_na", "e_na", "z_till", "f_exp",
    "fw", "ph_om", "g_na", "h_exp"
  ),
  process = c(
    rep("carbon", 5), rep("bioturbation", 2),
    rep("weathering", 4), rep("illuviation", 3),
    rep("leaching", 4), rep("biocycling", 2),
    rep("acidity", 3), rep("kaolinisation", 2),
    rep("gibbsite", 2), rep("iron_oxides", 6), "leaching", "iron_oxides", "iron_oxides",
    "carbonates", "carbonates", "sodium", "sodium", "sodium", "sodium", "sodium", "sodium",
    "tillage", "biocycling", "leaching", "acidity", "sodium", "leaching"
  ),
  transform = c(
    "log", "log", "log", "log", "logit", "log", "log",
    "log", "log", "log", "logit", "log", "log", "log",
    "log", "log", "log", "log", "log", "log",
    "log", "log", "log", "log", "log",
    "log", "log", "logit", "log", "log", "logit", "log", "identity", "identity", "logit", "log",
    "log", "identity", "logit", "log", "identity", "log", "identity", "logit", "identity", "identity",
    "identity", "identity", "identity", "identity"
  ),
  default = c(
    0.30, 0.15, 0.50, 0.004, 0.15, 1e-4, 0.15,
    2e-5, 60, 1.0, 0.5, 3e-4, 0.25, 3,
    2, 0.1, 60, 525, 0.01, 0.3,
    5.55, 0.50, 5, 1e-6, 8,
    2e-7, 1, 0.03, 1, 10, 0.35, 14, 0, 0, 0.08, 3e5,
    3, 8.05, 0.2, 100, 0, 1, 10, 0.35, 0, 0,
    0, 0, 0.5, 0
  ),
  unit = c(
    "kg C m-2 yr-1", "m", "yr-1", "yr-1", "-", "m2 yr-1", "m",
    "yr-1", "kJ mol-1", "m", "-", "yr-1", "m", "m-1",
    "molc kg-1", "molc m-3", "cmolc kg-1", "cmolc kg-1", "yr-1", "m",
    "-", "-", "-", "yr-1", "cmolc kg-1",
    "yr-1", "cmolc kg-1", "-", "-", "-", "-", "degC", "-", "molc m-2 yr-1", "-", "yr",
    "molc m-3", "-", "-", "-", "molc m-2 yr-1", "molc m-3", "-", "-", "m", "-",
    "-", "-", "-", "molc m-2 yr-1"
  ),
  description = c(
    "Total carbon input to the column",
    "e-folding depth of the carbon input profile",
    "Decay rate of the fast SOC pool",
    "Decay rate of the slow SOC pool",
    "Fraction of decayed fast carbon transferred to the slow pool",
    "Bioturbation diffusivity at the surface",
    "e-folding depth of bioturbation",
    "Weathering rate of primary minerals at the surface and at 10 degC",
    "Apparent activation energy of weathering",
    "e-folding depth of weathering intensity",
    "Clay yield: weathered mass fraction that becomes clay",
    "Clay mobilisation rate at the surface and at reference percolation",
    "e-folding depth of clay mobilisation",
    "Filter coefficient for suspended clay",
    "Base cations released per kg of weathered primary minerals",
    "Base-cation concentration of percolating water at full base saturation",
    "Exchange capacity of clay",
    "Exchange capacity of organic carbon",
    "Root uptake rate of exchangeable bases at the surface",
    "e-folding depth of root uptake",
    "pH (H2O) at 50 % base saturation",
    "Change of pH per unit of log10(BS / (1 - BS))",
    "pH at which half of the exchangeable acidity is aluminium",
    "Kaolinisation rate of 2:1 clay at the surface, 10 degC and reference percolation",
    "Exchange capacity of kaolinite",
    "Desilication rate of kaolinite to gibbsite at the surface, 10 degC and reference percolation",
    "Exchange capacity of gibbsite",
    "Iron (as Fe) released per kg of weathered primary minerals, kept as oxides",
    "Weathering rate of the resistant iron minerals (Fp), relative to the bulk primary minerals",
    "Weathering rate of the fast iron minerals (Fg: volcanic glass, olivine, pyroxene), relative to the bulk primary minerals",
    "Share of the iron oxides that moves with the mobilised clay (relative to the clay's mobile fraction)",
    "Temperature at which hematite and goethite are equally likely at reference percolation",
    "Weight of log(percolation / reference) against hematite (drier soils redder)",
    "Atmospheric deposition of base cations (dust, sea salt) onto the surface layer",
    "Reddening power of goethite relative to hematite (per unit Fe2O3), for the Munsell hue",
    "Time scale over which the iron oxides ripen to hematite (ferrihydrite and goethite give way to it)",
    "Calcite solubility in the soil water (Ca, at soil CO2): what the percolating water carries",
    "pH (water) of a calcareous layer",
    "Share of sodium in the bases released by weathering",
    "Mobility of sodium relative to the other bases in the percolating water",
    "Atmospheric deposition of sodium (sea salt) onto the surface layer",
    "Sodium concentration the percolating water carries at most (sodium salts, apart from the calcite limit)",
    "pH (water) of a sodic layer (sodium carbonate in the soil solution)",
    "Exchangeable sodium (share of the CEC) at which the pH is halfway to ph_na",
    "Depth of the ploughed layer, mixed every step (0: no tillage)",
    "Share of the bases taken up by plants that leaves with the harvest instead of returning with the litter",
    "Share of the water taken up by roots that first carries bases down (0: the percolation below the root zone leaches every layer)",
    "Shift of ph50 for the organic exchange sites (weak acids counted in the CEC by sum of cations), per unit organic share of the CEC",
    "Exponent of the fall of sodium mobility with the salt concentration of the water carrying the excess bases (Gapon exchange, the default: 0.5; 0: s_na at any concentration)",
    "Base cations (Ca, Mg, K) removed with the harvest, taken from the root zone"
  ),
  stringsAsFactors = FALSE
)

# v2 processes (design.md, section 4.10): colour value and chroma, redox,
# decalcification and catenas. One row per parameter: name, process,
# transform, default, unit, description.
.pg_param_spec <- rbind(.pg_param_spec, do.call(rbind, lapply(list(
  list("v_dark", "colour", "log", 2.36, "-", "Munsell value (moist) of a horizon rich in organic matter"),
  list("v_light", "colour", "log", 4.42, "-", "Munsell value (moist) of the mineral matrix without organic matter or iron oxides"),
  list("oc_v", "colour", "log", 1.78, "%", "Organic carbon (% of the fine earth) that darkens the value by a factor e towards v_dark"),
  list("fe_v", "colour", "log", 7.95, "%", "Iron oxides (% Fe2O3 of the fine earth) that darken the value by a factor e"),
  list("c_grey", "colour", "log", 1, "-", "Munsell chroma (moist) of a matrix without iron oxides or organic matter (gleyed)"),
  list("c_dark", "colour", "log", 2.21, "-", "Munsell chroma (moist) of a horizon rich in organic matter"),
  list("c_fe", "colour", "log", 2.98, "-", "Chroma given by abundant yellow-brown (goethitic) iron oxides"),
  list("fe_c", "colour", "log", 0.332, "%", "Iron oxides (% Fe2O3 of the fine earth) at which their chroma is reached to 1 - 1/e"),
  list("oc_c", "colour", "log", 1.04, "%", "Organic carbon (% of the fine earth) that masks the chroma of the oxides by a factor e"),
  list("a_red", "colour", "log", 1.01, "-", "Extra chroma of red (hematitic, 10R) oxides relative to yellow-brown ones"),
  list("k_red", "redox", "log", 1e-3, "yr-1", "Reduction rate of iron oxides in a saturated layer with ample fresh carbon, at 10 degC"),
  list("oc_red", "redox", "log", 0.01, "kg C m-3 yr-1", "Carbon input at which iron reduction is half its maximum"),
  list("k_ox", "redox", "log", 10, "yr-1", "Oxidation rate of ferrous iron in aerated soil"),
  list("d_fe", "redox", "log", 0.01, "m2 yr-1", "Dispersion of ferrous iron in the soil water"),
  list("r_fe", "redox", "log", 30, "-", "Retardation of ferrous iron relative to the percolating water (water content times sorption)"),
  list("k_lat", "redox", "log", 0.01, "yr-1", "Export of ferrous iron by flowing groundwater from a saturated layer"),
  list("d_co2", "decalcification", "log", 30, "m2 yr-1", "Effective diffusivity of CO2 in the soil"),
  list("f_root", "decalcification", "log", 1, "-", "Root respiration relative to the carbon input (distributed like it)"),
  list("k_creep", "catena", "log", 0.003, "m2 yr-1", "Soil creep coefficient: soil flux per unit gradient"),
  list("z_creep", "catena", "log", 0.2, "m", "e-folding depth of the creep velocity"),
  list("f_lat", "catena", "logit", 0.3, "-", "Share of the water entering a profile that flows laterally to the one below"),
  list("z_lat", "catena", "log", 0.5, "m", "e-folding depth of the lateral flow"),
  list("f_ag", "carbon", "logit", 0.35, "-", "Share of the slow carbon occluded in aggregates (particulate carbon; a part of the slow pool, exposed by the plough)"),
  list("k_ag", "tillage", "log", 0.12, "yr-1", "Release rate of the aggregate-occluded carbon of the ploughed layer to the fast pool"),
  list("zb_zr", "biocycling", "log", 1, "-", "e-folding depth of the uptake of bases by roots relative to zr, the depth of the water uptake"),
  list("e_rate", "erosion", "identity", 0, "m yr-1", "Erosion rate: lowering of the soil surface, the column moving up and parent material entering at the base"),
  list("adep", "leaching", "identity", 0, "molc m-2 yr-1", "Deposition of mobile anions (chloride, sulphate, nitrate of the rain) that leave with the percolating water and carry bases out with them"),
  list("f_lit", "carbon", "logit", 0, "-", "Share of the carbon input that enters the surface layer as aboveground litter (the rest follows the roots, e-folding depth lambda); 0: none"),
  list("kz", "carbon", "log", 0, "m-1", "Decrease of the decay rates with depth: kf and ks times exp(-kz z); 0: none"),
  list("b_clay", "carbon", "log", 0, "-", "Mineral protection: the slow decay rate ks times (clay / 200 kg m-3)^-b_clay in each layer; 0: none"),
  list("q_cap", "capillary", "log", 1, "m yr-1", "Capillary rise from a water table at the surface; it falls as exp(-wt / z_cap) with the depth of the water table"),
  list("z_cap", "capillary", "log", 0.5, "m", "e-folding depth of the capillary rise with the depth of the water table"),
  list("c_gw", "capillary", "log", 20, "molc m-3", "Cations carried by the groundwater that rises (salts left where it is taken up or evaporates)"),
  list("f_gw", "capillary", "logit", 0.5, "-", "Share of sodium in the cations of the groundwater"),
  list("f_doc", "carbon", "log", 0, "-", "Share of the decay of the fast pool leached as dissolved organic carbon and sorbed deeper, in the deep pool Cd; at most 1 - h; 0: no deep pool"),
  list("lambda_doc", "carbon", "log", 0.3, "m", "Distance over which the dissolved organic carbon is sorbed as it moves down: the share left falls as exp(-distance / lambda_doc)"),
  list("k_doc", "carbon", "log", 1e-3, "yr-1", "Decay rate of the deep pool Cd of sorbed dissolved carbon (mean residence 1000 yr)"),
  list("c_inh", "carbon", "log", 0, "kg C m-3", "Organic carbon inherited from the parent material (sediment): in every layer at the start and in the parent material that enters the column, state Ci; 0: none"),
  list("k_inh", "carbon", "log", 1e-4, "yr-1", "Decay rate of the inherited carbon Ci (mean residence 10 000 yr)"),
  list("f14_inh", "carbon", "logit", 0.5, "-", "Fraction modern of the inherited carbon when the sediment was deposited (0.5: a radiocarbon age of 5700 yr)"),
  list("f_min", "carbon", "logit", 0, "-", "Share of the carbon decomposed in the slow and deep pools that is sorbed on the clay as mineral-associated carbon, state Cm; 0: no mineral pool"),
  list("q_min", "carbon", "log", 0.05, "kg C kg-1", "Capacity of the clay for mineral-associated carbon: the share of the supply that meets occupied sites displaces what is held or, with x_min, is turned away"),
  list("k_min", "carbon", "log", 1e-5, "yr-1", "Decay rate of the mineral-associated carbon Cm (mean residence 100 000 yr)"),
  list("x_min", "carbon", "logit", 0, "-", "Share of the carbon meeting occupied sites of the clay that is turned away instead of displacing what is held (sorption hysteresis): the same stocks, older held carbon; 0: full exchange; 1: what is held leaves only by its decay"),
  list("n_min", "carbon", "log", 0, "-", "Power of the carbon input on the capacity of the clay, q_min (I_tot / I_ref)^n_min; 1: the held carbon is in proportion to the input; 0: one capacity whatever the input"),
  list("I_ref", "carbon", "log", 0.3, "kg C m-2 yr-1", "Carbon input at which the capacity of the clay is q_min (with n_min)"),
  list("fi_par", "fine_clay", "logit", 0.35, "-", "Share of fine clay (below 0.2 micrometres) in the clay of the parent material"),
  list("fi_new", "fine_clay", "logit", 0.35, "-", "Share of fine clay in the clay formed by weathering"),
  list("r_kd", "fine_clay", "logit", 0.25, "-", "Mobility of the coarse clay relative to that of the fine clay (kd)"),
  list("p_slow", "slow_minerals", "log", 650, "kg m-3", "Slow primary minerals of the parent material (feldspars and the like that outlast the bulk ones), state Ps, in every layer at the start"),
  list("kw_slow", "slow_minerals", "log", 1e-6, "yr-1", "Weathering rate of the slow primary minerals at the surface and at 10 degC")
), function(r) {
  data.frame(name = r[[1]], process = r[[2]], transform = r[[3]], default = r[[4]],
             unit = r[[5]], description = r[[6]], stringsAsFactors = FALSE)
})))

#' Climatic forcing of simulated profiles
#'
#' Forcings drive the processes but are not estimated: mean annual
#' temperature controls weathering (Arrhenius) and annual percolation controls
#' clay mobilisation. In the parameter-learning setting (dPL) they are inputs.
#'
#' @param temp Mean annual temperature (degC), length 1 or `B`.
#' @param perc Annual percolation below the root zone (m yr-1), length 1 or
#'   `B`.
#' @param prec Annual precipitation (m yr-1), length 1 or `B`; needed by the
#'   `"carbonates"` process (water entering the soil, taken up by roots with
#'   depth down to the percolation).
#' @param prec_cv Coefficient of variation of the annual precipitation
#'   between years, length 1 or `B`, or `NULL` (no variability). Used by the
#'   `"carbonates"` process: a wet year wets the soil deeper and carries the
#'   calcite further down.
#' @param wt Mean depth of the water table (m), length 1 or `B`, or `NULL`
#'   (no water table). Needed by the `"redox"` process.
#' @param wt_amp Half-range of the seasonal fluctuation of the water table
#'   (m), length 1 or `B`.
#' @param wt_base Depth of the slowly permeable layer on which the water
#'   is perched (m), length 1 or `B`: no saturation below it. `NULL` or
#'   `Inf` for groundwater.
#' @param wt_months Depth of the water table (m) through the year, in
#'   periods of equal length (for instance the 12 months): a vector, the
#'   same for every profile, or a matrix with one row per profile, or
#'   `NULL`. The `"capillary"` process takes the mean of its flux over the
#'   periods. When `wt` is `NULL`, `wt` and `wt_amp` are set from the
#'   shallowest and the deepest period (for the `"redox"` process).
#' @param year Calendar year at the end of the run (AD, the year of
#'   sampling), length 1 or `B`, or `NULL`: the `"radiocarbon"` process then
#'   adds the 14C of the atmosphere since 1850, the bomb carbon
#'   ([pg_atm14c()]). `NULL`: a pre-industrial atmosphere throughout.
#' @param zone Zone of the atmospheric 14C record, `"NH"`, `"tropics"` or
#'   `"SH"` (see [pg_atm14c()]), length 1 or `B`.
#' @inheritParams pg_param_table
#' @return A named list of tensors of class `pg_forcing`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_forcing.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' pg_forcing(temp = c(10, 25), perc = c(0.2, 0.6), B = 2)
#' pg_forcing(wt = 0.6, wt_amp = 0.4) # a seasonal water table
#' # month by month: at 0.2 m in winter, 2.5 m in summer
#' pg_forcing(wt_months = c(0.2, 0.2, 0.3, 0.6, 1.2, 2.5, 2.5, 2.5, 2.5, 1.5, 0.6, 0.3))$wt
pg_forcing <- function(temp = 15, perc = 0.3, B = 1L, prec = NULL, prec_cv = NULL,
                       wt = NULL, wt_amp = 0, wt_base = NULL, wt_months = NULL,
                       year = NULL, zone = "NH", dtype = torch::torch_float64(), device = "cpu") {
  if (!length(temp) %in% c(1L, B) || !length(perc) %in% c(1L, B) ||
      (!is.null(prec) && !length(prec) %in% c(1L, B))) {
    stop("`temp`, `perc` and `prec` must have length 1 or B.", call. = FALSE)
  }
  out <- list(
    temp = new_tensor(rep_len(temp, B), dtype = dtype, device = device),
    perc = new_tensor(rep_len(perc, B), dtype = dtype, device = device)
  )
  if (!is.null(prec)) {
    if (any(prec < perc)) stop("`prec` must be at least `perc`.", call. = FALSE)
    out$prec <- new_tensor(rep_len(prec, B), dtype = dtype, device = device)
  }
  if (!is.null(prec_cv)) {
    if (!length(prec_cv) %in% c(1L, B) || any(prec_cv < 0)) {
      stop("`prec_cv` must be non-negative, of length 1 or B.", call. = FALSE)
    }
    out$prec_cv <- new_tensor(rep_len(prec_cv, B), dtype = dtype, device = device)
  }
  if (!is.null(wt_months)) {
    wm <- if (is.matrix(wt_months)) wt_months else matrix(wt_months, nrow = 1L)
    if (!nrow(wm) %in% c(1L, B) || any(!is.finite(wm)) || any(wm < 0)) {
      stop("`wt_months` must be non-negative depths, a vector or a matrix with B rows.", call. = FALSE)
    }
    wm <- wm[rep_len(seq_len(nrow(wm)), B), , drop = FALSE]
    if (is.null(wt)) {
      lo <- apply(wm, 1, min)
      hi <- apply(wm, 1, max)
      wt <- (lo + hi) / 2
      wt_amp <- (hi - lo) / 2
    }
  }
  if (!is.null(wt)) {
    if (!length(wt) %in% c(1L, B) || !length(wt_amp) %in% c(1L, B) || any(wt_amp < 0) ||
        (!is.null(wt_base) && !length(wt_base) %in% c(1L, B))) {
      stop("`wt`, `wt_amp` and `wt_base` must have length 1 or B, `wt_amp` non-negative.", call. = FALSE)
    }
    out$wt <- new_tensor(rep_len(wt, B), dtype = dtype, device = device)
    out$wt_amp <- new_tensor(rep_len(wt_amp, B), dtype = dtype, device = device)
    if (!is.null(wt_base) && any(is.finite(wt_base))) {
      out$wt_base <- new_tensor(rep_len(pmin(wt_base, 1e6), B), dtype = dtype, device = device)
    }
    if (!is.null(wt_months)) {
      out$wt_months <- new_tensor(as.numeric(t(wm)), dtype = dtype, device = device)$reshape(c(B, ncol(wm)))
    }
  }
  if (!is.null(year)) {
    zone <- match.arg(zone, c("NH", "tropics", "SH"), several.ok = TRUE)
    if (!length(year) %in% c(1L, B) || any(!is.finite(year)) || !length(zone) %in% c(1L, B)) {
      stop("`year` and `zone` must have length 1 or B, `year` finite.", call. = FALSE)
    }
    out$year <- new_tensor(rep_len(year, B), dtype = dtype, device = device)
    out$zone <- new_tensor(rep_len(match(zone, c("NH", "tropics", "SH")), B), dtype = dtype, device = device)
  }
  structure(out, class = "pg_forcing")
}

#' Initial state of a soil column (fresh parent material)
#'
#' @param grid A [pg_grid()].
#' @param clay Initial clay concentration (kg m-3).
#' @param primary Initial weatherable primary minerals (kg m-3).
#' @param calcite Calcite inherited from the parent material (molc m-3 of
#'   base equivalents; 1 % CaCO3 at 1400 kg m-3 is 280 molc m-3), for the
#'   `"carbonates"` and `"decalcification"` processes; one value or one per
#'   profile. 0: no `Cc`.
#' @inheritParams pg_param_table
#' @return A named list of `[B, N]` tensors: `Cf`, `Cs` (no carbon), `P`,
#'   `Cl`, and `Cc` when `calcite` is positive.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_initial_state.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' s <- pg_initial_state(pg_grid(1, 0.1), clay = 80, primary = 400)
#' s <- pg_initial_state(pg_grid(1, 0.1), calcite = 2800) # 10 % CaCO3
pg_initial_state <- function(grid, clay = 100, primary = 300, B = 1L, calcite = 0,
                             dtype = torch::torch_float64(), device = "cpu") {
  full <- function(v) torch::torch_full(c(B, grid$n), v, dtype = dtype, device = device)
  out <- list(Cf = full(0), Cs = full(0), P = full(primary), Cl = full(clay))
  if (any(calcite > 0)) {
    if (!length(calcite) %in% c(1L, B)) stop("`calcite` must have length 1 or B.", call. = FALSE)
    out$Cc <- new_tensor(rep_len(calcite, B), dtype = dtype, device = device)$unsqueeze(2)$expand(c(B, grid$n))$clone()
  }
  out
}

#' Parameters of the soil formation model
#'
#' `pg_param_table()` lists every parameter with its unit and default.
#' `pg_params()` builds a batch of parameter sets on the physical scale: each
#' element is a tensor of length `B`, one value per simulated profile.
#'
#' @param ... Named physical values overriding the defaults. Each may be a
#'   scalar or a vector of length `B`.
#' @param B Number of profiles in the batch.
#' @param dtype,device Torch dtype and device.
#' @return `pg_param_table()`: a data frame. `pg_params()`: a named list of
#'   tensors of class `pg_params`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_param_table.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' pg_param_table()
#' p <- pg_params(kf = c(0.4, 0.6), B = 2)
pg_param_table <- function() .pg_param_spec

#' @rdname pg_param_table
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_params.html>
#' @export
pg_params <- function(..., B = 1L, dtype = torch::torch_float64(), device = "cpu") {
  spec <- .pg_param_spec
  values <- stats::setNames(as.list(spec$default), spec$name)
  user <- list(...)
  unknown <- setdiff(names(user), spec$name)
  if (length(unknown)) {
    stop("Unknown parameter(s): ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  values[names(user)] <- user
  out <- lapply(values, function(v) {
    if (!length(v) %in% c(1L, B)) stop("Each parameter must have length 1 or B.", call. = FALSE)
    new_tensor(rep_len(v, B), dtype = dtype, device = device)
  })
  structure(out, class = "pg_params")
}

#' Move parameters between the physical and the unconstrained scale
#'
#' `pg_unconstrain()` maps physical parameters to the unconstrained scale
#' (log, logit, or unchanged for parameters of either sign), on which they
#' are optimised; `pg_constrain()` maps back.
#' Both are differentiable.
#'
#' @param params A `pg_params` list (physical scale).
#' @param raw A named list of tensors on the unconstrained scale.
#' @return A named list of tensors.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_unconstrain.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' p <- pg_params(kf = 0.4)
#' raw <- pg_unconstrain(p)
#' raw$kf                      # log(0.4)
#' pg_constrain(raw)$kf        # back to 0.4
pg_unconstrain <- function(params) {
  tr <- stats::setNames(.pg_param_spec$transform, .pg_param_spec$name)
  out <- lapply(names(params), function(nm) {
    x <- params[[nm]]
    switch(tr[[nm]], log = torch::torch_log(x), logit = torch::torch_logit(x), x)
  })
  stats::setNames(out, names(params))
}

#' @rdname pg_unconstrain
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_constrain.html>
#' @export
pg_constrain <- function(raw) constrain_as(raw)

# pg_constrain() with the transforms of some parameters replaced (a named
# character vector), as for a fit made when they had other transforms.
constrain_as <- function(raw, transform = NULL) {
  tr <- stats::setNames(.pg_param_spec$transform, .pg_param_spec$name)
  if (length(transform)) tr[names(transform)] <- transform
  out <- lapply(names(raw), function(nm) {
    x <- raw[[nm]]
    switch(tr[[nm]], log = torch::torch_exp(x), logit = torch::torch_sigmoid(x), x)
  })
  structure(stats::setNames(out, names(raw)), class = "pg_params")
}

# The transforms of the estimated parameters `nms` of a fit. A fit records
# them (`transform`); one made before they were recorded used these, which
# were on the identity scale, kept within range by a clamp, until 2026-12-20.
.pg_legacy_transform <- c(f_lit = "identity", kz = "identity", b_clay = "identity",
                          f_doc = "identity", c_inh = "identity")

fit_transforms <- function(nms, recorded = NULL, legacy = FALSE) {
  if (!length(nms)) return(character(0))
  if (!is.null(recorded)) return(recorded[nms])
  tr <- stats::setNames(.pg_param_spec$transform, .pg_param_spec$name)[nms]
  if (legacy) {
    old <- intersect(nms, names(.pg_legacy_transform))
    tr[old] <- .pg_legacy_transform[old]
  }
  tr
}
