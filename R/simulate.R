#' Simulate soil profile formation
#'
#' Runs the column model forward in time for a batch of profiles. Each step
#' applies, in order: carbon input and decay with the bioturbation of the
#' carbon pools (solved together, [pg_carbon_operator()]), weathering (exact), clay
#' iron oxides from weathering, kaolinisation of 2:1 clay and desilication
#' of kaolinite to gibbsite (exact, when requested), clay illuviation (exact
#' filtering operator, carrying kaolinite, gibbsite, iron oxides and the
#' exchangeable bases held on the clay), base biocycling and base-cation
#' leaching (implicit, when requested) and bioturbation (implicit mixing of
#' every other state variable). Every operation is a torch operation, so gradients
#' of any function of the output with respect to the parameters are available
#' with `$backward()`.
#'
#' @param params A `pg_params` list (physical scale), one value per profile.
#' @param grid A [pg_grid()].
#' @param years Simulated duration (yr). With `steps = NULL`, a single
#'   number rounded to a whole number of steps of length `dt`. With `steps`,
#'   one age per profile (length 1 or `B`), possibly a tensor that requires
#'   gradient: the age is then a differentiable input.
#' @param dt Time step (yr), used when `steps` is `NULL`.
#' @param steps Number of steps. When given, each profile is integrated in
#'   exactly `steps` steps of length `years / steps` (time rescaling, see
#'   `design/design.md`, section 6.1).
#' @param forcing A [pg_forcing()] list. Defaults to 15 degC and 0.3 m yr-1
#'   of percolation for every profile.
#' @param state Optional initial state, a list of `[B, N]` tensors (`Cf`,
#'   `Cs`, `Cp` for the aggregate-occluded part of `Cs` (default `f_ag Cs`), `Cd` for the deep pool (default none),
#'   `Ci` for the carbon inherited from the parent material (default `c_inh`
#'   in every layer when it is above 0), `Cm` for the carbon held by the clay
#'   (default none),
#'   `Rf`, `Rs`, `Rd`, `Ri`, `Rm` for their radiocarbon (default: modern, and
#'   `f14_inh Ci` for the inherited carbon),
#'   `P`, `Cl`, `Ps` for the slow primary minerals (default: `p_slow` in every
#'   layer), `Bx` for leaching and biocycling, `Kc` for
#'   kaolinisation, `Gb` for gibbsite, `Fo` for iron oxides, `Fp` for the
#'   iron of resistant primary minerals such as magnetite and `Fg` for the iron
#'   of fast-weathering ones such as volcanic glass, `Cc` for calcite (with
#'   any sodium salts, molc m-3), `Fi` for the fine clay (part of `Cl`;
#'   default: the share `fi_par` of the initial clay), `Na` for exchangeable sodium (part of `Bx`)
#'   and `Ns` for sodium salts (part of `Cc`)). Missing variables are taken
#'   from [pg_initial_state()] (fresh parent material without carbon); a
#'   missing `Bx` is the CEC of the initial state (full base saturation).
#' @param processes Processes to run: any of `"carbon"`, `"weathering"`,
#'   `"iron_oxides"`, `"kaolinisation"`, `"gibbsite"`, `"illuviation"`,
#'   `"biocycling"`, `"leaching"`, `"carbonates"`, `"sodium"`,
#'   `"bioturbation"`, `"tillage"` (mixing of the layer above `z_till`
#'   every step, after bioturbation; not run by default). Iron oxides, kaolinisation and gibbsite
#'   (`design/design.md`, sections 4.4.3-4.4.5), leaching of base cations and
#'   their biocycling by plants (sections 4.5 and 4.6), calcite (4.8, needs
#'   `leaching` and precipitation in the forcing) and sodium (4.9, needs
#'   `leaching`) are not run by default. Missing `Kc`, `Gb`, `Fo`, `Fp`, `Fg`,
#'   `Cc`, `Na` and `Ns` start at 0. The v2 processes (section 4.10) are
#'   also opt-in: `"colour"` (Munsell value and chroma reported by
#'   [pg_as_horizons()] and passed to soilKey; [pg_munsell()]), `"redox"`
#'   (reduction of iron oxides under a water table and their redeposition as
#'   redox concentrations, state `Fm`; needs `iron_oxides` and a water table
#'   in the forcing), `"decalcification"` (calcite solubility from the soil
#'   CO2; needs `carbonates`) and `"catena"` (profiles chained down a
#'   hillslope exchange water, bases and soil; needs `catena`) and
#'   `"capillary"` (salts brought up from a shallow water table,
#'   [pg_capillary_input()]; needs `leaching` and a water table in the
#'   forcing) and `"radiocarbon"` (the 14C of the carbon pools, states `Rf`,
#'   `Rs` and `Rd`, with the atmosphere up to the year of sampling of the
#'   forcing; [pg_radiocarbon()]; needs `carbon`) and `"fine_clay"` (the fine
#'   clay as a part of the clay that moves faster than the rest, state `Fi`,
#'   section 4.4.6: the fine clay is mobilised at `kd` and the coarse clay at
#'   `r_kd` times it, and the clay formed by weathering has the share
#'   `fi_new` of fine clay) and `"slow_minerals"` (a second stock of primary
#'   minerals, state `Ps`, section 4.4.7: `p_slow` at the start, weathering at
#'   `kw_slow` instead of `kw`, with the clay yield and the bases and iron
#'   released per kg of the others; needs `weathering`).
#' @param catena A [pg_catena()] chaining the profiles down hillslopes, for
#'   the `"catena"` process: lateral flow of water and exchangeable bases,
#'   and soil creep. All profiles then have the same age.
#' @param record_every Record the state every this many years (`NULL`: only
#'   the final state). With `steps`, measured on the oldest profile.
#' @param start Age of the soil at the start of the run (yr, length 1 or
#'   `B`), added to the recorded `times`: a run that continues an earlier
#'   one (as in [pg_counterfactual()]) reports soil ages, which the
#'   ripening of the iron oxides depends on.
#' @return A list of class `pg_sim` with the final `state`, the recorded
#'   `history` (list of states) and `times`, and cumulative mass budgets per
#'   profile: `input` and `respired` carbon (kg C m-2), `dissolved` mineral
#'   mass lost by weathering and clay `leached` below the column (kg m-2);
#'   with the deep carbon pool (`f_doc` above 0; state `Cd`), the dissolved
#'   carbon `doc_leached` below the column (kg C m-2);
#'   with leaching or biocycling, `bases_released` by weathering and
#'   `bases_leached` below the column, with leaching `bases_deposited`
#'   from the atmosphere (`bdep`), with biocycling `bases_cycled`
#'   (taken up by roots), with biocycling or a harvest `bases_exported`
#'   (taken away with the harvest, `f_exp` or `h_exp`), with sodium
#'   `sodium_released`, `sodium_deposited` (`ndep`, part of
#'   `bases_deposited`) and `sodium_leached` (molc m-2), with the
#'   capillary rise `bases_capillary` and `sodium_capillary` (part of it),
#'   with iron oxides and illuviation `iron_leached` below the column with
#'   the clay, with redox `iron_lost` (kg Fe m-2), with a catena `bases_lateral` (bases leaving the foot of the hillslope with
#'   the lateral flow, molc m-2) and, for the mineral mass (primary minerals
#'   and clay, kg m-2), `soil_produced` (from the parent material at the
#'   base), `soil_buried` (below the column) and `soil_exported` (from the
#'   foot of the hillslope); with erosion `soil_eroded` (mineral mass, kg
#'   m-2) and `carbon_eroded` (kg C m-2) removed from the surface. `params`, `forcing` and `processes` keep the
#'   parameters, forcing (with a catena, its routed percolation) and
#'   processes.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_simulate.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(), g, years = 500, record_every = 100)
#' sim
pg_simulate <- function(params, grid, years, dt = 10, steps = NULL, forcing = NULL, state = NULL,
                        processes = c("carbon", "weathering", "illuviation", "bioturbation"),
                        record_every = NULL, start = 0, catena = NULL) {
  all_processes <- c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite",
                     "illuviation", "biocycling", "leaching", "carbonates", "sodium",
                     "bioturbation", "tillage", "erosion", "colour", "redox", "decalcification", "catena",
                     "capillary", "radiocarbon", "fine_clay", "slow_minerals")
  if (!length(processes) || !all(processes %in% all_processes)) {
    stop("`processes` must be among ", paste(all_processes, collapse = ", "), ".", call. = FALSE)
  }
  ref <- params$kf
  B <- ref$size(1)
  if (is.null(steps)) {
    if (inherits(years, "torch_tensor") || length(years) != 1L) {
      stop("Per-profile or tensor `years` need `steps`.", call. = FALSE)
    }
    n_steps <- as.integer(round(years / dt))
    if (n_steps < 1L) stop("`years` must be at least one `dt`.", call. = FALSE)
    dt_step <- dt
    years_t <- torch::torch_full(B, n_steps * dt, dtype = ref$dtype, device = ref$device)
  } else {
    n_steps <- as.integer(steps)
    if (n_steps < 1L) stop("`steps` must be positive.", call. = FALSE)
    years_t <- if (inherits(years, "torch_tensor")) years else
      new_tensor(years, dtype = ref$dtype, device = ref$device)
    if (years_t$numel() == 1L) years_t <- years_t$reshape(1)$expand(B)
    if (years_t$numel() != B) stop("`years` must have length 1 or B.", call. = FALSE)
    dt_step <- (years_t / n_steps)$unsqueeze(2)
  }
  years_num <- as.numeric(torch::as_array(years_t$detach()$cpu()))
  dt_num <- years_num / n_steps
  if (is.null(forcing)) forcing <- pg_forcing(B = B, dtype = ref$dtype, device = ref$device)
  init <- pg_initial_state(grid, B = B, dtype = ref$dtype, device = ref$device)
  state <- utils::modifyList(init, as.list(state))
  run <- stats::setNames(all_processes %in% processes, all_processes)
  bases <- run[["leaching"]] || run[["biocycling"]]
  if ((run[["carbonates"]] || run[["sodium"]]) && !run[["leaching"]]) {
    stop("`carbonates` and `sodium` need `leaching`.", call. = FALSE)
  }
  if (run[["carbonates"]] && is.null(forcing$prec)) {
    stop("`carbonates` needs precipitation in the forcing (`pg_forcing(prec = )`).", call. = FALSE)
  }
  if (run[["redox"]] && (!run[["iron_oxides"]] || is.null(forcing$wt))) {
    stop("`redox` needs `iron_oxides` and a water table in the forcing (`pg_forcing(wt = )`).", call. = FALSE)
  }
  if (run[["radiocarbon"]] && !run[["carbon"]]) {
    stop("`radiocarbon` needs `carbon`.", call. = FALSE)
  }
  if (run[["slow_minerals"]] && !run[["weathering"]]) {
    stop("`slow_minerals` needs `weathering`.", call. = FALSE)
  }
  if (run[["capillary"]] && (!run[["leaching"]] || is.null(forcing$wt))) {
    stop("`capillary` needs `leaching` and a water table in the forcing (`pg_forcing(wt = )`).", call. = FALSE)
  }
  if (run[["decalcification"]] && !run[["carbonates"]]) {
    stop("`decalcification` needs `carbonates`.", call. = FALSE)
  }
  if (run[["catena"]]) {
    if (!inherits(catena, "pg_catena") || catena$B != B) {
      stop("`catena` needs a `pg_catena()` with one entry per profile.", call. = FALSE)
    }
    if (length(unique(signif(years_num, 12))) > 1L) {
      stop("The profiles of a catena must have the same age.", call. = FALSE)
    }
    # water routed down the hillslope: the vertical percolation of each
    # profile drives every other process
    cat_water <- pg_catena_water(catena, params, forcing)
    forcing$perc <- cat_water$perc
    if (!is.null(forcing$prec)) forcing$prec <- torch::torch_maximum(forcing$prec, forcing$perc)
  }
  if ((run[["kaolinisation"]] || run[["gibbsite"]]) && is.null(state$Kc)) {
    state$Kc <- torch::torch_zeros_like(state$Cl)
  }
  if (run[["gibbsite"]] && is.null(state$Gb)) state$Gb <- torch::torch_zeros_like(state$Cl)
  # the fine clay, part of Cl: its share in the clay of the parent material
  two_clays <- run[["fine_clay"]]
  if (two_clays && is.null(state$Fi)) state$Fi <- params$fi_par$unsqueeze(2) * state$Cl
  # the slow primary minerals, beside P
  slow <- run[["slow_minerals"]]
  if (slow && is.null(state$Ps)) state$Ps <- params$p_slow$unsqueeze(2) * torch::torch_ones_like(state$Cl)
  if (run[["iron_oxides"]] && is.null(state$Fo)) state$Fo <- torch::torch_zeros_like(state$Cl)
  if (run[["iron_oxides"]] && is.null(state$Fp)) state$Fp <- torch::torch_zeros_like(state$Cl)
  if (run[["iron_oxides"]] && is.null(state$Fg)) state$Fg <- torch::torch_zeros_like(state$Cl)
  if (run[["redox"]] && is.null(state$Fm)) state$Fm <- torch::torch_zeros_like(state$Cl)
  # exchangeable bases: fully saturated parent material unless given
  if (bases && is.null(state$Bx)) state$Bx <- pg_cec(state, params)
  # aggregate-occluded carbon: its share of the slow pool, unless given
  if (run[["carbon"]] && is.null(state$Cp)) state$Cp <- params$f_ag$unsqueeze(2) * state$Cs
  # the deep pool of sorbed dissolved carbon, when f_doc is set
  deep <- run[["carbon"]] && uses(params$f_doc)
  if (deep && is.null(state$Cd)) state$Cd <- torch::torch_zeros_like(state$Cl)
  # the carbon of the parent material (sediment), when c_inh is set: in
  # every layer at the start, and in the parent material that enters
  if (run[["carbon"]] && uses(params$c_inh) && is.null(state$Ci)) {
    state$Ci <- params$c_inh$clamp(min = 0)$unsqueeze(2) * torch::torch_ones_like(state$Cl)
  }
  inherit <- run[["carbon"]] && !is.null(state$Ci)
  # the carbon held by the clay, when f_min is set
  mineral <- run[["carbon"]] && uses(params$f_min)
  if (mineral && is.null(state$Cm)) state$Cm <- torch::torch_zeros_like(state$Cl)
  # radiocarbon of the pools: the carbon present at the start is modern,
  # the inherited carbon has the fraction modern it was deposited with
  radio <- run[["radiocarbon"]]
  if (radio) {
    if (is.null(state$Rf)) state$Rf <- state$Cf$clone()
    if (is.null(state$Rs)) state$Rs <- state$Cs$clone()
    if (deep && is.null(state$Rd)) state$Rd <- state$Cd$clone()
    if (inherit && is.null(state$Ri)) state$Ri <- params$f14_inh$unsqueeze(2) * state$Ci
    if (mineral && is.null(state$Rm)) state$Rm <- state$Cm$clone()
  }
  if (run[["carbonates"]] && is.null(state$Cc)) state$Cc <- torch::torch_zeros_like(state$Cl)
  if (run[["sodium"]] && is.null(state$Na)) state$Na <- torch::torch_zeros_like(state$Cl)
  if (run[["sodium"]] && run[["carbonates"]] && is.null(state$Ns)) {
    state$Ns <- torch::torch_zeros_like(state$Cl)
  }
  initial <- state
  if (run[["carbon"]]) {
    f_lit <- params$f_lit
    if (!is.null(f_lit) && !f_lit$requires_grad && as.numeric(f_lit$abs()$max()$item()) == 0) f_lit <- NULL
    input_w <- pg_carbon_input_profile(params$lambda, grid, f_lit)
    depth_k <- carbon_depth_factor(params, grid)
    if (deep) {
      doc_op <- pg_doc_operator(params$lambda_doc, grid)
    }
    # pools the carbon step follows; bioturbation mixes them while they
    # decay, in the same step
    pools <- c("Cf", "Cs", "Cp", if (deep) "Cd", if (inherit) "Ci", if (mineral) "Cm")
    pools_14c <- if (radio) c("Rf", "Rs", if (deep) "Rd", if (inherit) "Ri", if (mineral) "Rm")
    pool_op <- if (run[["bioturbation"]]) {
      pg_carbon_operator(params, grid, dt_step, depth_k, setdiff(c(pools, pools_14c), c("Cp", "Cm", "Rm")))
    }
  }
  # litterfall returns the bases taken up by roots to the surface layer
  if (run[["biocycling"]]) {
    litter_w <- grid_tensor(c(1 / grid$dz, rep(0, grid$n - 1L)), params$kb)$expand(c(B, grid$n))
  }
  # with leaching, biocycling is solved with it (one operator for the run)
  if (run[["biocycling"]] && run[["leaching"]]) bio_op <- biocycling_operator(params, litter_w, grid, dt_step)
  if (run[["weathering"]]) w_rate <- pg_weathering_rate(params, forcing, grid)
  if (slow) {
    at_slow <- params
    at_slow$kw <- params$kw_slow
    slow_rate <- pg_weathering_rate(at_slow, forcing, grid)
  }
  if (run[["kaolinisation"]]) k_rate <- pg_kaolinisation_rate(params, forcing, grid)
  if (run[["gibbsite"]]) g_rate <- pg_desilication_rate(params$kgb, params, forcing, grid)
  if (run[["illuviation"]]) illu <- pg_illuviation_operator(params, forcing, grid, dt_step)
  if (run[["illuviation"]] && two_clays) {
    fine <- illu$mobile
    coarse <- 1 - torch::torch_exp(-mobilisation_rate(params, forcing, grid) * params$r_kd$unsqueeze(2) * dt_step)
  }
  if (run[["bioturbation"]]) mix <- pg_diffusion_operator(params$D0, params$zb, grid, dt_step)
  # the exchangeable bases are mixed in the step that leaches and cycles them
  mix_bases <- if (run[["bioturbation"]] && bases) {
    exchange_matrix(interface_diffusivity(params$D0, params$zb, grid) * (dt_step / grid$dz^2))
  }
  if (run[["tillage"]]) till <- pg_tillage_operator(params$z_till, grid)
  if (run[["redox"]]) redox <- pg_redox_operator(params, forcing, grid, dt_step)
  if (run[["catena"]] || run[["erosion"]]) {
    # parent material: the base of the initial column
    parent <- lapply(state, function(x) x[, grid$n])
  }
  if (run[["catena"]]) creep <- pg_creep_operator(params, catena, grid, dt_step)
  if (run[["erosion"]]) erosion <- pg_erosion_operator(params$e_rate, grid, dt_step)
  # what the water can carry out of each layer as calcite (molc m-3 per step)
  if (run[["carbonates"]]) {
    w_flux <- pg_water_flux(params, forcing, grid)
    cal_cap <- params$c_cal$unsqueeze(2) * w_flux * dt_step / grid$dz
  }
  if (run[["leaching"]]) leach_flux <- pg_leaching_flux(params, forcing, grid)
  # salts brought up from the water table (molc m-3 per step)
  if (run[["capillary"]]) capillary <- pg_capillary_input(params, forcing, grid, dt_step)
  # harvest: Ca, Mg and K removed from the root zone (molc m-3 per step)
  harvest <- if (run[["leaching"]]) pg_harvest_demand(params, grid, dt_step)

  every <- if (is.null(record_every)) n_steps else
    max(1L, as.integer(round(record_every / max(dt_num))))
  history <- list()
  recorded <- integer()
  zero_b <- torch::torch_zeros_like(ref)
  budget <- list(respired = zero_b, dissolved = zero_b, leached = zero_b)
  if (deep) budget$doc_leached <- zero_b
  if (bases) {
    budget$bases_released <- zero_b
    budget$bases_leached <- zero_b
    if (run[["leaching"]]) budget$bases_deposited <- zero_b
    if (run[["capillary"]]) budget$bases_capillary <- zero_b
  }
  if (run[["sodium"]]) {
    budget$sodium_released <- zero_b
    budget$sodium_deposited <- zero_b
    budget$sodium_leached <- zero_b
    if (run[["capillary"]]) budget$sodium_capillary <- zero_b
  }
  if (run[["biocycling"]] || !is.null(harvest)) {
    budget$bases_cycled <- zero_b
    budget$bases_exported <- zero_b
  }
  if (run[["redox"]]) budget$iron_lost <- zero_b
  if (run[["iron_oxides"]] && run[["illuviation"]]) budget$iron_leached <- zero_b
  if (run[["catena"]]) {
    if (bases) budget$bases_lateral <- zero_b
    budget$soil_produced <- zero_b
    budget$soil_buried <- zero_b
    budget$soil_exported <- zero_b
  }
  if (run[["erosion"]]) {
    budget$soil_eroded <- zero_b
    budget$carbon_eroded <- zero_b
  }
  respired_rate <- torch::torch_zeros_like(state$Cl)

  for (i in seq_len(n_steps)) {
    if (run[["carbon"]]) {
      out <- pg_carbon_step(state$Cf, state$Cs, params, input_w, dt_step, Cp = state$Cp, depth = depth_k, clay = state$Cl,
                            Cd = state$Cd, doc = if (deep) doc_op, Ci = if (inherit) state$Ci,
                            Cm = if (mineral) state$Cm,
                            R = if (radio) state[pools_14c], operator = pool_op)
      state$Cf <- out$Cf
      if (radio) state[names(out$R)] <- out$R
      state$Cs <- out$Cs
      state$Cp <- out$Cp
      if (deep) {
        state$Cd <- out$Cd
        budget$doc_leached <- budget$doc_leached + out$doc_out
      }
      if (inherit) state$Ci <- out$Ci
      if (mineral) state$Cm <- out$Cm
      # the plough exposes the carbon occluded in the aggregates it breaks
      if (run[["tillage"]]) state <- pg_aggregate_release(state, params, grid, dt_step)
      budget$respired <- budget$respired + out$respired$sum(dim = 2) * grid$dz
      respired_rate <- out$respired / dt_step
    }
    if (run[["weathering"]]) {
      out <- pg_weathering_step(state$P, state$Cl, w_rate, params, dt_step)
      if (slow) {
        out <- pg_slow_weathering_step(out, state$Ps, slow_rate, params, dt_step)
        state$Ps <- out$Ps
      }
      state$P <- out$P
      if (two_clays) state$Fi <- state$Fi + params$fi_new$unsqueeze(2) * (out$Cl - state$Cl)
      state$Cl <- out$Cl
      budget$dissolved <- budget$dissolved + out$dissolved$sum(dim = 2) * grid$dz
      if (bases) {
        released <- params$yb$unsqueeze(2) * out$weathered
        state$Bx <- state$Bx + released
        if (run[["sodium"]]) {
          na_rel <- params$f_na$unsqueeze(2) * released
          state$Na <- state$Na + na_rel
          budget$sodium_released <- budget$sodium_released + na_rel$sum(dim = 2) * grid$dz
        }
        budget$bases_released <- budget$bases_released + released$sum(dim = 2) * grid$dz
      }
      if (run[["iron_oxides"]]) {
        # part of the dissolved mass stays as Fe oxides; the iron of resistant
        # (Fp) and fast-weathering (Fg) minerals, kept apart from P, turns
        # into oxides at rfe and rfg times the rate
        fe <- params$yfe$unsqueeze(2) * out$weathered
        fp <- state$Fp * (1 - torch::torch_exp(-params$rfe$unsqueeze(2) * w_rate * dt_step))
        fg <- state$Fg * (1 - torch::torch_exp(-params$rfg$unsqueeze(2) * w_rate * dt_step))
        state$Fp <- state$Fp - fp
        state$Fg <- state$Fg - fg
        state$Fo <- state$Fo + fe + fp + fg
        budget$dissolved <- budget$dissolved - fe$sum(dim = 2) * grid$dz
      }
    }
    if (run[["kaolinisation"]]) {
      state$Kc <- pg_kaolinisation_step(state$Kc, state$Cl, k_rate, dt_step, state$Gb)
    }
    if (run[["gibbsite"]]) {
      out <- pg_gibbsite_step(state$Kc, state$Gb, state$Cl, g_rate, dt_step)
      # fine and coarse clay lose the same share of their mass
      if (two_clays) state$Fi <- state$Fi * (out$Cl / state$Cl$clamp(min = 1e-12))
      state[c("Kc", "Gb", "Cl")] <- out[c("Kc", "Gb", "Cl")]
      budget$dissolved <- budget$dissolved + out$dissolved$sum(dim = 2) * grid$dz
    }
    if (run[["illuviation"]]) {
      if (two_clays) {
        illu$mobile <- mixed_mobility(state, fine, coarse)
        M_f <- state$Fi * fine
        fine_new <- state$Fi - M_f + pg_route_mobile(M_f, illu, grid)$deposited
      }
      # kaolinite and gibbsite are clay and move with it (the same mobile
      # fraction and routing); iron oxides coat the clay but also the silt and
      # sand and cement aggregates, so only a share fmo of them moves with it
      for (v in intersect(c("Kc", "Gb", "Fo"), names(state))) {
        # redox concentrations (Fm, part of Fo) do not move with the clay
        M_v <- (if (v == "Fo") matrix_iron(state) else state[[v]]) * illu$mobile
        if (v == "Fo" && !is.null(params$fmo)) M_v <- M_v * params$fmo$unsqueeze(2)
        moved <- pg_route_mobile(M_v, illu, grid)
        state[[v]] <- state[[v]] - M_v + moved$deposited
        if (v == "Fo" && run[["iron_oxides"]]) budget$iron_leached <- budget$iron_leached + moved$out
      }
      if (bases) { # bases held on the mobilised clay move with it
        out <- pg_bases_with_clay(state$Bx, state, params, illu, grid, Na = state$Na)
        state$Bx <- out$Bx
        budget$bases_leached <- budget$bases_leached + out$out
        if (run[["sodium"]]) {
          state$Na <- out$Na
          budget$sodium_leached <- budget$sodium_leached + out$na_out
        }
      }
      out <- pg_illuviation_step(state$Cl, illu, grid)
      state$Cl <- out$Cl
      if (two_clays) state$Fi <- fine_new
      budget$leached <- budget$leached + out$leached
    }
    if (run[["redox"]]) {
      out <- pg_redox_step(state$Fo, state$Fm, redox, grid)
      state$Fo <- out$Fo
      state$Fm <- out$Fm
      budget$iron_lost <- budget$iron_lost + out$lost
    }
    if (run[["bioturbation"]]) {
      # every state but the carbon pools, mixed in their own step, and the
      # exchangeable bases, mixed in theirs, below: the CEC is then that of
      # the end of the step
      v <- setdiff(names(state), c(if (run[["carbon"]]) c(pools, pools_14c), if (bases) c("Bx", "Na")))
      state[v] <- lapply(state[v], function(x) pg_apply_transport(mix, x))
    }
    if (run[["catena"]] && bases) {
      # exchangeable bases move with the lateral flow to the profile below
      out <- catena_bases_step(state$Bx, pg_cec(state, params), state$Na, params, cat_water,
                               catena, grid, dt_step)
      state$Bx <- out$Bx
      if (!is.null(out$Na)) state$Na <- out$Na
      budget$bases_lateral <- budget$bases_lateral + out$out
    }
    if (run[["biocycling"]] && !run[["leaching"]]) {
      # plants take up Ca, Mg and K, not sodium
      na <- if (run[["sodium"]]) state$Na else NULL
      out <- pg_biocycling_step(if (is.null(na)) state$Bx else state$Bx - na, params, litter_w, grid, dt_step,
                                mix_bases)
      budget$bases_cycled <- budget$bases_cycled + out$uptake
      budget$bases_exported <- budget$bases_exported + out$exported
      # litter returns Ca, Mg and K to the surface; they refill the root zone
      # (the cascade) and leave the sodium where it is
      x <- if (is.null(na)) out$Bx else out$Bx + na
      out <- pg_cascade_excess(x, pg_cec(state, params))
      state$Bx <- out$Bx
      budget$bases_leached <- budget$bases_leached + out$out * grid$dz
    }
    if (run[["leaching"]]) {
      # atmospheric deposition enters the surface layer
      # atmospheric deposition enters the surface layer (sodium: sea salt)
      top <- function(v) torch::torch_cat(list(v / grid$dz,
                                               torch::torch_zeros_like(state$Bx)[, 2:grid$n, drop = FALSE]), dim = 2)
      dep_top <- params$bdep$unsqueeze(2) * dt_step # [B, 1], molc m-2
      na_dep <- NULL
      if (run[["sodium"]]) {
        na_top <- params$ndep$unsqueeze(2) * dt_step
        na_dep <- top(na_top)
        dep_top <- dep_top + na_top
        budget$sodium_deposited <- budget$sodium_deposited + na_top$squeeze(2)
      }
      dep <- top(dep_top)
      budget$bases_deposited <- budget$bases_deposited + dep_top$squeeze(2)
      if (run[["capillary"]]) {
        # groundwater salts, left where the rising water is taken up
        dep <- dep + capillary$total
        budget$bases_capillary <- budget$bases_capillary + capillary$total$sum(dim = 2) * grid$dz
        if (run[["sodium"]]) {
          na_dep <- if (is.null(na_dep)) capillary$sodium else na_dep + capillary$sodium
          budget$sodium_capillary <- budget$sodium_capillary + capillary$sodium$sum(dim = 2) * grid$dz
        }
      }
      if (run[["decalcification"]]) {
        # calcite solubility from the CO2 of the soil air of this step
        sol <- pg_calcite_solubility(pg_soil_co2(respired_rate, params, forcing, grid), params, forcing)
        cal_cap <- sol * w_flux * dt_step / grid$dz
      }
      out <- pg_leaching_step(state$Bx, dep, pg_cec(state, params), params, forcing, grid, dt_step,
                              Cc = state$Cc, Na = state$Na, Ns = state$Ns,
                              na_released = na_dep,
                              cap = if (run[["carbonates"]]) cal_cap,
                              bio = if (run[["biocycling"]]) bio_op, wflux = leach_flux,
                              mixing = mix_bases)
      state$Bx <- out$Bx
      if (run[["biocycling"]]) {
        budget$bases_cycled <- budget$bases_cycled + out$uptake
        budget$bases_exported <- budget$bases_exported + out$exported
      }
      budget$bases_leached <- budget$bases_leached + out$leached
      if (run[["carbonates"]]) state$Cc <- out$Cc
      if (run[["sodium"]]) {
        state$Na <- out$Na
        if (!is.null(state$Ns)) state$Ns <- out$Ns
        budget$sodium_leached <- budget$sodium_leached + out$na_leached
      }
      if (!is.null(harvest)) {
        # the crop takes what the exchange complex holds, sodium apart
        avail <- if (run[["sodium"]]) state$Bx - state$Na else state$Bx
        taken <- torch::torch_minimum(harvest, avail$clamp(min = 0))
        state$Bx <- state$Bx - taken
        budget$bases_exported <- budget$bases_exported + taken$sum(dim = 2) * grid$dz
      }
    }
    if (run[["tillage"]]) {
      state <- lapply(state, function(x) pg_apply_transport(till, x))
    }
    if (run[["catena"]]) {
      # soil creeps down the hillslope (every state variable moves with it)
      for (v in names(state)) {
        out <- pg_creep_apply(creep, state[[v]], parent[[v]])
        state[[v]] <- out$x
        if (v %in% c("P", "Ps", "Cl")) {
          budget$soil_produced <- budget$soil_produced + out$produced
          budget$soil_buried <- budget$soil_buried + out$buried
          budget$soil_exported <- budget$soil_exported + out$exported
        }
      }
    }
    if (run[["erosion"]]) {
      # the surface is lowered: the column moves up, parent material enters
      for (v in names(state)) {
        out <- pg_erosion_apply(erosion, state[[v]], parent[[v]])
        state[[v]] <- out$x
        if (v %in% c("P", "Ps", "Cl")) budget$soil_eroded <- budget$soil_eroded + out$eroded
        if (v %in% c("Cf", "Cs", "Cd", "Ci", "Cm")) budget$carbon_eroded <- budget$carbon_eroded + out$eroded
      }
    }
    if (i %% every == 0L || i == n_steps) {
      history[[length(history) + 1L]] <- state
      recorded <- c(recorded, i)
    }
  }

  # the bomb radiocarbon, up to the year of sampling
  if (radio && !is.null(forcing$year)) {
    state <- radiocarbon_bomb(state, params, input_w, depth_k, grid, forcing, if (deep) doc_op,
                              mixed = run[["bioturbation"]])
    history[[length(history)]] <- state
  }
  input <- if (run[["carbon"]]) params$I_tot * years_t else zero_b
  # recorded times: one row per record, one column per profile (yr)
  if (!length(start) %in% c(1L, B)) stop("`start` must have length 1 or B.", call. = FALSE)
  times <- outer(recorded / n_steps, years_num) + rep(start, each = length(recorded))
  structure(
    c(
      list(
        state = state, history = history, times = times, grid = grid,
        dt = dt_num, steps = n_steps, years = years_t,
        initial = initial, input = input, params = params, forcing = forcing,
        processes = processes, catena = catena
      ),
      budget
    ),
    class = "pg_sim"
  )
}

#' Mineral mass of simulated profiles
#'
#' @inheritParams pg_stock
#' @return Tensor of length `B`: primary minerals (with the slow ones) plus
#'   clay (kg m-2). The iron oxides, state `Fo`, are not counted.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_mineral_mass.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(), g, years = 1e4, dt = 100)
#' # mineral mass lost by weathering (kg m-2)
#' pg_mineral_mass(pg_initial_state(g), g) - pg_mineral_mass(sim)
pg_mineral_mass <- function(x, grid = x$grid) {
  s <- if (inherits(x, "pg_sim")) x$state else x
  (primary_of(s) + s$Cl)$sum(dim = 2) * grid$dz
}

#' Carbon stock of simulated profiles
#'
#' @param x A `pg_sim` object or a state list.
#' @param grid Grid, needed when `x` is a state list.
#' @return Tensor of length `B`: total SOC stock (kg C m-2).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_stock.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' sim <- pg_simulate(pg_params(B = 2), g, years = c(100, 1e4), steps = 50)
#' pg_stock(sim)
pg_stock <- function(x, grid = x$grid) {
  s <- if (inherits(x, "pg_sim")) x$state else x
  soc_of(s)$sum(dim = 2) * grid$dz
}

#' @export
print.pg_sim <- function(x, ...) {
  stock <- as.numeric(torch::as_array(pg_stock(x)$detach()$cpu()))
  age <- x$times[nrow(x$times), ]
  cat(sprintf(
    "<pg_sim> %d profile(s), %s yr in %d steps of %s yr, %d recorded time(s)\n",
    length(stock), paste(unique(signif(range(age), 4)), collapse = "-"), x$steps,
    paste(unique(signif(range(x$dt), 3)), collapse = "-"), nrow(x$times)
  ))
  cat("SOC stock (kg C m-2):", format(signif(stock, 4)), "\n")
  invisible(x)
}
