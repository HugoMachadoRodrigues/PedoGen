# Mean life of radiocarbon (yr): half-life 5730 yr / log(2)
.tau14 <- 8267

# One step of the radiocarbon of the pools, `R` a list of `Rf`, `Rs` (and
# `Rd`, `Ri`, `Rm`): carbon times its 14C ratio to the standard (fraction modern),
# kg C m-3. They follow the carbon pools (same inputs, rates and transfers)
# and also decay radioactively; `I14` is the input times the fraction
# modern of the atmosphere. What each pool passes on is its biological
# decay only, the share k / (k + 1 / 8267) of what it loses. `m`: the supply
# and turnover of the carbon held by the clay (mineral_rates()), with `Rm`.
# `operator`: the bioturbation of the pools (pg_carbon_operator()).
radiocarbon_pools <- function(R, I14, kf, ks, h, dt, p, doc = NULL, m = NULL, operator = NULL) {
  lam <- 1 / .tau14
  # one pool with the biological rate k: its new value and what it passes on
  pool <- function(v, k, source) {
    s <- pool_step(R[[v]], source, pool_operator_of(v, k + lam, dt, operator))
    list(x = s$x, passed = s$lost * (k / (k + lam)))
  }
  f <- pool("Rf", kf, I14)
  s <- pool("Rs", ks, h * f$passed / dt)
  out <- list(Rf = f$x, Rs = s$x)
  passed <- s$passed
  if (!is.null(R$Rd)) {
    f_doc <- torch::torch_minimum(p$f_doc$clamp(min = 0)$unsqueeze(2), 1 - h)
    moved <- torch::torch_matmul(doc, (f_doc * f$passed)$unsqueeze(3))$squeeze(3)[, seq_len(ncol(R$Rd))]
    d <- pool("Rd", p$k_doc$unsqueeze(2), moved / dt)
    out$Rd <- d$x
    passed <- passed + d$passed
  }
  # the clay takes the 14C of what the slow and deep pools decompose, less
  # what its occupied sites turn away (x_min)
  if (!is.null(R$Rm)) {
    source <- p$f_min$unsqueeze(2) * passed / dt
    if (!is.null(m$x)) source <- source * (1 - m$x * m$occupied)
    out$Rm <- pool("Rm", m$r14, source)$x
  }
  # inherited carbon: no input, biological and radioactive decay
  if (!is.null(R$Ri)) out$Ri <- pool("Ri", p$k_inh$unsqueeze(2), torch::torch_zeros_like(R$Ri))$x
  out
}

#' Radiocarbon of the atmosphere
#'
#' Delta-14C of the atmospheric CO2 (per mil) in a calendar year: the
#' annual zonal means compiled by Graven et al. (2017) from 1850 to 2015,
#' the projection of Sierra (2018) from 2020 to 2025 (the tropics as the
#' mean of the two hemispheres), linear in between; 0 before 1850 (the
#' pre-industrial atmosphere, taken as the standard) and the 2025 value
#' after. The bomb peak of the 1960s nearly doubled the 14C of the air; the
#' burning of fossil carbon diluted it before and after.
#'
#' @param year Calendar years (AD, decimal).
#' @param zone `"NH"` (north of 30 degrees N), `"tropics"` or `"SH"` (south
#'   of 30 degrees S); recycled with `year`.
#' @return Delta-14C (per mil), one per year and zone.
#' @references Graven, H. et al. (2017) Compiled records of carbon isotopes
#'   in atmospheric CO2 for historical simulations in CMIP6. Geoscientific
#'   Model Development 10, 4405-4417. Sierra, C. A. (2018) Forecasting
#'   atmospheric radiocarbon decline to pre-bomb values. Radiocarbon 60,
#'   1055-1066. Both as distributed by the International Soil Radiocarbon
#'   Database (Lawrence et al. 2020, Earth System Science Data 12, 61-76).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_atm14c.html>
#' @export
#' @examples
#' pg_atm14c(c(1900, 1963.5, 2000, 2020))
#' pg_atm14c(1963.5, c("NH", "tropics", "SH"))
pg_atm14c <- function(year, zone = "NH") {
  zone <- match.arg(zone, c("NH", "tropics", "SH"), several.ok = TRUE)
  n <- max(length(year), length(zone))
  year <- rep_len(year, n)
  zone <- rep_len(zone, n)
  a <- .atm14c
  out <- numeric(n)
  for (z in unique(zone)) {
    i <- zone == z
    out[i] <- stats::approx(a$year, a[[z]], xout = year[i], rule = 2)$y
  }
  out[year < min(a$year)] <- 0
  out
}

# The bomb radiocarbon of the pools: their response to the atmosphere
# since 1850 above the pre-industrial standard, year by year up to the
# year of each profile (`forcing$year`), with the rates and inputs of the
# final state (the decades of the bomb are short beside the soil). Added
# to the run with a constant atmosphere, it gives the radiocarbon of the
# soil when it was sampled: the model is linear in its radiocarbon. With
# `mixed`, bioturbation mixes it as it does the carbon. Only the profiles
# sampled after 1850 are run.
radiocarbon_bomb <- function(state, p, input, depth, grid, forcing, doc = NULL, mixed = FALSE) {
  year <- as.numeric(torch::as_array(forcing$year$detach()$cpu()))
  after <- which(year > 1850)
  if (!length(after)) return(state)
  zone <- if (is.null(forcing$zone)) rep(1L, length(year)) else
    as.integer(torch::as_array(forcing$zone$detach()$cpu()))
  whole <- state
  index <- torch::torch_tensor(after, dtype = torch::torch_long(), device = state$Cf$device)$clone()
  if (length(after) < length(year)) {
    take <- function(x) if (is.null(x)) NULL else x$index_select(1, index)
    state <- lapply(state, take)
    p <- lapply(p, take)
    input <- take(input)
    depth <- take(depth)
    doc <- take(doc)
    year <- year[after]
    zone <- zone[after]
  }
  B <- length(year)
  n <- as.integer(ceiling(max(year) - 1850))
  # mid-year of each annual step, ending at the year of each profile
  when <- outer(year, seq_len(n) - n - 0.5, "+")
  excess <- matrix(pg_atm14c(as.vector(when), rep(c("NH", "tropics", "SH")[zone], n)) / 1000, B, n)
  excess[when < 1850] <- 0
  e <- new_tensor(as.vector(t(excess)), dtype = state$Cf$dtype, device = state$Cf$device)$reshape(c(B, n))
  r <- carbon_rates(p, input, depth, state$Cl)
  zero <- torch::torch_zeros_like(state$Cf)
  d <- list(Rf = zero, Rs = zero)
  if (!is.null(state$Rd)) d$Rd <- zero
  # the clay exchanges its carbon with what the slow and deep pools
  # decompose in a year of the final state
  m <- NULL
  if (!is.null(state$Rm)) {
    d$Rm <- zero
    decomposed <- r$ks * state$Cs
    if (!is.null(state$Cd)) decomposed <- decomposed + p$k_doc$unsqueeze(2) * state$Cd
    m <- mineral_rates(p, decomposed, state$Cl, 1)
    if (!is.null(m$x)) m$occupied <- (state$Cm / m$capacity)$clamp(0, 1)
  }
  operator <- NULL
  if (mixed) {
    # the rates of the final state hold for every year: one inverse per pool
    operator <- pg_carbon_operator(p, grid, 1, depth, setdiff(names(d), "Rm"))
    invert <- function(k) pool_operator(k + 1 / .tau14, 1, operator$mixing, invert = TRUE)
    if (is.null(operator$pools$Rs)) operator$pools$Rs <- invert(r$ks)
    if (!is.null(m)) operator$pools$Rm <- invert(m$r14)
  }
  for (k in seq_len(n)) {
    d <- radiocarbon_pools(d, r$I * e[, k]$unsqueeze(2), r$kf, r$ks, r$h, 1, p, doc, m, operator)
  }
  for (v in names(d)) whole[[v]] <- whole[[v]]$index_add(1, index, d[[v]])
  whole
}

#' Radiocarbon of the soil carbon
#'
#' Delta-14C (per mil) of the organic carbon of each layer, from the
#' radiocarbon the `"radiocarbon"` process of [pg_simulate()] follows in
#' each pool: `1000 (R / C - 1)`, with `R` the sum over the pools of carbon
#' times fraction modern. The pools start at the fraction modern 1 (the
#' standard) and take the atmosphere of their time: 1 before 1850, then the
#' record of [pg_atm14c()] up to the year of sampling (`pg_forcing(year =
#' )`), when one is given. Radioactive decay (mean life 8267 yr) ages the
#' carbon that stays: -100 per mil is about 870 years, -500 per mil 5700.
#' Old carbon at depth, the slow and the deep pools and the carbon
#' inherited from the parent material (fraction modern `f14_inh` when
#' deposited), gives the negative values of subsoils; the bomb carbon of the last decades, the positive
#' values of the topsoil.
#'
#' @param x A `pg_sim` (run with `"radiocarbon"`) or a state list with
#'   `Rf` and `Rs`.
#' @return A `[B, N]` tensor of Delta-14C (per mil); `NA` where there is no
#'   carbon.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_radiocarbon.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' p <- pg_params(f_doc = 0.04, k_doc = 0.002)
#' sim <- pg_simulate(p, g, years = 1e4, steps = 50, forcing = pg_forcing(year = 2000),
#'                    processes = c("carbon", "bioturbation", "radiocarbon"))
#' round(as.numeric(pg_radiocarbon(sim)))
pg_radiocarbon <- function(x) {
  s <- if (inherits(x, "pg_sim")) x$state else x
  if (is.null(s$Rf) || is.null(s$Rs)) {
    stop("No radiocarbon in the state: simulate with \"radiocarbon\".", call. = FALSE)
  }
  R <- s$Rf + s$Rs
  if (!is.null(s$Rd)) R <- R + s$Rd
  if (!is.null(s$Ri)) R <- R + s$Ri
  if (!is.null(s$Rm)) R <- R + s$Rm
  C <- soc_of(s)
  out <- (R / C$clamp(min = 1e-12) - 1) * 1000
  torch::torch_where(C > 1e-12, out, torch::torch_full_like(out, NaN))
}
