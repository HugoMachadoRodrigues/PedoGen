#' Vertical distribution of carbon input
#'
#' Share of the total input received by each layer, per unit volume, for an
#' exponential root/litter profile with e-folding depth `lambda`, integrated
#' exactly over each layer and normalised over the column, so that
#' `sum(w) * dz = 1`.
#'
#' With `f_lit`, that share of the input enters the surface layer instead,
#' as aboveground litter, and the rest follows the roots.
#'
#' @param lambda Tensor of length `B` (m).
#' @param grid A [pg_grid()].
#' @param f_lit Optional tensor of length `B`: share of the input entering
#'   the surface layer as litter (kept within 0-1).
#' @return A `[B, N]` tensor (m-1).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_carbon_input_profile.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.05)
#' w <- pg_carbon_input_profile(torch::torch_tensor(0.15, dtype = torch::torch_float64()), g)
#' # the shares integrate to one over the column
#' sum(as.numeric(w)) * g$dz
pg_carbon_input_profile <- function(lambda, grid, f_lit = NULL) {
  opts <- list(dtype = lambda$dtype, device = lambda$device)
  top <- do.call(torch::torch_tensor, c(list(grid$top), opts))$unsqueeze(1)
  bot <- do.call(torch::torch_tensor, c(list(grid$bottom), opts))$unsqueeze(1)
  l <- lambda$unsqueeze(2)
  share <- torch::torch_exp(-top / l) - torch::torch_exp(-bot / l)
  w <- share / share$sum(dim = 2, keepdim = TRUE) / grid$dz
  if (is.null(f_lit)) return(w)
  f <- f_lit$clamp(0, 1)$unsqueeze(2)
  surface <- do.call(torch::torch_tensor, c(list(c(1 / grid$dz, rep(0, grid$n - 1L))), opts))$unsqueeze(1)
  w * (1 - f) + surface * f
}

# Total organic carbon of a state, the deep pool included when present.
soc_of <- function(s) {
  out <- s$Cf + s$Cs
  if (!is.null(s$Cd)) out <- out + s$Cd
  if (!is.null(s$Ci)) out <- out + s$Ci
  if (!is.null(s$Cm)) out <- out + s$Cm
  out
}

# TRUE when an optional parameter is set: non-zero, or being estimated.
uses <- function(x) !is.null(x) && (x$requires_grad || as.numeric(x$abs()$max()$item()) > 0)

# Decay rates relative to the surface, exp(-kz z) at the layer midpoints,
# or NULL when kz is 0 everywhere.
carbon_depth_factor <- function(p, grid) {
  if (is.null(p$kz)) return(NULL)
  kz <- p$kz$clamp(min = 0)
  if (!kz$requires_grad && as.numeric(kz$max()$item()) == 0) return(NULL)
  mid <- grid_tensor((grid$top + grid$bottom) / 2, kz)
  torch::torch_exp(-kz$unsqueeze(2) * mid)
}

#' One time step of the two-pool carbon model
#'
#' Integrates, layer by layer,
#' `dCf/dt = I(z) - kf Cf` exactly, and
#' `dCs/dt = S - ks Cs` exactly, where `S = h * (decay of Cf) / dt` is the
#' mean transfer rate from the fast pool during the step. The scheme is stable
#' for any `dt`, conserves mass by construction, and has the exact steady
#' state (`Cf = I / kf`, `Cs = h I / ks`).
#'
#' With `Cp`, the part of the slow pool occluded in aggregates is followed
#' too: it receives the share `f_ag` of the transfer and decays at `ks`
#' like the rest of the slow pool (`dCp/dt = f_ag S - ks Cp`), so the slow
#' pool as a whole is unchanged. See [pg_aggregate_release()] for what the
#' plough does to it.
#'
#' With `Cd` and `doc` (the parameter `f_doc` above 0), a third pool: the
#' share `f_doc` of the decay of the fast pool leaves as dissolved organic
#' carbon (instead of CO2), moves down with the water and is sorbed below
#' (`doc`, from [pg_doc_operator()]); sorbed, it decays at `k_doc`
#' (`dCd/dt = D - k_doc Cd`, exactly), thousands of years. Its steady
#' profile is deeper than the input, so the soil carbon becomes the sum of
#' a shallow and a deep profile. What passes the base of the column is
#' returned as `doc_out`.
#'
#' With `Ci` (the parameter `c_inh` above 0), the carbon inherited from the
#' parent material: present from the start, it receives nothing and decays
#' at `k_inh`, exactly (`dCi/dt = -k_inh Ci`).
#'
#' With `Cm` (the parameter `f_min` above 0), the carbon held by the clay:
#' the share `f_min` of what the slow and deep pools decompose (microbial
#' products, instead of CO2) is sorbed on the clay, whose capacity is
#' `Q = q_min clay`, and displaces what the clay holds in proportion to how
#' full it is (Langmuir exchange); held, it decays at `k_min`
#' (`dCm/dt = M - (k_min + M / Q) Cm`, with `M` the supply, exactly). It
#' fills over tens of thousands of years and, where little is supplied
#' (the subsoil), turns over at about `k_min`: the old carbon of old soils.
#' With `x_min` above 0, that share of the supply meeting occupied sites is
#' turned away instead of displacing what is held (sorption hysteresis):
#' the carbon is the same, but what is held leaves faster than by its decay
#' only at `(1 - x_min) M / Q`, and its radiocarbon is older.
#' With `n_min` above 0 the capacity follows the carbon input,
#' `Q = q_min clay (I_tot / I_ref)^n_min`: with 1, a soil with twice the input
#' holds twice the carbon on the same clay, as in a linear partition between
#' the clay and the dissolved carbon, where a clay of one capacity, once full,
#' holds no more.
#'
#' With `operator`, bioturbation mixes the pools while they decay: each layer
#' also exchanges carbon with its neighbours, and the two are solved together
#' ([pg_carbon_operator()]).
#'
#' @param Cf,Cs States, `[B, N]` (kg C m-3).
#' @param Cp Optional state: aggregate-occluded carbon, a part of `Cs`,
#'   `[B, N]` (kg C m-3).
#' @param p A `pg_params` list.
#' @param input `[B, N]` input profile from [pg_carbon_input_profile()].
#' @param dt Time step (yr).
#' @param depth Optional `[B, N]` multiplier of both decay rates by layer
#'   (decay slowing with depth, see the parameter `kz`).
#' @param clay Optional `[B, N]` clay (kg m-3): with the parameter `b_clay`,
#'   the slow decay rate is `ks (clay / 200)^-b_clay` in each layer (mineral
#'   protection).
#' @param Cd Optional state: the deep pool of sorbed dissolved carbon,
#'   `[B, N]` (kg C m-3).
#' @param doc With `Cd`: the `[B, N + 1, N]` operator of [pg_doc_operator()].
#' @param Ci Optional state: the carbon inherited from the parent material,
#'   `[B, N]` (kg C m-3).
#' @param Cm Optional state: the carbon held by the clay, `[B, N]` (kg C
#'   m-3); needs `clay`.
#' @param R Optional radiocarbon of the pools: a list of `Rf`, `Rs` (and
#'   `Rd` with `Cd`, `Ri` with `Ci`, `Rm` with `Cm`), each pool times its fraction modern,
#'   `[B, N]` (kg C m-3). They take the same inputs, rates and transfers as the carbon and
#'   decay radioactively too (mean life 8267 yr); see [pg_radiocarbon()].
#' @param operator Optional [pg_carbon_operator()]: bioturbation of the pools
#'   during the step, solved together with their decay.
#' @param f_atm With `R`: fraction modern of the carbon input (the
#'   atmosphere), a number or a `[B, 1]` tensor.
#' @return A list with the new `Cf`, `Cs` (and `Cp`, `Cd`, `Ci`, `Cm` when given) and
#'   `respired`, the carbon lost as CO2 during the step, `[B, N]` (kg C m-3);
#'   with `Cd`, `doc_out`, the dissolved carbon leached below the column
#'   during the step, length `B` (kg C m-2); with `R`, the new `R`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_carbon_step.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' p <- pg_params()
#' input <- pg_carbon_input_profile(p$lambda, g)
#' s <- pg_initial_state(g)
#' step <- pg_carbon_step(s$Cf, s$Cs, p, input, dt = 10)
#' step$Cf[1, 1:3]
pg_carbon_step <- function(Cf, Cs, p, input, dt, Cp = NULL, depth = NULL, clay = NULL,
                           Cd = NULL, doc = NULL, Ci = NULL, Cm = NULL, R = NULL, f_atm = 1,
                           operator = NULL) {
  r <- carbon_rates(p, input, depth, clay)
  h <- r$h

  f <- pool_step(Cf, r$I, pool_operator_of("Cf", r$kf, dt, operator))
  S <- h * f$lost / dt
  op_s <- pool_operator_of("Cs", r$ks, dt, operator)
  s <- pool_step(Cs, S, op_s)

  out <- list(Cf = f$x, Cs = s$x, respired = (1 - h) * f$lost + s$lost)
  decomposed <- s$lost
  if (!is.null(Cp)) out$Cp <- pool_step(Cp, p$f_ag$unsqueeze(2) * S, op_s)$x
  if (!is.null(Cd)) {
    # dissolved carbon: taken from what the fast pool respires
    f_doc <- torch::torch_minimum(p$f_doc$clamp(min = 0)$unsqueeze(2), 1 - h)
    leached <- f_doc * f$lost
    moved <- torch::torch_matmul(doc, leached$unsqueeze(3))$squeeze(3)
    d <- pool_step(Cd, moved[, seq_len(ncol(Cd))] / dt,
                   pool_operator_of("Cd", p$k_doc$unsqueeze(2), dt, operator))
    out$Cd <- d$x
    out$respired <- out$respired - leached + d$lost
    decomposed <- decomposed + d$lost
    out$doc_out <- moved[, ncol(Cd) + 1L]
  }
  if (!is.null(Ci)) {
    i <- pool_step(Ci, torch::torch_zeros_like(Ci), pool_operator_of("Ci", p$k_inh$unsqueeze(2), dt, operator))
    out$Ci <- i$x
    out$respired <- out$respired + i$lost
  }
  m <- NULL
  if (!is.null(Cm)) {
    if (is.null(clay)) stop("`Cm` needs `clay`.", call. = FALSE)
    m <- mineral_rates(p, decomposed, clay, dt)
    held <- pool_step(Cm, m$supply, pool_operator_of("Cm", m$r, dt, operator))
    out$Cm <- held$x
    if (!is.null(m$x)) m$occupied <- mineral_occupied(Cm, m, dt)
    # what the clay takes no longer leaves as CO2, what it loses does
    out$respired <- out$respired - (m$supply * dt - held$lost)
  }
  if (!is.null(R)) out$R <- radiocarbon_pools(R, r$I * f_atm, r$kf, r$ks, h, dt, p, doc, m, operator)
  out
}

# Operator of one pool over a step: decay at the rate `k` (yr-1, [B, 1] or
# [B, N]) and, with `mixing` (the exchange matrix of exchange_matrix(),
# yr-1), bioturbation, solved together. Between layers the mixing flux is
# taken at the end of the step (backward Euler); given that flux, each layer
# decays exactly. The new pool x1 then solves
#   (e + k + M) x1 = e x0 + source, with e = k / (exp(k dt) - 1),
# a symmetric positive definite system. Without mixing it is the exact step;
# at steady state it is exact for any dt. `invert`: keep the inverse, for
# rates that do not change from step to step.
pool_operator <- function(k, dt, mixing = NULL, invert = FALSE) {
  # a pool that does not decay (k = 0) takes the limit: it keeps all it gets
  k <- k$clamp(min = 1e-20)
  if (is.null(mixing)) {
    return(list(k = k, dt = dt, keep = torch::torch_exp(-k * dt), gain = -torch::torch_expm1(-k * dt) / k))
  }
  kdt <- k * dt
  # beyond exp(50) nothing of the start is left
  e <- k / torch::torch_expm1(kdt$clamp(max = 50))
  diagonal <- (e + k)$expand(c(mixing$size(1), mixing$size(2)))
  A <- torch::torch_diag_embed(diagonal) + mixing
  list(k = k, dt = dt, e = e, A = if (!invert) A, inverse = if (invert) torch::linalg_inv(A))
}

# The operator of the pool `v` (named as its state): prepared by
# pg_carbon_operator() when its rate is constant, else built here.
pool_operator_of <- function(v, k, dt, operator = NULL) {
  ready <- operator$pools[[v]]
  if (is.null(ready)) pool_operator(k, dt, operator$mixing) else ready
}

# A pool `x` (kg m-3) with a constant `source` (kg m-3 yr-1) over a step:
# its new value and `lost`, what decayed in each layer (kg m-3). With mixing,
# lost = x0 + (source - M x1) dt - x1: never negative, and what the layers
# exchange cancels over the column.
pool_step <- function(x, source, op) {
  if (!is.null(op$keep)) {
    new <- x * op$keep + source * op$gain
    return(list(x = new, lost = x + source * op$dt - new))
  }
  b <- x * op$e + source
  new <- if (is.null(op$inverse)) torch::linalg_solve(op$A, b$unsqueeze(3))$squeeze(3) else
    pg_apply_transport(op$inverse, b)
  list(x = new, lost = new * op$k * op$dt - (new - x) * (1 - op$e * op$dt))
}

#' Decay and bioturbation of the carbon pools, solved together
#'
#' The carbon pools turn over in years to thousands of years, a step of a
#' long run lasts hundreds to thousands. Decaying a pool over the step first
#' and mixing the result over the whole step afterwards spreads fresh
#' carbon much deeper than its short life allows. This operator solves both
#' at once in [pg_carbon_step()]: the mixing flux between layers is taken at
#' the end of the step (backward Euler, as in [pg_diffusion_operator()]) and,
#' given that flux, each layer decays exactly. The step is stable and
#' positive for any `dt`, conserves carbon in every layer, is the exact
#' decay without mixing (`D0 = 0`) and has the exact steady state of decay
#' and mixing for any `dt`. See `design/design.md`, section 4.4.1.
#'
#' The system of each pool is inverted once when its rate does not change
#' during the run; the pools whose rate follows the clay (the slow pool with
#' `b_clay`, the carbon held by the clay) are solved in each step.
#'
#' @param p A `pg_params` list (`D0`, `zb` and the decay rates).
#' @param grid A [pg_grid()].
#' @param dt Time step (yr), a number or a `[B, 1]` tensor.
#' @param depth Optional `[B, N]` multiplier of the decay rates by layer, as
#'   in [pg_carbon_step()].
#' @param pools Pools to prepare, named as their states: `"Cf"`, `"Cs"`,
#'   `"Cd"`, `"Ci"` and their radiocarbon `"Rf"`, `"Rs"`, `"Rd"`, `"Ri"`.
#'   Others are solved in each step.
#' @return A list for the argument `operator` of [pg_carbon_step()], used
#'   with the same `p` and `dt`.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_carbon_operator.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' p <- pg_params()
#' input <- pg_carbon_input_profile(p$lambda, g)
#' s <- pg_initial_state(g)
#' op <- pg_carbon_operator(p, g, dt = 250)
#' step <- pg_carbon_step(s$Cf, s$Cs, p, input, dt = 250, operator = op)
#' as.numeric(step$Cs)
pg_carbon_operator <- function(p, grid, dt, depth = NULL, pools = c("Cf", "Cs")) {
  mixing <- exchange_matrix(interface_diffusivity(p$D0, p$zb, grid) / grid$dz^2)
  r <- carbon_rates(p, depth = depth)
  k <- list(Cf = r$kf, Cs = if (!uses(p$b_clay)) r$ks,
            Cd = if (!is.null(p$k_doc)) p$k_doc$unsqueeze(2),
            Ci = if (!is.null(p$k_inh)) p$k_inh$unsqueeze(2))
  ops <- list()
  for (v in pools) {
    k_v <- k[[sub("^R", "C", v)]]
    if (is.null(k_v)) next
    if (startsWith(v, "R")) k_v <- k_v + 1 / .tau14
    ops[[v]] <- pool_operator(k_v, dt, mixing, invert = TRUE)
  }
  list(mixing = mixing, pools = ops)
}

# Supply of the carbon held by the clay (the share f_min of what the slow
# and deep pools decompose during the step, kg C m-3 yr-1) and its turnover
# rate: its decay plus the share of the capacity the supply takes up each
# year, which displaces as much of what is held (Langmuir exchange). With
# x_min (sorption hysteresis), that share of the supply meeting occupied
# sites is turned away instead: the carbon is the same, but what is held is
# displaced at `r14` = k_min + (1 - x_min) supply / capacity, the rate its
# radiocarbon follows, and only the supply not turned away brings new
# carbon (see mineral_occupied()). With n_min the capacity follows the carbon
# input: supply and capacity then grow together and the turnover is the same.
mineral_rates <- function(p, decomposed, clay, dt) {
  supply <- p$f_min$unsqueeze(2) * decomposed / dt
  capacity <- p$q_min$unsqueeze(2) * clay
  if (uses(p$n_min)) capacity <- capacity * (p$I_tot / p$I_ref)$pow(p$n_min)$unsqueeze(2)
  capacity <- capacity$clamp(min = 1e-12)
  out <- list(supply = supply, capacity = capacity, r = p$k_min$unsqueeze(2) + supply / capacity)
  out$r14 <- out$r
  if (uses(p$x_min)) {
    out$x <- p$x_min$clamp(0, 1)$unsqueeze(2)
    out$r14 <- p$k_min$unsqueeze(2) + (1 - out$x) * supply / capacity
  }
  out
}

# Share of the capacity occupied during a step, as the radiocarbon of the
# held carbon sees it: the supply that brings new carbon to the clay is
# supply * (1 - x_min * occupied). Over the step the held carbon goes as
# Cm(t) = C* + (Cm0 - C*) exp(-r t), with C* = supply / r, and its
# radiocarbon decays at c = r14 + 1 / 8267: the share is that of Cm(t)
# weighted by exp(-c (dt - t)), so that a constant source gives the exact
# radiocarbon without mixing.
mineral_occupied <- function(Cm, m, dt) {
  a <- m$r * dt
  b <- (m$r14 + 1 / .tau14) * dt
  y <- (b - a)$abs()
  small <- y < 1e-8
  y_safe <- torch::torch_where(small, torch::torch_ones_like(y), y)
  phi <- torch::torch_where(small, 1 - y / 2, -torch::torch_expm1(-y_safe) / y_safe)
  w <- b * torch::torch_exp(-torch::torch_minimum(a, b)) * phi / (-torch::torch_expm1(-b))
  steady <- m$supply / m$r
  ((steady + (Cm - steady) * w) / m$capacity)$clamp(0, 1)
}

# Input and decay rates of the carbon pools in each layer, [B, N].
carbon_rates <- function(p, input = NULL, depth = NULL, clay = NULL) {
  kf <- p$kf$unsqueeze(2)
  ks <- p$ks$unsqueeze(2)
  if (!is.null(depth)) {
    kf <- kf * depth
    ks <- ks * depth
  }
  if (!is.null(clay) && uses(p$b_clay)) {
    ks <- ks * (clay$clamp(min = 1) / 200)$pow(-p$b_clay$clamp(min = 0)$unsqueeze(2))
  }
  list(I = if (!is.null(input)) p$I_tot$unsqueeze(2) * input, kf = kf, ks = ks, h = p$h$unsqueeze(2))
}

#' Downward transport and sorption of dissolved organic carbon
#'
#' Dissolved carbon produced in a layer (at its midpoint) moves down and is
#' sorbed as it goes: the share left after a distance `x` is
#' `exp(-x / lambda_doc)`. Element `[b, i, j]` is the share of what layer `j`
#' produces that is sorbed in layer `i` (`i >= j`), integrated exactly over
#' the layer; the last row (`i = N + 1`) is the share that passes the base of
#' the column, times `dz`. Applied to a production in kg C m-3, the first `N`
#' rows give kg C m-3 sorbed and the last kg C m-2 lost (see
#' [pg_carbon_step()]).
#'
#' @param lambda_doc Tensor of length `B` (m).
#' @param grid A [pg_grid()].
#' @return A `[B, N + 1, N]` tensor.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_doc_operator.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(1, 0.1)
#' M <- pg_doc_operator(torch::torch_tensor(0.3, dtype = torch::torch_float64()), g)
#' # each source layer: sorbed below plus leached out sum to one
#' as.numeric(M[1, 1:10, 1]$sum() + M[1, 11, 1] / 0.1)
pg_doc_operator <- function(lambda_doc, grid) {
  n <- grid$n
  mid <- (grid$top + grid$bottom) / 2
  # distances from each source midpoint to the top and base of each layer
  top <- outer(grid$top, mid, "-")
  bot <- outer(grid$bottom, mid, "-")
  # the source layer sorbs from its midpoint down only
  top[cbind(seq_len(n), seq_len(n))] <- 0
  below <- outer(seq_len(n), seq_len(n), ">=")
  like <- function(x) new_tensor(x, dtype = lambda_doc$dtype, device = lambda_doc$device)
  l <- lambda_doc$view(c(-1, 1, 1))
  share <- (torch::torch_exp(-like(pmax(top, 0))$unsqueeze(1) / l) -
    torch::torch_exp(-like(pmax(bot, 0))$unsqueeze(1) / l)) * like(below * 1)$unsqueeze(1)
  out_share <- torch::torch_exp(-like(grid$bottom[n] - mid)$unsqueeze(1) / lambda_doc$view(c(-1, 1)))
  # rows 1..N: kg C m-3 sorbed per kg C m-3 produced (equal layer thickness);
  # row N + 1: kg C m-2 leached out per kg C m-3 produced
  torch::torch_cat(list(share, (out_share * grid$dz)$unsqueeze(2)), dim = 2)
}

#' Release of aggregate-occluded carbon by the plough
#'
#' Ploughing breaks the aggregates of the ploughed layer and exposes the
#' particulate carbon they occlude, which then decays like fresh residues.
#' In the layer share `s` above the plough depth `z_till`, the occluded
#' carbon `Cp` (a part of the slow pool `Cs`) is released to the fast pool
#' at the rate `k_ag`, exactly over the step:
#' `released = Cp (1 - exp(-k_ag s dt))`. Without tillage nothing changes.
#' See `design/design.md`, section 4.1.
#'
#' @param state A state list with `Cf`, `Cs` and `Cp`, `[B, N]` tensors.
#' @param p A `pg_params` list (`z_till`, `k_ag`).
#' @param grid A [pg_grid()].
#' @param dt Time step (yr).
#' @return The state with `Cf`, `Cs` and `Cp` updated.
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_aggregate_release.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' g <- pg_grid(0.6, 0.05)
#' p <- pg_params(z_till = 0.25)
#' s <- pg_initial_state(g)
#' s$Cs <- s$Cs + 10
#' s$Cp <- s$Cs * 0.4
#' out <- pg_aggregate_release(s, p, g, dt = 1)
#' as.numeric(out$Cp[1, ])
pg_aggregate_release <- function(state, p, grid, dt) {
  top <- grid_tensor(grid$top, p$z_till)
  s <- ((p$z_till$unsqueeze(2) - top) / grid$dz)$clamp(min = 0, max = 1)
  released <- state$Cp * (1 - torch::torch_exp(-p$k_ag$unsqueeze(2) * s * dt))
  if (!is.null(state$Rs)) {
    # the released carbon carries the radiocarbon of the slow pool
    moved <- state$Rs * (released / state$Cs$clamp(min = 1e-12))
    state$Rs <- state$Rs - moved
    state$Rf <- state$Rf + moved
  }
  state$Cp <- state$Cp - released
  state$Cs <- state$Cs - released
  state$Cf <- state$Cf + released
  state
}
