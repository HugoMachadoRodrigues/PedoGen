# Parameter table: name, transform to the physical scale, default, unit, meaning.
# Positive quantities are stored as logs; fractions as logits. Keeping the
# stored ("raw") values unconstrained lets gradient descent and, later, the
# parameter network work without constraints.
.pg_param_spec <- data.frame(
  name = c("I_tot", "lambda", "kf", "ks", "h", "D0", "zb"),
  transform = c("log", "log", "log", "log", "logit", "log", "log"),
  default = c(0.30, 0.15, 0.50, 0.004, 0.15, 5e-4, 0.30),
  unit = c("kg C m-2 yr-1", "m", "yr-1", "yr-1", "-", "m2 yr-1", "m"),
  description = c(
    "Total carbon input to the column",
    "e-folding depth of the carbon input profile",
    "Decay rate of the fast SOC pool",
    "Decay rate of the slow SOC pool",
    "Fraction of decayed fast carbon transferred to the slow pool",
    "Bioturbation diffusivity at the surface",
    "e-folding depth of bioturbation"
  ),
  stringsAsFactors = FALSE
)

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
#' @export
#' @examples
#' pg_param_table()
#' p <- pg_params(kf = c(0.4, 0.6), B = 2)
pg_param_table <- function() .pg_param_spec

#' @rdname pg_param_table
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
    torch::torch_tensor(rep_len(v, B), dtype = dtype, device = device)
  })
  structure(out, class = "pg_params")
}

#' Move parameters between the physical and the unconstrained scale
#'
#' `pg_unconstrain()` maps physical parameters to the unconstrained scale
#' (log or logit), on which they are optimised; `pg_constrain()` maps back.
#' Both are differentiable.
#'
#' @param params A `pg_params` list (physical scale).
#' @param raw A named list of tensors on the unconstrained scale.
#' @return A named list of tensors.
#' @export
pg_unconstrain <- function(params) {
  tr <- stats::setNames(.pg_param_spec$transform, .pg_param_spec$name)
  out <- lapply(names(params), function(nm) {
    x <- params[[nm]]
    if (tr[[nm]] == "log") torch::torch_log(x) else torch::torch_logit(x)
  })
  stats::setNames(out, names(params))
}

#' @rdname pg_unconstrain
#' @export
pg_constrain <- function(raw) {
  tr <- stats::setNames(.pg_param_spec$transform, .pg_param_spec$name)
  out <- lapply(names(raw), function(nm) {
    x <- raw[[nm]]
    if (tr[[nm]] == "log") torch::torch_exp(x) else torch::torch_sigmoid(x)
  })
  structure(stats::setNames(out, names(raw)), class = "pg_params")
}
