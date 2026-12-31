# Atmospheric deposition of base cations and sodium from the climate and the
# distance to the coast (design.md, section 4.5; dev/m6_deposition_fit.R).

# Volume-weighted mean concentrations in rain (ueq L-1) at 17 NADP/NTN
# stations from the Oregon coast to the Palouse and the Sierra Nevada
# (stations in a rain shadow or in the desert left out): c(d) = inland +
# coast exp(-d / L), d the distance to the open Pacific (km), fitted on the
# log concentrations. Sodium and magnesium are marine (Cl / Na 1.15 and, near
# the coast, Mg / Na 0.22, as in sea water); calcium and potassium are not
# and take their median over the stations.
.PG_RAIN <- list(
  na = c(inland = 1.74, coast = 36.7, L = 71),
  mg = c(inland = 0.63, coast = 7.6, L = 71),
  ca = 1.81,
  k = 0.51
)

#' Atmospheric deposition from the rainfall and the distance to the coast
#'
#' Wet deposition of base cations (Ca, Mg and K: `bdep`) and of sodium
#' (`ndep`), molc m-2 yr-1: the annual precipitation times the concentration
#' of the rain, which falls with the distance to the coast for the sea salt
#' (Na, Mg) and is a regional background for Ca and K. The concentrations
#' were fitted on the volume-weighted means of 17 NADP/NTN stations of
#' Oregon, Washington and California, 36 to 520 km from the Pacific (stations
#' in a rain shadow or in the desert left out): Na `1.74 + 36.7 exp(-d / 71)`
#' and Mg `0.63 + 7.6 exp(-d / 71)` ueq L-1, Ca 1.81 and K 0.51 ueq L-1 (the
#' station medians). See `design/design.md`, section 4.5, and
#' `design/m6-science-fixes-results.md`.
#'
#' No station lies within 35 km of the coast, where sea-salt deposition
#' rises far more steeply (dry deposition of sea spray), and wet deposition
#' leaves out the dry deposition of dust and aerosols: give it with `dry`
#' (share of the wet deposition) and `dust` (base cations, molc m-2 yr-1),
#' which apply to `bdep`, and `dry_na` for the sodium.
#'
#' @param prec Mean annual precipitation (mm).
#' @param coast_km Distance to the open coast (km).
#' @param dust Base cations deposited with dust (molc m-2 yr-1), added to
#'   `bdep`.
#' @param dry Dry deposition of the base cations of the rain, as a share of
#'   their wet deposition.
#' @param dry_na Dry deposition of sodium, as a share of its wet deposition.
#' @return A data frame with `bdep` and `ndep` (molc m-2 yr-1), one row per
#'   value of `prec` and `coast_km` (recycled).
#' @seealso The article with its equations, figures and checks:
#'   <https://hugomachadorodrigues.github.io/PedoGen/articles/pg_deposition.html>
#' @export
#' @examplesIf torch::torch_is_installed()
#' # 1375 mm of rain 100 km from the coast (Cowlitz River)
#' pg_deposition(1375, 100)
#' # semi-arid and inland
#' pg_deposition(300, 136)
pg_deposition <- function(prec, coast_km, dust = 0, dry = 0, dry_na = dry) {
  args <- list(prec = prec, coast_km = coast_km, dust = dust, dry = dry, dry_na = dry_na)
  ok <- vapply(args, function(v) is.numeric(v) && length(v) > 0 && all(is.finite(v)) && all(v >= 0),
               logical(1))
  if (!all(ok)) stop("Deposition inputs must be non-negative numbers.", call. = FALSE)
  n <- max(lengths(args))
  args <- lapply(args, rep_len, n)
  r <- .PG_RAIN
  conc <- function(x, d) x[["inland"]] + x[["coast"]] * exp(-d / x[["L"]])
  water <- args$prec / 1000 * 1e-3 # m of rain x (molc m-2 per ueq L-1 m)
  bases <- r$ca + r$k + conc(r$mg, args$coast_km)
  data.frame(bdep = water * bases * (1 + args$dry) + args$dust,
             ndep = water * conc(r$na, args$coast_km) * (1 + args$dry_na))
}
