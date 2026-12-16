#' Soil chronosequences of the western United States (USGS Bulletin 1590)
#'
#' Profiles and horizons of nine soil chronosequences sampled by the USGS
#' between 1975 and 1983 and compiled digitally by Rogness et al. (2024).
#' Built by `data-raw/usgs_bulletin_1590.R`: horizons repeated on several
#' rows were averaged, horizons with `bottom <= top` and horizons overlapping
#' the previous one were dropped, and profiles without an age were removed.
#'
#' @format `usgs1590_profiles`, one row per profile:
#' \describe{
#'   \item{profile_id}{Unique identifier, `chronosequence|site|profile`.}
#'   \item{chronosequence, site, profile}{Names as in the source.}
#'   \item{lat, lon, elevation}{Location (decimal degrees, m).}
#'   \item{mat, map}{Mean annual temperature (degC) and precipitation (mm).}
#'   \item{age, age_min, age_max}{Estimated surface age and its range (yr);
#'     `age_min` is floored at `age / 10`.}
#'   \item{age_sd_log}{Standard deviation of log age, the reported range
#'     taken as +/- 2 standard deviations.}
#'   \item{parent_material, parent_notes, soil_taxon}{As in the source.}
#' }
#'
#' `usgs1590_horizons`, one row per horizon:
#' \describe{
#'   \item{profile_id}{Key to `usgs1590_profiles`.}
#'   \item{top, bottom}{Horizon limits (cm).}
#'   \item{hzn}{Horizon designation.}
#'   \item{clay_pct, silt_pct, sand_pct}{Particle size of the fine earth (%).}
#'   \item{oc_pct}{Organic carbon (%).}
#'   \item{bd}{Bulk density (g cm-3).}
#'   \item{coarse_pct}{Coarse fragments (%).}
#'   \item{zr_pct}{Total zirconium (%), an immobile element.}
#'   \item{fe_total}{Total iron (%), by X-ray fluorescence or ICP.}
#'   \item{ca_total, mg_total, na_total, k_total}{Total calcium, magnesium,
#'     sodium and potassium (%), as iron.}
#'   \item{fe_dith}{Dithionite-extractable iron (mg g-1).}
#'   \item{ph_h2o}{pH in water (1:1).}
#'   \item{cec_sum}{Sum of exchangeable cations (cmolc kg-1).}
#'   \item{ca_exch, mg_exch, k_exch, na_exch}{Exchangeable cations
#'     (cmolc kg-1).}
#'   \item{fe_ox, al_ox}{Oxalate-extractable iron and aluminium.}
#'   \item{ph_h2o_assumed}{`TRUE` where `ph_h2o` is a pH whose method the
#'     release leaves open (water or KCl, all of Honcut), taken as pH in
#'     water (see `data-raw/usgs_bulletin_1590.R`).}
#'   \item{bs_sum_pct}{Base saturation, the four bases over `cec_sum` (%).}
#'   \item{hue_moist, value_moist, chroma_moist}{Munsell colour of the moist
#'     soil (primary colour); three typos of the source are corrected or
#'     dropped (see `data-raw/usgs_bulletin_1590.R`).}
#' }
#'
#' `usgs1590_clay_minerals`, one row per fraction analysed by X-ray
#' diffraction (`fraction`: `"clay"` or `"silt+clay"`) of a horizon
#' (`profile_id`, `top`, `bottom`): abundance of `kaolinite` (with
#' halloysite), `smectite`, `vermiculite`, `illite`, `mica` and `chlorite`
#' as 0 (not listed), 1, 2, 3 (+, ++, +++ in the source; percentages of
#' some chronosequences recoded to the same classes: < 10, 10-30, >= 30 %).
#' @source Rogness, N. P., Creamer, C. A., Harden, J. W., Lawrence, C. R.,
#'   Manies, K. L., Todd-Brown, K., White, E. L., Burke, R., Busacca, A.,
#'   Dethier, D., Reheis, M., Sarna-Wojcicki, A. M., Singer, M. (2024). Soil
#'   data release of U.S. Geological Survey Bulletin 1590, collected across
#'   the Western United States between 1975 and 1983. U.S. Geological Survey
#'   data release, \doi{10.5066/P1LNNTHH}. Public domain (CC0 1.0).
#' @examplesIf torch::torch_is_installed()
#' table(usgs1590_profiles$chronosequence)
#' head(usgs1590_horizons)
"usgs1590_profiles"

#' @rdname usgs1590_profiles
"usgs1590_horizons"

#' @rdname usgs1590_profiles
"usgs1590_clay_minerals"
