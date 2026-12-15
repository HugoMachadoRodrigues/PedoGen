# Build the package datasets `usgs1590_profiles` and `usgs1590_horizons` from
# the USGS Bulletin 1590 data release (Rogness et al. 2024,
# doi:10.5066/P1LNNTHH, CC0 1.0).
#
# Raw files (not versioned) go to data-raw/usgs-bulletin-1590/:
#   1590_dataset.csv, 1590_data_dictionary.csv, 1590_metadata.xml
# Run from the package root:  Rscript data-raw/usgs_bulletin_1590.R

raw <- utils::read.csv("data-raw/usgs-bulletin-1590/1590_dataset.csv",
                       check.names = FALSE, na.strings = c("", "NA"))

raw$profile_id <- paste(raw$pro_chrono_name, raw$site_name, raw$pro_name, sep = "|")
raw <- raw[!is.na(raw$pro_chrono_name) & !is.na(raw$pro_name), ]

# ---- profiles --------------------------------------------------------------
first <- raw[!duplicated(raw$profile_id), ]
age <- first$pro_soil_age * 1000
age_min <- pmax(first$pro_soil_age_min * 1000, age / 10, na.rm = TRUE)
age_max <- pmax(first$pro_soil_age_max * 1000, age, na.rm = TRUE)
# Treat the reported range as +/- 2 standard deviations on the log scale.
age_sd_log <- (log(age_max) - log(age_min)) / 4
age_sd_log[!is.finite(age_sd_log) | age_sd_log <= 0] <- NA

usgs1590_profiles <- data.frame(
  profile_id = first$profile_id,
  chronosequence = first$pro_chrono_name,
  site = first$site_name,
  profile = first$pro_name,
  lat = first$pro_lat,
  lon = first$pro_long,
  elevation = first$pro_elevation,
  mat = first$pro_MAT,
  map = first$pro_MAP,
  age = age,
  age_min = age_min,
  age_max = age_max,
  age_sd_log = age_sd_log,
  parent_material = first$pro_parent_material,
  parent_notes = first$pro_parent_material_notes,
  soil_taxon = first$pro_soil_taxon,
  stringsAsFactors = FALSE
)
usgs1590_profiles <- usgs1590_profiles[!is.na(usgs1590_profiles$age), ]

# ---- horizons --------------------------------------------------------------
num_cols <- c(
  clay_pct = "lyr_clay_tot_psa", silt_pct = "lyr_silt_tot_psa", sand_pct = "lyr_sand_tot_psa",
  oc_pct = "lyr_c_org", bd = "lyr_bd_tot", coarse_pct = "lyr_coarse_tot",
  zr_pct = "lyr_maj_zr", fe_total = "lyr_maj_fe", ca_total = "lyr_maj_ca", mg_total = "lyr_maj_mg",
  na_total = "lyr_maj_na", k_total = "lyr_maj_k", fe_dith = "lyr_fe_dith",
  ph_h2o = "lyr_ph_h2o", cec_sum = "lyr_cec_sum", ca_exch = "lyr_ca_exch",
  mg_exch = "lyr_mg_exch", k_exch = "lyr_k_exch", na_exch = "lyr_na_exch",
  fe_ox = "lyr_fe_ox", al_ox = "lyr_al_ox", ph_h2o_assumed = "ph_assumed"
)
hz <- raw[raw$profile_id %in% usgs1590_profiles$profile_id & raw$lyr_bot > raw$lyr_top, ]
# Dithionite Fe of 0 is a missing value: the release has it on two Cowlitz
# River horizons only (CW7_1978 70-101 cm, not analysed, with no texture and
# dithionite Al also 0; CW12_1978 66-137 cm, a B2 with 49 % clay between
# horizons of 24.5 and 30 g kg-1), and the lowest other value is 2.4.
hz$lyr_fe_dith[hz$lyr_fe_dith %in% 0] <- NA
# Honcut has its pH in lyr_ph, whose method the release leaves open ("1:1
# water or 1 M KCl; the publication does not specify"). It is taken as pH in
# water and flagged (ph_h2o_assumed): where both were measured (Colorado alpine
# gneiss, Cowlitz River, Merced) pH in water is 1.2-1.3 units above pH in KCl,
# so as KCl the Honcut values (median 6.6-7.2 up to 250 kyr, up to 8.2) would
# mean pH 8 in water on soils with no carbonate recorded, while as water they
# match Merced on the same ages and climate (6.1-7.3).
assumed <- is.na(hz$lyr_ph_h2o) & !is.na(hz$lyr_ph) & is.na(hz$lyr_ph_method) &
  grepl("does not specify", hz$lyr_note, fixed = TRUE)
hz$lyr_ph_h2o[assumed] <- hz$lyr_ph[assumed]
hz$ph_assumed <- as.numeric(assumed)
# Some profiles (Honcut) repeat each horizon on several rows: average them.
key <- paste(hz$profile_id, hz$lyr_top, hz$lyr_bot, sep = "#")
agg <- lapply(num_cols, function(col) {
  v <- tapply(hz[[col]], key, function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
  as.numeric(v[unique(key)])
})
keep <- !duplicated(key)
first_non_na <- function(col) {
  v <- tapply(hz[[col]], key, function(x) if (all(is.na(x))) NA_character_ else as.character(x[!is.na(x)][1]))
  as.character(v[unique(key)])
}
usgs1590_horizons <- data.frame(
  profile_id = hz$profile_id[keep],
  top = hz$lyr_top[keep],
  bottom = hz$lyr_bot[keep],
  hzn = hz$lyr_hzn[keep],
  agg,
  munsell_moist = first_non_na("lyr_color_primary"),
  stringsAsFactors = FALSE
)
# base saturation by sum of cations, and Munsell hue / value / chroma (moist).
# Cowlitz River has no exchangeable Na: its CEC by sum is Ca + Mg + K + H
# (median ratio 0.98), and Na is 0.4 % of the CEC at the other humid site of
# the release (Colorado alpine gneiss), so missing Na counts as 0.
bases <- with(usgs1590_horizons, ca_exch + mg_exch + k_exch + ifelse(is.na(na_exch), 0, na_exch))
usgs1590_horizons$bs_sum_pct <- ifelse(usgs1590_horizons$cec_sum > 0,
                                       pmin(100, 100 * bases / usgs1590_horizons$cec_sum), NA)
# typos in the release: "5YRR4/4" is 5YR4/4; "7.5Y64.5/4" and "10YJ15/2"
# are ambiguous and left out (value above 10, unknown hue)
usgs1590_horizons$munsell_moist <- sub("YRR", "YR", usgs1590_horizons$munsell_moist, fixed = TRUE)
mun <- regmatches(usgs1590_horizons$munsell_moist,
                  regexec("^([0-9.]+)(R|YR|Y)([0-9.]+)/([0-9.]+)$", usgs1590_horizons$munsell_moist))
part <- function(i) vapply(mun, function(m) if (length(m) == 5) m[i] else NA_character_, "")
usgs1590_horizons$hue_moist <- ifelse(is.na(part(2)), NA, paste0(part(2), part(3)))
usgs1590_horizons$value_moist <- as.numeric(part(4))
bad <- !is.na(usgs1590_horizons$value_moist) & usgs1590_horizons$value_moist > 10
usgs1590_horizons$hue_moist[bad] <- NA
usgs1590_horizons$value_moist[bad] <- NA
usgs1590_horizons$chroma_moist <- as.numeric(part(5))
usgs1590_horizons$chroma_moist[bad] <- NA
usgs1590_horizons$munsell_moist <- NULL
usgs1590_horizons$ph_h2o_assumed <- usgs1590_horizons$ph_h2o_assumed > 0 & !is.na(usgs1590_horizons$ph_h2o_assumed)
usgs1590_horizons <- usgs1590_horizons[order(usgs1590_horizons$profile_id, usgs1590_horizons$top), ]

# Drop horizons overlapping the previous one in the same profile (keep the
# first, shallower description).
drop <- logical(nrow(usgs1590_horizons))
for (p in unique(usgs1590_horizons$profile_id)) {
  i <- which(usgs1590_horizons$profile_id == p)
  last_bottom <- -Inf
  for (j in i) {
    if (usgs1590_horizons$top[j] < last_bottom - 1e-9) drop[j] <- TRUE else last_bottom <- usgs1590_horizons$bottom[j]
  }
}
usgs1590_horizons <- usgs1590_horizons[!drop, ]
rownames(usgs1590_horizons) <- NULL
usgs1590_profiles <- usgs1590_profiles[usgs1590_profiles$profile_id %in% usgs1590_horizons$profile_id, ]
rownames(usgs1590_profiles) <- NULL

# ---- clay mineralogy (qualitative) ---------------------------------------------
# X-ray diffraction of the clay or silt + clay fraction, reported as +, ++,
# +++ (coded 101-103 in the release): recoded 1-3, 0 when the mineral is not
# listed for a fraction that has some mineral recorded. Some chronosequences
# report percentages instead, recoded to the same classes.
min_cols <- c(kaolinite = "frc_kaol_halloy", smectite = "frc_smectite",
              vermiculite = "frc_vermiculite", illite = "frc_illite", mica = "frc_mica",
              chlorite = "frc_chlorite")
mn <- raw[raw$profile_id %in% usgs1590_profiles$profile_id & !is.na(raw$frc_property), ]
code <- sapply(min_cols, function(col) {
  v <- mn[[col]]
  # qualitative codes 101-103 -> 1-3; quantitative percentages (other
  # chronosequences) -> the same classes: 0, < 10 %, 10-30 %, >= 30 %
  ifelse(is.na(v), NA, ifelse(v > 100, v - 100, as.numeric(cut(v, c(-Inf, 0, 10, 30, Inf))) - 1))
})
recorded <- rowSums(!is.na(code)) > 0
code[is.na(code)] <- 0
usgs1590_clay_minerals <- data.frame(
  profile_id = mn$profile_id, top = mn$lyr_top, bottom = mn$lyr_bot,
  fraction = mn$frc_property, code, stringsAsFactors = FALSE
)[recorded, ]
usgs1590_clay_minerals <- usgs1590_clay_minerals[!duplicated(usgs1590_clay_minerals), ]
rownames(usgs1590_clay_minerals) <- NULL

message(sprintf("%d profiles, %d horizons, %d overlapping horizons dropped, %d mineralogy rows",
                nrow(usgs1590_profiles), nrow(usgs1590_horizons), sum(drop),
                nrow(usgs1590_clay_minerals)))
usethis::use_data(usgs1590_profiles, usgs1590_horizons, usgs1590_clay_minerals,
                  overwrite = TRUE, compress = "xz")
