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
  zr_pct = "lyr_maj_zr", fe_dith = "lyr_fe_dith"
)
hz <- raw[raw$profile_id %in% usgs1590_profiles$profile_id & raw$lyr_bot > raw$lyr_top, ]
# Some profiles (Honcut) repeat each horizon on several rows: average them.
key <- paste(hz$profile_id, hz$lyr_top, hz$lyr_bot, sep = "#")
agg <- lapply(num_cols, function(col) {
  v <- tapply(hz[[col]], key, function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
  as.numeric(v[unique(key)])
})
keep <- !duplicated(key)
usgs1590_horizons <- data.frame(
  profile_id = hz$profile_id[keep],
  top = hz$lyr_top[keep],
  bottom = hz$lyr_bot[keep],
  hzn = hz$lyr_hzn[keep],
  agg,
  stringsAsFactors = FALSE
)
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

message(sprintf("%d profiles, %d horizons, %d overlapping horizons dropped",
                nrow(usgs1590_profiles), nrow(usgs1590_horizons), sum(drop)))
usethis::use_data(usgs1590_profiles, usgs1590_horizons, overwrite = TRUE, compress = "xz")
