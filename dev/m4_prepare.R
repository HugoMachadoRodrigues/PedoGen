# Helpers shared by the M4 scripts: turn one USGS chronosequence into the
# inputs of pg_fit() / pg_cv_chronosequence().
prepare_chrono <- function(name, max_depth = 300) {
  pr <- usgs1590_profiles[usgs1590_profiles$chronosequence == name, ]
  pr <- pr[order(pr$age), ]
  hz <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  hz <- pg_harmonize(hz, profile = "profile_id", oc = "oc_pct", clay = "clay_pct",
                     bd = "bd", coarse = "coarse_pct")
  hz <- hz[hz$top < max_depth, ]
  hz$bottom <- pmin(hz$bottom, max_depth)
  hz$profile <- match(hz$profile_id, pr$profile_id)
  # zero values cannot be compared on the log scale
  hz$soc[!is.na(hz$soc) & hz$soc <= 0] <- NA
  hz$clay[!is.na(hz$clay) & hz$clay <= 0] <- NA
  hz <- hz[order(hz$profile, hz$top), ]
  # parent material prior: clay of the deepest horizon of the youngest profile
  young <- hz[hz$profile == 1 & !is.na(hz$clay), ]
  clay0 <- if (nrow(young)) young$clay[which.max(young$top)] else 100
  list(
    name = name, profiles = pr,
    obs = hz[, c("profile", "top", "bottom", "soc", "clay", "hzn", "profile_id")],
    ages = pr$age,
    age_sd = ifelse(is.na(pr$age_sd_log), 0.3, pr$age_sd_log),
    mat = stats::median(pr$mat, na.rm = TRUE),
    map = stats::median(pr$map, na.rm = TRUE),
    clay0 = clay0
  )
}

# Reduced, identifiable parameter set (see design/m3-results.md):
# depth parameters, mixing, slow carbon decay (I_tot fixed: only the ratio
# I_tot / ks is informed), weathering and illuviation (zd fixed: phi-zd ridge).
m4_fit_set <- c("lambda", "zb", "D0", "ks", "kw", "kd", "phi")
