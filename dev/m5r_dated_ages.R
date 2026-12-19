# Measured surface ages for the KSSL pedons on glacial deposits (2026-12-17).
# Cosmogenic exposure ages of moraine boulders and bedrock (10Be, recalculated
# consistently in expage; Heyman, expage-202610, expage.github.io, CC0) date
# the glacial deposits of the Sierra Nevada, the Cascades, the Wallowas and
# Puget Sound. Each dated group (one moraine or surface) takes the median
# 10Be age of its samples (boulder ages scatter: inheritance makes some too
# old, exhumation some too young).
# A pedon takes the age of a dated group when
#   - it lies within 2 km of the group and 150 m of its elevation, on a
#     glacial landform or glacial parent material: median of the groups,
#     sd of log age 0.25;
#   - or it lies on the same Quaternary unit of the geologic map
#     (dev/m5r_geol_ages.R) as a dated group within 15 km: median of those
#     groups, sd of log age 0.4.
# Other pedons keep the geologic prior of dev/m5r_geol_ages.R.
# Data (dev/README.md): expage-202610.txt in dev/output/expage/, the
# geologic maps in dev/output/usgs_geol/.
# Usage (after dev/m5r_geol_ages.R): Rscript dev/m5r_dated_ages.R
# Writes dev/output/m5r_dated_ages.rds (one row per pedon).
library(sf)
sf::sf_use_s2(FALSE)
d <- readRDS("dev/output/m5r_data.rds")
geo <- readRDS("dev/output/m5r_geol_ages.rds")
stopifnot(identical(geo$pedon_key, d$pedons$pedon_key))
e <- utils::read.delim("dev/output/expage/expage-202610.txt", skip = 3, check.names = FALSE,
                       stringsAsFactors = FALSE, na.strings = "-")
e <- e[e[["Lat(DD)"]] > 32 & e[["Lat(DD)"]] < 49.5 & e[["Long(DD)"]] > -125 & e[["Long(DD)"]] < -114, ]
e$age <- suppressWarnings(as.numeric(e[["10Be-age(yr)"]]))
e <- e[is.finite(e$age) & e$age > 0, ]
grp <- do.call(rbind, lapply(split(e, e[["Group-ID"]]), function(x) data.frame(
  group = x[["Group-ID"]][1], lat = mean(x[["Lat(DD)"]]), lon = mean(x[["Long(DD)"]]),
  elev = mean(x[["Elev(masl)"]]), n = nrow(x), age = stats::median(x$age))))
cat("dated groups", nrow(grp), "with", sum(grp$n), "samples; median age", round(stats::median(grp$age)), "yr\n")

proj <- function(x) sf::st_transform(sf::st_as_sf(x, coords = c("lon", "lat"), crs = 4326), 5070)
pp <- proj(d$pedons); gg <- proj(grp)
# geologic unit of each dated group
dir <- "dev/output/usgs_geol"
gpts <- sf::st_as_sf(grp, coords = c("lon", "lat"), crs = 4326)
grp$unit <- NA_character_
for (s in c("CA", "OR", "WA")) {
  g <- sf::st_transform(sf::st_read(file.path(dir, paste0(s, "geol_dd"), paste0(tolower(s), "geol_poly_dd.shp")),
                                    quiet = TRUE), 4326)
  j <- suppressMessages(sf::st_join(gpts, g["UNIT_LINK"], left = TRUE))
  j <- j[!duplicated(j$group), ]
  hit <- !is.na(j$UNIT_LINK) & is.na(grp$unit)
  grp$unit[hit] <- j$UNIT_LINK[hit]
}

glacial <- d$pedons$age_group %in% c("glacial", "pm: glacial") | d$pedons$pm_group == "glacial"
near2 <- sf::st_is_within_distance(pp, gg, dist = 2000)
near15 <- sf::st_is_within_distance(pp, gg, dist = 15000)
direct <- mapply(function(i, k) i[abs(grp$elev[i] - d$pedons$elevation[k]) <= 150], near2, seq_along(near2),
                 SIMPLIFY = FALSE)
direct[!glacial] <- list(integer(0))
same_unit <- mapply(function(i, k) i[!is.na(grp$unit[i]) & grp$unit[i] == geo$unit[k] & geo$quaternary[k]],
                    near15, seq_along(near15), SIMPLIFY = FALSE)

out <- geo[, c("pedon_key", "unit", "quaternary", "age_prior", "age_sd_log", "age_prior_geol", "age_sd_log_geol")]
out$dated <- "none"
out$age_prior_dated <- out$age_prior_geol
out$age_sd_log_dated <- out$age_sd_log_geol
out$groups <- ""
for (k in seq_len(nrow(out))) {
  i <- if (length(direct[[k]])) direct[[k]] else same_unit[[k]]
  if (!length(i)) next
  out$dated[k] <- if (length(direct[[k]])) "moraine within 2 km" else "same map unit"
  out$age_prior_dated[k] <- stats::median(grp$age[i])
  out$age_sd_log_dated[k] <- if (length(direct[[k]])) 0.25 else 0.4
  out$groups[k] <- paste(grp$group[i], collapse = " ")
}
print(table(out$dated))
x <- out[out$dated != "none", ]
print(data.frame(pedon = x$pedon_key, unit = x$unit, how = x$dated, landform = round(x$age_prior),
                 geologic = round(x$age_prior_geol), dated = round(x$age_prior_dated)), row.names = FALSE)
saveRDS(out, "dev/output/m5r_dated_ages.rds")
