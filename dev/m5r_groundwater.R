# Measured groundwater for the KSSL pedons of M5 regional: the depth of the
# water table and the salinity and sodium of the shallow groundwater near
# each pedon, for the capillary salts of the `_chemgw` variant
# (dev/m5r_run.R; design.md 6.3 item 10).
#
# Sources (downloaded once into dev/output/groundwater/, about 100 MB):
# - USGS Water Data OGC API (api.waterdata.usgs.gov): the latest depth to
#   water below land surface of each well (parameter 72019), and the depth
#   of the wells (monitoring-locations), California, Oregon, Washington;
# - Water Quality Portal (waterqualitydata.us): specific conductance and
#   sodium of the wells of the three states;
# - Fan et al. (2017, PNAS 114:10572-10577): equilibrium water-table depth,
#   North America, 30 arc-seconds (NAMERICA_WTD_annualmean.nc), where no
#   well is near.
#
# Each pedon takes the median of the shallow wells (at most 60 m deep, or
# of unknown depth; no reading flagged as pumping) within 3 km, else the
# grid. Conductance: the median of the wells within 10 km, else none.
# Writes dev/output/m5r_groundwater.rds, and the wells themselves in
# dev/output/m5r_wells.rds, from which dev/sci_esp_uncertainty.R takes the
# error of a value read from the wells nearby.
# Usage: Rscript dev/m5r_groundwater.R
library(sf)
dir <- "dev/output/groundwater"
dir.create(dir, showWarnings = FALSE, recursive = TRUE)
STATES <- c(CA = "06", OR = "41", WA = "53")

options(timeout = 3600)
get <- function(url, file) {
  if (!file.exists(file)) {
    message("downloading ", basename(file))
    tmp <- paste0(file, ".part")
    utils::download.file(url, tmp, mode = "wb", quiet = TRUE, method = "libcurl")
    file.rename(tmp, file)
  }
  file
}

# OGC API collections in pages of 10000 rows (offset); the API stops at an
# offset of 50000, so each state is queried in bounding-box tiles
BBOX <- list("06" = c(-124.5, 32.5, -114.1, 42.1), "41" = c(-124.7, 41.9, -116.4, 46.3),
             "53" = c(-124.9, 45.5, -116.9, 49.1))
tiles <- function(b, n = 4) {
  xs <- seq(b[1], b[3], length.out = n + 1); ys <- seq(b[2], b[4], length.out = n + 1)
  out <- character(0)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    out <- c(out, sprintf("bbox=%.4f,%.4f,%.4f,%.4f", xs[i], ys[j], xs[i + 1], ys[j + 1]))
  }
  out
}
ogc <- function(collection, query, file, st) {
  if (file.exists(file)) return(utils::read.csv(file, stringsAsFactors = FALSE))
  out <- do.call(rbind, lapply(tiles(BBOX[[st]]), function(b) ogc_pages(collection, paste0(query, "&", b))))
  out <- out[!duplicated(out), ]
  utils::write.csv(out, file, row.names = FALSE)
  utils::read.csv(file, stringsAsFactors = FALSE)
}
ogc_pages <- function(collection, query) {
  base <- paste0("https://api.waterdata.usgs.gov/ogcapi/v0/collections/", collection,
                 "/items?f=csv&limit=10000&", query)
  pages <- list(); offset <- 0
  repeat {
    tmp <- tempfile(fileext = ".csv")
    for (try in 1:5) {
      ok <- tryCatch({
        utils::download.file(paste0(base, "&offset=", offset), tmp, quiet = TRUE, method = "libcurl")
        TRUE
      }, error = function(e) FALSE)
      if (ok) break
      Sys.sleep(10 * try)
    }
    if (!ok) stop("download failed: ", collection, " offset ", offset)
    # a tile with no well (the sea) returns nothing
    x <- tryCatch(utils::read.csv(tmp, stringsAsFactors = FALSE, colClasses = "character"),
                  error = function(e) NULL)
    if (is.null(x)) break
    pages[[length(pages) + 1L]] <- x
    if (nrow(x) < 10000) break
    offset <- offset + 10000
    if (offset >= 50000) stop("more than 50000 rows in one tile: ", query)
  }
  message(collection, " ", query, ": ", offset + if (is.null(x)) 0 else nrow(x))
  do.call(rbind, pages)
}

# ---- water levels and well depths ------------------------------------------
lev <- do.call(rbind, lapply(STATES, function(st) ogc("latest-field-measurements",
  paste0("parameter_code=72019&state_code=", st,
         "&properties=monitoring_location_id,value,unit_of_measure,time,qualifier"),
  file.path(dir, paste0("usgs_levels_", st, ".csv")), st)))
wells <- do.call(rbind, lapply(STATES, function(st) ogc("monitoring-locations",
  paste0("state_code=", st, "&site_type_code=GW&properties=id,well_constructed_depth"),
  file.path(dir, paste0("usgs_wells_", st, ".csv")), st)))
lev$depth_m <- as.numeric(lev$value) * ifelse(lev$unit_of_measure == "ft", 0.3048, 1)
lev$well_m <- as.numeric(wells$well_constructed_depth[match(lev$monitoring_location_id, wells$id)]) * 0.3048
lev <- lev[is.finite(lev$depth_m) & lev$depth_m >= 0 & !grepl("Pumping|Dry|Flowing", lev$qualifier) &
             (is.na(lev$well_m) | lev$well_m <= 60), ]

# ---- conductance and sodium (Water Quality Portal) -------------------------
wqp <- function(kind, st) {
  f <- file.path(dir, sprintf("wqp_%s_%s.zip", kind, st))
  get(sprintf(paste0("https://www.waterqualitydata.us/data/%s/search?statecode=US:%s&siteType=Well",
                     "&characteristicName=Specific%%20conductance&characteristicName=Sodium",
                     "&mimeType=csv&zip=yes%s"), kind, st,
              if (kind == "Result") "&dataProfile=narrowResult" else ""), f)
  utils::read.csv(unz(f, utils::unzip(f, list = TRUE)$Name[1]), stringsAsFactors = FALSE)
}
res <- do.call(rbind, lapply(STATES, function(st) {
  x <- wqp("Result", st)
  x[, c("MonitoringLocationIdentifier", "CharacteristicName", "ResultMeasureValue",
        "ResultMeasure.MeasureUnitCode")]
}))
sta <- do.call(rbind, lapply(STATES, function(st) {
  x <- wqp("Station", st)
  x[, c("MonitoringLocationIdentifier", "LatitudeMeasure", "LongitudeMeasure",
        "WellDepthMeasure.MeasureValue", "WellDepthMeasure.MeasureUnitCode")]
}))
res$v <- suppressWarnings(as.numeric(res$ResultMeasureValue))
unit <- tolower(res$ResultMeasure.MeasureUnitCode)
res <- res[is.finite(res$v) & res$v > 0 &
             ((res$CharacteristicName == "Specific conductance" & grepl("^(us|umho)", unit)) |
                (res$CharacteristicName == "Sodium" & unit %in% c("mg/l", "mg/l as na"))), ]
med <- function(name) {
  x <- res[res$CharacteristicName == name, ]
  tapply(x$v, x$MonitoringLocationIdentifier, stats::median)
}
sc <- med("Specific conductance"); na <- med("Sodium")
q <- sta[match(names(sc), sta$MonitoringLocationIdentifier), ]
wd <- as.numeric(q$WellDepthMeasure.MeasureValue) *
  ifelse(tolower(q$WellDepthMeasure.MeasureUnitCode) %in% c("ft", "feet"), 0.3048, 1)
quality <- data.frame(id = names(sc), lat = q$LatitudeMeasure, lon = q$LongitudeMeasure,
                      sc = as.numeric(sc), na = as.numeric(na[names(sc)]), well_m = wd)
quality <- quality[is.finite(quality$lat) & is.finite(quality$lon) & (is.na(quality$well_m) | quality$well_m <= 100), ]

# ---- equilibrium water table (Fan et al. 2017) ------------------------------
nc <- get("http://thredds-gfnl.usc.es/thredds/fileServer/GLOBALWTDFTP/annualmeans/NAMERICA_WTD_annualmean.nc",
          file.path(dir, "NAMERICA_WTD_annualmean.nc"))

# ---- join to the pedons -----------------------------------------------------
d <- readRDS("dev/output/m5r_data.rds")
p <- d$pedons
pts <- st_as_sf(p, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
pts <- st_transform(pts, 5070)
near <- function(df, x, y, km) {
  s <- st_transform(st_as_sf(df, coords = c(x, y), crs = 4326), 5070)
  st_is_within_distance(pts, s, dist = km * 1000)
}
lev_near <- near(lev, "x", "y", 3)
p$wt_wells <- vapply(lev_near, length, 1L)
p$wt_obs <- vapply(lev_near, function(i) if (length(i)) stats::median(lev$depth_m[i]) else NA_real_, 0)
# the nearest cell of the grid (its longitudes are not quite regular, which
# terra refuses); ncdf4 applies the scale and offset
con <- ncdf4::nc_open(nc)
glon <- ncdf4::ncvar_get(con, "lon"); glat <- ncdf4::ncvar_get(con, "lat")
fan <- vapply(seq_len(nrow(p)), function(k) {
  i <- which.min(abs(glon - p$lon[k])); j <- which.min(abs(glat - p$lat[k]))
  ncdf4::ncvar_get(con, "WTD", start = c(i, j, 1), count = c(1, 1, 1))
}, 0)
ncdf4::nc_close(con)
# stored as negative depth below the surface (m)
p$wt_fan <- pmax(-fan, 0)
p$wt <- ifelse(is.na(p$wt_obs), p$wt_fan, p$wt_obs)
p$wt_source <- ifelse(is.na(p$wt_obs), "Fan et al. 2017", "wells within 3 km")

q_near <- near(quality, "lon", "lat", 10)
p$sc_wells <- vapply(q_near, length, 1L)
p$sc <- vapply(q_near, function(i) if (length(i)) stats::median(quality$sc[i]) else NA_real_, 0)
p$na_mg <- vapply(q_near, function(i) {
  v <- quality$na[i]; if (any(is.finite(v))) stats::median(v, na.rm = TRUE) else NA_real_
}, 0)
# cations (molc m-3 = meq/L) from conductance, about SC / 100 (uS/cm);
# share sodium from the sodium (meq/L = mg/L / 23)
p$c_gw <- p$sc / 100
p$f_gw <- pmin(pmax((p$na_mg / 22.99) / p$c_gw, 0.01), 0.99)

out <- p[, c("pedon_key", "drainage_class", "wt_wells", "wt_obs", "wt_fan", "wt", "wt_source",
             "sc_wells", "sc", "na_mg", "c_gw", "f_gw")]
saveRDS(out, "dev/output/m5r_groundwater.rds")
saveRDS(list(levels = lev[, c("x", "y", "depth_m", "well_m")], quality = quality), "dev/output/m5r_wells.rds")
cat("pedons", nrow(out), "| water table from wells", sum(!is.na(out$wt_obs)),
    "| conductance", sum(!is.na(out$sc)), "| sodium", sum(!is.na(out$na_mg)), "\n")
print(round(t(sapply(split(out, out$drainage_class), function(x)
  c(n = nrow(x), wt_wells = stats::median(x$wt_obs, na.rm = TRUE), wt_fan = stats::median(x$wt_fan),
    sc = stats::median(x$sc, na.rm = TRUE), f_gw = stats::median(x$f_gw, na.rm = TRUE)))), 2))
