# Radiocarbon profiles of the region for the `_cd14` variant of M5 regional
# (dev/m5r_run.R; design.md 6.3 item 11): the Delta-14C of the bulk organic
# carbon of mineral horizons, with their carbon, from the International
# Soil Radiocarbon Database (ISRaD; Lawrence et al. 2020, Earth System
# Science Data 12, 61-76), file ISRaD_extra.rda of the repository
# github.com/International-Soil-Radiocarbon-Database/ISRaD (branch main,
# ISRaD_data_files/database), in dev/output/israd/ (3 MB).
#
# Profiles: controls (no experimental treatment) under forest, grassland or
# shrubland within 100 km of a KSSL pedon of the regional set; horizons of
# the mineral soil within 2 m with Delta-14C or organic carbon. Their
# soil-forming factors are those of the pedons (dev/m5r_prepare.R): climate
# from WorldClim 2.1 at the site; elevation and slope (degrees, as %) and
# drainage class from ISRaD where recorded, else the WorldClim elevation,
# the median slope of the pedons and well drained; parent material from the
# ISRaD notes with the patterns of dev/m5r_prepare.R, else from its class
# (intrusive, metamorphic and sedimentary rocks residual, pyroclastic
# volcanic). Ages: the soil age of ISRaD (chronosequences: Merced, Santa
# Cruz terraces, ...; sd of log age 0.1), else the parent-material prior of
# the pedons. Initial clay: the clay of the deepest horizon, else the
# median of the pedons. Year of sampling: the latest of the profile.
# Writes dev/output/m5r_radiocarbon.rds (pedons, obs).
# Usage: Rscript dev/m5r_radiocarbon.R
library(sf)
d <- readRDS("dev/output/m5r_data.rds")
e <- new.env()
load("dev/output/israd/ISRaD_extra.rda", envir = e)
x <- e$ISRaD_extra
key <- function(t) paste(t$entry_name, t$site_name)
pk <- function(t) paste(t$entry_name, t$site_name, t$pro_name)
p <- x$profile
p$lat <- x$site$site_lat[match(key(p), key(x$site))]
p$lon <- x$site$site_long[match(key(p), key(x$site))]
l <- x$layer
l$d14c <- ifelse(is.na(l$lyr_14c), l$lyr_14c_fill_extra, l$lyr_14c)
bd <- ifelse(is.na(l$lyr_bd_samp), l$lyr_bd_samp_filled, l$lyr_bd_samp)
oc <- ifelse(is.na(l$lyr_c_org), l$lyr_c_org_filled, l$lyr_c_org)
l$soc <- oc / 100 * bd * 1000 # kg m-3
l$clay <- l$lyr_clay_tot_psa / 100 * bd * 1000
l <- l[is.finite(l$lyr_top) & is.finite(l$lyr_bot) & l$lyr_top >= 0 & l$lyr_bot <= 200 &
         l$lyr_bot > l$lyr_top & (is.finite(l$d14c) | is.finite(l$soc)), ]

# ---- profiles of the region ------------------------------------------------
p <- p[is.finite(p$lat) & is.finite(p$lon) & p$pro_treatment %in% "control" &
         p$pro_land_cover %in% c("forest", "rangeland/grassland", "shrubland") &
         pk(p) %in% pk(l[is.finite(l$d14c), ]), ]
pts <- st_transform(st_as_sf(p, coords = c("lon", "lat"), crs = 4326), 5070)
ped <- st_transform(st_as_sf(d$pedons, coords = c("lon", "lat"), crs = 4326), 5070)
p <- p[lengths(st_is_within_distance(pts, ped, dist = 1e5)) > 0, ]

# ---- soil-forming factors ---------------------------------------------------
wc_dir <- "dev/output/worldclim/climate/wc2.1_10m"
wc <- function(v) terra::extract(terra::rast(file.path(wc_dir, sprintf("wc2.1_10m_%s.tif", v))),
                                 cbind(p$lon, p$lat))[, 1]
p$mat <- wc("bio_1")
p$map <- wc("bio_12")
p$prec_seasonality <- wc("bio_15")
p$elevation <- ifelse(is.finite(p$pro_elevation), p$pro_elevation, wc("elev"))
p$slope <- ifelse(is.finite(p$pro_slope), tan(p$pro_slope * pi / 180) * 100, stats::median(d$pedons$slope))
DRAINAGE <- c("excessively" = 1, "somewhat excessively" = 2, "well" = 3, "moderately well" = 4,
              "somewhat poorly" = 5, "poorly" = 6, "very poorly" = 7)
p$drainage_class <- unname(ifelse(is.na(p$pro_drainage_class), 3, DRAINAGE[as.character(p$pro_drainage_class)]))
pm <- tolower(as.character(p$pro_parent_material_notes))
pm_text <- ifelse(is.na(pm), "unknown",
  ifelse(grepl("till|moraine|drift", pm), "glacial",
  ifelse(grepl("loess|eolian|aeolian", pm), "eolian",
  ifelse(grepl("\\bash\\b|pumice|tephra|cinder|lahar|volcanic|tuff", pm), "volcanic",
  ifelse(grepl("residuum|colluvium|slope alluvium|saprolite|pedisediment|mass movement|landslide|creep|weathered", pm), "residual",
  ifelse(grepl("alluvium|alluvial|lacustrine|marine|outwash|estuarine|deltaic|fluvi|beach|lagoon|terrace|formation|deposits|channel|floodplain", pm), "alluvial",
  "unknown"))))))
cls <- as.character(p$pro_parent_material)
pm_class <- ifelse(cls %in% c("igneous intrusive", "igneous extrusive", "metamorphic", "sedimentary-clastics"), "residual",
            ifelse(cls %in% "igneous pyroclastic", "volcanic", ifelse(cls %in% "loess", "eolian", "unknown")))
p$pm_group <- ifelse(pm_text == "unknown", pm_class, pm_text)
prior <- d$age_prior[match(paste0("pm: ", p$pm_group), d$age_prior$group), ]
dated <- is.finite(p$pro_soil_age)
p$age_prior <- ifelse(dated, p$pro_soil_age * 1000, prior$median) # ISRaD ages are in kyr
p$age_sd_log <- ifelse(dated, 0.1, prior$sd_log)
p$dated <- dated

# ---- horizons ---------------------------------------------------------------
l <- l[pk(l) %in% pk(p), ]
p <- p[pk(p) %in% pk(l), ]
p$year <- vapply(pk(p), function(k) {
  y <- l$lyr_obs_date_y[pk(l) == k]
  if (any(is.finite(y))) max(y, na.rm = TRUE) else 2000
}, 0)
obs <- data.frame(profile = match(pk(l), pk(p)), top = l$lyr_top, bottom = l$lyr_bot,
                  soc = l$soc, clay = l$clay, d14c = l$d14c, entry = l$entry_name)
obs <- obs[order(obs$profile, obs$top), ]
p$clay0 <- vapply(seq_len(nrow(p)), function(j) {
  o <- obs[obs$profile == j & is.finite(obs$clay) & obs$clay > 0, ]
  if (nrow(o)) o$clay[which.max(o$top)] else stats::median(d$pedons$clay0)
}, 0)
p$pedon_key <- -seq_len(nrow(p)) # negative: not KSSL pedons
pedons <- data.frame(pedon_key = p$pedon_key, entry = p$entry_name, site = p$site_name, profile = p$pro_name,
                     lat = p$lat, lon = p$lon, mat = p$mat, map = p$map, prec_seasonality = p$prec_seasonality,
                     elevation = p$elevation, slope = p$slope, drainage_class = p$drainage_class,
                     pm_group = p$pm_group, age_prior = p$age_prior, age_sd_log = p$age_sd_log, dated = p$dated,
                     clay0 = p$clay0, year = p$year, land_cover = as.character(p$pro_land_cover))
saveRDS(list(pedons = pedons, obs = obs,
             source = "ISRaD_extra.rda (ISRaD main branch, December 2026)"), "dev/output/m5r_radiocarbon.rds")

cat("profiles:", nrow(pedons), " dated:", sum(pedons$dated), " studies:", length(unique(pedons$entry)), "\n")
cat("horizons:", nrow(obs), " with Delta-14C:", sum(is.finite(obs$d14c)), " with carbon:", sum(is.finite(obs$soc)),
    " Delta-14C below 30 cm:", sum(is.finite(obs$d14c) & obs$top >= 30), "\n")
print(table(pedons$pm_group))
print(table(pedons$land_cover))
cat("Delta-14C by depth (median per mil):\n")
print(tapply(obs$d14c, cut(obs$top, c(-1, 10, 30, 60, 100, 200)), stats::median, na.rm = TRUE))
