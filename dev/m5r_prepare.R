# M5 regional: KSSL pedons of California, Oregon and Washington, harmonised
# for learning process rates from soil-forming factors with a latent soil age
# (design.md, section 6.3). Writes dev/output/m5r_data.rds, or the file named in
# the variable PG_DATA.
# Usage (from the package root):
#   Rscript dev/m5r_prepare.R
# Needs labtaxa (KSSL laboratory and morphology snapshots, release 2026.07,
# cached by `labtaxa::load_labtaxa()` and `labtaxa::load_labmorph()`) and
# WorldClim 2.1 at 10 arc-minutes (bio1, bio12, bio15 and elevation) in
# dev/output/worldclim/climate/wc2.1_10m.
suppressMessages(library(aqp))
devtools::load_all(quiet = TRUE)
set.seed(1)

lab <- labtaxa::load_labtaxa()
s <- aqp::site(lab)
s$Shape <- NULL
h <- aqp::horizons(lab)
rm(lab)
morph <- aqp::site(labtaxa::load_labmorph())
invisible(gc())
counts <- c(kssl_pedons = nrow(s))

# ---- pedons of California, Oregon and Washington ---------------------------
s$state <- ifelse(grepl("^S?[0-9]{2,4}[A-Z]{2}[0-9]", s$upedonid),
                  sub("^S?[0-9]{2,4}([A-Z]{2})[0-9].*$", "\\1", s$upedonid), NA)
s$lat <- ifelse(is.na(s$latitude_std_decimal_degrees), s$latitude_decimal_degrees, s$latitude_std_decimal_degrees)
s$lon <- ifelse(is.na(s$longitude_std_decimal_degrees), s$longitude_decimal_degrees, s$longitude_std_decimal_degrees)
s <- s[s$state %in% c("CA", "OR", "WA") & !is.na(s$lat) & !is.na(s$lon) &
         s$lon > -125 & s$lon < -116 & s$lat > 32 & s$lat < 49.1, ]
counts["pacific_with_coordinates"] <- nrow(s)
first <- function(...) {
  x <- list(...)
  out <- x[[1]]
  for (y in x[-1]) out[is.na(out) | out == ""] <- y[is.na(out) | out == ""]
  out
}
s$order <- tolower(first(s$SSL_taxorder, s$corr_taxorder, s$samp_taxorder))
s$subgroup <- tolower(first(s$SSL_taxsubgrp, s$corr_taxsubgrp, s$samp_taxsubgrp))
# volcanic-ash soils (allophane holds carbon and disperses poorly, so their
# clay is underestimated), organic and permafrost soils are outside the model
s <- s[!(s$order %in% c("andisols", "histosols", "gelisols")) & !grepl("andic", s$subgroup), ]
counts["mineral_non_andic"] <- nrow(s)

# ---- horizons ---------------------------------------------------------------
h <- h[h$pedon_key %in% s$pedon_key & !is.na(h$hzn_top) & !is.na(h$hzn_bot) & h$hzn_bot > h$hzn_top, ]
h$oc <- h$estimated_organic_carbon
wb <- h$organic_carbon_walkley_black
h$oc[is.na(h$oc)] <- wb[is.na(h$oc)]
desg <- toupper(gsub("^[0-9]+", "", ifelse(is.na(h$hzn_desgn), "", h$hzn_desgn)))
h$master <- ifelse(!is.na(h$hzn_master) & h$hzn_master != "", toupper(h$hzn_master), substr(desg, 1, 1))
h$organic <- h$master == "O" | (!is.na(h$oc) & h$oc > 20)
h$rock <- h$master %in% c("R", "CR", "M") | grepl("^(CR|R)", desg)
h <- h[order(h$pedon_key, h$hzn_top), ]
# organic horizons on top are litter, not the mineral soil the model starts
# from: depths are taken from the top of the mineral soil
offset <- tapply(seq_len(nrow(h)), h$pedon_key, function(i) {
  top <- 0
  for (j in i) if (h$organic[j] && h$hzn_top[j] <= top + 1) top <- h$hzn_bot[j] else break
  top
})
h$top <- h$hzn_top - as.numeric(offset[as.character(h$pedon_key)])
h$bottom <- h$hzn_bot - as.numeric(offset[as.character(h$pedon_key)])
h <- h[!h$organic & !h$rock & h$top >= 0 & !is.na(h$oc) & !is.na(h$clay_total) & h$top < 200, ]
h$bottom <- pmin(h$bottom, 200)
per <- data.frame(pedon_key = as.integer(names(tapply(h$top, h$pedon_key, min))),
                  n = as.integer(tapply(h$top, h$pedon_key, length)),
                  top = as.numeric(tapply(h$top, h$pedon_key, min)),
                  bottom = as.numeric(tapply(h$bottom, h$pedon_key, max)))
keep <- per$pedon_key[per$n >= 4 & per$top <= 10 & per$bottom >= 100]
s <- s[s$pedon_key %in% keep, ]
h <- h[h$pedon_key %in% keep, ]
counts["four_horizons_to_1m"] <- nrow(s)

# ---- soil-forming factors ---------------------------------------------------
wc_dir <- "dev/output/worldclim/climate/wc2.1_10m"
wc <- function(v) terra::extract(terra::rast(file.path(wc_dir, sprintf("wc2.1_10m_%s.tif", v))),
                                 cbind(s$lon, s$lat))[, 1]
s$mat <- wc("bio_1")
s$map <- wc("bio_12")
s$prec_seasonality <- wc("bio_15")
s$elev_wc <- wc("elev")
s <- s[!is.na(s$mat) & !is.na(s$map), ]
m <- morph[match(s$peiid, morph$peiid), ]
s$landform <- tolower(m$landform_string)
s$pmkind <- m$pmkind
s$drainage <- m$drainagecl
s$hillslope_position <- m$hillslopeprof
s$elevation <- ifelse(is.na(m$elev) | m$elev < -100 | m$elev > 5000, s$elev_wc, m$elev)
# some are recorded in feet (section 31 of design/m5-regional-results.md): more
# than 600 m above the WorldClim cell, and at less than half the distance when
# read as feet; not the metres that are a round number of feet, converted
# already
whole <- s$elevation %% 1 != 0 & abs(s$elevation / 0.3048 - round(s$elevation / 0.3048, -1)) < 0.2
feet <- !is.na(s$elev_wc) & s$elevation - s$elev_wc > 600 & !whole &
  abs(s$elevation * 0.3048 - s$elev_wc) < abs(s$elevation - s$elev_wc) / 2
s$elevation[feet] <- s$elevation[feet] * 0.3048
s$slope <- ifelse(is.na(m$slope) | m$slope > 150, NA, m$slope)
counts["with_climate"] <- nrow(s)

# parent material, from the first kind recorded
pm <- tolower(sub(" *&.*$", "", s$pmkind))
s$pm_group <- ifelse(is.na(pm), "unknown",
  ifelse(grepl("till|moraine|drift", pm), "glacial",
  ifelse(grepl("loess|eolian|aeolian", pm), "eolian",
  # "ash" as a word: the pattern alone also took outwash (fixed 2026-12-17)
  ifelse(grepl("\\bash\\b|pumice|tephra|cinder|lahar|volcanic", pm), "volcanic",
  ifelse(grepl("residuum|colluvium|slope alluvium|saprolite|pedisediment|mass movement|landslide|creep", pm), "residual",
  ifelse(grepl("alluvium|lacustrine|marine|outwash|estuarine|deltaic|fluvi|beach|lagoon", pm), "alluvial", "unknown"))))))

# relative-age prior from the landform (median age, yr; sd of log age), and
# from the parent material where no landform is recorded
lf <- s$landform
lf_group <- ifelse(is.na(lf), NA_character_,
  ifelse(grepl("fan remnant|ballena", lf), "fan remnant",
  ifelse(grepl("marine terrace|wave-cut", lf), "marine terrace",
  ifelse(grepl("moraine|till plain|drumlin|kame|esker|outwash plain|outwash terrace|cirque|glacial", lf), "glacial",
  ifelse(grepl("flood plain|flood-plain|alluvial flat|channel|levee|delta|tidal|marsh|swamp|meander|drainageway|valley floor|playa|basin floor|bar$", lf), "flood plain",
  ifelse(grepl("alluvial fan|fan apron|fan skirt|fan collar|bajada|alluvial plain|alluvial cone", lf), "alluvial fan",
  ifelse(grepl("terrace|bench|strath", lf), "terrace",
  ifelse(grepl("lake plain|lacustrine", lf), "lake plain",
  ifelse(grepl("dune|sand sheet|eolian", lf), "dune",
  ifelse(grepl("plateau|mesa|tableland|pediment|erosion remnant", lf), "plateau",
  ifelse(grepl("hill|ridge|mountain|slope|interfluve|escarpment|canyon|knob|spur|saddle|cuesta|hogback|upland|summit|shoulder|nose|head", lf),
         "hillslope", "other")))))))))))
AGE_PRIOR <- data.frame(
  group = c("flood plain", "alluvial fan", "dune", "lake plain", "glacial", "hillslope", "terrace",
            "fan remnant", "marine terrace", "plateau", "other",
            "pm: alluvial", "pm: residual", "pm: eolian", "pm: glacial", "pm: volcanic", "pm: unknown"),
  median = c(2e3, 1e4, 5e3, 1.2e4, 1.5e4, 2e4, 5e4, 1e5, 1.2e5, 2e5, 2e4,
             1e4, 2e4, 1e4, 1.5e4, 1e4, 2e4),
  sd_log = c(1, 1.2, 1.2, 1, 0.8, 1.5, 1.2, 1, 1, 1.5, 1.8,
             1.5, 1.5, 1.2, 0.8, 1.5, 1.8))
s$age_group <- ifelse(is.na(lf_group), paste0("pm: ", s$pm_group), lf_group)
ap <- AGE_PRIOR[match(s$age_group, AGE_PRIOR$group), ]
s$age_prior <- ap$median
s$age_sd_log <- ap$sd_log

DRAINAGE <- c("Excessively drained" = 1, "Somewhat excessively drained" = 2, "Well drained" = 3,
              "Moderately well drained" = 4, "Somewhat poorly drained" = 5, "Poorly drained" = 6,
              "Very poorly drained" = 7)
s <- s[is.na(s$drainage) | s$drainage %in% names(DRAINAGE), ]
s$drainage_class <- unname(ifelse(is.na(s$drainage), 3, DRAINAGE[s$drainage]))
# slope where not recorded: the median of the landform group
med <- tapply(s$slope, s$age_group, stats::median, na.rm = TRUE)
s$slope_filled <- is.na(s$slope)
s$slope[is.na(s$slope)] <- med[s$age_group[is.na(s$slope)]]
s$slope[is.na(s$slope)] <- stats::median(s$slope, na.rm = TRUE)
counts["drainage_class_known"] <- nrow(s)

# ---- harmonised horizons ----------------------------------------------------
h <- h[h$pedon_key %in% s$pedon_key, ]
h$coarse_vol <- h$volume_pct_gt_2_mm_thirdbar_ws
hz <- pg_harmonize(h, profile = "pedon_key", oc = "oc", clay = "clay_total", bd = "bulk_density_third_bar",
                   coarse = "coarse_vol")
hz <- hz[!is.na(hz$soc) & hz$soc > 0 & !is.na(hz$clay) & hz$clay > 0, ]
s <- s[s$pedon_key %in% hz$pedon_key, ]
counts["with_soc_and_clay"] <- nrow(s)
s <- s[order(s$pedon_key), ]
hz$profile <- match(hz$pedon_key, s$pedon_key)
hz <- hz[order(hz$profile, hz$top), ]
# parent material: clay of the deepest horizon of each pedon
s$clay0 <- vapply(split(hz, hz$profile), function(x) x$clay[which.max(x$top)], numeric(1))

# ---- spatial blocks: 1-degree cells, five folds ------------------------------
s$block <- paste(floor(s$lat), floor(s$lon))
blocks <- sort(unique(s$block))
fold_of <- stats::setNames(sample(rep_len(1:5, length(blocks))), blocks)
s$fold <- unname(fold_of[s$block])

pedons <- s[, c("pedon_key", "peiid", "upedonid", "state", "lat", "lon", "order", "subgroup", "mat", "map",
                "prec_seasonality", "elevation", "slope", "slope_filled", "drainage", "drainage_class",
                "hillslope_position", "landform", "pmkind", "pm_group", "age_group", "age_prior", "age_sd_log",
                "clay0", "block", "fold")]
obs <- hz[, c("profile", "top", "bottom", "soc", "clay", "hzn_desgn", "oc", "clay_total", "bd_used", "bd_filled")]
saveRDS(list(pedons = pedons, obs = obs, age_prior = AGE_PRIOR, counts = counts,
             source = "labtaxa 0.0.4, KSSL snapshot release 2026.07; WorldClim 2.1 10 arc-minutes"),
        Sys.getenv("PG_DATA", "dev/output/m5r_data.rds"))
print(counts)
print(table(pedons$state))
print(table(pedons$age_group))
print(table(pedons$pm_group))
print(table(pedons$fold))
message("horizons: ", nrow(obs))
