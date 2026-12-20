# The seasonal water table of the soil survey for the KSSL pedons of M5
# regional: for each pedon, the depth of free water in each month of the
# year, for the capillary salts of the `_chemwt` variant (dev/m5r_run.R;
# design.md 6.3 item 11).
#
# Source: SSURGO through Soil Data Access (USDA-NRCS,
# sdmdataaccess.sc.egov.usda.gov), queried once into dev/output/ssurgo/
# (about 1 MB):
# - the map unit under each pedon (SDA_Get_Mukey_from_intersection_with_WktWgs84);
# - its components (name, share, drainage class);
# - their monthly soil moisture (comonth, cosoilmoist): the layers flagged
#   "Wet" hold free water, the seasonal water table of the soil;
# - the map-unit aggregates wtdepannmin and wtdepaprjunmin (muaggatt), for
#   comparison.
#
# Each pedon takes the component of its map unit with the name of its
# series (labtaxa morphology, `taxonname`), else the largest component.
# The depth of the water table in a month is the top of the shallowest wet
# layer; a month with no wet layer takes the depth of the aquifer
# (dev/m5r_groundwater.R: wells, else Fan et al. 2017), at least 2 m, the
# depth the survey describes. A component with no monthly moisture keeps
# the aquifer depth all year: the survey records the moisture months only
# where a water table comes within 2 m (for 1112 of the 1166 pedons whose
# component has none, the map-unit aggregate wtdepannmin is missing or
# deeper than 2 m as well).
# Writes dev/output/m5r_seasonal_wt.rds.
# Usage: Rscript dev/m5r_seasonal_wt.R
dir <- "dev/output/ssurgo"
dir.create(dir, showWarnings = FALSE, recursive = TRUE)

d <- readRDS("dev/output/m5r_data.rds")
p <- d$pedons
gw <- readRDS("dev/output/m5r_groundwater.rds")
p$wt_aquifer <- gw$wt[match(p$pedon_key, gw$pedon_key)]
morph <- aqp::site(labtaxa::load_labmorph())
p$series <- toupper(trimws(morph$taxonname[match(p$peiid, morph$peiid)]))

cached <- function(file, query) {
  file <- file.path(dir, file)
  if (!file.exists(file)) {
    message("querying ", basename(file))
    utils::write.csv(query(), file, row.names = FALSE)
  }
  utils::read.csv(file, stringsAsFactors = FALSE)
}
sda <- function(sql) {
  out <- soilDB::SDA_query(sql)
  if (inherits(out, "try-error") || is.null(out)) stop("Soil Data Access failed:\n", sql)
  out
}
chunks <- function(x, n) split(x, ceiling(seq_along(x) / n))
inlist <- function(x) paste0("(", paste0("'", x, "'", collapse = ","), ")")

# ---- map unit under each pedon ----------------------------------------------
mu <- cached("pedon_mukey.csv", function() {
  do.call(rbind, lapply(chunks(seq_len(nrow(p)), 40), function(i) {
    sql <- paste(sprintf("SELECT %d AS pedon_key, mukey FROM SDA_Get_Mukey_from_intersection_with_WktWgs84('point(%.6f %.6f)')",
                         as.integer(p$pedon_key[i]), p$lon[i], p$lat[i]), collapse = " UNION ALL ")
    Sys.sleep(0.2)
    sda(sql)
  }))
})
mu <- mu[!duplicated(mu$pedon_key), ]
mukeys <- unique(mu$mukey)

comp <- cached("component.csv", function() {
  do.call(rbind, lapply(chunks(mukeys, 300), function(k) {
    sda(paste("SELECT mukey, cokey, compname, comppct_r, majcompflag, drainagecl FROM component WHERE mukey IN", inlist(k)))
  }))
})
moist <- cached("cosoilmoist.csv", function() {
  do.call(rbind, lapply(chunks(unique(comp$cokey), 300), function(k) {
    sda(paste("SELECT cm.cokey, cm.month, sm.soimoistdept_r, sm.soimoistdepb_r, sm.soimoiststat",
              "FROM comonth cm INNER JOIN cosoilmoist sm ON sm.comonthkey = cm.comonthkey",
              "WHERE cm.cokey IN", inlist(k)))
  }))
})
agg <- cached("muaggatt.csv", function() {
  do.call(rbind, lapply(chunks(mukeys, 300), function(k) {
    sda(paste("SELECT mukey, wtdepannmin, wtdepaprjunmin, drclassdcd FROM muaggatt WHERE mukey IN", inlist(k)))
  }))
})

# ---- the component of each pedon ---------------------------------------------
base_name <- function(x) toupper(trimws(sub("(?i)\\s+(variant|taxadjunct|family).*$", "", x, perl = TRUE)))
comp$name <- base_name(comp$compname)
p$mukey <- mu$mukey[match(p$pedon_key, mu$pedon_key)]
pick <- vapply(seq_len(nrow(p)), function(k) {
  cc <- comp[!is.na(p$mukey[k]) & comp$mukey == p$mukey[k], ]
  if (!nrow(cc)) return(NA_character_)
  same <- which(cc$name == base_name(p$series[k]))
  if (length(same)) return(as.character(cc$cokey[same[which.max(cc$comppct_r[same])]]))
  as.character(cc$cokey[which.max(cc$comppct_r)])
}, "")
p$cokey <- pick
p$component <- comp$compname[match(p$cokey, comp$cokey)]
p$component_match <- (comp$name[match(p$cokey, comp$cokey)] == base_name(p$series)) %in% TRUE

# ---- monthly depth of free water ---------------------------------------------
MONTHS <- c("January", "February", "March", "April", "May", "June", "July",
            "August", "September", "October", "November", "December")
moist$wet <- moist$soimoiststat == "Wet"
described <- unique(as.character(moist$cokey))
wet <- moist[moist$wet & is.finite(moist$soimoistdept_r), ]
wet_top <- tapply(wet$soimoistdept_r / 100, list(as.character(wet$cokey), wet$month), min)
dry <- pmax(ifelse(is.na(p$wt_aquifer), 2, p$wt_aquifer), 2)
wt_months <- t(vapply(seq_len(nrow(p)), function(k) {
  out <- rep(dry[k], 12)
  ck <- p$cokey[k]
  if (!is.na(ck) && ck %in% rownames(wet_top)) {
    v <- wet_top[ck, ]
    v <- v[match(MONTHS, names(v))]
    out[is.finite(v)] <- pmin(v[is.finite(v)], dry[k])
  }
  out
}, numeric(12)))
colnames(wt_months) <- substr(MONTHS, 1, 3)
p$wt_source <- ifelse(is.na(p$cokey), "no map unit",
               ifelse(!p$cokey %in% described, "no monthly moisture",
               ifelse(p$cokey %in% rownames(wet_top), "wet months", "no wet month")))
p$wet_months <- rowSums(wt_months < dry - 1e-9)
p$wt_min <- apply(wt_months, 1, min)
p$wtdepannmin <- agg$wtdepannmin[match(p$mukey, agg$mukey)] / 100

out <- p[, c("pedon_key", "drainage_class", "series", "mukey", "cokey", "component",
             "component_match", "wt_source", "wet_months", "wt_min", "wt_aquifer", "wtdepannmin")]
out$wt_months <- wt_months
saveRDS(out, "dev/output/m5r_seasonal_wt.rds")

cat("pedons:", nrow(out), " with a map unit:", sum(!is.na(out$mukey)),
    " component of the same series:", sum(out$component_match), "\n")
print(table(out$wt_source))
cat("wet months by drainage class (median, share with any):\n")
print(do.call(rbind, lapply(split(out, out$drainage_class), function(x)
  data.frame(n = nrow(x), wet_months = stats::median(x$wet_months), any = round(mean(x$wet_months > 0), 2),
             wt_min = round(stats::median(x$wt_min), 2)))))
