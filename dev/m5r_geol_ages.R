# Age bounds of the KSSL pedons from the geologic map (2026-12-17).
# The age prior of each pedon (dev/m5r_prepare.R) comes from its landform or
# parent material. Where the pedon lies on a Quaternary deposit of the
# USGS integrated geologic map of the western states (Ludington et al.
# 2007, Open-File Report 2005-1305, version 1.3), the age range of the unit
# bounds the age of the soil formed on it: the log-normal prior is
# truncated to that range and replaced by the log-normal with the same mean
# and sd of log age. Units older than the Quaternary (bedrock, Tertiary
# sediments) leave the prior as it is: the soil on them is younger than the
# rock by an unknown amount.
# Data (dev/README.md): the polygons (<state>geol_dd.zip) and the tables
# (<state>csv.zip) for CA, OR and WA from pubs.usgs.gov/of/2005/1305/data/,
# unpacked in dev/output/usgs_geol/.
# Usage (from the package root, after dev/m5r_prepare.R):
#   Rscript dev/m5r_geol_ages.R
# Writes dev/output/m5r_geol_ages.rds (one row per pedon of
# dev/output/m5r_data.rds) and prints how many priors change.
library(sf)
sf::sf_use_s2(FALSE)
d <- readRDS("dev/output/m5r_data.rds")
dir <- "dev/output/usgs_geol"
pts <- sf::st_as_sf(d$pedons, coords = c("lon", "lat"), crs = 4326)
QUATERNARY_MA <- 2.6
units <- do.call(rbind, lapply(c("CA", "OR", "WA"), function(s) {
  g <- sf::st_read(file.path(dir, paste0(s, "geol_dd"), paste0(tolower(s), "geol_poly_dd.shp")), quiet = TRUE)
  g <- sf::st_transform(g, 4326)
  a <- utils::read.csv(file.path(dir, paste0(s, "csv"), paste0(s, "age.csv")))
  j <- suppressMessages(sf::st_join(pts[pts$state == s, ], g["UNIT_LINK"], left = TRUE))
  j <- j[!duplicated(j$pedon_key), ]
  data.frame(pedon_key = j$pedon_key, unit = j$UNIT_LINK,
             min_ma = a$MIN_MA[match(j$UNIT_LINK, a$UNIT_LINK)],
             max_ma = a$MAX_MA[match(j$UNIT_LINK, a$UNIT_LINK)])
}))
units <- units[match(d$pedons$pedon_key, units$pedon_key), ]

# log-normal (mu, s) truncated to log ages [lo, hi]: mean and sd of log age
truncate_lognormal <- function(mu, s, lo, hi) {
  a <- (lo - mu) / s
  b <- (hi - mu) / s
  z <- pmax(stats::pnorm(b) - stats::pnorm(a), 1e-12)
  da <- ifelse(is.finite(a), stats::dnorm(a), 0)
  db <- ifelse(is.finite(b), stats::dnorm(b), 0)
  aa <- ifelse(is.finite(a), a * da, 0)
  bb <- ifelse(is.finite(b), b * db, 0)
  m <- mu + s * (da - db) / z
  v <- s^2 * (1 + (aa - bb) / z - ((da - db) / z)^2)
  list(mean = m, sd = sqrt(pmax(v, 1e-6)))
}
# a pedon that falls in a water polygon (small location errors) keeps its prior
quat <- !is.na(units$max_ma) & units$max_ma <= QUATERNARY_MA & !grepl("water", units$unit)
lo <- ifelse(quat & units$min_ma > 0, log(units$min_ma * 1e6), -Inf)
hi <- ifelse(quat, log(units$max_ma * 1e6), Inf)
tr <- truncate_lognormal(log(d$pedons$age_prior), d$pedons$age_sd_log, lo, hi)
out <- data.frame(pedon_key = d$pedons$pedon_key, units[, c("unit", "min_ma", "max_ma")],
                  quaternary = quat, age_prior = d$pedons$age_prior, age_sd_log = d$pedons$age_sd_log,
                  age_prior_geol = exp(tr$mean), age_sd_log_geol = tr$sd)
changed <- abs(log(out$age_prior_geol / out$age_prior)) > 0.05 | abs(out$age_sd_log_geol - out$age_sd_log) > 0.05
out$changed <- changed
cat("pedons", nrow(out), "; on Quaternary units", sum(quat), "; prior changed", sum(changed), "\n")
tab <- stats::aggregate(cbind(age_prior, age_prior_geol, age_sd_log, age_sd_log_geol) ~ unit,
                        out[changed, ], stats::median)
tab$pedons <- as.integer(table(out$unit[changed])[tab$unit])
print(utils::head(tab[order(-tab$pedons), ], 15), digits = 3, row.names = FALSE)
saveRDS(out, "dev/output/m5r_geol_ages.rds")
