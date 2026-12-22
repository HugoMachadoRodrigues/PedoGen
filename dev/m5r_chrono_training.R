# The USGS chronosequences as training profiles of the regional fits, and the
# ISRaD radiocarbon profiles that are the same soils (design.md, section 6.3
# item 17; variants `_cm14xs` and `_cm14xt` of dev/m5r_run.R).
#
# The dated ISRaD profiles of the region include soils of two of the four
# chronosequences that test the time: the eleven profiles of Lawrence_2015
# are the pits of the Cowlitz River chronosequence, and those of Harden_1987
# and Baisden (2002, 2007) lie on the terraces of the Merced one. A fit that
# is tested on a chronosequence must leave them out too:
# - `chrono`: the chronosequence whose soils a radiocarbon profile belongs to
#   (within 10 km of one of its profiles), else NA;
# - `drop`: the four profiles of Baisden_2002 that repeat, without a date,
#   the samples of Baisden_2007;
# - the two other profiles of Baisden_2002 get the date of their terrace
#   from Baisden_2007 (they had the prior of alluvium, 10 kyr).
#
# A pit in both sources enters once: its carbon and clay come from the source
# with more values of them (ISRaD on a tie), its Delta-14C from ISRaD. The
# soil-forming factors and the depth (200 cm) are those of the time test
# (chrono_pedons() in dev/m5r_common.R).
# Writes dev/output/m5r_chrono_training.rds: radiocarbon (pedons, obs) with
# the columns above, pedons and obs (the chronosequence profiles), and pits
# (those in both sources).
# Usage (after dev/m5r_radiocarbon.R): Rscript dev/m5r_chrono_training.R
devtools::load_all(quiet = TRUE)
source("dev/m5r_common.R")
source("dev/m4_prepare.R")
d <- readRDS("dev/output/m5r_data.rds")
RC <- readRDS("dev/output/m5r_radiocarbon.rds")

# ---- the chronosequences ---------------------------------------------------
peds <- list()
obs <- list()
n <- 0
for (s in names(CHRONO_FOLD)) {
  ch <- prepare_chrono(s, max_depth = 200)
  p <- chrono_pedons(ch, d)
  p$lat <- ch$profiles$lat
  p$lon <- ch$profiles$lon
  p$age_prior <- ch$ages
  p$age_sd_log <- ch$age_sd
  p$chrono <- s
  p$profile_id <- ch$profiles$profile_id
  o <- ch$obs[, c("profile", "top", "bottom", "soc", "clay")]
  o$profile <- o$profile + n
  n <- n + nrow(p)
  peds[[s]] <- p
  obs[[s]] <- o
}
peds <- do.call(rbind, peds)
obs <- do.call(rbind, obs)
rownames(peds) <- rownames(obs) <- NULL
peds$pedon_key <- -1000 - seq_len(nrow(peds)) # neither KSSL nor ISRaD
# the fold whose fits leave the chronosequence out: that of the KSSL pedons
# around it
km <- function(lat, lon, p) 111.2 * sqrt((p$lat - lat)^2 + ((p$lon - lon) * cos(lat * pi / 180))^2)
for (j in which(is.finite(peds$lat))) {
  k <- d$pedons$fold[which.min(km(peds$lat[j], peds$lon[j], d$pedons))]
  stopifnot(k == CHRONO_FOLD[[peds$chrono[j]]])
}

# ---- the radiocarbon profiles on the same soils -----------------------------
rp <- RC$pedons
rp$chrono <- vapply(seq_len(nrow(rp)), function(i) {
  k <- km(rp$lat[i], rp$lon[i], peds)
  if (min(k, na.rm = TRUE) < 10) peds$chrono[which.min(k)] else NA_character_
}, "")
rp$drop <- FALSE
for (i in which(rp$entry == "Baisden_2002")) {
  twin <- which(rp$entry == "Baisden_2007" & tolower(rp$site) == tolower(rp$site[i]))
  rp$age_prior[i] <- rp$age_prior[twin[1]]
  rp$age_sd_log[i] <- rp$age_sd_log[twin[1]]
  rp$dated[i] <- TRUE
  v <- stats::na.omit(RC$obs$soc[RC$obs$profile == i])
  # all its carbon among that of one twin (the two entries round differently)
  rp$drop[i] <- any(vapply(twin, function(j) {
    w <- RC$obs$soc[RC$obs$profile == j]
    all(vapply(v, function(x) any(abs(w - x) < 1e-3 * x, na.rm = TRUE), NA))
  }, NA))
}

stopifnot(sum(rp$drop) == 4)

# ---- pits in both sources ---------------------------------------------------
pit <- ifelse(rp$entry == "Lawrence_2015",
              paste0("Cowlitz River|Cowlitz|", sub("^CW0?([0-9]+)_1979$", "CW\\1_1978", rp$profile)),
              ifelse(rp$entry == "Harden_1987", paste0("Merced|Merced|", sub("-2$", "", rp$profile)), NA))
pits <- data.frame(radiocarbon = seq_len(nrow(rp)), chrono = match(pit, peds$profile_id))
pits <- pits[!is.na(pits$chrono), ]
stopifnot(sum(rp$entry[pits$radiocarbon] == "Lawrence_2015") == 11,
          rp$age_prior[pits$radiocarbon] == peds$age_prior[pits$chrono])
ro <- RC$obs
values <- function(o, j) sum(is.finite(o$soc) & o$soc > 0 & o$profile == j) + sum(is.finite(o$clay) & o$clay > 0 & o$profile == j)
pits$from <- ifelse(mapply(function(i, j) values(obs, j) > values(ro, i), pits$radiocarbon, pits$chrono), "usgs", "israd")
obs$twice <- obs$profile %in% pits$chrono[pits$from == "israd"]
ro$twice <- ro$profile %in% pits$radiocarbon[pits$from == "usgs"]

saveRDS(list(radiocarbon = list(pedons = rp, obs = ro), pedons = peds, obs = obs, pits = pits),
        "dev/output/m5r_chrono_training.rds")
cat("Chronosequence profiles and their horizons with carbon and clay (entering the training set once):\n")
use <- obs[!obs$twice, ]
print(data.frame(chrono = names(CHRONO_FOLD), fold = unname(CHRONO_FOLD),
                 profiles = as.numeric(table(factor(peds$chrono, names(CHRONO_FOLD)))),
                 entering = vapply(names(CHRONO_FOLD), function(s) length(unique(use$profile[peds$chrono[use$profile] == s])), 0),
                 soc = vapply(names(CHRONO_FOLD), function(s) sum(is.finite(use$soc[peds$chrono[use$profile] == s])), 0),
                 clay = vapply(names(CHRONO_FOLD), function(s) sum(is.finite(use$clay[peds$chrono[use$profile] == s])), 0)),
      row.names = FALSE)
cat("Radiocarbon profiles on their soils:\n")
print(table(rp$chrono, ifelse(rp$drop, "repeated", "kept")))
print(cbind(pits, profile = peds$profile_id[pits$chrono]), row.names = FALSE)
