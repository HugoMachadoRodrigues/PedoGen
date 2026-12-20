# Atmospheric Delta-14C for pg_atm14c(): R/sysdata.rda (.atm14c).
#
# Source: the International Soil Radiocarbon Database repository
# (github.com/International-Soil-Radiocarbon-Database/ISRaD, branch main,
# Rpkg/data), downloaded into dev/output/israd/:
# - Graven_2017.rda: Graven et al. (2017, Geosci. Model Dev. 10, 4405-4417),
#   annual Delta-14C of CO2, 1850.5-2015.5, north of 30 N, tropics, south
#   of 30 S;
# - future14C.rda: Sierra (2018, Radiocarbon 60, 1055-1066), projected
#   Delta-14C, 2020-2025, northern and southern hemispheres (the tropics
#   here as their mean).
# Usage: Rscript data-raw/atm14c.R
e <- new.env()
load("dev/output/israd/Graven_2017.rda", envir = e)
load("dev/output/israd/future14C.rda", envir = e)
g <- e$Graven_2017
f <- e$future14C
.atm14c <- rbind(
  data.frame(year = g$Date, NH = g$NHc14, tropics = g$Tropicsc14, SH = g$SHc14),
  data.frame(year = f$Year.AD + 0.5, NH = f$NH14C, tropics = (f$NH14C + f$SH14C) / 2, SH = f$SH14C)
)
stopifnot(!is.unsorted(.atm14c$year), !anyNA(.atm14c))
save(.atm14c, file = "R/sysdata.rda", compress = "xz")
