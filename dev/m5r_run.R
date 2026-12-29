# M5 regional: rates learned from soil-forming factors on KSSL pedons of
# California, Oregon and Washington, with a latent soil age (design.md,
# section 6.3).
# Usage (from the package root, after dev/m5r_prepare.R):
#   Rscript dev/m5r_run.R <fold> <model>
#     fold:  1 to 5 (that spatial fold held out and predicted) or all
#     model: physics  one global rate set (climate only through the forcing)
#            linear   rates linear in the factors
#            network  rates from a one-hidden-layer network of the factors
#            flat     linear, with one uninformative age prior for all pedons
#            (all four with latent ages)
#            known    linear, ages fixed at the prior median (no latent age)
#            physics_known, network_known  the same for physics and network
#            any of these with the suffix _itot: the carbon input I_tot is
#            learned from the factors too (2026-12-16; global otherwise)
#            or _lam: the root e-folding depth lambda (the depth profile of
#            the carbon input) learned from the factors instead of shared
#            or _chem: base-cation leaching is simulated and the pH and base
#            saturation of the horizons are fitted too, with the leaching
#            concentration cb learned from the factors (2026-12-16,
#            dev/m5r_chem_prepare.R)
#            or _chemdep: _chem with the atmospheric deposition of bases
#            bdep of each pedon from its precipitation and distance to the
#            sea (pg_deposition(), as in M6; 2026-12-16)
#            or _chemfe: _chemdep with the iron oxides simulated and the
#            dithionite iron of the horizons fitted too, the iron yield yfe
#            learned from the factors and the inherited iron of each pedon
#            from its deepest horizon (2026-12-16)
#            or _chemph: _chemdep with the relation of pH to base saturation
#            (ph50, ph_slope) fitted on the region, one value for all
#            pedons (2026-12-16)
#            or _cz: the depth profile of carbon, with the share of the
#            input entering the surface as litter (f_lit) and the slowing of
#            decay with depth (kz) fitted on the region, one value for all
#            pedons (2026-12-16)
#            or _cl: mineral protection, the slow decay rate falling with
#            the clay of each layer (b_clay), fitted on the region
#            (2026-12-16)
#            or _chemna: _chemph with sodium and calcite simulated (the
#            sodium deposition from pg_deposition() too), the calcareous and
#            sodic horizons kept and their exchangeable sodium percentage
#            fitted (esp), the share of sodium in the weathered bases f_na
#            and its mobility s_na shared (2026-12-16)
#            or _chemnal: _chemna with f_na learned from the soil-forming
#            factors (drainage among them) instead of shared (2026-12-16)
#            or _czs: _cz started from f_lit = 0.3 and kz = 1 m-1 (from 0,
#            f_lit fell below its bound at once, where its gradient is
#            zero) (2026-12-17)
#            or _full: all the training pedons of the fold (instead of 600)
#            and 600 iterations (2026-12-17)
#            or _geo: the age priors truncated by the age range of the
#            Quaternary unit of the geologic map (dev/m5r_geol_ages.R)
#            (2026-12-17)
#            or _clf: the log of the initial clay among the factors, and
#            mineral protection (b_clay) learned from them for each pedon
#            (2026-12-17)
#            or _cd: a deep carbon pool of dissolved carbon sorbed below
#            (f_doc, lambda_doc, k_doc fitted on the region, one value each,
#            started from f_doc = 0.02) (2026-12-17)
#            or _dated: _geo with the cosmogenic ages of dated moraines on
#            the same glacial map unit (dev/m5r_dated_ages.R) (2026-12-17)
#            or _chemgw: _chemcap with measured groundwater: the water
#            table of the wells within 3 km (else Fan et al. 2017), the
#            groundwater cations c_gw and sodium share f_gw from the wells
#            within 10 km (else their regional median), all fixed; q_cap
#            and z_cap shared (dev/m5r_groundwater.R) (2026-12-17)
#            or _chemwt: _chemgw with the seasonal water table of the
#            soil survey: the depth of free water in each month (SSURGO
#            component months; the aquifer depth, at least 2 m, in the
#            months without) (dev/m5r_seasonal_wt.R) (2026-12-19)
#            or _cd14: _cd with the radiocarbon of the carbon (process
#            radiocarbon) and the Delta-14C of the ISRaD profiles of the
#            region added to the training set (dev/m5r_radiocarbon.R; their
#            soil ages where dated, else the parent-material prior; the
#            year of sampling for the bomb carbon) (2026-12-19)
#            or _cdz14: _cd14 with the decay of the fast and slow pools
#            slowed with depth, exp(-kz z), kz shared, started from 1.2
#            m-1, the value of the stocks alone (_czs) (2026-12-19)
#            or _ci14: _cd14 with carbon inherited from the parent
#            material: c_inh learned from the factors (started from 1 kg C
#            m-3), k_inh and f14_inh shared (2026-12-20)
#            or _ci14f: _ci14 with f14_inh learned from the factors too,
#            k_inh shared: the radiocarbon of the carbon brought in with
#            the sediment may differ with the parent material (2026-12-20)
#            or _ci14d: _ci14 with the deep pool kept at the values of the
#            _cd14 fit of the same fold and age model (f_doc, lambda_doc,
#            k_doc not fitted again; in _ci14 f_doc fell below 0, where it
#            has no gradient) (2026-12-20)
#            or _cj14: _ci14 with f_doc and c_inh on the log scale (the
#            package's scale since 2026-12-20; _ci14, fitted before, kept
#            them at 0 or above by a clamp): the deep pool and the
#            inherited carbon fitted together (2026-12-20)
#            or _cm14: _cj14 with the carbon held by the clay (f_min, q_min,
#            k_min shared, started from 0.1, 0.05 kg C kg-1 and 1e-5 yr-1):
#            the old carbon of old soils (2026-12-20)
#            or _cm14k: _cm14 with k_inh held at 1e-4 yr-1, its default:
#            in _cm14 with latent ages c_inh rose to tens of kg C m-3 and
#            decayed within about a thousand years, a start that the young
#            soils keep and the old ones lose (2026-12-20)
#            or _cm14x: _cm14 with sorption hysteresis (x_min shared,
#            started from 0.5): the carbon meeting occupied sites of the
#            clay is turned away instead of displacing what is held; the
#            stocks do not depend on it, only the radiocarbon (2026-12-21)
#            or _cm14h, _cm14xh: _cm14 and _cm14x with the ages of the
#            radiocarbon profiles held (the dated ones at their date, the
#            others at the median of their prior), the ages of the KSSL
#            pedons latent: the radiocarbon moves no age (2026-12-21)
#            or _cm14xs, _cm14xt: _cm14x tested in time without the soils
#            of the test (dev/m5r_chrono_training.R): folds 1, 3 and 4
#            leave out the radiocarbon profiles on the soils of the
#            chronosequences around their pedons (Cowlitz River and Honcut,
#            Merced, Ventura). _cm14xt adds the profiles of the other
#            chronosequences to the training set. The dated profiles
#            (radiocarbon and chronosequences) are held at their date, the
#            others and the KSSL pedons latent (2026-12-22)
#            or _cm14xsg, _cm14xtg: _cm14xs and _cm14xt with the latent ages
#            tied by the group that gave the prior (landform, else parent
#            material): one shift per group instead of one age per profile.
#            The held-out pedons are predicted at the shifted age of their
#            group; `pred_prior` keeps the prediction at the prior median
#            (2026-12-22)
#            or _cm14xtc, _cm14xtgc: _cm14xt and _cm14xtg with the clay of
#            the parent material of each pedon estimated with the rates
#            (fit_clay) instead of the clay of its own deepest horizon,
#            which in an old soil has gained clay (dev/sci_group_ages.R).
#            The chronosequences keep the clay of their youngest soil. A
#            held-out pedon starts from the clay that its deepest horizon,
#            the only one used, implies at its age (pg_parent_clay())
#            (2026-12-22)
#            or _cm14xtgu, _cm14xtgl: _cm14xtg trained on the KSSL pedons
#            whose silt-to-sand ratio changes least (u, uniform) or most (l,
#            layered) with depth, ranked within the group that gave the
#            prior so that the landforms stay in proportion; as many pedons
#            as in _cm14xtg, which draws them at random
#            (dev/sci_parent_texture.R) (2026-12-23)
#            or _cm14xtgr: _cm14xtg with the clay each KSSL pedon starts from
#            changing with depth as its silt-to-sand ratio (r) does: that of
#            its deepest horizon times exp(b (r - r_deep)), b the slope of
#            the log clay on r within the training pedons of the young
#            landforms (start_by_layer(), dev/sci_layered_parent.R). The
#            dated soils and the radiocarbon profiles keep one value
#            (2026-12-23)
#            or _cm14xtgrp: _cm14xtgr with the primary minerals held at
#            PRIMARY instead of estimated, about twice the estimates: the
#            pedons only tell their product with the weathering rate, and
#            the old dated soils ask for the larger stock
#            (dev/sci_clay_rates.R) (2026-12-24)
#            or _cm14xtgrpf: _cm14xtgrp with the filter of the moving clay
#            (phi) held at its default, 3 m-1, too: the pedons do not tell
#            it, and free it drains the old soils (2026-12-24)
#            or _cm14xtg2: _cm14xtg with fine and coarse clay (process
#            fine_clay): the fine clay moves at kd, the coarse clay at r_kd
#            times it, and the share of fine clay in the clay formed is
#            fi_new (both shared). The fine to total clay ratio of the KSSL
#            horizons (below 0.2 um, about a third of the pedons) is fitted
#            too, on the log odds; each pedon starts from the ratio of its
#            deepest horizon with one, else from the median of the training
#            pedons, as the dated soils and the radiocarbon profiles do
#            (after dev/sci_fine_clay.R data) (2026-12-26)
#            or _cm14xtgm: _cm14xtg with the dated marine terraces of Santa
#            Cruz and Mattole left out of folds 3 and 4, the folds of the
#            KSSL pedons around them (the other folds would be those of
#            _cm14xtg) (2026-12-28)
#            or _cm14xtgs: _cm14xtgm with a slow stock of primary minerals
#            (process slow_minerals), held: 650 kg m-3 and the rate of the
#            loss of sodium from the dated soils not left out by the fold
#            (after dev/sci_clay_ceiling.R minerals) (2026-12-28)
#            or _cm14xtgw: _cm14xtg with the grains counted (weatherable over
#            resistant) in the pedons of uniform sediment of the training
#            folds, as profiles of their own beside the training pedons, with
#            neither carbon nor clay: only their change within the pedon is
#            fitted, at a quarter of their spread, as the clay is
#            (after dev/sci_parent_minerals.R grains) (2026-12-29)
#            or _cm14xtgwh: _cm14xtgw with the grains at ten times that
#            weight, so that they hold (h) the weathering and the clay is
#            left to tell the stock of minerals (2026-12-29)
#            or _chemcap: _chemnal with salts brought up from the water
#            table (process capillary; the water table from the drainage
#            class, pg_drainage_water_table()), the groundwater salts c_gw
#            learned from the factors, z_cap and f_gw shared (2026-12-17)
# Writes dev/output/m5r_<fold>_<model>.rds.
args <- commandArgs(trailingOnly = TRUE)
fold <- args[1]
model <- args[2]
base_model <- sub("_(itot|chem|chemdep|chemfe|chemph|chemna|chemnal|chemcap|lam|cz|czs|cl|full|geo|clf|cd|cd14|cdz14|ci14|ci14f|ci14d|cj14|cm14|cm14k|cm14x|cm14h|cm14xh|cm14xs|cm14xt|cm14xsg|cm14xtg|cm14xtc|cm14xtgc|cm14xtgu|cm14xtgl|cm14xtgr|cm14xtgrp|cm14xtgrpf|cm14xtg2|cm14xtgm|cm14xtgs|cm14xtgw|cm14xtgwh|dated|chemgw|chemwt)$", "", model)
# with the clay of the parent material estimated, a fit is otherwise that
# of the name without the c
latent_clay <- grepl("_cm14xtg?c$", model)
kind <- if (latent_clay) sub("c$", "", model) else model
# the training pedons chosen by the change of their texture with depth
layering <- if (grepl("_cm14xtg[ul]$", kind)) sub("^.*(.)$", "\\1", kind) else ""
if (nzchar(layering)) kind <- sub("[ul]$", "", kind)
# the primary minerals held (kg m-3) instead of estimated from 300
PRIMARY <- 650
held_filter <- grepl("_cm14xtgrpf$", kind)
if (held_filter) kind <- sub("f$", "", kind)
held_primary <- grepl("_cm14xtgrp$", kind)
if (held_primary) kind <- sub("p$", "", kind)
# the slow stock of primary minerals, and the marine terraces left out
slow_minerals <- grepl("_cm14xtgs$", kind)
marine_out <- grepl("_cm14xtg[ms]$", kind)
if (marine_out) kind <- sub("[ms]$", "", kind)
# the grains counted, as a witness of the weathering
grains_hold <- grepl("_cm14xtgwh$", kind)
if (grains_hold) kind <- sub("h$", "", kind)
grains <- grepl("_cm14xtgw$", kind)
if (grains) kind <- sub("w$", "", kind)
# fine and coarse clay
two_clays <- grepl("_cm14xtg2$", kind)
if (two_clays) kind <- sub("2$", "", kind)
# the start of the clay by layer, from the silt-to-sand ratio
by_layer <- grepl("_cm14xtgr$", kind)
if (by_layer) kind <- sub("r$", "", kind)
chem <- grepl("_chem(dep|fe|ph|na|nal|cap|gw|wt)?$", kind)
dep <- grepl("_chem(dep|fe|ph|na|nal|cap|gw|wt)$", kind)
na <- grepl("_chem(na|nal|cap|gw|wt)$", kind)
nal <- grepl("_chem(nal|cap|gw|wt)$", kind)
cap <- grepl("_chem(cap|gw|wt)$", kind)
gw <- grepl("_chem(gw|wt)$", kind)
seasonal <- grepl("_chemwt$", kind)
fe <- grepl("_chemfe$", kind)
stopifnot(base_model %in% c("physics", "linear", "network", "flat", "known", "physics_known", "network_known"))
out_path <- file.path("dev/output", sprintf("m5r_%s_%s.rds", fold, model))
# several runners can share one job list: skip a run done or under way
lock <- paste0(out_path, ".lock")
if (file.exists(out_path) || file.exists(lock)) quit(save = "no")
file.create(lock)
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
source("dev/m5r_common.R")
if (grepl("_itot$", kind)) SETTINGS$learn <- c(SETTINGS$learn, "I_tot")
if (grepl("_lam$", kind)) {
  SETTINGS$learn <- c(SETTINGS$learn, "lambda")
  SETTINGS$shared <- setdiff(SETTINGS$shared, "lambda")
}
VARS <- c("soc", "clay")
PROCESSES <- c("carbon", "weathering", "illuviation", "bioturbation")
SIGMA <- SETTINGS$sigma
if (chem) {
  SETTINGS$learn <- c(SETTINGS$learn, "cb")
  VARS <- c(VARS, "bs", "ph")
  PROCESSES <- c("carbon", "weathering", "illuviation", "leaching", "bioturbation")
  # log scale: pH varies little in log units
  SIGMA <- list(soc = SETTINGS$sigma, clay = SETTINGS$sigma, bs = 0.3, ph = 0.03)
}
if (grepl("_czs?$", kind)) SETTINGS$shared <- c(SETTINGS$shared, "f_lit", "kz")
START <- if (grepl("_czs$", kind)) pg_params(B = 1L, f_lit = 0.3, kz = 1) else NULL
if (grepl("_c(d|d14|dz14|i14f?|j14|m14[kx]?([hst]|[st]g)?)$", kind)) {
  SETTINGS$shared <- c(SETTINGS$shared, "f_doc", "lambda_doc", "k_doc")
  START <- pg_params(B = 1L, f_doc = 0.02)
}
# carbon of the parent material, its amount from the factors (the parent
# material among them)
if (grepl("_c(i14[fd]?|j14|m14[kx]?([hst]|[st]g)?)$", kind)) {
  SETTINGS$learn <- c(SETTINGS$learn, "c_inh")
  SETTINGS$shared <- c(SETTINGS$shared, "k_inh", "f14_inh")
  if (grepl("f$", kind)) {
    SETTINGS$learn <- c(SETTINGS$learn, "f14_inh")
    SETTINGS$shared <- setdiff(SETTINGS$shared, "f14_inh")
  }
  START <- pg_params(B = 1L, f_doc = 0.02, c_inh = 1)
}
# the carbon held by the clay: a share of what the slow and deep pools
# decompose, up to the capacity of the clay, turning over in 100 kyr
if (grepl("_cm14[kx]?([hst]|[st]g)?$", kind)) {
  SETTINGS$shared <- c(SETTINGS$shared, "f_min", "q_min", "k_min")
  if (grepl("_cm14kh?$", kind)) SETTINGS$shared <- setdiff(SETTINGS$shared, "k_inh")
  # sorption hysteresis: the share of the carbon meeting occupied sites
  # that is turned away, identified by the radiocarbon alone
  hysteresis <- grepl("_cm14x([hst]|[st]g)?$", kind)
  if (hysteresis) SETTINGS$shared <- c(SETTINGS$shared, "x_min")
  START <- pg_params(B = 1L, f_doc = 0.02, c_inh = 1, f_min = 0.1, x_min = if (hysteresis) 0.5 else 0)
}
# the deep pool of _cd14, held fixed: the KSSL pedons, 10-20 kyr old, do
# not tell a pool that fills from one that drains
if (grepl("_ci14d$", kind)) {
  cd <- readRDS(file.path("dev/output", sprintf("m5r_%s_%s_cd14.rds", fold, base_model)))$fit$estimates
  SETTINGS$shared <- setdiff(SETTINGS$shared, c("f_doc", "lambda_doc", "k_doc"))
  START <- pg_params(B = 1L, f_doc = as.numeric(cd$f_doc[1]), lambda_doc = as.numeric(cd$lambda_doc[1]),
                     k_doc = as.numeric(cd$k_doc[1]), c_inh = 1)
}
# decay slowed with depth (kz), which radiocarbon may identify; kz is kept
# at 0 or above, with no gradient below 0, so the start is that of the
# stocks alone (_czs), well above 0
if (grepl("_cdz14$", kind)) {
  SETTINGS$shared <- c(SETTINGS$shared, "kz")
  START <- pg_params(B = 1L, f_doc = 0.02, kz = 1.2)
}
# radiocarbon: the ISRaD profiles join the training set; the pedons have no
# Delta-14C and no year of sampling (no bomb carbon)
cd14 <- grepl("_c(dz?14|i14[fd]?|j14|m14[kx]?([hst]|[st]g)?)$", kind)
if (cd14) {
  PROCESSES <- c(PROCESSES, "radiocarbon")
  VARS <- c(VARS, "d14c")
  SIGMA <- list(soc = SETTINGS$sigma, clay = SETTINGS$sigma, d14c = 0.1)
  RC <- readRDS("dev/output/m5r_radiocarbon.rds")
  RC$use <- rep(TRUE, nrow(RC$pedons))
  # the chronosequences and the radiocarbon profiles on their soils: those of
  # the held-out fold leave the training set
  dated_held <- grepl("_cm14x[st]g?$", kind)
  if (dated_held) {
    CT <- readRDS("dev/output/m5r_chrono_training.rds")
    RC <- CT$radiocarbon
    out_sites <- names(CHRONO_FOLD)[CHRONO_FOLD == suppressWarnings(as.integer(fold))]
    RC$use <- !RC$pedons$drop & !RC$pedons$chrono %in% out_sites
    if (marine_out) {
      marine <- marine_site(RC$pedons$lat, RC$pedons$lon)
      RC$use <- RC$use & !marine %in% names(MARINE_FOLD)[MARINE_FOLD == suppressWarnings(as.integer(fold))]
    }
  }
  forcing_of <- function(p) {
    pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), B = nrow(p),
               year = if (is.null(p$year)) 1850 else ifelse(is.na(p$year), 1850, p$year))
  }
}
if (grepl("_cl$", kind)) SETTINGS$shared <- c(SETTINGS$shared, "b_clay")
if (grepl("_clf$", kind)) SETTINGS$learn <- c(SETTINGS$learn, "b_clay")
covariates_of <- function(p) {
  x <- factors(p)
  if (grepl("_clf$", kind)) x$log_clay0 <- log(p$clay0)
  x
}
if (grepl("_chem(ph|na|nal|cap|gw|wt)$", kind)) SETTINGS$shared <- c(SETTINGS$shared, "ph50", "ph_slope")
if (na) {
  if (nal) {
    SETTINGS$learn <- c(SETTINGS$learn, "f_na")
    SETTINGS$shared <- c(SETTINGS$shared, "s_na")
  } else {
    SETTINGS$shared <- c(SETTINGS$shared, "f_na", "s_na")
  }
  VARS <- c(VARS, "esp")
  PROCESSES <- c("carbon", "weathering", "illuviation", "leaching", "carbonates", "sodium", "bioturbation")
  SIGMA$esp <- 0.5
}
if (cap && gw) {
  SETTINGS$shared <- c(SETTINGS$shared, "q_cap", "z_cap")
  GW <- readRDS("dev/output/m5r_groundwater.rds")
  if (seasonal) SW <- readRDS("dev/output/m5r_seasonal_wt.rds")
}
if (cap && !gw) {
  SETTINGS$learn <- c(SETTINGS$learn, "c_gw")
  SETTINGS$shared <- c(SETTINGS$shared, "z_cap", "f_gw")
}
if (cap) {
  PROCESSES <- c(PROCESSES, "capillary")
}
if (fe) {
  SETTINGS$learn <- c(SETTINGS$learn, "yfe")
  VARS <- c(VARS, "iron")
  PROCESSES <- c("carbon", "weathering", "iron_oxides", "illuviation", "leaching", "bioturbation")
  SIGMA$iron <- SETTINGS$sigma
}

if (two_clays) {
  SETTINGS$shared <- c(SETTINGS$shared, "fi_new", "r_kd")
  VARS <- c(VARS, "fine_clay_pct")
  PROCESSES <- c(PROCESSES, "fine_clay")
  SIGMA$fine_clay_pct <- SETTINGS$sigma
}

if (grains) {
  GR <- readRDS("dev/output/m5r_grains.rds")
  VARS <- c(VARS, "weatherable")
  # the clay has sigma 0.15 where its error is about 0.6: a quarter of it, as
  # for the grains, so that each counts in proportion to its own error
  SIGMA$weatherable <- GR$sd / 4 / if (grains_hold) sqrt(10) else 1
}

if (slow_minerals) {
  PROCESSES <- c(PROCESSES, "slow_minerals")
  r <- readRDS("dev/output/m5r_minerals.rds")$rate
  r <- r[r$span_kyr >= 200 & !r$site %in% out_sites, ]
  held <- pg_params(B = 1L, p_slow = 650, kw_slow = exp(mean(log(r$k))))
  START[c("p_slow", "kw_slow")] <- held[c("p_slow", "kw_slow")]
  message("slow minerals: 650 kg m-3 at ", format(as.numeric(held$kw_slow), digits = 3), " yr-1, the sodium of ", paste(r$site, collapse = " and "))
}

# deposition of bases per pedon (molc m-2 yr-1), or none; with fine and
# coarse clay, the share of fine clay each profile starts from
fixed_of <- function(p) {
  if (two_clays) {
    s <- fine0[match(p$pedon_key, d$pedons$pedon_key)]
    return(list(fi_par = ifelse(is.na(s), fine0_median, s)))
  }
  if (!dep) return(NULL)
  dp <- pg_deposition(p$map, p$coast_km)
  out <- if (na) list(bdep = dp$bdep, ndep = dp$ndep) else list(bdep = dp$bdep)
  if (gw) {
    g <- GW[match(p$pedon_key, GW$pedon_key), ]
    out$c_gw <- ifelse(is.na(g$c_gw), stats::median(GW$c_gw, na.rm = TRUE), g$c_gw)
    out$f_gw <- ifelse(is.na(g$f_gw), stats::median(GW$f_gw, na.rm = TRUE), g$f_gw)
  }
  out
}
# calcite needs the precipitation in the forcing
if (na) {
  forcing_of <- function(p) {
    pg_forcing(temp = p$mat, perc = pg_percolation(p$map, p$mat), prec = p$map / 1000, B = nrow(p),
               wt = if (seasonal) NULL
                    else if (gw) GW$wt[match(p$pedon_key, GW$pedon_key)]
                    else if (cap) pg_drainage_water_table(p$drainage_class),
               wt_months = if (seasonal) SW$wt_months[match(p$pedon_key, SW$pedon_key), , drop = FALSE])
  }
}

d <- readRDS("dev/output/m5r_data.rds")
if (grepl("_dated$", kind)) {
  dated <- readRDS("dev/output/m5r_dated_ages.rds")
  stopifnot(identical(dated$pedon_key, d$pedons$pedon_key))
  d$pedons$age_prior <- dated$age_prior_dated
  d$pedons$age_sd_log <- dated$age_sd_log_dated
}
if (grepl("_geo$", kind)) {
  geo <- readRDS("dev/output/m5r_geol_ages.rds")
  stopifnot(identical(geo$pedon_key, d$pedons$pedon_key))
  d$pedons$age_prior <- geo$age_prior_geol
  d$pedons$age_sd_log <- geo$age_sd_log_geol
}
# the sodium variant keeps the calcareous and sodic horizons
if (na) {
  d$obs$ph <- d$obs$ph_all
  d$obs$bs <- d$obs$bs_all
}
# inherited iron of each pedon: the dithionite iron of its deepest horizon
# with a value, else the median of these
iron0_all <- vapply(seq_len(nrow(d$pedons)), function(j) {
  x <- d$obs[d$obs$profile == j & !is.na(d$obs$iron), ]
  if (nrow(x)) x$iron[which.max(x$top)] else NA_real_
}, numeric(1))
iron0_all[is.na(iron0_all)] <- stats::median(iron0_all, na.rm = TRUE)
d$pedons$iron0 <- iron0_all
if (by_layer) {
  tex <- readRDS("dev/output/m5r_texture.rds")
  stopifnot(nrow(tex) == nrow(d$obs), all(tex$profile == d$obs$profile), all(tex$top == d$obs$top))
  d$obs$ratio <- log_silt_sand(tex$silt, tex$sand)
}
if (two_clays) {
  x <- readRDS("dev/output/m5r_fine_clay.rds")
  stopifnot(nrow(x) == nrow(d$obs), all(x$profile == d$obs$profile), all(x$top == d$obs$top))
  d$obs$fine_clay_pct <- fine_ratio(x)
  fine0 <- deepest_ratio(d)
}
pd <- d$pedons
train_i <- if (fold == "all") seq_len(nrow(pd)) else which(pd$fold != as.integer(fold))
set.seed(if (fold == "all") 99 else as.integer(fold))
if (grepl("_full$", kind)) {
  N_TRAIN <- Inf
  SETTINGS$iter <- 600L
}
train_i <- if (nzchar(layering)) {
  # position of each pedon within its group, from the most uniform (0) to
  # the most layered (1)
  position <- stats::ave(texture_change(d)[train_i], pd$age_group[train_i],
                         FUN = function(x) (rank(x, ties.method = "first") - 0.5) / length(x))
  sort(train_i[order(position, decreasing = layering == "l")[seq_len(N_TRAIN)]])
} else {
  sort(if (length(train_i) > N_TRAIN) sample(train_i, N_TRAIN) else train_i)
}
test_i <- if (fold == "all") integer(0) else which(pd$fold == as.integer(fold))
tr <- subset_pedons(d, train_i)
if (two_clays) fine0_median <- stats::median(fine0[train_i], na.rm = TRUE)
age_prior <- if (base_model == "flat") rep(FLAT_AGE, nrow(tr$pedons)) else tr$pedons$age_prior
age_sd <- if (base_model == "flat") rep(FLAT_SD, nrow(tr$pedons)) else tr$pedons$age_sd_log
if (cd14) {
  n0 <- nrow(tr$pedons)
  cols <- c("pedon_key", "lat", "lon", "mat", "map", "prec_seasonality", "elevation", "slope",
            "drainage_class", "pm_group", "age_group", "age_prior", "age_sd_log", "clay0")
  # an undated radiocarbon profile has the prior of its parent material
  RC$pedons$age_group <- paste0("pm: ", RC$pedons$pm_group)
  tr$pedons$year <- NA_real_
  tr$obs$d14c <- NA_real_
  if (grains) tr$obs$weatherable <- NA_real_
  # adds the profiles `use` of a source to the training set, numbered after
  # those already there
  join <- function(tr, pedons, obs, use) {
    obs <- obs[obs$profile %in% which(use), ]
    if (two_clays) obs$fine_clay_pct <- NA_real_
    if (grains && is.null(obs$weatherable)) obs$weatherable <- NA_real_
    obs$profile <- match(obs$profile, which(use)) + nrow(tr$pedons)
    list(pedons = rbind(tr$pedons[, c(cols, "year")], pedons[use, c(cols, "year")]),
         obs = rbind(tr$obs[, c("profile", "top", "bottom", VARS)], obs[, c("profile", "top", "bottom", VARS)]))
  }
  ro <- RC$obs
  if (grepl("_cm14xtg?$", kind)) ro$soc[ro$twice] <- ro$clay[ro$twice] <- NA # a pit in both sources enters once
  tr <- join(tr, RC$pedons, ro, RC$use)
  if (grepl("_cm14xtg?$", kind)) {
    CT$pedons$year <- NA_real_
    CT$pedons$age_group <- NA_character_ # dated, all held
    CT$obs$d14c <- NA_real_
    co <- CT$obs[!CT$obs$twice, ]
    tr <- join(tr, CT$pedons, co, seq_len(nrow(CT$pedons)) %in% co$profile & !CT$pedons$chrono %in% out_sites)
  }
  if (grains) {
    pg <- d$pedons
    pg$year <- NA_real_
    og <- GR$obs
    names(og)[names(og) == "i"] <- "profile"
    og$soc <- og$clay <- og$d14c <- NA_real_
    use <- seq_len(nrow(pg)) %in% og$profile & !pg$fold %in% suppressWarnings(as.integer(fold))
    message("grains of ", sum(use), " pedons, sigma ", format(SIGMA$weatherable, digits = 3))
    tr <- join(tr, pg, og, use)
  }
  age_prior <- tr$pedons$age_prior
  age_sd <- tr$pedons$age_sd_log
}
# latent ages: none with known ages; with _cm14h and _cm14xh only those of
# the KSSL pedons, the radiocarbon profiles held at their date or prior
fit_age <- !grepl("known", kind)
if (fit_age && grepl("_cm14[kx]?h$", kind)) fit_age <- seq_len(nrow(tr$pedons)) <= n0
if (fit_age[1] && cd14 && dated_held) {
  dated <- tr$pedons$pedon_key %in% c(RC$pedons$pedon_key[RC$pedons$dated], CT$pedons$pedon_key)
  fit_age <- !dated
}

# the clay the profiles start from: of their deepest horizon, or estimated
# around a value of the region except in the chronosequences and their pits
# among the radiocarbon profiles, which start from their youngest soil
start_clay <- tr$pedons$clay0
if (latent_clay) {
  known_start <- tr$pedons$pedon_key %in% CT$pedons$pedon_key
  pit <- match(tr$pedons$pedon_key, RC$pedons$pedon_key[CT$pits$radiocarbon])
  start_clay[!is.na(pit)] <- CT$pedons$clay0[CT$pits$chrono[pit[!is.na(pit)]]]
  known_start <- known_start | !is.na(pit)
  start_clay[!known_start] <- stats::median(tr$pedons$clay0[seq_len(n0)])
}

if (by_layer) {
  z <- subset_pedons(d, train_i)
  slope <- within_slope(z$obs[z$pedons$age_group[z$obs$profile] %in% YOUNG_LANDFORMS, ])$b
  message("slope of the log clay on the log silt-to-sand ratio: ", format(slope, digits = 3))
  start_clay <- matrix(start_clay, length(start_clay), GRID$n)
  start_clay[seq_len(n0), ] <- start_by_layer(z$pedons$clay0, z$obs, z$obs$ratio, slope)
}

tied <- grepl("_cm14x[st]g$", kind)
if (held_filter) SETTINGS$shared <- setdiff(SETTINGS$shared, "phi") # at the value of START

t0 <- Sys.time()
fit <- pg_fit_dpl(
  start = START,
  obs = tr$obs[, c("profile", "top", "bottom", VARS)], grid = GRID,
  age = age_prior, site = seq_len(nrow(tr$pedons)), covariates = covariates_of(tr$pedons),
  learn = SETTINGS$learn, shared = SETTINGS$shared,
  hidden = if (grepl("network", kind)) SETTINGS$hidden else 0L, climate = !grepl("physics", kind),
  initial = c(list(clay = start_clay, primary = if (held_primary) PRIMARY else 300), if (fe) list(iron = tr$pedons$iron0)),
  fit_initial = c("clay", if (!held_primary) "primary"),
  forcing = forcing_of(tr$pedons), steps = SETTINGS$steps, sigma = SIGMA, processes = PROCESSES,
  weight_sd = SETTINGS$weight_sd, iter = SETTINGS$iter, lr = SETTINGS$lr,
  fit_age = fit_age, age_sd = age_sd, age_group = if (tied) tr$pedons$age_group,
  fit_clay = if (latent_clay) !known_start else FALSE, clay_sd = 1, fixed = fixed_of(tr$pedons), verbose = TRUE
)
message(fold, " / ", model, ": fit ", format(Sys.time() - t0))
out <- list(fold = fold, model = model, settings = SETTINGS, fit = fit,
            train = tr$pedons$pedon_key, age_prior = age_prior)
if (by_layer) out$slope <- slope
if (two_clays) out$fi_par <- fine0_median
# with tied ages, the factor on the prior age of each group (1 for a group
# without a latent profile in training)
age_factor <- function(group) {
  if (!tied) return(1)
  f <- fit$age_factor[group]
  ifelse(is.na(f), 1, f)
}
# the clay a profile outside the training set starts from
parent_clay <- function(p, obs, age, fixed = NULL) {
  if (by_layer && !is.null(obs$ratio)) return(start_by_layer(p$clay0, obs, obs$ratio, slope))
  if (!latent_clay) return(p$clay0)
  pg_parent_clay(fit, deepest_clay(obs), GRID, age = age, covariates = covariates_of(p),
                 forcing = forcing_of(p), fixed = fixed)
}
if (length(test_i)) {
  te <- subset_pedons(d, test_i)
  # a new pedon has no observed age: it is predicted at the median of its
  # prior (the landform or parent-material group), times the factor of the
  # group with tied ages
  te_age <- if (base_model == "flat") rep(FLAT_AGE, nrow(te$pedons)) else te$pedons$age_prior
  predict_test <- function(age) {
    pg_predict_dpl(fit, te$obs, GRID, age = age, covariates = covariates_of(te$pedons),
                   initial_clay = parent_clay(te$pedons, te$obs, age, fixed_of(te$pedons)),
                   forcing = forcing_of(te$pedons), vars = setdiff(VARS, c("d14c", "weatherable")), fixed = fixed_of(te$pedons),
                   initial_iron = if (fe) te$pedons$iron0)
  }
  out$pred <- predict_test(te_age * age_factor(te$pedons$age_group))
  if (tied) out$pred_prior <- predict_test(te_age)
  out$test <- te$pedons$pedon_key
}
if (cd14) {
  # the radiocarbon profiles, at their fitted ages (those out of the training
  # set at their date or prior)
  rc_age <- RC$pedons$age_prior
  if (tied) rc_age <- rc_age * ifelse(RC$pedons$dated, 1, age_factor(RC$pedons$age_group))
  in_fit <- n0 + seq_len(sum(RC$use))
  if (!grepl("known", kind)) rc_age[RC$use] <- fit$age[in_fit]
  rc_clay <- parent_clay(RC$pedons, RC$obs, rc_age)
  if (latent_clay) rc_clay[RC$use] <- fit$clay0[in_fit]
  out$n_kssl <- n0
  out$radiocarbon_used <- RC$use
  out$radiocarbon <- pg_predict_dpl(fit, RC$obs[, c("profile", "top", "bottom", "soc", "d14c")], GRID,
                                    age = rc_age, covariates = covariates_of(RC$pedons),
                                    initial_clay = rc_clay, forcing = forcing_of(RC$pedons), fixed = fixed_of(RC$pedons),
                                    vars = c("soc", "d14c"))
}
saveRDS(out, out_path)
unlink(lock)
message(fold, " / ", model, ": done")
