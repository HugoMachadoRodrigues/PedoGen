# v2 processes (design.md, section 4.10): calibration and checks of the
# Munsell value and chroma, decalcification, redox and the catena; writes
# design/v2-results.md and design/figures/v2_*.png.
# Usage (from the package root, after dev/m4_run_chrono.R):
#   Rscript dev/v2_run.R
# 1. Colour, calibration: value and chroma (moist) of the measured USGS
#    Bulletin 1590 horizons against their measured organic carbon and
#    dithionite iron, the form of the oxides from the observed hue; each fit
#    checked by leaving one chronosequence out.
# 2. Colour, validation: the four chronosequences of M4 and M6 (M4 rates,
#    parent iron of dev/m6_iron.R) simulated at the ages of the observed
#    profiles with process "colour"; every observed horizon compared with
#    the simulated layers within its limits.
# 3. Decalcification: the Kane fan chronosequence (arid, calcareous
#    alluvium), simulated top of the calcareous material against the top of
#    the first "ca" horizon; and a humid case against the mass balance of
#    the front.
# 4. Redox and catena: a synthetic hydrosequence (water table 0.3 to 5 m)
#    and a five-profile hillslope, checked for mass conservation and against
#    the field rules for gleyed matrices and redox concentrations.
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2)
source("dev/m4_prepare.R")
source("dev/m6_iron.R")
source("dev/m6_deposition.R")
num <- function(x) if (inherits(x, "torch_tensor")) as.numeric(torch::as_array(x$detach()$cpu())) else as.numeric(x)
fmt <- function(x) paste(utils::capture.output(print(x, row.names = FALSE)), collapse = "\n")
block <- function(x) c("```", fmt(x), "```", "")
rmse <- function(o, s) sqrt(mean((s - o)^2, na.rm = TRUE))
hue_index <- function(x) {
  n <- as.numeric(sub("[A-Z]+$", "", x)); l <- sub("^[0-9.]+", "", x)
  ifelse(l == "R", n - 10, ifelse(l == "YR", n, ifelse(l == "Y", n + 10, NA)))
}
t_start <- Sys.time()
md <- c("# v2 processes: calibration and checks", "",
        "Written by `dev/v2_run.R` (design.md, section 4.10). Munsell value and chroma",
        "are moist; organic carbon (OC) and iron oxides (Fe, as Fe2O3) in % of the fine",
        "earth.", "")

# ---- 1. colour: calibration on measured horizons ----------------------------
h <- merge(usgs1590_horizons, usgs1590_profiles[, c("profile_id", "chronosequence", "age")])
h$fe <- h$fe_dith / 10 * .FE2O3_PER_FE
h$calcareous <- grepl("ca|k", h$hzn)
h$hi <- hue_index(h$hue_moist)
# form of the oxides of an observed hue: oxide_redness() at the geometric
# centre of the redness range that hue_from_hematite() gives that hue (10YR
# and yellower: 0; 10R: 1), interpolated between the hue pages
red_of <- function(R) pmin(pmax(log(R / 0.3) / log(5 / 0.3), 0), 1)
hue_red <- data.frame(hi = c(0, 2.5, 5, 7.5, 10),
                      red = c(1, red_of(sqrt(1.5 * 5)), red_of(sqrt(0.7 * 1.5)), red_of(sqrt(0.3 * 0.7)), 0))
h$red <- stats::approx(hue_red$hi, hue_red$red, h$hi, rule = 2)$y
e <- h[!is.na(h$value_moist) & !is.na(h$chroma_moist) & !is.na(h$oc_pct) & !is.na(h$fe) &
         !is.na(h$red) & !h$calcareous, ]
e$oc <- e$oc_pct
f_value <- value_moist ~ v_dark + (v_light - v_dark) * exp(-oc / oc_v) * exp(-fe / fe_v)
f_value_oc <- value_moist ~ v_dark + (v_light - v_dark) * exp(-oc / oc_v)
f_chroma <- chroma_moist ~ c_dark + (1 + c_fe * (1 - exp(-fe / fe_c)) * (1 + a_red * red) - c_dark) * exp(-oc / oc_c)
f_chroma_noform <- chroma_moist ~ c_dark + (1 + c_fe * (1 - exp(-fe / fe_c)) - c_dark) * exp(-oc / oc_c)
starts <- list(value = c(v_dark = 2.4, v_light = 4.4, oc_v = 1.8, fe_v = 8),
               value_oc = c(v_dark = 2.4, v_light = 4.4, oc_v = 1.8),
               chroma = c(c_dark = 2.2, c_fe = 2.7, fe_c = 0.3, oc_c = 1.1, a_red = 1.2),
               chroma_noform = c(c_dark = 2.2, c_fe = 3, fe_c = 0.3, oc_c = 1.1))
forms <- list(value = f_value, value_oc = f_value_oc, chroma = f_chroma, chroma_noform = f_chroma_noform)
fit_nls <- function(d, k) {
  stats::nls(forms[[k]], d, start = as.list(starts[[k]]), algorithm = "port",
             lower = rep(1e-3, length(starts[[k]])), control = stats::nls.control(maxiter = 500))
}
fits <- lapply(stats::setNames(names(forms), names(forms)), function(k) fit_nls(e, k))
resp <- c(value = "value_moist", value_oc = "value_moist", chroma = "chroma_moist", chroma_noform = "chroma_moist")
cal_all <- data.frame(relation = names(fits), n = nrow(e),
                      rmse = vapply(fits, function(f) round(sqrt(mean(stats::resid(f)^2)), 3), numeric(1)),
                      sd_observed = round(vapply(resp, function(v) stats::sd(e[[v]]), numeric(1)), 3))
coef_tab <- data.frame(parameter = c(names(stats::coef(fits$value)), names(stats::coef(fits$chroma))),
                       value = signif(c(stats::coef(fits$value), stats::coef(fits$chroma)), 3))
cal_cv <- do.call(rbind, lapply(sort(unique(e$chronosequence)), function(s) {
  tr <- e[e$chronosequence != s, ]; te <- e[e$chronosequence == s, ]
  err <- function(k) {
    f <- tryCatch(fit_nls(tr, k), error = function(err) NULL)
    if (is.null(f)) NA else round(rmse(te[[resp[k]]], stats::predict(f, te)), 3)
  }
  data.frame(held_out = s, n = nrow(te),
             value = err("value"), value_oc_only = err("value_oc"), value_mean = round(rmse(te$value_moist, mean(tr$value_moist)), 3),
             chroma = err("chroma"), chroma_no_form = err("chroma_noform"), chroma_mean = round(rmse(te$chroma_moist, mean(tr$chroma_moist)), 3))
}))
# calcareous horizons: residual of the value relation
ecal <- h[!is.na(h$value_moist) & !is.na(h$oc_pct) & h$calcareous, ]
ecal$oc <- ecal$oc_pct
ecal$fe[is.na(ecal$fe)] <- 0
calc_bias <- if (nrow(ecal)) round(mean(ecal$value_moist - stats::predict(fits$value, ecal)), 2) else NA
message("colour calibration done")

md <- c(md, "## 1. Munsell value and chroma: calibration", "",
        "Measured horizons of the USGS Bulletin 1590 chronosequences with moist value and",
        "chroma, organic carbon and dithionite iron, calcareous horizons (designation `ca`",
        "or `k`) left out. The form of the oxides (`red`, 0 at 10YR and yellower, 1 at",
        "10R) is that of the observed hue: `oxide_redness()` at the geometric centre of",
        "the redness range each hue stands for in the hue relation (section 4.4.5),",
        "interpolated between hue pages. `c_grey` is fixed at 1 (the chroma of a matrix",
        "with neither oxides nor organic matter: a gleyed matrix); the other parameters",
        "are least squares (`nls`, port algorithm). All horizons:", "", block(cal_all),
        "Fitted parameters (the package defaults, `pg_param_table()`):", "", block(coef_tab),
        "Leave one chronosequence out (RMSE on the held-out one; `mean`: the mean of the",
        "training horizons; `value_oc_only`: value from organic carbon alone;",
        "`chroma_no_form`: chroma without the form of the oxides):", "", block(cal_cv),
        sprintf(paste("Calcareous horizons (designation `ca` or `k`, n = %d, %s; iron taken as 0 where not",
                      "measured): observed minus predicted value %.2f. Calcite lightens a soil, which the",
                      "relation does not represent."), nrow(ecal),
                paste(sort(unique(ecal$chronosequence)), collapse = ", "), calc_bias), "")

# ---- 2. colour: validation of the simulated chronosequences ----------------
sites <- c("Cowlitz River", "Honcut", "Merced", "Ventura")
grid <- pg_grid(3, 0.05)
sim_colour <- function(name) {
  fit <- readRDS(file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds")))$fit
  cs <- prepare_chrono(name)
  pr <- cs$profiles
  hz_obs <- usgs1590_horizons[usgs1590_horizons$profile_id %in% pr$profile_id, ]
  perc <- as.numeric(torch::as_array(pg_percolation(cs$map, cs$mat, PREC_CV[[name]])))
  vals <- lapply(fit$params, function(x) x[1])
  vals$kd <- vals$kd * 0.3 / perc
  ages <- sort(unique(pr$age))
  A <- length(ages)
  fe_parent <- parent_iron(pr, hz_obs, ages, fit$initial$primary[1])
  for (v in c("yfe", "rfe", "rfg", "fmo")) vals[[v]] <- fe_parent[[v]]
  state <- iron_state(pg_initial_state(grid, clay = fit$initial$clay[1], primary = fit$initial$primary[1], B = A),
                      fe_parent)
  pA <- do.call(pg_params, c(vals, list(B = A)))
  sim <- pg_simulate(pA, grid, years = ages, steps = 200,
                     forcing = pg_forcing(temp = cs$mat, perc = perc, prec = cs$map / 1000,
                                          prec_cv = prec_variability(name), B = A),
                     state = state,
                     processes = c("carbon", "weathering", "iron_oxides", "kaolinisation", "gibbsite",
                                   "illuviation", "bioturbation", "colour"))
  hs <- pg_as_horizons(sim, spc = FALSE)
  hs$age <- ages[match(hs$id, sprintf("p%03d", seq_len(A)))]
  obs <- merge(hz_obs, pr[, c("profile_id", "profile", "age")])
  obs <- obs[obs$top < 300 & !is.na(obs$value_moist) & !is.na(obs$chroma_moist), ]
  cols <- c("soc_pct", "fe_dcb_pct", "redness_pct", "value_moist", "chroma_moist")
  sim_at <- t(vapply(seq_len(nrow(obs)), function(i) {
    l <- hs[hs$age == obs$age[i] & hs$bottom > obs$top[i] & hs$top < min(obs$bottom[i], 300), ]
    w <- pmin(l$bottom, obs$bottom[i]) - pmax(l$top, obs$top[i])
    vapply(cols, function(v) sum(l[[v]] * w) / sum(w), numeric(1))
  }, numeric(length(cols))))
  colnames(sim_at) <- paste0("sim_", cols)
  data.frame(chronosequence = name, obs[, c("profile", "age", "top", "bottom", "hzn", "oc_pct", "fe_dith",
                                            "hue_moist", "value_moist", "chroma_moist")], sim_at)
}
val <- do.call(rbind, lapply(sites, sim_colour))
val$calcareous <- grepl("ca|k", val$hzn)
val$fe <- val$fe_dith / 10 * .FE2O3_PER_FE
val$oc <- val$oc_pct
val$red <- stats::approx(hue_red$hi, hue_red$red, hue_index(val$hue_moist), rule = 2)$y
val$rel_value <- stats::predict(fits$value, val)
val$rel_chroma <- stats::predict(fits$chroma, val)
v <- val[!val$calcareous, ]
vmet <- function(d, o, s) {
  ok <- !is.na(d[[o]]) & !is.na(d[[s]])
  c(n = sum(ok), bias = round(mean(d[[s]][ok] - d[[o]][ok]), 2), rmse = round(rmse(d[[o]][ok], d[[s]][ok]), 2),
    r = round(stats::cor(d[[o]][ok], d[[s]][ok]), 2))
}
val_tab <- do.call(rbind, lapply(c(sites, "all"), function(s) {
  d <- if (s == "all") v else v[v$chronosequence == s, ]
  data.frame(site = s, n = nrow(d), obs_value = round(mean(d$value_moist), 2), sim_value = round(mean(d$sim_value_moist), 2),
             rmse_value = round(rmse(d$value_moist, d$sim_value_moist), 2),
             rmse_value_measured_inputs = round(rmse(d$value_moist, d$rel_value), 2),
             rmse_value_mean = round(rmse(d$value_moist, mean(v$value_moist)), 2),
             obs_chroma = round(mean(d$chroma_moist), 2), sim_chroma = round(mean(d$sim_chroma_moist), 2),
             rmse_chroma = round(rmse(d$chroma_moist, d$sim_chroma_moist), 2),
             rmse_chroma_measured_inputs = round(rmse(d$chroma_moist, d$rel_chroma), 2),
             rmse_chroma_mean = round(rmse(d$chroma_moist, mean(v$chroma_moist)), 2))
}))
# simulated against measured inputs of the relation
inputs <- data.frame(
  quantity = c("organic carbon (%)", "dithionite Fe (g kg-1)"),
  rmse = c(round(rmse(v$oc_pct, v$sim_soc_pct), 2), round(rmse(v$fe_dith, 10 * v$sim_fe_dcb_pct), 2)),
  bias = c(round(mean(v$sim_soc_pct - v$oc_pct, na.rm = TRUE), 2),
           round(mean(10 * v$sim_fe_dcb_pct - v$fe_dith, na.rm = TRUE), 2)))
# value by depth: the darkening of the topsoil
v$layer <- cut(v$top, c(-Inf, 20, 50, Inf), labels = c("0-20 cm", "20-50 cm", "50 cm and deeper"), right = FALSE)
depth_tab <- stats::aggregate(cbind(value_moist, sim_value_moist, chroma_moist, sim_chroma_moist) ~ layer, v,
                              function(x) round(mean(x), 2))
message("colour validation done")

md <- c(md, "## 2. Munsell value and chroma: simulated chronosequences", "",
        "The four chronosequences of M4 and M6 with the M4 rates, the parent iron of",
        "`dev/m6_iron.R` and the processes carbon, weathering, iron oxides,",
        "kaolinisation, gibbsite, illuviation, bioturbation and colour; each observed",
        "non-calcareous horizon against the thickness-weighted mean of the simulated",
        "layers within its limits. `measured_inputs`: the relation applied to the",
        "measured organic carbon and iron and the observed hue (the error of the",
        "relation alone); `mean`: the mean of all the observed horizons.", "",
        block(val_tab),
        "Error of the simulated inputs of the relation on the same horizons:", "", block(inputs),
        "Mean by depth (observed and simulated):", "", block(depth_tab))

png("design/figures/v2_colour.png", width = 1800, height = 1500, res = 200)
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.2, 1))
pal <- c("Colorado alpine gneiss" = "grey40", "Cowlitz River" = "#1b9e77", "Honcut" = "#d95f02",
         "Merced" = "#7570b3", "Ventura" = "#e7298a")
jit <- function(x) x + stats::runif(length(x), -0.12, 0.12)
set.seed(1)
plot(jit(e$value_moist), stats::fitted(fits$value), col = pal[e$chronosequence], pch = 16, cex = 0.6,
     xlab = "observed value", ylab = "relation (measured OC, Fe)", main = "a. value, calibration")
abline(0, 1, lty = 2)
plot(jit(e$chroma_moist), stats::fitted(fits$chroma), col = pal[e$chronosequence], pch = 16, cex = 0.6,
     xlab = "observed chroma", ylab = "relation (measured OC, Fe, hue)", main = "b. chroma, calibration")
abline(0, 1, lty = 2)
legend("topleft", names(pal), col = pal, pch = 16, cex = 0.7, bty = "n")
plot(jit(v$value_moist), v$sim_value_moist, col = pal[v$chronosequence], pch = 16, cex = 0.6,
     xlab = "observed value", ylab = "simulated value", main = "c. value, simulated soils")
abline(0, 1, lty = 2)
plot(jit(v$chroma_moist), v$sim_chroma_moist, col = pal[v$chronosequence], pch = 16, cex = 0.6,
     xlab = "observed chroma", ylab = "simulated chroma", main = "d. chroma, simulated soils")
abline(0, 1, lty = 2)
par(op)
dev.off()
md <- c(md, "![Colour](figures/v2_colour.png)", "")

# ---- 3. decalcification -----------------------------------------------------
pct_to_molc <- 1400 / (100 * .CACO3_PER_MOLC) # molc m-3 per % CaCO3 at 1400 kg m-3
kp <- usgs1590_profiles[usgs1590_profiles$chronosequence == "Kane fan", ]
kh <- usgs1590_horizons[usgs1590_horizons$profile_id %in% kp$profile_id, ]
first_ca <- vapply(kp$profile_id, function(id) {
  x <- kh[kh$profile_id == id, ]
  x <- x[order(x$top), ]
  i <- grep("ca", x$hzn)
  if (length(i)) x$top[i[1]] else NA_real_
}, numeric(1))
kane_obs <- data.frame(profile = kp$profile, age = kp$age, first_ca_cm = first_ca)
k_ages <- sort(unique(kp$age))
K_CV <- 0.35 # year-to-year rainfall variability of a dry climate (Honcut and Merced, dev/m6_deposition.R)
k_perc <- num(pg_percolation(165, 7.2, K_CV))
calc_procs <- c("carbon", "weathering", "illuviation", "leaching", "carbonates", "bioturbation")
kane_run <- function(set, pr) {
  B <- nrow(set)
  s <- pg_simulate(pg_params(B = B, cb = BDEP_CB_REF, bdep = set$bdep), grid, years = set$age, steps = 400,
                   forcing = pg_forcing(temp = 7.2, perc = k_perc, prec = 0.165, prec_cv = K_CV, B = B),
                   state = pg_initial_state(grid, clay = 100, primary = 400, B = B, calcite = set$caco3 * pct_to_molc),
                   processes = pr)
  cc <- matrix(num(s$state$Cc), B) * (100 * .CACO3_PER_MOLC / 1400)
  data.frame(front = pg_calcite_front(s), peak_cm = 100 * grid$top[apply(cc, 1, which.max)],
             peak_pct = round(apply(cc, 1, max), 1))
}
settings <- expand.grid(age = k_ages, caco3 = c(5, 10, 20), bdep = 0)
settings$front_constant <- kane_run(settings, calc_procs)$front
settings$front_co2 <- kane_run(settings, c(calc_procs, "decalcification"))$front
dust <- expand.grid(age = k_ages, caco3 = 10, bdep = c(0, 0.003, 0.01, 0.03))
dust <- cbind(dust, kane_run(dust, c(calc_procs, "decalcification")))
obs_age <- stats::aggregate(first_ca_cm ~ age, kane_obs, function(x) round(mean(x), 1))
wide <- function(d, v, key, fmt) {
  w <- do.call(cbind, lapply(split(d, d[[key]]), function(s) stats::setNames(data.frame(s[[v]]), sprintf(fmt, s[[key]][1]))))
  cbind(obs_age, w[match(obs_age$age, k_ages), , drop = FALSE])
}
kane_tab <- wide(settings, "front_co2", "caco3", "caco3_%g%%")
const_tab <- wide(settings, "front_constant", "caco3", "caco3_%g%%")
dust_tab <- cbind(wide(dust, "front", "bdep", "front_dust_%g"),
                  wide(dust, "peak_cm", "bdep", "peak_dust_%g")[, -(1:2)])
message("Kane fan done")

# humid case: front against the mass balance c q t / Cc0
H <- c(10, 15, 20, 30)
h_state <- pg_initial_state(grid, clay = 100, primary = 400, B = length(H), calcite = H * pct_to_molc)
h_forcing <- pg_forcing(temp = 10, perc = num(pg_percolation(800, 10)), prec = 0.8, B = length(H))
h_params <- pg_params(B = length(H), cb = BDEP_CB_REF)
humid <- lapply(list(constant = calc_procs, co2 = c(calc_procs, "decalcification")), function(pr) {
  s <- pg_simulate(h_params, grid, years = 1e4, steps = 400, forcing = h_forcing, state = h_state,
                   processes = pr, record_every = 500)
  list(sim = s, front = sapply(seq_len(nrow(s$times)), function(k) pg_calcite_front(s, time = k)))
})
h_times <- humid$constant$sim$times[, 1]
c_cal <- num(h_params$c_cal)[1]
q <- num(h_forcing$perc)[1]
analytic <- outer(h_times, H, function(t, cc) pmin(100 * c_cal * q * t / (cc * pct_to_molc), 300))
co2_profile <- pg_soil_co2(torch::torch_zeros(1, grid$n, dtype = torch::torch_float64()),
                           pg_params(B = 1), pg_forcing(temp = 10, perc = q, prec = 0.8), grid)
sol_profile <- pg_calcite_solubility(co2_profile, pg_params(B = 1), pg_forcing(temp = 10, perc = q, prec = 0.8))
at <- c(1, 3, 5, 10, 20, 40)
co2_tab <- data.frame(depth_cm = 100 * grid$mid[at], pco2_atm = signif(num(co2_profile)[at], 3),
                      solubility_molc_m3 = signif(num(sol_profile)[at], 3))
humid_tab <- data.frame(caco3_pct = H, perc_m_yr = round(q, 3),
                        front_10kyr_constant = humid$constant$front[, ncol(humid$constant$front)],
                        front_10kyr_co2 = humid$co2$front[, ncol(humid$co2$front)],
                        mass_balance_constant = round(analytic[nrow(analytic), ], 0))
message("humid decalcification done")

md <- c(md, "## 3. Decalcification", "",
        "**Kane fan** (Bighorn Basin, MAT 7.2 C, MAP 165 mm; calcareous alluvium of",
        "sedimentary rocks, 5 to 585 kyr). The data have no measured CaCO3: the check is",
        "the top of the first horizon designated `ca` against the simulated top of the",
        "calcareous material (first layer with at least 0.5 % CaCO3). Parent CaCO3 5, 10",
        "and 20 %; Turc percolation with year-to-year rainfall variability (`prec_cv` =",
        sprintf("%g, %.1f mm yr-1), no dust. Observed mean by age and simulated front (cm), with", K_CV, 1000 * k_perc),
        "the CO2-dependent solubility (`decalcification`):", "", block(kane_tab),
        "The same with a constant solubility `c_cal` (process `carbonates` alone):", "", block(const_tab),
        "With calcareous dust (`bdep`, molc m-2 yr-1; 10 % CaCO3 in the parent material): the",
        "front and the depth of the largest calcite content (`peak`, cm):", "", block(dust_tab),
        "**Humid case** (MAT 10 C, MAP 800 mm, 10 kyr). Soil CO2 and calcite solubility",
        "with the default carbon inputs (no respiration term), and the front after 10 kyr",
        "against the mass balance `c_cal q t / Cc0` of a front that all the percolating",
        "water reaches at saturation (constant solubility):", "", block(co2_tab), block(humid_tab))

png("design/figures/v2_decalcification.png", width = 1800, height = 800, res = 200)
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.2, 1))
plot(kane_obs$age / 1000, kane_obs$first_ca_cm, ylim = c(250, 0), pch = 16, log = "x",
     xlab = "age (kyr)", ylab = "depth (cm)", main = "a. Kane fan: top of calcareous material")
cols3 <- c("5" = "#66a61e", "10" = "#1f78b4", "20" = "#6a3d9a")
for (cc in c(5, 10, 20)) {
  s <- settings[settings$caco3 == cc, ]
  lines(s$age / 1000, s$front_co2, col = cols3[as.character(cc)])
}
s <- dust[dust$bdep == 0.03, ]
lines(s$age / 1000, s$front, col = cols3[["10"]], lty = 2)
legend("bottomleft", c("observed (first ca)", "5 % CaCO3", "10 %", "20 %", "10 %, dust 0.03"),
       pch = c(16, NA, NA, NA, NA), lty = c(NA, 1, 1, 1, 2), col = c("black", cols3, cols3[["10"]]), cex = 0.7, bty = "n")
plot(NA, xlim = c(0, 10), ylim = c(300, 0), xlab = "time (kyr)", ylab = "front depth (cm)",
     main = "b. humid case: decalcification front")
colsH <- c("#e31a1c", "#ff7f00", "#1f78b4", "#6a3d9a")
for (j in seq_along(H)) {
  lines(h_times / 1000, humid$constant$front[j, ], col = colsH[j], lty = 1)
  lines(h_times / 1000, humid$co2$front[j, ], col = colsH[j], lty = 2)
  lines(h_times / 1000, analytic[, j], col = colsH[j], lty = 3)
}
legend("bottomleft", c(paste0(H, " % CaCO3"), "constant solubility", "CO2-dependent", "mass balance"),
       col = c(colsH, rep("grey40", 3)), lty = c(rep(1, 4), 1, 2, 3), cex = 0.7, bty = "n")
par(op)
dev.off()
md <- c(md, "![Decalcification](figures/v2_decalcification.png)", "")

# ---- 4. redox and catena ----------------------------------------------------
g2 <- pg_grid(2, 0.05)
wt <- c(0.3, 0.6, 1, 2, 5)
Bw <- length(wt)
fe0 <- 10 # inherited iron oxides, g Fe kg-1
r_state <- pg_initial_state(g2, clay = 150, primary = 400, B = Bw)
r_state$Fo <- torch::torch_full(c(Bw, g2$n), fe0 * 1.4, dtype = torch::torch_float64())
r_forcing <- pg_forcing(temp = 12, perc = 0.25, prec = 0.8, B = Bw, wt = wt, wt_amp = 0.4)
r_procs <- c("carbon", "weathering", "iron_oxides", "illuviation", "redox", "bioturbation", "colour")
r_params <- pg_params(B = Bw)
rsim <- pg_simulate(r_params, g2, years = 1e4, steps = 100, forcing = r_forcing, state = r_state, processes = r_procs)
rh <- pg_as_horizons(rsim, spc = FALSE)
rh$wt <- wt[match(rh$id, sprintf("p%03d", seq_len(Bw)))]
sat <- matrix(num(pg_saturation(r_forcing, g2)), Bw)
rh$saturation <- unlist(lapply(seq_len(Bw), function(b) sat[b, ]))
# field rules: gleyed (depleted) matrix, chroma <= 2 and value >= 4; redox
# concentrations, at least 2 % of the oxides (area proxy)
depth_of <- function(d, ok) if (any(ok)) range(c(d$top[ok], d$bottom[ok])) else c(NA, NA)
hydro_tab <- do.call(rbind, lapply(seq_len(Bw), function(b) {
  d <- rh[rh$wt == wt[b], ]
  gley <- depth_of(d, d$munsell_chroma_moist <= 2 & d$munsell_value_moist >= 4)
  conc <- depth_of(d, d$redox_conc_pct >= 2)
  sat50 <- depth_of(d, d$saturation >= 0.5)
  data.frame(water_table_m = wt[b], saturated_half_year_cm = sprintf("%g-%g", sat50[1], sat50[2]),
             gleyed_matrix_cm = sprintf("%g-%g", gley[1], gley[2]),
             redox_concentrations_cm = sprintf("%g-%g", conc[1], conc[2]),
             max_redox_conc_pct = round(max(d$redox_conc_pct), 1),
             min_matrix_fe_pct = round(min(d$fe_dcb_pct * (1 - d$redox_conc_pct / 100)), 2),
             iron_lost_kg_m2 = round(num(rsim$iron_lost)[b], 3))
}))
# conservation and step independence (no transport, no weathering coupling)
cons_procs <- c("weathering", "iron_oxides", "redox")
cons_params <- pg_params(B = Bw, yfe = 0.03)
s50 <- pg_simulate(cons_params, g2, years = 1e4, steps = 50, forcing = r_forcing, state = r_state, processes = cons_procs)
s400 <- pg_simulate(cons_params, g2, years = 1e4, steps = 400, forcing = r_forcing, state = r_state, processes = cons_procs)
formed <- num(((s50$initial$P - s50$state$P) * 0.03)$sum(dim = 2)) * g2$dz
balance <- num(s50$state$Fo$sum(dim = 2)) * g2$dz + num(s50$iron_lost) - num(r_state$Fo$sum(dim = 2)) * g2$dz - formed
step_diff <- max(abs(num(s400$state$Fo) - num(s50$state$Fo)))
message("hydrosequence done")

# catena: five profiles, 20 m each, drained summit to wet toe
cat5 <- pg_catena(length = 20, slope = c(0.02, 0.15, 0.25, 0.10, 0.02))
Bc <- 5
c_wt <- c(5, 5, 3, 1, 0.4)
c_state <- pg_initial_state(g2, clay = 150, primary = 400, B = Bc)
c_state$Fo <- torch::torch_full(c(Bc, g2$n), fe0 * 1.4, dtype = torch::torch_float64())
c_forcing <- pg_forcing(temp = 12, perc = 0.25, prec = 0.8, B = Bc, wt = c_wt, wt_amp = 0.3)
c_params <- pg_params(B = Bc, cb = BDEP_CB_REF)
c_procs <- c("carbon", "weathering", "iron_oxides", "illuviation", "leaching", "redox", "bioturbation", "colour")
csim <- pg_simulate(c_params, g2, years = 1e4, steps = 100, forcing = c_forcing, state = c_state,
                    processes = c(c_procs, "catena"), catena = cat5)
cflat <- pg_simulate(c_params, g2, years = 1e4, steps = 100, forcing = c_forcing, state = c_state,
                     processes = c_procs)
# mineral balance (primary minerals and clay) of the hillslope, without iron
# oxides (whose iron leaves the minerals but is not counted as dissolved)
cmin <- pg_simulate(c_params, g2, years = 1e4, steps = 100, forcing = c_forcing, state = c_state,
                    processes = c("carbon", "weathering", "illuviation", "leaching", "bioturbation", "catena"),
                    catena = cat5)
m0 <- num(pg_mineral_mass(cmin$initial, g2)); m1 <- num(pg_mineral_mass(cmin))
L <- cat5$length
mineral_balance <- sum(L * (m1 - m0)) -
  sum(L * (num(cmin$soil_produced) - num(cmin$soil_buried) - num(cmin$soil_exported) - num(cmin$dissolved) - num(cmin$leached)))
ch <- pg_as_horizons(csim, spc = FALSE)
fh <- pg_as_horizons(cflat, spc = FALSE)
at50 <- function(d, v) vapply(sprintf("p%03d", seq_len(Bc)), function(id) d[[v]][d$id == id & d$top == 50], numeric(1))
bx <- function(s) num(s$state$Bx$sum(dim = 2)) * g2$dz
catena_tab <- data.frame(
  position = c("summit", "shoulder", "backslope", "footslope", "toeslope"),
  slope = cat5$slope, water_table_m = c_wt,
  perc_mm = round(1000 * num(csim$forcing$perc), 0),
  soc_kg_m2 = round(num(pg_stock(csim)), 2), soc_kg_m2_no_catena = round(num(pg_stock(cflat)), 2),
  bases_molc_m2 = round(bx(csim), 0), bases_molc_m2_no_catena = round(bx(cflat), 0),
  produced_kg_m2 = round(num(csim$soil_produced), 0), buried_kg_m2 = round(num(csim$soil_buried), 0),
  exported_kg_m2 = round(num(csim$soil_exported), 0),
  chroma_50cm = at50(ch, "munsell_chroma_moist"), redox_conc_50cm_pct = round(at50(ch, "redox_conc_pct"), 1))
message("catena done")

md <- c(md, "## 4. Redox and catena", "",
        "**Hydrosequence.** Five profiles 10 kyr old (MAT 12 C, percolation 0.25 m yr-1,",
        sprintf("%g g kg-1 inherited Fe oxides), mean water table at 0.3 to 5 m with a", fe0),
        "seasonal amplitude of 0.4 m, processes carbon, weathering, iron oxides,",
        "illuviation, redox, bioturbation and colour. Field rules: a gleyed (depleted)",
        "matrix has chroma 2 or less and value 4 or more; redox concentrations are",
        "counted where they hold at least 2 % of the oxides (a proxy of their area).", "",
        block(hydro_tab),
        sprintf(paste("Iron balance without transport (weathering, iron oxides, redox; 50 steps):",
                      "largest error %.1e kg m-2; largest change of Fo between 50 and 400 steps %.1e kg m-3."),
                max(abs(balance)), step_diff), "",
        "**Catena.** Five profiles of 20 m (summit to toeslope, slopes 2 to 25 %), the",
        "water table rising downslope (5 to 0.4 m), 10 kyr, the processes above with",
        "leaching, with and without the catena (lateral water, bases and soil creep):", "",
        block(catena_tab),
        sprintf(paste("Mineral balance of the hillslope (primary minerals and clay, kg per m of contour, the",
                      "same run without iron oxides and redox): error %.1e."), mineral_balance), "")

png("design/figures/v2_redox_catena.png", width = 1800, height = 1500, res = 200)
op <- par(mfrow = c(2, 2), mar = c(4.2, 4.2, 2.2, 1))
colsW <- c("#08306b", "#2171b5", "#6baed6", "#fd8d3c", "#a63603")
mid <- function(d) (d$top + d$bottom) / 2
plot(NA, xlim = c(0, 8), ylim = c(200, 0), xlab = "simulated chroma (moist)", ylab = "depth (cm)",
     main = "a. hydrosequence: matrix chroma")
for (b in seq_len(Bw)) { d <- rh[rh$wt == wt[b], ]; lines(d$chroma_moist, mid(d), col = colsW[b], lwd = 1.5) }
legend("bottomright", paste("water table", wt, "m"), col = colsW, lwd = 1.5, cex = 0.7, bty = "n")
plot(NA, xlim = c(0, max(rh$redox_conc_pct) * 1.05), ylim = c(200, 0), xlab = "redox concentrations (% of the oxides)",
     ylab = "depth (cm)", main = "b. hydrosequence: redox concentrations")
for (b in seq_len(Bw)) { d <- rh[rh$wt == wt[b], ]; lines(d$redox_conc_pct, mid(d), col = colsW[b], lwd = 1.5) }
xs <- cumsum(L) - L / 2
plot(xs, catena_tab$soc_kg_m2, type = "b", pch = 16, ylim = range(c(catena_tab$soc_kg_m2, catena_tab$soc_kg_m2_no_catena)),
     xlab = "distance from the divide (m)", ylab = "SOC stock (kg m-2)", main = "c. catena: carbon")
lines(xs, catena_tab$soc_kg_m2_no_catena, type = "b", lty = 2, pch = 1)
legend("topleft", c("catena", "independent profiles"), lty = c(1, 2), pch = c(16, 1), cex = 0.7, bty = "n")
yl <- range(c(0, catena_tab$produced_kg_m2, -catena_tab$buried_kg_m2, -catena_tab$exported_kg_m2))
barplot(rbind(catena_tab$produced_kg_m2, -catena_tab$buried_kg_m2, -catena_tab$exported_kg_m2),
        names.arg = catena_tab$position, col = c("#66a61e", "#a6761d", "grey50"), ylim = yl, cex.names = 0.7,
        ylab = "kg m-2 in 10 kyr", main = "d. catena: soil produced, buried, exported")
legend("bottomleft", c("produced", "buried", "exported"), fill = c("#66a61e", "#a6761d", "grey50"), cex = 0.7, bty = "n")
par(op)
dev.off()
md <- c(md, "![Redox and catena](figures/v2_redox_catena.png)", "")

writeLines(md, "design/v2-results.md")
saveRDS(list(fits = fits, val = val, settings = settings, hydro = hydro_tab, catena = catena_tab),
        "dev/output/v2_run.rds")
message("done in ", format(Sys.time() - t_start))
