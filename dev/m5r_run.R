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
# Writes dev/output/m5r_<fold>_<model>.rds.
args <- commandArgs(trailingOnly = TRUE)
fold <- args[1]
model <- args[2]
stopifnot(model %in% c("physics", "linear", "network", "flat", "known", "physics_known", "network_known"))
out_path <- file.path("dev/output", sprintf("m5r_%s_%s.rds", fold, model))
# several runners can share one job list: skip a run done or under way
lock <- paste0(out_path, ".lock")
if (file.exists(out_path) || file.exists(lock)) quit(save = "no")
file.create(lock)
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
source("dev/m5r_common.R")

d <- readRDS("dev/output/m5r_data.rds")
pd <- d$pedons
train_i <- if (fold == "all") seq_len(nrow(pd)) else which(pd$fold != as.integer(fold))
set.seed(if (fold == "all") 99 else as.integer(fold))
train_i <- sort(if (length(train_i) > N_TRAIN) sample(train_i, N_TRAIN) else train_i)
test_i <- if (fold == "all") integer(0) else which(pd$fold == as.integer(fold))
tr <- subset_pedons(d, train_i)
age_prior <- if (model == "flat") rep(FLAT_AGE, nrow(tr$pedons)) else tr$pedons$age_prior
age_sd <- if (model == "flat") rep(FLAT_SD, nrow(tr$pedons)) else tr$pedons$age_sd_log

t0 <- Sys.time()
fit <- pg_fit_dpl(
  obs = tr$obs[, c("profile", "top", "bottom", "soc", "clay")], grid = GRID,
  age = age_prior, site = seq_len(nrow(tr$pedons)), covariates = factors(tr$pedons),
  learn = SETTINGS$learn, shared = SETTINGS$shared,
  hidden = if (grepl("network", model)) SETTINGS$hidden else 0L, climate = !grepl("physics", model),
  initial = list(clay = tr$pedons$clay0, primary = 300), fit_initial = c("clay", "primary"),
  forcing = forcing_of(tr$pedons), steps = SETTINGS$steps, sigma = SETTINGS$sigma,
  weight_sd = SETTINGS$weight_sd, iter = SETTINGS$iter, lr = SETTINGS$lr,
  fit_age = !grepl("known", model), age_sd = age_sd, verbose = TRUE
)
message(fold, " / ", model, ": fit ", format(Sys.time() - t0))
out <- list(fold = fold, model = model, settings = SETTINGS, fit = fit,
            train = tr$pedons$pedon_key, age_prior = age_prior)
if (length(test_i)) {
  te <- subset_pedons(d, test_i)
  # a new pedon has no observed age: it is predicted at the median of its
  # prior (the landform or parent-material group)
  te_age <- if (model == "flat") rep(FLAT_AGE, nrow(te$pedons)) else te$pedons$age_prior
  out$pred <- pg_predict_dpl(fit, te$obs, GRID, age = te_age, covariates = factors(te$pedons),
                             initial_clay = te$pedons$clay0, forcing = forcing_of(te$pedons))
  out$test <- te$pedons$pedon_key
}
saveRDS(out, out_path)
unlink(lock)
message(fold, " / ", model, ": done")
