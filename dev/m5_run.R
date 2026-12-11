# M5: rates learned from climate across chronosequences.
# Usage (from the package root):
#   Rscript dev/m5_run.R all          # fit on all five sites
#   Rscript dev/m5_run.R "Merced"     # leave Merced out, predict it
args <- commandArgs(trailingOnly = TRUE)
held_out <- args[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2)
source("dev/m4_prepare.R")

sites <- c("Colorado alpine gneiss", "Cowlitz River", "Honcut", "Merced", "Ventura")
grid <- pg_grid(3, 0.05)
settings <- list(learn = c("ks", "kw", "kd", "D0"), shared = c("lambda", "zb", "phi"),
                 fit_initial = c("clay", "primary"), steps = 50, sigma = 0.15,
                 weight_sd = 1, iter = 400, lr = 0.05)

# Stack several chronosequences into one batch of profiles.
stack_sites <- function(names) {
  parts <- lapply(names, prepare_chrono)
  offset <- cumsum(c(0, vapply(parts, function(p) length(p$ages), integer(1))))
  obs <- do.call(rbind, lapply(seq_along(parts), function(i) {
    o <- parts[[i]]$obs
    o$profile <- o$profile + offset[i]
    o$site_name <- parts[[i]]$name
    o
  }))
  per_profile <- function(f) unlist(lapply(parts, function(p) rep(f(p), length(p$ages))))
  mat <- vapply(parts, function(p) p$mat, numeric(1))
  map <- vapply(parts, function(p) p$map, numeric(1))
  list(
    names = names, obs = obs,
    ages = unlist(lapply(parts, function(p) p$ages)),
    site = rep(seq_along(parts), vapply(parts, function(p) length(p$ages), integer(1))),
    covariates = data.frame(mat = mat, log_map = log(map)),
    temp = per_profile(function(p) p$mat),
    perc = per_profile(function(p) pg_percolation(p$map, p$mat)),
    clay0 = per_profile(function(p) p$clay0)
  )
}

fit_model <- function(d, climate) {
  B <- length(d$ages)
  do.call(pg_fit_dpl, c(list(
    obs = d$obs[, c("profile", "top", "bottom", "soc", "clay")], grid = grid,
    age = d$ages, site = d$site, covariates = d$covariates, climate = climate,
    initial = list(clay = d$clay0, primary = 300),
    forcing = pg_forcing(temp = d$temp, perc = d$perc, B = B)
  ), settings))
}

train_names <- if (held_out == "all") sites else setdiff(sites, held_out)
train <- stack_sites(train_names)
out <- list(held_out = held_out, train = train_names, settings = settings)
for (type in c("dpl", "physics")) {
  t0 <- Sys.time()
  m <- fit_model(train, climate = type == "dpl")
  message(held_out, " / ", type, ": fit ", format(Sys.time() - t0))
  out[[type]] <- m
  if (held_out != "all") {
    test <- stack_sites(held_out)
    B <- length(test$ages)
    out[[paste0("pred_", type)]] <- pg_predict_dpl(
      m, test$obs, grid, age = test$ages, covariates = test$covariates,
      initial_clay = test$clay0, forcing = pg_forcing(temp = test$temp, perc = test$perc, B = B)
    )
  }
}
if (held_out != "all") {
  test <- stack_sites(held_out)
  pred <- out$pred_dpl
  for (v in c("soc", "clay")) {
    pred[[paste0("pred_chrono_", v)]] <- chronofunction_pooled_predict(
      train$obs, train$ages, train$covariates[train$site, ], test$obs, test$ages[test$obs$profile],
      test$covariates[rep(1, nrow(test$obs)), , drop = FALSE], v
    )
  }
  out$pred_dpl <- pred
}
dir.create("dev/output", showWarnings = FALSE)
saveRDS(out, file.path("dev/output", paste0("m5_", gsub("[^A-Za-z]", "_", held_out), ".rds")))
message(held_out, ": done")
