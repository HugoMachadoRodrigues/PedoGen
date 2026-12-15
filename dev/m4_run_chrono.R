# Fit one USGS chronosequence and validate it (leave one profile out).
# Usage (from the package root):  Rscript dev/m4_run_chrono.R "Merced"
args <- commandArgs(trailingOnly = TRUE)
name <- args[1]
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(2)
source("dev/m4_prepare.R")
set.seed(1)

cs <- prepare_chrono(name)
grid <- pg_grid(3, 0.05)
B <- length(cs$ages)
common <- list(
  fit = m4_fit_set, initial = list(clay = cs$clay0, primary = 300),
  fit_initial = c("clay", "primary"), steps = 50, sigma = 0.15, lr = 0.05
)

t0 <- Sys.time()
fit <- do.call(pg_fit, c(list(obs = cs$obs, grid = grid, age = cs$ages,
  forcing = pg_forcing(temp = cs$mat, perc = 0.3, B = B), iter = 2000), common))
pred <- pg_predict_fit(fit, cs$obs, grid, age = cs$ages, temp = cs$mat, perc = 0.3)
message(name, ": full fit ", format(Sys.time() - t0))
out <- file.path("dev/output", paste0("m4_", gsub("[^A-Za-z]", "_", name), ".rds"))
full <- fit
full$raw <- NULL
full$params <- lapply(full$params, function(x) as.numeric(torch::as_array(x)))
dir.create("dev/output", showWarnings = FALSE)
saveRDS(list(chrono = cs, fit = full, pred = pred, cv = NULL), out) # M6 needs only the fit

t0 <- Sys.time()
cv <- do.call(pg_cv_chronosequence, c(list(obs = cs$obs, ages = cs$ages, grid = grid,
  temp = cs$mat, perc = 0.3, iter = 1000), common))
message(name, ": cross-validation ", format(Sys.time() - t0))

saveRDS(list(chrono = cs, fit = full, pred = pred, cv = cv), out) # tensors dropped above
message(name, ": done")
