# Milestone M1: cost of a forward pass and of a gradient through long
# simulations. Run from the package root:  Rscript dev/benchmark_m1.R
devtools::load_all(quiet = TRUE)
library(torch)

grid <- pg_grid(2, 0.02) # 100 layers

run_case <- function(B, steps, dt, dtype, device) {
  p0 <- pg_params(B = B, dtype = dtype, device = device)
  raw <- lapply(pg_unconstrain(p0), function(x) x$detach()$clone()$requires_grad_(TRUE))
  sync <- function() if (device == "mps") invisible(torch_tensor(0, device = device)$cpu())

  # warm-up
  pg_simulate(pg_constrain(raw), grid, years = 5 * dt, dt = dt)

  t0 <- Sys.time()
  sim <- pg_simulate(pg_constrain(raw), grid, years = steps * dt, dt = dt)
  loss <- pg_stock(sim)$sum()
  sync()
  t1 <- Sys.time()
  loss$backward()
  sync()
  t2 <- Sys.time()

  g <- vapply(raw, function(x) x$grad$abs()$sum()$item(), numeric(1))
  data.frame(
    device = device, dtype = if (dtype == torch_float64()) "float64" else "float32",
    B = B, steps = steps, dt = dt, years = steps * dt,
    forward_s = as.numeric(t1 - t0, units = "secs"),
    backward_s = as.numeric(t2 - t1, units = "secs"),
    grad_finite = all(is.finite(g))
  )
}

cases <- expand.grid(B = c(1, 64, 256), steps = c(1000, 10000), stringsAsFactors = FALSE)
cases$dt <- ifelse(cases$steps == 1000, 10, 1)

results <- list()
for (dev in c("cpu", if (backends_mps_is_available()) "mps")) {
  dtypes <- if (dev == "cpu") list(torch_float64(), torch_float32()) else list(torch_float32())
  for (dtype in dtypes) {
    for (i in seq_len(nrow(cases))) {
      r <- tryCatch(
        run_case(cases$B[i], cases$steps[i], cases$dt[i], dtype, dev),
        error = function(e) {
          message(dev, ": ", conditionMessage(e))
          NULL
        }
      )
      if (!is.null(r)) {
        print(r)
        results[[length(results) + 1]] <- r
      }
    }
  }
}

res <- do.call(rbind, results)
dir.create("dev/output", showWarnings = FALSE)
utils::write.csv(res, "dev/output/benchmark_m1.csv", row.names = FALSE)
print(res, digits = 3)
