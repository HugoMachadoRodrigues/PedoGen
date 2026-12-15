# Milestone M3: identifiability experiments (synthetic twins).
# Run from the package root:  Rscript dev/m3_identifiability.R
# Writes tables to dev/output/ and figures + results to design/.
devtools::load_all(quiet = TRUE)
library(torch)
set.seed(42)
torch_manual_seed(42)

out_dir <- "dev/output"
fig_dir <- "design/figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

grid <- pg_grid(1.5, 0.05)
steps <- 40
horizons <- data.frame(
  top = c(0, 5, 15, 30, 45, 60, 80, 110),
  bottom = c(5, 15, 30, 45, 60, 80, 110, 150)
)
rates <- c("I_tot", "kf", "ks", "D0", "kw", "kd")
all_params <- pg_param_table()$name
num <- function(x) as.numeric(torch::as_array(x$detach()$cpu()))

observe_truth <- function(params, ages, noise = 0.05) {
  B <- length(ages)
  obs <- do.call(rbind, lapply(seq_len(B), function(b) cbind(profile = b, horizons)))
  sim <- pg_simulate(params, grid, years = ages, steps = steps)
  d <- pg_obs_design(cbind(obs, soc = 1, clay = 1), grid)
  pred <- pg_observe(sim, d)
  obs$soc <- num(pred$soc) * exp(rnorm(nrow(obs), 0, noise))
  obs$clay <- num(pred$clay) * exp(rnorm(nrow(obs), 0, noise))
  obs
}

timed <- function(label, expr) {
  t0 <- Sys.time()
  val <- force(expr)
  message(sprintf("%s: %.1f s", label, as.numeric(Sys.time() - t0, units = "secs")))
  val
}

# ---------------------------------------------------------------- E1 ----
# Local identifiability at the defaults: prior sd 2 on the unconstrained
# scale; report posterior sd / prior sd (1 = not informed by the data).
obs1 <- cbind(profile = 1, horizons)
e1_cases <- expand.grid(vars = c("soc", "clay", "soc+clay"), age = c("known", "unknown"),
                        stringsAsFactors = FALSE)
e1 <- lapply(seq_len(nrow(e1_cases)), function(i) {
  vars <- strsplit(e1_cases$vars[i], "+", fixed = TRUE)[[1]]
  S <- pg_sensitivity(pg_params(), obs1, grid, which = all_params, age = 10000,
                      include_age = e1_cases$age[i] == "unknown", vars = vars,
                      sigma = 0.05, prior_sd = 2, steps = steps)
  list(case = e1_cases[i, ], S = S)
})
e1_table <- do.call(cbind, lapply(e1, function(x) {
  r <- x$S$posterior_sd[c(all_params, "log_age[1]")] / 2
  names(r) <- c(all_params, "log_age")
  r
}))
colnames(e1_table) <- sprintf("%s|age %s", e1_cases$vars, e1_cases$age)
e1_summary <- data.frame(
  case = colnames(e1_table),
  n_obs = vapply(e1, function(x) nrow(x$S$jacobian), numeric(1)),
  rank = vapply(e1, function(x) sum(x$S$eigen$values > 1e-8 * max(x$S$eigen$values)), numeric(1)),
  unknowns = vapply(e1, function(x) ncol(x$S$jacobian), numeric(1)),
  collinearity = vapply(e1, function(x) x$S$collinearity, numeric(1))
)
null_alignment <- with(e1[[6]], {
  v <- pg_time_symmetry(colnames(S$jacobian))
  max(abs(S$jacobian %*% v))
})
utils::write.csv(round(e1_table, 3), file.path(out_dir, "m3_e1_posterior_ratio.csv"))
utils::write.csv(e1_summary, file.path(out_dir, "m3_e1_summary.csv"), row.names = FALSE)

# ---------------------------------------------------------------- E2 ----
# One profile of 10 kyr; 8 random starts batched as 8 "profiles" with all
# fitted parameters local. Age known vs latent (prior median 15 kyr, wrong).
fit_set <- c("I_tot", "ks", "kw", "kd", "phi", "zd", "lambda")
truth <- pg_params()
n_starts <- 8
obs_one <- observe_truth(truth, 10000)
obs_rep <- do.call(rbind, lapply(seq_len(n_starts), function(b) transform(obs_one, profile = b)))
random_start <- function(B) {
  p <- pg_params(B = B)
  for (nm in fit_set) p[[nm]] <- p[[nm]] * torch_exp(torch_randn(B, dtype = torch_float64()))
  p
}
start2 <- random_start(n_starts)
truth_num <- vapply(fit_set, function(nm) truth[[nm]]$item(), numeric(1))

e2_known <- timed("E2 age known", pg_fit(obs_rep, grid, fit = fit_set, local = fit_set,
  age = 10000, start = start2, steps = steps, sigma = 0.05, iter = 400, lr = 0.05))
e2_latent <- timed("E2 age latent", pg_fit(obs_rep, grid, fit = fit_set, local = fit_set,
  age = 15000, fit_age = TRUE, age_sd = 1, start = start2, steps = steps, sigma = 0.05,
  iter = 400, lr = 0.05))

log_err <- function(f) {
  e <- log(sweep(as.matrix(f$estimates[fit_set]), 2, truth_num, "/"))
  cbind(e, log_age = log(f$age / 10000))
}
e2_known_err <- log_err(e2_known)
e2_latent_err <- log_err(e2_latent)
utils::write.csv(round(e2_known_err, 3), file.path(out_dir, "m3_e2_known_logerr.csv"), row.names = FALSE)
utils::write.csv(round(e2_latent_err, 3), file.path(out_dir, "m3_e2_latent_logerr.csv"), row.names = FALSE)

# ---------------------------------------------------------------- E3 ----
# Chronosequence of 4 profiles (2, 5, 10, 20 kyr) sharing all rates.
ages3 <- c(2000, 5000, 10000, 20000)
obs3 <- observe_truth(pg_params(B = 4), ages3)
start3 <- random_start(1)
start3 <- lapply(start3, function(x) x$expand(4)$clone())
class(start3) <- "pg_params"
fit3 <- function(label, ...) timed(label, pg_fit(obs3, grid, fit = fit_set, start = start3,
  steps = steps, sigma = 0.05, iter = 400, lr = 0.05, ...))
e3 <- list(
  known = fit3("E3 ages known", age = ages3),
  latent = fit3("E3 ages latent", age = ages3 * 1.5, fit_age = TRUE, age_sd = 1),
  one_dated = fit3("E3 one profile dated", age = c(ages3[1:2] * 1.5, ages3[3], ages3[4] * 1.5),
                   fit_age = TRUE, age_sd = c(1, 1, 1e-3, 1))
)
e3_err <- do.call(rbind, lapply(names(e3), function(nm) {
  f <- e3[[nm]]
  r <- log(unlist(f$estimates[1, fit_set]) / truth_num)
  data.frame(case = nm, t(round(r, 3)), age_logerr = paste(round(log(f$age / ages3), 3), collapse = " "))
}))
utils::write.csv(e3_err, file.path(out_dir, "m3_e3_logerr.csv"), row.names = FALSE)

# ------------------------------------------------------------- figure ----
png(file.path(fig_dir, "m3_time_symmetry.png"), width = 1600, height = 800, res = 160)
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1))
plot(e2_latent_err[, "log_age"], rowMeans(e2_latent_err[, intersect(fit_set, rates)]),
     pch = 19, col = "#B5541C", xlab = "log(age estimate / true age)",
     ylab = "mean log(rate estimate / true rate)",
     main = "E2: one profile, age latent", xlim = c(-1, 1), ylim = c(-1, 1))
abline(0, -1, lty = 2, col = "grey40")
points(e2_known_err[, "log_age"], rowMeans(e2_known_err[, intersect(fit_set, rates)]),
       pch = 17, col = "#2C6E8F")
legend("topright", c("age latent", "age known", "symmetry: rate x c, age / c"),
       pch = c(19, 17, NA), lty = c(NA, NA, 2), col = c("#B5541C", "#2C6E8F", "grey40"), bty = "n")
bars <- sapply(e3, function(f) mean(abs(log(unlist(f$estimates[1, intersect(fit_set, rates)]) /
  truth_num[intersect(fit_set, rates)]))))
barplot(bars, names.arg = c("ages known", "ages latent", "one dated"), col = "#7A8B3C",
        ylab = "mean |log error| of rates", main = "E3: chronosequence (4 profiles)")
par(op)
dev.off()

# ------------------------------------------------------------ results ----
fmt <- function(x) paste(utils::capture.output(print(x)), collapse = "\n")
res <- c(
  "# M3 results: identifiability (synthetic twins)",
  "",
  sprintf("Generated by `dev/m3_identifiability.R` on %s. Grid %g m / %g m, %d steps, 8 observed horizons, 5 %% log-normal noise, sigma = 0.05.",
          format(Sys.Date()), grid$depth, grid$dz, steps),
  "",
  "## E1 local identifiability (prior sd 2, unconstrained scale)",
  "",
  "Summary (rank = number of Fisher eigenvalues above 1e-8 of the largest):",
  "", "```", fmt(e1_summary), "```", "",
  "Posterior sd / prior sd (1 = not informed by the data):",
  "", "```", fmt(round(e1_table, 2)), "```", "",
  sprintf("Largest |J v| along the time-symmetry direction (soc+clay, age unknown): %.2e.", null_alignment),
  "",
  "## E2 one profile, 8 random starts",
  "",
  "log(estimate / truth), age known:", "", "```", fmt(round(e2_known_err, 2)), "```", "",
  "log(estimate / truth), age latent (prior median 15 kyr, truth 10 kyr):", "", "```",
  fmt(round(e2_latent_err, 2)), "```", "",
  "## E3 chronosequence (2, 5, 10, 20 kyr), shared rates", "", "```", fmt(e3_err), "```", "",
  "![time symmetry](figures/m3_time_symmetry.png)"
)
writeLines(res, "design/m3-results.md")
message("done")
