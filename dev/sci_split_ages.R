# Did the latent ages of the regional fits follow the error of the split
# step? Until 2026-12-21 the carbon decayed and was mixed one after the
# other, with an error that grows with the length of the step, that is with
# the age of the soil (design.md, section 4.4.1), so an age could fit the
# carbon through the error. This scores the carbon of the training pedons
# under one step, for the `linear` fits made with each step, at the fitted
# ages and at the prior: 0.5 * sum((log(pred) - log(obs))^2) / sigma^2.
# Usage: Rscript dev/sci_split_ages.R <fold> [package folder]
# The folder holds the version of the package whose step is used, by default
# this one; for the split step check out d6c4332 elsewhere
# (`git worktree add <folder> d6c4332`). The fits before are read from
# dev/output/split_step/.
args <- commandArgs(TRUE)
fold <- as.integer(args[1])
pkg <- if (length(args) > 1) args[2] else "."
devtools::load_all(pkg, quiet = TRUE)
source("dev/m5r_common.R")
d <- readRDS("dev/output/m5r_data.rds")
for (dir in c("dev/output/split_step", "dev/output")) {
  o <- readRDS(file.path(dir, sprintf("m5r_%d_linear.rds", fold)))
  tr <- subset_pedons(d, match(o$train, d$pedons$pedon_key))
  for (ages in c("fitted", "prior")) {
    p <- pg_predict_dpl(o$fit, tr$obs, GRID, age = if (ages == "fitted") o$fit$age else o$age_prior,
                        covariates = factors(tr$pedons), initial_clay = tr$pedons$clay0,
                        forcing = forcing_of(tr$pedons), vars = "soc")
    ok <- is.finite(p$soc) & p$soc > 0
    cat(sprintf("fold %d, fit of %s, %s ages: carbon misfit %.0f\n", fold, dir, ages,
                0.5 * sum(log(p$pred_soc[ok] / p$soc[ok])^2) / SETTINGS$sigma^2))
  }
}
