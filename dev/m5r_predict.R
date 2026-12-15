# M5 regional: the held-out folds predicted at the ages learned for their
# landform group (design.md, section 6.3).
# dev/m5r_run.R predicts a held-out pedon at the median of its age prior.
# Here it is predicted instead at the median of the latent ages fitted to
# the training pedons of its group (landform, else parent material), when
# the group has at least MIN_GROUP of them, else at the prior median.
# Usage (from the package root, after dev/m5r_run.R):
#   Rscript dev/m5r_predict.R
# Writes dev/output/m5r_predict.rds.
devtools::load_all(quiet = TRUE)
torch::torch_set_num_threads(as.integer(Sys.getenv("PG_THREADS", "2")))
source("dev/m5r_common.R")
MIN_GROUP <- 5
d <- readRDS("dev/output/m5r_data.rds")
pd <- d$pedons
rows <- list()
for (m in c("physics", "linear", "network", "flat")) for (k in 1:5) {
  f <- file.path("dev/output", sprintf("m5r_%d_%s.rds", k, m))
  if (!file.exists(f)) next
  r <- readRDS(f)
  grp <- pd$age_group[match(r$train, pd$pedon_key)]
  n <- table(grp)
  learned <- tapply(r$fit$age, grp, stats::median)
  te <- subset_pedons(d, which(pd$fold == k))
  g <- te$pedons$age_group
  prior <- if (m == "flat") rep(FLAT_AGE, nrow(te$pedons)) else te$pedons$age_prior
  age <- ifelse(g %in% names(n)[n >= MIN_GROUP], learned[g], prior)
  p <- pg_predict_dpl(r$fit, te$obs, GRID, age = unname(age), covariates = factors(te$pedons),
                      initial_clay = te$pedons$clay0, forcing = forcing_of(te$pedons))
  rows[[length(rows) + 1]] <- data.frame(model = m, fold = k, pedon_key = te$pedons$pedon_key[p$profile],
                                         top = p$top, bottom = p$bottom, soc = p$soc, clay = p$clay,
                                         pred_soc = p$pred_soc, pred_clay = p$pred_clay,
                                         age = unname(age)[p$profile])
  message(k, " / ", m, " done")
}
saveRDS(do.call(rbind, rows), "dev/output/m5r_predict.rds")
