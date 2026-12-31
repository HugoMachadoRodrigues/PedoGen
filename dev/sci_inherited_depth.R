# Does the carbon inherited from the parent material change with depth or with
# the material? (design.md, section 6.3 item 46). In the model it is one value
# for the column and for the region (c_inh), and it is 0.24 of the carbon at
# 60-100 cm and 0.38 at 100-200 cm (section 44 of m5-regional-results.md).
# No fit is made: the pools of the held-out pedons under linear_cm14xtg.
#
# Written on 2026-12-30 before any of the results was seen.
# 1. `where`: if sediments carry the carbon of buried soils, the horizons
#    described as buried (suffix b) hold more carbon than predicted, against
#    the other horizons below 60 cm at the same depth, with the interval above
#    zero. The same is given for the horizons below a lithologic discontinuity
#    (a number in front), the floodplains and the alluvium, with what the
#    RMSLE below 60 cm would gain if the mean error of the group were known:
#    the most that it can give.
# 2. `laws`: the inherited carbon times exp(a + ...), the coefficients found
#    on the other folds, on all their horizons:
#      level     a
#      depth     a + b depth
#      clay      a + c log(starting clay): the carbon comes with the clay
#      material  one a for each parent material, drawn to one another
#      all       the three together
#      buried    a + b if the horizon is buried: not known where no one dug
#    A law is worth new fits if it lowers the RMSLE of the carbon below 60 cm
#    by more than 1 % of it with its interval below zero, for the pedons not
#    told their topsoil or for those told, and by more than the same terms on
#    the whole carbon (`whole`): if not, it is not the inherited pool.
# 3. And it must not make the RMSE of the Delta-14C of the ISRaD profiles
#    below 60 cm worse by more than 10 per mil.
# Usage (from the package root, after dev/sci_deep_input.R pools and
# dev/sci_told_forest.R default):
#   Rscript dev/sci_inherited_depth.R <where|laws|known>
# After the results of 1 and 2 (the buried A horizons hold 3.5 times the carbon
# predicted, but are 1 % of the horizons):
# 4. `known`: for a profile already described, what the inherited carbon of
#    its buried A horizons has to be, found on the other folds, and what is
#    gained in those horizons. Not a rule: it says whether to give the function
#    a starting carbon by depth is of use to who has a buried soil.
part <- commandArgs(trailingOnly = TRUE)[1]
options(width = 150)
show <- function(x) print(x, digits = 3, row.names = FALSE)
rms <- function(e) sqrt(mean(e^2))
d <- readRDS("dev/output/m5r_data.rds")
bands <- function(n, block, B = 500) {
  k <- split(seq_len(n), block)
  set.seed(1)
  replicate(B, unlist(k[sample.int(length(k), replace = TRUE)], use.names = FALSE), simplify = FALSE)
}
ci <- function(v) stats::quantile(v, c(0.025, 0.975), names = FALSE, na.rm = TRUE)
versus <- function(e1, e0, bt) {
  b <- ci(vapply(bt, function(j) rms(e1[j]) - rms(e0[j]), 0))
  data.frame(before = rms(e0), after = rms(e1), difference = rms(e1) - rms(e0), low = b[1], high = b[2])
}

# the input of the fit is the 7th of dev/sci_deep_input.R; the inherited
# carbon does not know the input, so it is the same for the pedons told
SAME <- 7L
Z <- lapply(1:5, function(f) readRDS(sprintf("dev/output/m5r_deepinput_%d.rds", f)))
q <- do.call(rbind, lapply(1:5, function(f) {
  z <- Z[[f]]
  C <- z$C[[SAME]]
  data.frame(fold = f, i = z$i, top = z$top, bottom = z$bottom, y = z$y, Ci = C[, "Ci"], alone = rowSums(C),
             told = exp(readRDS(sprintf("dev/output/m5r_lowestdef_%d.rds", f))[[3]]))
}))
own <- match(paste(q$i, q$top, q$bottom), paste(d$obs$profile, d$obs$top, d$obs$bottom))
stopifnot(!anyNA(own), max(abs(Z[[1]]$C[[1]][, "Ci"] - Z[[1]]$C[[SAME]][, "Ci"])) < 1e-9)
q$name <- d$obs$hzn_desgn[own]
q <- q[is.finite(q$y), ]
p <- d$pedons[q$i, ]
q$mid <- (q$top + q$bottom) / 200
q$clay <- log(p$clay0 / stats::median(d$pedons$clay0))
q$material <- p$pm_group
q$block <- p$block
q$buried <- as.numeric(grepl("[A-Z][a-z0-9]*b", q$name) & !is.na(q$name))
q$other <- grepl("^[2-9]", q$name)
q$flood <- grepl("flood", p$landform, ignore.case = TRUE)
q$deep <- q$mid > 0.6
stopifnot(all(q$told > q$Ci), all(q$alone > q$Ci))

if (part == "where") {
  for (kind in c("alone", "told")) {
    z <- q[q$deep, ]
    e <- z$y - log(z[[kind]])
    # the error that is left at each depth
    e0 <- e - stats::fitted(stats::lm(e ~ stats::poly(z$mid, 2)))
    bt <- bands(nrow(z), z$block)
    G <- list(buried = z$buried == 1, "buried A" = z$buried == 1 & grepl("A", z$name), "other material" = z$other, floodplain = z$flood, alluvium = z$material == "alluvial",
              "in a pedon with a buried horizon" = z$i %in% z$i[z$buried == 1] & z$buried == 0)
    cat("\n", kind, ": horizons below 60 cm", nrow(z), ", RMSLE", format(rms(e), digits = 4), "\nError (measured less predicted, log) of the group less that of the others at the same depth, and what the RMSLE gains with it known\n")
    show(do.call(rbind, lapply(names(G), function(k) {
      g <- G[[k]]
      gap <- function(j) mean(e0[j][g[j]]) - mean(e0[j][!g[j]])
      b <- ci(vapply(bt, gap, 0))
      best <- e0
      best[g] <- e0[g] - mean(e0[g])
      best[!g] <- e0[!g] - mean(e0[!g])
      data.frame(group = k, horizons = sum(g), pedons = length(unique(z$i[g])), error = gap(seq_along(g)), low = b[1], high = b[2], gain = rms(best) - rms(e0))
    })))
  }
  # how much of the error is of the pedon, and how much jumps from one horizon
  # to the next: a stratified carbon would show in the second
  e <- (q$y - log(q$alone))[q$deep]
  i <- q$i[q$deep]
  many <- i %in% names(which(table(i) > 1))
  cat("\nVariance of the error below 60 cm: whole", format(stats::var(e[many]), digits = 3), ", within the pedons",
      format(sum((e[many] - stats::ave(e[many], i[many]))^2) / (sum(many) - length(unique(i[many]))), digits = 3), "\n")
}

if (part == "laws") {
  M <- stats::model.matrix(~ material - 1, q)
  TERMS <- list(level = NULL, depth = cbind(q$mid), clay = cbind(q$clay), material = M, all = cbind(q$mid, q$clay, M), buried = cbind(q$buried))
  # the material and the depth of the radiocarbon profiles
  RC <- readRDS("dev/output/m5r_chrono_training.rds")$radiocarbon
  rp <- RC$pedons[RC$obs$profile, ]
  rm <- (RC$obs$top + RC$obs$bottom) / 200
  rc <- log(rp$clay0 / stats::median(d$pedons$clay0))
  RM <- vapply(sub("^material", "", colnames(M)), function(k) as.numeric(rp$pm_group == k), numeric(nrow(rp)))
  RTERMS <- list(level = NULL, depth = cbind(rm), clay = cbind(rc), material = RM, all = cbind(rm, rc, RM))
  delta <- function(f, g) {
    r <- Z[[f]]$rc[[1]]
    1000 * ((rowSums(r$R) + r$R[, "Ri"] * (g - 1)) / (rowSums(r$C) + r$C[, "Ci"] * (g - 1)) - 1)
  }
  find <- function(X, j, base, whole) {
    X <- X[j, , drop = FALSE]
    loss <- function(b) {
      g <- b[1] + drop(X %*% b[-1])
      e <- if (whole) q$y[j] - log(base[j]) - g else q$y[j] - log(base[j] + q$Ci[j] * (exp(pmin(g, 5)) - 1))
      sum(e^2) + 5 * sum(b[-1]^2)
    }
    o <- stats::optim(numeric(ncol(X) + 1), loss, method = "BFGS", control = list(maxit = 500))
    stopifnot(o$convergence == 0)
    o$par
  }
  for (kind in c("alone", "told")) {
    base <- q[[kind]]
    e0 <- q$y - log(base)
    k <- which(q$deep)
    bt <- bands(length(k), q$block[k])
    B <- list()
    E <- list()
    out <- list()
    for (law in names(TERMS)) for (whole in c(FALSE, TRUE)) {
      X <- if (is.null(TERMS[[law]])) matrix(0, nrow(q), 0) else TERMS[[law]]
      e <- numeric(nrow(q))
      b <- lapply(1:5, function(f) find(X, which(q$fold != f), base, whole))
      for (f in 1:5) {
        j <- q$fold == f
        g <- b[[f]][1] + drop(X[j, , drop = FALSE] %*% b[[f]][-1])
        e[j] <- if (whole) e0[j] - g else q$y[j] - log(base[j] + q$Ci[j] * (exp(pmin(g, 5)) - 1))
      }
      n <- paste(law, if (whole) "whole" else "inherited")
      E[[n]] <- e
      B[[n]] <- b
      out[[n]] <- data.frame(law = law, on = if (whole) "whole" else "inherited", versus(e[k], e0[k], bt), all_depths = rms(e))
    }
    cat("\n", kind, ": carbon of the held-out horizons below 60 cm, against the reference (all depths:", format(rms(e0), digits = 4), ")\n")
    show(do.call(rbind, out))
    cat("The inherited pool against the whole carbon, same terms\n")
    show(do.call(rbind, lapply(names(TERMS), function(law) cbind(law = law, versus(E[[paste(law, "inherited")]][k], E[[paste(law, "whole")]][k], bt)))))
    cat("Coefficients on the inherited carbon, by fold (a, then the terms)\n")
    for (law in names(TERMS)) {
      m <- do.call(rbind, B[[paste(law, "inherited")]])
      colnames(m) <- c("a", switch(law, level = NULL, depth = "depth", clay = "clay", buried = "buried", material = sub("^material", "", colnames(M)), all = c("depth", "clay", sub("^material", "", colnames(M)))))
      cat(law, "\n")
      print(round(m, 2))
    }
    if (kind == "alone") {
      deep <- rm > 0.6
      score <- function(s, w) c(rms(s[w]), mean(s[w]))
      cat("Delta-14C of the radiocarbon profiles (per mil): RMSE and bias (measured less predicted), mean over the folds\n")
      show(do.call(rbind, lapply(c("reference", names(RTERMS)), function(law) {
        v <- vapply(1:5, function(f) {
          X <- if (law %in% c("reference", "level")) matrix(0, nrow(rp), 0) else RTERMS[[law]]
          b <- if (law == "reference") 0 else B[[paste(law, "inherited")]][[f]]
          s <- RC$obs$d14c - delta(f, exp(pmin(b[1] + drop(X %*% b[-1]), 5)))
          w <- Z[[f]]$rc_used[RC$obs$profile] & is.finite(s)
          old <- rp$age_prior > 1e5
          c(score(s, w & deep), score(s, w & rm <= 0.3), mean(s[w & deep & old]), mean(s[w & deep & !old]))
        }, numeric(6))
        m <- rowMeans(v)
        data.frame(law = law, rmse_deep = m[1], bias_deep = m[2], rmse_top = m[3], bias_top = m[4], bias_deep_old = m[5], bias_deep_younger = m[6])
      })))
    }
  }
}

if (part == "known") {
  a <- q$buried == 1 & grepl("A", q$name) & q$deep
  base <- q$alone
  # kg m-3 to add in a buried A horizon, one value for all, or a multiple of
  # the inherited carbon there
  e0 <- q$y - log(base)
  LAWS <- list("the same amount" = function(j, x) q$y[j] - log(base[j] + exp(x)),
               "a multiple of the inherited" = function(j, x) q$y[j] - log(base[j] + q$Ci[j] * exp(x)),
               "a multiple of the whole" = function(j, x) q$y[j] - log(base[j]) - x)
  bt <- bands(sum(a), q$block[a])
  cat("Buried A horizons below 60 cm:", sum(a), "in", length(unique(q$i[a])), "pedons and", length(unique(q$block[a])), "blocks; medians (kg m-3): measured",
      format(stats::median(exp(q$y[a])), digits = 3), ", predicted", format(stats::median(base[a]), digits = 3), ", of it inherited", format(stats::median(q$Ci[a]), digits = 3), "\n")
  show(do.call(rbind, lapply(names(LAWS), function(k) {
    x <- vapply(1:5, function(f) stats::optimize(function(x) sum(LAWS[[k]](which(a & q$fold != f), x)^2), c(-6, 8))$minimum, 0)
    e <- e0
    for (f in 1:5) {
      j <- which(a & q$fold == f)
      e[j] <- LAWS[[k]](j, x[f])
    }
    data.frame(added = k, least = min(exp(x)), most = max(exp(x)), versus(e[a], e0[a], bt), all_below_60 = rms(e[q$deep]) - rms(e0[q$deep]))
  })))
}
