# Test coverage of the package (covr) and the badge of the README.
# Usage (from the package root): Rscript dev/coverage.R
# Prints the coverage by file and rewrites the coverage badge in README.md.
Sys.setenv(NOT_CRAN = "true") # with the long tests
cv <- covr::package_coverage(quiet = TRUE)
print(cv)
pct <- covr::percent_coverage(cv)
col <- if (pct >= 90) "brightgreen" else if (pct >= 75) "green" else if (pct >= 60) "yellow" else "red"
badge <- sprintf("[![coverage](https://img.shields.io/badge/coverage-%.1f%%25-%s)](https://github.com/HugoMachadoRodrigues/PedoGen/blob/main/dev/coverage.R)",
                 pct, col)
readme <- readLines("README.md")
i <- grep("img.shields.io/badge/coverage", readme)
if (length(i)) readme[i] <- badge else readme <- append(readme, badge, after = grep("badges: end", readme) - 1)
writeLines(readme, "README.md")
cat(sprintf("Coverage %.1f %%; README badge updated.\n", pct))
