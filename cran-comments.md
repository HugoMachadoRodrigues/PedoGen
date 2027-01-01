## Submission

This is a new submission.

## Test environments

* local: macOS (arm64), R 4.6.2
* GitHub Actions: macOS, Windows and Ubuntu (R release), Ubuntu (R devel and
  oldrel-1)

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.

The local machine adds a note on its own copy of HTML Tidy, too old to validate
the manual.

## The 'torch' backend

The models run on the 'torch' package, whose backend (libtorch) is
downloaded by the user with `torch::install_torch()`. Where it is not
installed, examples and tests that need it are skipped and the vignettes are
built without their results. The package never downloads it on its own. The
one call of `install_torch()` in the vignettes runs only on r-universe
(`MY_UNIVERSE` set). With the backend installed, the whole test suite runs on
GitHub Actions; the tests of more than four seconds have `skip_on_cran()`.
