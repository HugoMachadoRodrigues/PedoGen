# Skip a test file when the torch backend (libtorch) is not installed, e.g. on CRAN.
skip_if_no_torch <- function() {
  testthat::skip_if_not(torch::torch_is_installed(), "torch backend not installed")
}
