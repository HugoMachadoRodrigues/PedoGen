# The check machines of CRAN allow two threads.
if (torch::torch_is_installed()) torch::torch_set_num_threads(min(2, torch::torch_get_num_threads()))

# Skip a test file when the torch backend (libtorch) is not installed, e.g. on CRAN.
skip_if_no_torch <- function() {
  testthat::skip_if_not(torch::torch_is_installed(), "torch backend not installed")
}
