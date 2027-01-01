# Copy R data into a new tensor. `torch_tensor()` can return a tensor that
# reads the memory of an R matrix instead of copying it; once R frees that
# object (e.g. a temporary, or a local variable of a returning function) the
# tensor holds garbage. Cloning while the R object is still alive gives the
# tensor its own storage.
new_tensor <- function(x, dtype = torch::torch_float64(), device = "cpu") {
  torch::torch_tensor(x, dtype = dtype, device = device)$clone()
}

# The state of R's random numbers, to give it back to the user after a
# function has set a seed of its own (NULL: no random number drawn yet).
random_state <- function() get0(".Random.seed", envir = globalenv(), inherits = FALSE)

restore_random_state <- function(old) {
  if (is.null(old)) {
    rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", old, envir = globalenv())
  }
  invisible()
}
