set_reproducible_seed <- function(seed_value) {
  set.seed(seed_value)
  invisible(seed_value)
}
