project_root <- function() {
  normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

path_in_project <- function(...) {
  file.path(project_root(), ...)
}

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}
