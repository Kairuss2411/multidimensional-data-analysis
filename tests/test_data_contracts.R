suppressPackageStartupMessages({
  library(readr)
})

source("src/common/config_utils.R")

run_data_contract_tests <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  req_files <- c(
    file.path(cfg$paths$data_processed, "master_dataset.csv"),
    file.path(cfg$paths$data_processed, "chemical_block.csv"),
    file.path(cfg$paths$data_processed, "sensory_block.csv"),
    file.path(cfg$paths$data_processed, "style_metadata.csv")
  )

  missing <- req_files[!file.exists(req_files)]
  if (length(missing) > 0) {
    stop("Missing required processed files:\n", paste(missing, collapse = "\n"))
  }

  message("Data contract tests passed.")
  invisible(TRUE)
}
