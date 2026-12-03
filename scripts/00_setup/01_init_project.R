source("src/common/config_utils.R")
source("src/common/path_utils.R")

init_project_dirs <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)

  dirs <- c(
    cfg$paths$data_interim,
    cfg$paths$data_processed,
    cfg$paths$data_metadata,
    cfg$paths$logs,
    "results/preprocessing_eda/tables", "results/preprocessing_eda/figures",
    "results/anova_welch/tables", "results/anova_welch/figures",
    "results/pca/tables", "results/pca/figures",
    "results/mfa/tables", "results/mfa/figures",
    "results/within_style_mfa/tables", "results/within_style_mfa/figures",
    "results/permutation_sensitivity/tables", "results/permutation_sensitivity/figures",
    "results/integrated"
  )

  lapply(dirs, ensure_dir)
  invisible(TRUE)
}

init_project_dirs()
