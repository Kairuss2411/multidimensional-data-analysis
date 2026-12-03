suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
})

source("src/common/config_utils.R")
source("src/common/seed_utils.R")
source("src/common/path_utils.R")
source("src/common/analysis_utils.R")

run_permutation_sensitivity <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  set_reproducible_seed(cfg$analysis$random_seed)

  ensure_dir("results/permutation_sensitivity/tables")
  ensure_dir("results/permutation_sensitivity/figures")

  perm_file <- "results/within_style_mfa/tables/permutation_rv_distribution.csv"
  summary_file <- "results/within_style_mfa/tables/permutation_test_summary.csv"
  sens_file <- "results/within_style_mfa/tables/sensitivity_rv_scenarios.csv"

  if (!file.exists(perm_file) || !file.exists(summary_file) || !file.exists(sens_file)) {
    out <- data.frame(
      status = "blocked",
      reason = "Run within-style MFA first to generate permutation/sensitivity artifacts"
    )
    readr::write_csv(out, "results/permutation_sensitivity/tables/permutation_module_status.csv")
    return(invisible(out))
  }

  perm <- readr::read_csv(perm_file, show_col_types = FALSE)
  summ <- readr::read_csv(summary_file, show_col_types = FALSE)
  sens <- readr::read_csv(sens_file, show_col_types = FALSE)

  readr::write_csv(perm, "results/permutation_sensitivity/tables/permutation_rv_distribution.csv")
  readr::write_csv(summ, "results/permutation_sensitivity/tables/permutation_test_summary.csv")
  readr::write_csv(sens, "results/permutation_sensitivity/tables/sensitivity_rv_scenarios.csv")

  p <- ggplot(perm, aes(x = rv_perm)) +
    geom_histogram(bins = 40, fill = "#636363", color = "white") +
    geom_vline(xintercept = summ$rv_observed_within[1], color = "#d7301f", linewidth = 1) +
    theme_minimal() +
    labs(
      title = "Permutation RV distribution (within-style)",
      subtitle = paste0("Observed RV = ", round(summ$rv_observed_within[1], 4), ", p = ", round(summ$p_value_one_sided[1], 4)),
      x = "RV under permutation",
      y = "Count"
    )

  safe_ggsave(
    "results/permutation_sensitivity/figures/permutation_rv_histogram.png",
    "results/permutation_sensitivity/figures/permutation_rv_histogram.pdf",
    p,
    width = 8,
    height = 5
  )

  p2 <- ggplot(sens, aes(x = scenario, y = rv)) +
    geom_col(fill = "#3182bd") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(title = "Sensitivity scenarios for RV", x = "Scenario", y = "RV")

  safe_ggsave(
    "results/permutation_sensitivity/figures/sensitivity_rv_scenarios.png",
    "results/permutation_sensitivity/figures/sensitivity_rv_scenarios.pdf",
    p2,
    width = 9,
    height = 5
  )

  out <- data.frame(status = "ok", n_perm = nrow(perm), p_value = summ$p_value_one_sided[1])
  readr::write_csv(out, "results/permutation_sensitivity/tables/permutation_module_status.csv")

  invisible(out)
}
