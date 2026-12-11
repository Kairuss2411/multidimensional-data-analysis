suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(FactoMineR)
  library(factoextra)
  library(ggplot2)
})

source("src/common/config_utils.R")
source("src/common/path_utils.R")
source("src/common/seed_utils.R")
source("src/common/analysis_utils.R")

run_mfa_main <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  set_reproducible_seed(cfg$analysis$random_seed)

  chem <- readr::read_csv(file.path(cfg$paths$data_processed, "chemical_block.csv"), show_col_types = FALSE)
  sens <- readr::read_csv(file.path(cfg$paths$data_processed, "sensory_block.csv"), show_col_types = FALSE)
  style_df <- readr::read_csv(file.path(cfg$paths$data_processed, "style_metadata.csv"), show_col_types = FALSE)

  id_col <- cfg$input$id_columns[[1]]
  style_col <- cfg$input$style_column

  keep_cols_chem <- setdiff(names(chem)[sapply(chem, is.numeric)], c(id_col))
  keep_cols_sens <- setdiff(names(sens)[sapply(sens, is.numeric)], c(id_col))

  merged <- chem %>%
    select(any_of(c(id_col, keep_cols_chem))) %>%
    inner_join(sens %>% select(any_of(c(id_col, keep_cols_sens))), by = id_col) %>%
    inner_join(style_df, by = id_col)

  X <- merged %>% select(any_of(c(keep_cols_chem, keep_cols_sens)))
  X <- X %>% select(where(is.numeric)) %>% mean_impute_df()
  X <- X %>% select(where(~ stats::sd(.x, na.rm = TRUE) > 0))

  if (ncol(X) < 4) {
    warning("Not enough numeric columns for MFA.")
    return(invisible(NULL))
  }

  group <- c(length(intersect(keep_cols_chem, names(X))), length(intersect(keep_cols_sens, names(X))))
  group <- group[group > 0]

  mfa <- FactoMineR::MFA(
    X,
    group = group,
    type = rep("s", length(group)),
    name.group = c("chemical", "sensory")[seq_along(group)],
    graph = FALSE
  )

  ensure_dir("results/mfa/tables")
  ensure_dir("results/mfa/figures")

  readr::write_csv(as.data.frame(mfa$eig), "results/mfa/tables/mfa_eigenvalues.csv")
  readr::write_csv(as.data.frame(mfa$group$contrib), "results/mfa/tables/mfa_group_contribution.csv")
  readr::write_csv(as.data.frame(mfa$quanti.var$contrib), "results/mfa/tables/mfa_variable_contribution.csv")
  readr::write_csv(as.data.frame(mfa$partial.axes$coord), "results/mfa/tables/mfa_partial_axes_coordinates.csv")
  readr::write_csv(as.data.frame(mfa$ind$coord), "results/mfa/tables/mfa_individual_coordinates.csv")
  if (!is.null(mfa$ind$coord.partiel)) {
    part_ind <- as.data.frame(mfa$ind$coord.partiel)
    readr::write_csv(part_ind, "results/mfa/tables/mfa_partial_individuals_coordinates.csv")
  }

  # RV coefficient between chemical and sensory blocks
  rv_stats <- compute_rv_stats(X[, intersect(keep_cols_chem, names(X))], X[, intersect(keep_cols_sens, names(X))])
  rv_tbl <- data.frame(
    rv_global = rv_stats$rv,
    rv_std = rv_stats$rv_std,
    rv_null_mean = rv_stats$rv_null_mean,
    rv_null_variance = rv_stats$rv_null_variance,
    rv_null_skewness = rv_stats$rv_null_skewness,
    p_value_asymptotic = rv_stats$p_value_asymptotic
  )
  readr::write_csv(rv_tbl, "results/mfa/tables/mfa_rv_global.csv")

  p <- factoextra::fviz_mfa_var(mfa, "group")
  safe_ggsave(
    "results/mfa/figures/mfa_group_contribution.png",
    "results/mfa/figures/mfa_group_contribution.pdf",
    p,
    width = 8,
    height = 5
  )

  p_ind <- factoextra::fviz_mfa_ind(mfa, habillage = as.factor(merged[[style_col]]), addEllipses = TRUE, repel = TRUE)
  safe_ggsave(
    "results/mfa/figures/mfa_individuals_dim1_dim2.png",
    "results/mfa/figures/mfa_individuals_dim1_dim2.pdf",
    p_ind,
    width = 10,
    height = 7
  )

  # Save a baseline scaling reference for within-style MFA comparability
  scaling_ref <- data.frame(
    variable = names(X),
    mean = sapply(X, mean, na.rm = TRUE),
    sd = sapply(X, sd, na.rm = TRUE)
  )
  readr::write_csv(scaling_ref, "results/mfa/tables/mfa_baseline_scaling_reference.csv")

  # Save analysis set used by MFA for strict comparability
  analysis_set <- bind_cols(
    merged %>% select(any_of(c(id_col, style_col))),
    X
  )
  readr::write_csv(analysis_set, "data/processed/mfa_analysis_dataset.csv")

  # Optional HCPC
  hcpc_done <- FALSE
  hcpc_note <- "HCPC skipped"
  if (nrow(X) >= 30) {
    hcpc <- tryCatch({
      FactoMineR::HCPC(mfa, graph = FALSE)
    }, error = function(e) NULL)
    if (!is.null(hcpc)) {
      hcpc_done <- TRUE
      hcpc_note <- "HCPC computed"
      readr::write_csv(as.data.frame(hcpc$data.clust), "results/mfa/tables/hcpc_clusters.csv")
    }
  }
  readr::write_csv(data.frame(hcpc_done = hcpc_done, note = hcpc_note), "results/mfa/tables/hcpc_status.csv")

  # Q1 analytical note
  eig <- as.data.frame(mfa$eig)
  q1_lines <- c(
    "# Q1 Summary (MFA)",
    "",
    sprintf("RV global between chemical and sensory blocks: %.4f", rv_stats$rv),
    sprintf("Standardized RV (RVstd): %.4f", rv_stats$rv_std),
    sprintf("Expected RV under independence: %.4f", rv_stats$rv_null_mean),
    sprintf("Asymptotic p-value (FactoMineR::coeffRV): %.3g", rv_stats$p_value_asymptotic),
    sprintf("Dim1 explained variance (%%): %.2f", eig[1, 2]),
    sprintf("Dim2 explained variance (%%): %.2f", eig[2, 2]),
    sprintf("HCPC status: %s", hcpc_note),
    "",
    "Interpretation anchor:",
    "- RV reflects the degree of concordance between the two profiles.",
    "- Group and variable contributions identify shared vs block-specific variation."
  )
  writeLines(q1_lines, "results/mfa/tables/q1_summary.md")

  invisible(mfa)
}
