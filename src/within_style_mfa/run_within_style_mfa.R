suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(FactoMineR)
  library(ggplot2)
})

source("src/common/config_utils.R")
source("src/common/path_utils.R")
source("src/common/seed_utils.R")
source("src/common/analysis_utils.R")

run_within_style_mfa <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  set_reproducible_seed(cfg$analysis$random_seed)

  master <- readr::read_csv(file.path(cfg$paths$data_processed, "master_dataset_imputed.csv"), show_col_types = FALSE)
  mfa_analysis <- readr::read_csv(file.path(cfg$paths$data_processed, "mfa_analysis_dataset.csv"), show_col_types = FALSE)
  scaling_ref <- readr::read_csv("results/mfa/tables/mfa_baseline_scaling_reference.csv", show_col_types = FALSE)
  rv_global_tbl <- readr::read_csv("results/mfa/tables/mfa_rv_global.csv", show_col_types = FALSE)
  style_col <- cfg$input$style_column
  id_col <- cfg$input$id_columns[[1]]

  active_vars <- scaling_ref$variable
  master <- master %>% inner_join(mfa_analysis %>% select(any_of(c(id_col, style_col))), by = c(id_col, style_col))

  numeric_cols <- intersect(active_vars, names(master))

  if (!style_col %in% names(master) || length(numeric_cols) < 4) {
    warning("Missing style column or insufficient numeric variables")
    return(invisible(NULL))
  }

  # Within-style residualization
  residual_df <- master %>%
    group_by(.data[[style_col]]) %>%
    mutate(across(all_of(numeric_cols), ~ .x - mean(.x, na.rm = TRUE))) %>%
    ungroup()

  X <- residual_df %>% select(all_of(numeric_cols))
  X <- zscale_with_reference(X, scaling_ref)

  # Split groups using config patterns
  patterns_chem <- cfg$analysis$chemical_prefix_patterns
  if (is.null(patterns_chem)) patterns_chem <- c("^acet", "^CS2$", "^DES$", "^DMS$", "^ethyl", "^iso", "^pH$", "^glycerol$", "acid", "protein", "kcal", "^CO2", "^SO2")
  chem_vars <- unique(unlist(lapply(patterns_chem, function(p) grep(p, names(X), value = TRUE))))
  chem_vars <- intersect(chem_vars, names(X))
  sens_vars <- setdiff(names(X), chem_vars)
  group <- c(length(chem_vars), length(sens_vars))

  if (any(group == 0)) {
    warning("Cannot derive two active groups for within-style MFA")
    return(invisible(NULL))
  }

  mfa_ws <- FactoMineR::MFA(
    X[, c(chem_vars, sens_vars)],
    group = group,
    type = c("s", "s"),
    name.group = c("chemical", "sensory"),
    graph = FALSE
  )

  ensure_dir("results/within_style_mfa/tables")
  ensure_dir("results/within_style_mfa/figures")
  readr::write_csv(as.data.frame(mfa_ws$eig), "results/within_style_mfa/tables/within_style_mfa_eigenvalues.csv")
  readr::write_csv(as.data.frame(mfa_ws$group$contrib), "results/within_style_mfa/tables/within_style_mfa_group_contribution.csv")

  # RV comparison
  rv_within <- FactoMineR::coeffRV(X[, chem_vars], X[, sens_vars])
  rv_cmp <- data.frame(
    rv_global = rv_global_tbl$rv_global[1],
    rv_within_style = as.numeric(rv_within),
    delta_within_minus_global = as.numeric(rv_within) - rv_global_tbl$rv_global[1]
  )
  readr::write_csv(rv_cmp, "results/within_style_mfa/tables/rv_global_vs_within_style.csv")

  p_ws <- factoextra::fviz_mfa_ind(mfa_ws, habillage = as.factor(residual_df[[style_col]]), addEllipses = TRUE, repel = TRUE)
  safe_ggsave(
    "results/within_style_mfa/figures/within_style_mfa_individuals_dim1_dim2.png",
    "results/within_style_mfa/figures/within_style_mfa_individuals_dim1_dim2.pdf",
    p_ws,
    width = 10,
    height = 7
  )

  # Permutation test: shuffle sensory rows within each style
  n_perm <- cfg$analysis$permutation$n_perm
  rv_perm <- numeric(n_perm)
  style_levels <- unique(residual_df[[style_col]])
  Xc <- as.matrix(X[, chem_vars])
  Xs <- as.matrix(X[, sens_vars])

  for (b in seq_len(n_perm)) {
    idx_perm <- seq_len(nrow(Xs))
    for (st in style_levels) {
      idx <- which(residual_df[[style_col]] == st)
      idx_perm[idx] <- sample(idx, length(idx), replace = FALSE)
    }
    rv_perm[b] <- as.numeric(FactoMineR::coeffRV(Xc, Xs[idx_perm, , drop = FALSE]))
  }

  p_value <- (1 + sum(rv_perm >= as.numeric(rv_within))) / (n_perm + 1)
  perm_tbl <- data.frame(
    perm_id = seq_len(n_perm),
    rv_perm = rv_perm
  )
  readr::write_csv(perm_tbl, "results/within_style_mfa/tables/permutation_rv_distribution.csv")
  readr::write_csv(
    data.frame(rv_observed_within = as.numeric(rv_within), p_value_one_sided = p_value, n_perm = n_perm),
    "results/within_style_mfa/tables/permutation_test_summary.csv"
  )

  # Sensitivity analysis
  complete_case <- residual_df %>% select(all_of(c(chem_vars, sens_vars))) %>% stats::na.omit()
  rv_complete <- if (nrow(complete_case) > 10) FactoMineR::coeffRV(complete_case[, chem_vars], complete_case[, sens_vars]) else NA

  master_median <- readr::read_csv(file.path(cfg$paths$data_processed, "master_dataset.csv"), show_col_types = FALSE)
  master_median <- master_median %>% inner_join(mfa_analysis %>% select(any_of(c(id_col, style_col))), by = c(id_col, style_col))
  med_num <- median_impute_df(master_median %>% select(all_of(numeric_cols)))
  med_res <- bind_cols(master_median %>% select(all_of(style_col)), med_num) %>%
    group_by(.data[[style_col]]) %>%
    mutate(across(all_of(numeric_cols), ~ .x - mean(.x, na.rm = TRUE))) %>%
    ungroup()
  med_res_num <- zscale_with_reference(med_res %>% select(all_of(numeric_cols)), scaling_ref)
  rv_median <- FactoMineR::coeffRV(med_res_num[, chem_vars], med_res_num[, sens_vars])

  sensitivity_tbl <- data.frame(
    scenario = c("within_style_mean_impute_baseline", "within_style_complete_case", "within_style_median_impute"),
    rv = c(as.numeric(rv_within), as.numeric(rv_complete), as.numeric(rv_median))
  )
  readr::write_csv(sensitivity_tbl, "results/within_style_mfa/tables/sensitivity_rv_scenarios.csv")

  q2_lines <- c(
    "# Q2 Summary (Within-style MFA)",
    "",
    sprintf("RV global: %.4f", rv_cmp$rv_global[1]),
    sprintf("RV within-style: %.4f", rv_cmp$rv_within_style[1]),
    sprintf("Delta (within - global): %.4f", rv_cmp$delta_within_minus_global[1]),
    sprintf("Permutation p-value (one-sided): %.4f", p_value),
    "",
    "Interpretation anchor:",
    "- If RV remains high after style-centering, concordance is not only style-driven.",
    "- Sensitivity table quantifies robustness to preprocessing choices."
  )
  writeLines(q2_lines, "results/within_style_mfa/tables/q2_summary.md")

  invisible(mfa_ws)
}
