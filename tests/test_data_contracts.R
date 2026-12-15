suppressPackageStartupMessages({
  library(readr)
})

source("src/common/config_utils.R")

run_data_contract_tests <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  id_cols <- unlist(cfg$input$id_columns)
  id_col <- id_cols[[1]]
  style_col <- cfg$input$style_column

  req_files <- c(
    file.path(cfg$paths$data_processed, "master_dataset.csv"),
    file.path(cfg$paths$data_processed, "master_dataset_imputed.csv"),
    file.path(cfg$paths$data_processed, "master_dataset_scaled.csv"),
    file.path(cfg$paths$data_processed, "baseline_scaling_reference.csv"),
    file.path(cfg$paths$data_processed, "chemical_block.csv"),
    file.path(cfg$paths$data_processed, "sensory_block.csv"),
    file.path(cfg$paths$data_processed, "style_metadata.csv"),
    file.path(cfg$paths$data_metadata, "missingness_by_variable.csv"),
    file.path(cfg$paths$data_metadata, "outlier_iqr_counts.csv"),
    file.path(cfg$paths$data_metadata, "chemical_negative_values.csv"),
    file.path(cfg$paths$data_metadata, "variable_dictionary_analysis.csv")
  )

  missing <- req_files[!file.exists(req_files)]
  if (length(missing) > 0) {
    stop("Missing required processed/metadata files:\n", paste(missing, collapse = "\n"))
  }

  # ---- Module 01 contracts: all 120 active vars preserved, 69 missing cells, no ID leaks ----
  dict <- readr::read_csv(file.path(cfg$paths$data_metadata, "variable_dictionary_analysis.csv"), show_col_types = FALSE)
  if (nrow(dict) != 120L || sum(dict$block == "chemical") != 70L || sum(dict$block == "sensory") != 50L) {
    stop(sprintf("variable_dictionary_analysis.csv must list 70 chemical + 50 sensory = 120 vars, found %d", nrow(dict)))
  }
  if (any(dict$variable %in% c(id_cols, style_col))) {
    stop("ID or style column leaked into variable_dictionary_analysis.csv")
  }

  miss_tbl <- readr::read_csv(file.path(cfg$paths$data_metadata, "missingness_by_variable.csv"), show_col_types = FALSE)
  if (nrow(miss_tbl) != 120L || sum(miss_tbl$missing_n) != 69L) {
    stop(sprintf("missingness_by_variable.csv must cover 120 vars with 69 missing cells, found %d vars / %d missing",
                 nrow(miss_tbl), sum(miss_tbl$missing_n)))
  }

  neg_tbl <- readr::read_csv(file.path(cfg$paths$data_metadata, "chemical_negative_values.csv"), show_col_types = FALSE)
  if (nrow(neg_tbl) != 3L || !setequal(unique(neg_tbl$variable), c("betaglucan.mg.L.", "unfermentables"))) {
    stop("chemical_negative_values.csv must report the 3 negative calibrated chemical cells (betaglucan.mg.L., unfermentables)")
  }
  out_iqr <- readr::read_csv(file.path(cfg$paths$data_metadata, "outlier_iqr_counts.csv"), show_col_types = FALSE)
  if (!all(c("negative_value_n", "min_value", "max_value") %in% names(out_iqr))) {
    stop("outlier_iqr_counts.csv must include negative_value_n, min_value, and max_value")
  }

  master_raw <- readr::read_csv(file.path(cfg$paths$data_processed, "master_dataset.csv"), show_col_types = FALSE)
  if (any(grepl("_(chem|sens)$", names(master_raw)))) {
    stop("master_dataset.csv contains duplicated _chem/_sens columns from join")
  }
  if (!all(c(id_cols, style_col, dict$variable) %in% names(master_raw))) {
    stop("master_dataset.csv is missing required key or active columns")
  }

  master_imp <- readr::read_csv(file.path(cfg$paths$data_processed, "master_dataset_imputed.csv"), show_col_types = FALSE)
  master_scl <- readr::read_csv(file.path(cfg$paths$data_processed, "master_dataset_scaled.csv"), show_col_types = FALSE)
  base_ref <- readr::read_csv(file.path(cfg$paths$data_processed, "baseline_scaling_reference.csv"), show_col_types = FALSE)
  if (!all(dict$variable %in% names(master_imp)) || anyNA(master_imp[, dict$variable])) {
    stop("master_dataset_imputed.csv must contain all 120 active variables with zero NAs")
  }
  if (!all(dict$variable %in% names(master_scl)) || anyNA(master_scl[, dict$variable])) {
    stop("master_dataset_scaled.csv must contain all 120 active variables with zero NAs")
  }
  if (!identical(base_ref$variable, dict$variable)) {
    stop("baseline_scaling_reference.csv variables differ from the 120 active variables")
  }

  # ---- EDA contracts: no ID columns in descriptive summaries ----
  eda_sum <- readr::read_csv("results/preprocessing_eda/tables/eda_numeric_summary.csv", show_col_types = FALSE)
  eda_desc <- readr::read_csv("results/preprocessing_eda/tables/descriptive_by_block.csv", show_col_types = FALSE)
  if (nrow(eda_sum) != 120L || any(eda_sum$variable %in% c(id_cols, "beer_chem", "beer_sens"))) {
    stop("eda_numeric_summary.csv must contain exactly 120 active variables and no ID columns")
  }
  if (nrow(eda_desc) != 120L || any(eda_desc$variable %in% id_cols)) {
    stop("descriptive_by_block.csv must contain exactly 120 active variables and no ID columns")
  }
  if (!file.exists("results/preprocessing_eda/figures/corr_heatmap_chemical_top25_mean_abs_r.png") ||
      !file.exists("results/preprocessing_eda/figures/corr_heatmap_sensory_top25_mean_abs_r.png")) {
    stop("Renamed mean-|r| correlation heatmap figures are missing")
  }

  # ---- MFA output schema contracts: explicit identifier columns ----
  mfa_eig <- readr::read_csv("results/mfa/tables/mfa_eigenvalues.csv", show_col_types = FALSE)
  mfa_grp <- readr::read_csv("results/mfa/tables/mfa_group_contribution.csv", show_col_types = FALSE)
  mfa_var <- readr::read_csv("results/mfa/tables/mfa_variable_contribution.csv", show_col_types = FALSE)
  mfa_ind <- readr::read_csv("results/mfa/tables/mfa_individual_coordinates.csv", show_col_types = FALSE)
  if (!all(c("dimension", "eigenvalue", "percentage of variance") %in% names(mfa_eig)) ||
      !"group" %in% names(mfa_grp) ||
      !all(c("variable", "block") %in% names(mfa_var)) || nrow(mfa_var) != 120L ||
      !all(c("beer_id", "beer", "style", "Dim.1", "Dim.2") %in% names(mfa_ind)) || nrow(mfa_ind) != 250L) {
    stop("MFA canonical output tables are missing required identifier columns or row counts")
  }
  if (!file.exists("results/mfa/tables/q1_sensitivity.csv") ||
      !file.exists("results/mfa/tables/hcpc_cluster_summary.csv") ||
      !file.exists("results/mfa/tables/hcpc_stability.csv") ||
      !file.exists("results/mfa/tables/hcpc_subsample_stability.csv")) {
    stop("Missing Q1 sensitivity or HCPC stability tables")
  }
  q1_sens <- readr::read_csv("results/mfa/tables/q1_sensitivity.csv", show_col_types = FALSE)
  req_q1_scen <- c("baseline", "omit_extreme_99pct_ss",
                   paste0("omit_top", cfg$analysis$mfa$sensitivity_top_dim2_n, "_dim2"),
                   "median_impute", "drop_overall_barnyard",
                   "drop_sensory_all", "drop_all_overall_barnyard",
                   "log1p", "winsor", "rank")
  if (!all(req_q1_scen %in% q1_sens$scenario) || !"rv2_global" %in% names(q1_sens)) {
    stop("q1_sensitivity.csv is missing required scenarios or rv2_global column")
  }
  ext_tbl <- readr::read_csv("results/mfa/tables/extreme_values.csv", show_col_types = FALSE)
  if (!all(c("extreme_value", "tail", "pct_ss") %in% names(ext_tbl)) ||
      !all(ext_tbl$tail[ext_tbl$variable %in% c("ethanol..v.v.", "kcalperc")] == "lower")) {
    stop("extreme_values.csv must detect two-sided extremes including lower-tail ethanol..v.v. and kcalperc")
  }
  if (!all(c("dim2_phi_same_dim", "dim2_best_match_dim", "dim2_best_match_phi") %in% names(q1_sens))) {
    stop("q1_sensitivity.csv must report Tucker-phi axis matching for Dim 2")
  }
  q1_cong_file <- "results/mfa/tables/q1_sensitivity_axis_congruence.csv"
  if (!file.exists(q1_cong_file)) stop("Missing ", q1_cong_file)
  q1_cong <- readr::read_csv(q1_cong_file, show_col_types = FALSE)
  base_cong <- q1_cong[q1_cong$scenario == "baseline" & q1_cong$baseline_dim == q1_cong$scenario_dim, ]
  if (any(q1_cong$abs_tucker_phi < 0 | q1_cong$abs_tucker_phi > 1 + 1e-10) ||
      nrow(base_cong) == 0L || any(abs(base_cong$abs_tucker_phi - 1) > 1e-8)) {
    stop("Tucker phi must lie in [0, 1] and equal 1 on the baseline diagonal")
  }
  hcpc_stab <- readr::read_csv("results/mfa/tables/hcpc_stability.csv", show_col_types = FALSE)
  if (!any(grepl("_fixed_k", hcpc_stab$scenario)) || !any(grepl("_refit_mfa_", hcpc_stab$scenario))) {
    stop("hcpc_stability.csv must separate fixed-K and refit-MFA subsampling")
  }
  hcpc_sum <- readr::read_csv("results/mfa/tables/hcpc_cluster_summary.csv", show_col_types = FALSE)
  if (nrow(hcpc_stab) < 4L || anyNA(hcpc_stab$mean_silhouette) || !"mean_silhouette" %in% names(hcpc_sum)) {
    stop("HCPC stability or cluster summary tables are incomplete")
  }
  c8 <- hcpc_sum[hcpc_sum$n_beers == 5L, , drop = FALSE]
  if (nrow(c8) == 1L && grepl("\\.\\.\\.", c8$top_styles[1])) {
    stop("5-beer HCPC cluster style list should not be truncated")
  }

  # ---- RV result contracts: consistent Q1/Q2 scale, permutation p-value exact ----
  rv_global_file <- "results/mfa/tables/mfa_rv_global.csv"
  perm_dist_file <- "results/within_style_mfa/tables/permutation_rv_distribution.csv"
  perm_summary_file <- "results/within_style_mfa/tables/permutation_test_summary.csv"
  rv_cmp_file <- "results/within_style_mfa/tables/rv_global_vs_within_style.csv"
  ol_file <- "results/within_style_mfa/tables/sensitivity_outliers_log.csv"
  ws_infl_file <- "results/within_style_mfa/tables/within_style_influential_individuals.csv"
  ws_chem_infl_file <- "results/within_style_mfa/tables/within_style_chem_pc1_influential_contrib.csv"
  ws_per_style_file <- "results/within_style_mfa/tables/within_style_rv_by_style.csv"
  rv_files <- c(rv_global_file, perm_dist_file, perm_summary_file, rv_cmp_file,
                ol_file, ws_infl_file, ws_chem_infl_file, ws_per_style_file)
  missing_rv <- rv_files[!file.exists(rv_files)]
  if (length(missing_rv) > 0) {
    stop("Missing RV/within-style result files:\n", paste(missing_rv, collapse = "\n"))
  }

  rv_global <- readr::read_csv(rv_global_file, show_col_types = FALSE)
  perm_dist <- readr::read_csv(perm_dist_file, show_col_types = FALSE)
  perm_summary <- readr::read_csv(perm_summary_file, show_col_types = FALSE)
  rv_cmp <- readr::read_csv(rv_cmp_file, show_col_types = FALSE)
  ol_tbl <- readr::read_csv(ol_file, show_col_types = FALSE)

  for (tbl_name in c("mfa_rv_global", "permutation_test_summary", "rv_global_vs_within_style")) {
    tbl <- switch(tbl_name,
      mfa_rv_global = rv_global,
      permutation_test_summary = perm_summary,
      rv_global_vs_within_style = rv_cmp
    )
    if (nrow(tbl) != 1) stop(sprintf("%s must have exactly 1 row, found %d", tbl_name, nrow(tbl)))
  }

  if (abs(rv_global$rv_global[1] - rv_cmp$rv_global_q1_scale[1]) > 1e-8) {
    stop(sprintf(
      "Q1 mfa_rv_global (%.6f) disagrees with Q2 rv_global_q1_scale (%.6f)",
      rv_global$rv_global[1], rv_cmp$rv_global_q1_scale[1]
    ))
  }

  rv_values <- c(
    rv_global$rv_global, rv_cmp$rv_within_style, perm_summary$rv_observed_within,
    perm_dist$rv_perm, ol_tbl$rv_global, ol_tbl$rv_within_style
  )
  if (any(is.na(rv_values)) || any(rv_values < 0 | rv_values > 1)) {
    stop("RV values must lie in [0, 1]")
  }
  if (!all(c("omit_influential_6", "log1p_chemical", "median_impute",
             "drop_overall_barnyard", "drop_sensory_all", "drop_all_overall_barnyard") %in% ol_tbl$scenario) ||
      any(ol_tbl$p_value_perm <= 0 | ol_tbl$p_value_perm > 1) ||
      !all(c("rv2_within_style", "perm_z_score", "ws_dim1_phi_same", "ws_dim2_phi_same",
             "ws_new_dim2_best_base_dim", "ws_new_dim2_best_base_phi") %in% names(ol_tbl))) {
    stop("sensitivity_outliers_log.csv must contain valid outlier, log1p, median_impute, drop_overall_barnyard, drop_sensory_all, drop_all_overall_barnyard scenarios and Tucker congruence columns")
  }
  ws_cong_file <- "results/within_style_mfa/tables/within_style_sensitivity_axis_congruence.csv"
  if (!file.exists(ws_cong_file)) stop("Missing ", ws_cong_file)
  ws_cong <- readr::read_csv(ws_cong_file, show_col_types = FALSE)
  if (any(ws_cong$abs_tucker_phi < 0 | ws_cong$abs_tucker_phi > 1 + 1e-10)) {
    stop("within_style_sensitivity_axis_congruence.csv Tucker phi must lie in [0, 1]")
  }
  ws_chem_infl <- readr::read_csv(ws_chem_infl_file, show_col_types = FALSE)
  if (nrow(ws_chem_infl) != 6L || any(!is.finite(ws_chem_infl$ws_dim1_contrib_pct))) {
    stop("within_style_chem_pc1_influential_contrib.csv must cover all 6 chemical PC1 influential beers")
  }
  per_style_tbl <- readr::read_csv(ws_per_style_file, show_col_types = FALSE)
  if (nrow(per_style_tbl) != 13L || !all(c("rv", "rv2", "p_value_perm", "p_value_holm",
                                           "p_value_rv2_perm", "p_value_rv2_holm") %in% names(per_style_tbl))) {
    stop("within_style_rv_by_style.csv must contain 13 styles (n >= 10) with RV, RV2, p and Holm p")
  }
  if (!all(c("rv_excl_pc1", "p_value_perm_excl_pc1", "p_value_holm_excl_pc1",
             "rv_excl_pc1_restd", "p_value_perm_excl_pc1_restd", "p_value_holm_excl_pc1_restd") %in% names(per_style_tbl))) {
    stop("within_style_rv_by_style.csv must include the pre-specified 6-outlier Q1-scale and re-standardized sensitivity columns")
  }
  unchanged_st <- is.na(per_style_tbl$excluded_pc1_beers) | !nzchar(per_style_tbl$excluded_pc1_beers)
  if (any(abs(per_style_tbl$p_value_perm[unchanged_st] - per_style_tbl$p_value_perm_excl_pc1[unchanged_st]) > 1e-12)) {
    stop("Unchanged styles must keep identical permutation p-values on the fixed Q1 scale")
  }
  if (any(abs(stats::p.adjust(per_style_tbl$p_value_perm, "holm") - per_style_tbl$p_value_holm) > 1e-12)) {
    stop("within_style_rv_by_style.csv Holm p-values do not match p.adjust()")
  }

  n_perm <- nrow(perm_dist)
  expected_hits <- sum(perm_dist$rv_perm >= perm_summary$rv_observed_within - 1e-12)
  expected_p <- (1 + expected_hits) / (n_perm + 1)
  if (n_perm != perm_summary$n_perm || expected_hits != perm_summary$n_perm_ge_observed ||
      abs(expected_p - perm_summary$p_value_one_sided) > 1e-12) {
    stop(sprintf(
      "Permutation p-value %.6f does not match distribution-derived %.6f",
      perm_summary$p_value_one_sided, expected_p
    ))
  }

  # Within-style MFA must use exactly the variables of the global MFA.
  ws_groups <- readr::read_csv("results/within_style_mfa/tables/within_style_variable_groups.csv", show_col_types = FALSE)
  global_vars <- readr::read_csv("results/mfa/tables/mfa_baseline_scaling_reference.csv", show_col_types = FALSE)$variable
  if (!identical(ws_groups$variable, global_vars)) {
    stop("Within-style variable set/order differs from the global MFA")
  }

  # Within-style RV must be on the Q1 scale: Q1 data divided by Q1 SD, then
  # style-centered, without re-standardization (proposal section 5.2).
  analysis <- readr::read_csv(file.path(cfg$paths$data_processed, "mfa_analysis_dataset.csv"), show_col_types = FALSE)
  z <- sweep(as.matrix(analysis[, ws_groups$variable]), 2, apply(analysis[, ws_groups$variable], 2, stats::sd), "/")
  style <- as.character(analysis[[style_col]])
  z_ws <- z - apply(z, 2, function(x) stats::ave(x, style))
  chem <- ws_groups$variable[ws_groups$group == "chemical"]
  sens <- ws_groups$variable[ws_groups$group == "sensory"]
  rv_expected <- c(
    global = as.numeric(FactoMineR::coeffRV(z[, chem], z[, sens])$rv),
    within = as.numeric(FactoMineR::coeffRV(z_ws[, chem], z_ws[, sens])$rv)
  )
  rv_reported <- c(global = rv_cmp$rv_global_q1_scale, within = rv_cmp$rv_within_style)
  if (any(abs(rv_expected - rv_reported) > 1e-8)) {
    stop(sprintf(
      "RV not on the Q1 scale: expected global %.6f / within %.6f, reported %.6f / %.6f",
      rv_expected["global"], rv_expected["within"], rv_reported["global"], rv_reported["within"]
    ))
  }

  # Reconstruct residual inertia and verify agreement by matching the two sets of beer scores by ID.
  ws_tables <- "results/within_style_mfa/tables"
  inertia <- readr::read_csv(file.path(ws_tables, "within_style_block_inertia.csv"), show_col_types = FALSE)
  groups <- list(chemical = chem, sensory = sens)
  expected_within <- vapply(groups, function(vars) sum(z_ws[, vars]^2), numeric(1))
  expected_total <- vapply(groups, function(vars) sum(scale(z[, vars], scale = FALSE)^2), numeric(1))
  n_obs_ws <- nrow(z)
  n_styles_ws <- length(unique(style))
  expected_between_adj <- 1 - (expected_within / expected_total) * (n_obs_ws - 1) / (n_obs_ws - n_styles_ws)
  if (!identical(inertia$group, names(groups)) ||
      !isTRUE(all.equal(inertia$within_inertia, unname(expected_within))) ||
      !isTRUE(all.equal(inertia$total_inertia, unname(expected_total))) ||
      !isTRUE(all.equal(inertia$within_fraction, unname(expected_within / expected_total))) ||
      !isTRUE(all.equal(inertia$between_fraction_adj, unname(expected_between_adj))) ||
      any(inertia$max_abs_style_mean > 1e-8)) {
    stop("Within-style block inertia does not match the Q1-scale residuals")
  }

  partial <- readr::read_csv(file.path(ws_tables, "within_style_mfa_partial_individuals.csv"), show_col_types = FALSE)
  agreement <- readr::read_csv(file.path(ws_tables, "within_style_mfa_axis_agreement.csv"), show_col_types = FALSE)
  scores <- readr::read_csv(file.path(ws_tables, "within_style_mfa_individual_coordinates.csv"), show_col_types = FALSE)
  if (!identical(scores$beer_id, analysis[[id_col]]) ||
      !identical(scores$style, style) ||
      nrow(partial) != 2L * nrow(scores)) {
    stop("Within-style score rows differ from the Q1 beers")
  }
  score_dims <- setdiff(names(scores), c("beer_id", "style"))
  partial_scores <- lapply(names(groups), function(group) {
    block <- partial[partial$group == group, , drop = FALSE]
    block <- block[match(scores$beer_id, block$beer_id), , drop = FALSE]
    if (!identical(block$beer_id, scores$beer_id) || !identical(block$style, style)) {
      stop("Within-style partial scores are missing or misaligned")
    }
    as.matrix(block[, score_dims])
  })
  expected_agreement <- diag(stats::cor(partial_scores[[1]], partial_scores[[2]]))
  expected_rank_agreement <- diag(stats::cor(partial_scores[[1]], partial_scores[[2]], method = "spearman"))
  if (!identical(as.integer(agreement$dimension), seq_along(score_dims)) ||
      !isTRUE(all.equal(as.matrix(scores[, score_dims]), (partial_scores[[1]] + partial_scores[[2]]) / 2)) ||
      !isTRUE(all.equal(agreement$pearson_r, unname(expected_agreement))) ||
      !isTRUE(all.equal(agreement$spearman_rho, unname(expected_rank_agreement)))) {
    stop("Within-style axis agreement does not match the paired partial scores")
  }

  # Block PCA must use exactly the global-MFA variables of its block (no ID
  # columns), and its eigenvalues must be the full correlation spectrum.
  pca_tables <- "results/pca/tables"
  for (block in names(groups)) {
    loadings <- readr::read_csv(file.path(pca_tables, sprintf("pca_%s_variable_loadings.csv", block)), show_col_types = FALSE)
    if (!identical(loadings$variable, groups[[block]])) {
      stop(sprintf("PCA %s variables differ from the global MFA %s group", block, block))
    }
    eig <- readr::read_csv(file.path(pca_tables, sprintf("pca_%s_eigenvalues.csv", block)), show_col_types = FALSE)
    expected_eig <- eigen(stats::cor(analysis[, groups[[block]]]), symmetric = TRUE, only.values = TRUE)$values
    if (nrow(eig) != length(groups[[block]]) || !isTRUE(all.equal(eig$eigenvalue, expected_eig)) ||
        abs(sum(eig$`percentage of variance`) - 100) > 1e-8) {
      stop(sprintf("PCA %s eigenvalues do not match the correlation matrix of the Q1 data", block))
    }
    ind <- readr::read_csv(file.path(pca_tables, sprintf("pca_%s_individual_coordinates.csv", block)), show_col_types = FALSE)
    if (!setequal(ind$beer_id, analysis[[id_col]])) {
      stop(sprintf("PCA %s individuals differ from the Q1 beers", block))
    }
    style_meta <- readr::read_csv(file.path(cfg$paths$data_processed, "style_metadata.csv"), show_col_types = FALSE,
                                  col_types = readr::cols(beer_id = readr::col_character()))
    ind_ids <- as.character(ind$beer_id)
    if (!identical(ind$style, style_meta[[style_col]][match(ind_ids, style_meta$beer_id)])) {
      stop(sprintf("PCA %s individual styles are misaligned with style_metadata.csv", block))
    }
    Z <- scale(as.matrix(analysis[match(ind_ids, as.character(analysis[[id_col]])), groups[[block]]]))
    Z <- Z * sqrt(nrow(Z) / (nrow(Z) - 1))
    ld <- as.matrix(loadings[, grep("^Dim", names(loadings))])
    proj <- Z %*% sweep(ld, 2, sqrt(eig$eigenvalue[seq_len(ncol(ld))]), "/")
    if (!isTRUE(all.equal(unname(proj), unname(as.matrix(ind[, colnames(ld)])), tolerance = 1e-6))) {
      stop(sprintf("PCA %s scores do not match data x loadings", block))
    }
  }

  # Verify MFA separate.analyses leading eigenvalues match block PCA lambda_1
  # exactly (type = c("s", "s") avoids the (n-1)/n discrepancy).
  mfa_fit <- readRDS("results/mfa/fit.rds")
  pca_chem_eig1 <- readr::read_csv(file.path(pca_tables, "pca_chemical_eigenvalues.csv"), show_col_types = FALSE)$eigenvalue[1]
  pca_sens_eig1 <- readr::read_csv(file.path(pca_tables, "pca_sensory_eigenvalues.csv"), show_col_types = FALSE)$eigenvalue[1]
  if (abs(mfa_fit$separate.analyses$Chemical$eig[1, 1] - pca_chem_eig1) > 1e-6 ||
      abs(mfa_fit$separate.analyses$Sensory$eig[1, 1] - pca_sens_eig1) > 1e-6) {
    stop("MFA$separate.analyses leading eigenvalues do not match block PCA lambda_1")
  }

  # ANOVA must test exactly the pre-specified indicators on raw values, in
  # styles above the minimum size, and the reported Welch/Holm results must be
  # reproducible from master_dataset.csv.
  cfg_a <- cfg$analysis$anova
  anova_tbl <- readr::read_csv("results/anova_welch/tables/anova_welch_summary.csv", show_col_types = FALSE)
  if (!identical(anova_tbl$variable, names(cfg_a$variables))) {
    stop("ANOVA variables differ from config analysis.anova.variables")
  }
  if (!identical(dict$block[match("bitternes", dict$variable)], "sensory")) {
    stop("Bitter taste indicator must be the sensory `bitternes` score")
  }
  raw <- master_raw
  raw_style <- as.character(raw[[style_col]])
  style_n <- table(raw_style)
  keep_rows <- raw_style %in% names(style_n)[style_n >= cfg_a$min_style_size]
  welch_p <- vapply(anova_tbl$variable, function(v) {
    w <- stats::oneway.test(raw[[v]][keep_rows] ~ factor(raw_style[keep_rows]), var.equal = FALSE)
    w$p.value
  }, numeric(1))
  if (any(anova_tbl$n_beers != sum(keep_rows)) ||
      any(anova_tbl$n_styles != sum(style_n >= cfg_a$min_style_size)) ||
      !isTRUE(all.equal(unname(welch_p), anova_tbl$p_welch)) ||
      !isTRUE(all.equal(stats::p.adjust(anova_tbl$p_welch, cfg$analysis$p_adjust_method), anova_tbl$p_welch_holm)) ||
      any(anova_tbl$omega2_welch < anova_tbl$omega2_welch_ci_low | anova_tbl$omega2_welch > anova_tbl$omega2_welch_ci_high) ||
      any(!is.finite(anova_tbl$omega2_welch_boot_ci_low) | !is.finite(anova_tbl$omega2_welch_boot_ci_high) |
          anova_tbl$omega2_welch_boot_ci_low < 0 | anova_tbl$omega2_welch_boot_ci_high > 1 |
          anova_tbl$omega2_welch_boot_ci_low > anova_tbl$omega2_welch_boot_ci_high)) {
    stop("ANOVA/Welch results are not reproducible from master_dataset.csv")
  }
  if (!all(c("omega2_welch_boot_median", "omega2_welch_boot_share_above_point",
             "omega2_welch_boot_n_degenerate") %in% names(anova_tbl))) {
    stop("ANOVA table must report bootstrap bias diagnostics for Welch omega^2")
  }
  for (i in seq_len(nrow(anova_tbl))) {
    y <- raw[[anova_tbl$variable[i]]][keep_rows]
    g <- factor(raw_style[keep_rows])
    tab <- stats::anova(stats::lm(y ~ g))
    ss_b <- tab$`Sum Sq`[1]; ss_t <- sum(tab$`Sum Sq`); ms_w <- tab$`Mean Sq`[2]; k <- nlevels(g)
    expected <- c(
      p_anova = tab$`Pr(>F)`[1],
      eta2_anova = ss_b / ss_t,
      omega2_anova = (ss_b - (k - 1) * ms_w) / (ss_t + ms_w),
      p_kruskal = stats::kruskal.test(y ~ g)$p.value,
      levene_p = car::leveneTest(y ~ g, center = stats::median)[1, "Pr(>F)"]
    )
    w <- stats::oneway.test(y ~ g, var.equal = FALSE)
    f_w <- as.numeric(w$statistic)
    expected <- c(expected,
      omega2_welch = max(0, (k - 1) * (f_w - 1) / ((k - 1) * (f_w - 1) + length(y))),
      epsilon2_kruskal = as.numeric(stats::kruskal.test(y ~ g)$statistic) / (length(y) - 1),
      cohen_f_anova = sqrt((ss_b / ss_t) / (1 - ss_b / ss_t))
    )
    reported <- unlist(anova_tbl[i, names(expected)])
    if (!isTRUE(all.equal(unname(expected), unname(reported)))) {
      stop(sprintf("ANOVA statistics for %s do not match a recomputation", anova_tbl$variable[i]))
    }
    if (anova_tbl$omega2_anova[i] < anova_tbl$omega2_anova_ci_low[i] ||
        anova_tbl$omega2_anova[i] > anova_tbl$omega2_anova_ci_high[i] ||
        anova_tbl$omega2_anova_ci_low[i] < 0 || anova_tbl$omega2_anova_ci_high[i] > 1) {
      stop(sprintf("omega^2 CI for %s does not contain the estimate", anova_tbl$variable[i]))
    }
  }
  if (!isTRUE(all.equal(stats::p.adjust(anova_tbl$p_anova, cfg$analysis$p_adjust_method), anova_tbl$p_anova_holm)) ||
      !isTRUE(all.equal(stats::p.adjust(anova_tbl$p_kruskal, cfg$analysis$p_adjust_method), anova_tbl$p_kruskal_holm))) {
    stop("Holm-adjusted ANOVA / Kruskal-Wallis p-values are wrong")
  }

  # A two-row informative stratum yields tied RVs for every valid permutation.
  source("src/common/analysis_utils.R")
  source("src/within_style_mfa/within_style_helpers.R")
  set.seed(2L)
  tied <- matrix(stats::rnorm(32L), nrow = 8L)
  colnames(tied) <- c("x1", "x2", "y1", "y2")
  tied_strata <- c("A", "A", paste0("style", 1:6))
  tied <- as.matrix(style_center(as.data.frame(tied), tied_strata))
  tied_test <- rv_block_test(tied, c("x1", "x2"), c("y1", "y2"), tied_strata, 9)
  if (!isTRUE(all.equal(tied_test$p_value_perm, 1))) {
    stop("Ties must count as permutation RVs at least as large as observed")
  }

  expected_cohen <- as.character(cut(anova_tbl$omega2_anova, c(-Inf, 0.01, 0.06, 0.14, Inf),
                                     labels = c("negligible", "small", "medium", "large"), right = FALSE))
  if (!identical(anova_tbl$effect_size_label, expected_cohen)) {
    stop("anova_welch_summary.csv effect_size_label must match classic omega2_anova Cohen thresholds")
  }
  stale_files <- c(
    "data/metadata/variable_dictionary.csv",
    "results/mfa/tables/mfa_individuals.csv",
    "results/mfa/tables/partial_individuals_labelled.csv"
  )
  if (any(file.exists(stale_files))) {
    stop("Stale duplicate/orphan files must not exist: ", paste(stale_files[file.exists(stale_files)], collapse = ", "))
  }
  message("Data contract tests passed.")
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_data_contract_tests()
}
