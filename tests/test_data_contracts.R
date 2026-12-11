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

  # RV result contracts: one RV per table, within [0, 1], and the reported
  # permutation p-value must match the stored permutation distribution.
  rv_global_file <- "results/mfa/tables/mfa_rv_global.csv"
  perm_dist_file <- "results/within_style_mfa/tables/permutation_rv_distribution.csv"
  perm_summary_file <- "results/within_style_mfa/tables/permutation_test_summary.csv"
  rv_cmp_file <- "results/within_style_mfa/tables/rv_global_vs_within_style.csv"
  rv_files <- c(rv_global_file, perm_dist_file, perm_summary_file, rv_cmp_file)
  missing_rv <- rv_files[!file.exists(rv_files)]
  if (length(missing_rv) > 0) {
    stop("Missing RV result files:\n", paste(missing_rv, collapse = "\n"))
  }

  rv_global <- readr::read_csv(rv_global_file, show_col_types = FALSE)
  perm_dist <- readr::read_csv(perm_dist_file, show_col_types = FALSE)
  perm_summary <- readr::read_csv(perm_summary_file, show_col_types = FALSE)
  rv_cmp <- readr::read_csv(rv_cmp_file, show_col_types = FALSE)

  for (tbl_name in c("mfa_rv_global", "permutation_test_summary", "rv_global_vs_within_style")) {
    tbl <- switch(tbl_name,
      mfa_rv_global = rv_global,
      permutation_test_summary = perm_summary,
      rv_global_vs_within_style = rv_cmp
    )
    if (nrow(tbl) != 1) stop(sprintf("%s must have exactly 1 row, found %d", tbl_name, nrow(tbl)))
  }

  rv_values <- c(rv_global$rv_global, rv_cmp$rv_within_style, perm_summary$rv_observed_within, perm_dist$rv_perm)
  if (any(is.na(rv_values)) || any(rv_values < 0 | rv_values > 1)) {
    stop("RV values must lie in [0, 1]")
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
  style <- as.character(analysis[[cfg$input$style_column]])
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
  if (!identical(inertia$group, names(groups)) ||
      !isTRUE(all.equal(inertia$within_inertia, unname(expected_within))) ||
      !isTRUE(all.equal(inertia$total_inertia, unname(expected_total))) ||
      !isTRUE(all.equal(inertia$within_fraction, unname(expected_within / expected_total))) ||
      any(inertia$max_abs_style_mean > 1e-8)) {
    stop("Within-style block inertia does not match the Q1-scale residuals")
  }

  partial <- readr::read_csv(file.path(ws_tables, "within_style_mfa_partial_individuals.csv"), show_col_types = FALSE)
  agreement <- readr::read_csv(file.path(ws_tables, "within_style_mfa_axis_agreement.csv"), show_col_types = FALSE)
  scores <- readr::read_csv(file.path(ws_tables, "within_style_mfa_individual_coordinates.csv"), show_col_types = FALSE)
  if (!identical(scores$beer_id, analysis[[cfg$input$id_columns[[1]]]]) ||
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

  message("Data contract tests passed.")
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_data_contract_tests()
}
