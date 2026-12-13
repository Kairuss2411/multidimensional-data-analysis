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
    if (!setequal(ind$beer_id, analysis[[cfg$input$id_columns[[1]]]])) {
      stop(sprintf("PCA %s individuals differ from the Q1 beers", block))
    }
    # Each beer's style label in the PCA output must match the style metadata.
    style_meta <- readr::read_csv(file.path(cfg$paths$data_processed, "style_metadata.csv"), show_col_types = FALSE,
                                  col_types = readr::cols(beer_id = readr::col_character()))
    ind_ids <- as.character(ind$beer_id)
    if (!identical(ind$style, style_meta[[cfg$input$style_column]][match(ind_ids, style_meta$beer_id)])) {
      stop(sprintf("PCA %s individual styles are misaligned with style_metadata.csv", block))
    }
    # Scores must equal the standardized data projected on the loadings.
    Z <- scale(as.matrix(analysis[match(ind_ids, as.character(analysis[[cfg$input$id_columns[[1]]]])), groups[[block]]]))
    Z <- Z * sqrt(nrow(Z) / (nrow(Z) - 1))
    ld <- as.matrix(loadings[, grep("^Dim", names(loadings))])
    proj <- Z %*% sweep(ld, 2, sqrt(eig$eigenvalue[seq_len(ncol(ld))]), "/")
    if (!isTRUE(all.equal(unname(proj), unname(as.matrix(ind[, colnames(ld)])), tolerance = 1e-6))) {
      stop(sprintf("PCA %s scores do not match data x loadings", block))
    }
  }

  # ANOVA must test exactly the pre-specified indicators on raw values, in
  # styles above the minimum size, and the reported Welch/Holm results must be
  # reproducible from master_dataset.csv.
  cfg_a <- cfg$analysis$anova
  anova_tbl <- readr::read_csv("results/anova_welch/tables/anova_welch_summary.csv", show_col_types = FALSE)
  if (!identical(anova_tbl$variable, names(cfg_a$variables))) {
    stop("ANOVA variables differ from config analysis.anova.variables")
  }
  dict <- readr::read_csv(file.path(cfg$paths$data_metadata, "variable_dictionary_analysis.csv"), show_col_types = FALSE)
  if (!identical(dict$block[match("bitternes", dict$variable)], "sensory")) {
    stop("Bitter taste indicator must be the sensory `bitternes` score")
  }
  raw <- readr::read_csv(file.path(cfg$paths$data_processed, "master_dataset.csv"), show_col_types = FALSE)
  raw_style <- as.character(raw[[cfg$input$style_column]])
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
      any(anova_tbl$omega2_welch < anova_tbl$omega2_welch_ci_low | anova_tbl$omega2_welch > anova_tbl$omega2_welch_ci_high)) {
    stop("ANOVA/Welch results are not reproducible from master_dataset.csv")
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
    # Hand formulas, independent of the effectsize package used in src/.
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

  message("Data contract tests passed.")
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  run_data_contract_tests()
}
