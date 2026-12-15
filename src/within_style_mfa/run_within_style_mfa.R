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
source("src/common/plot_utils.R")
source("src/within_style_mfa/within_style_helpers.R")
source("src/within_style_mfa/plot_within_style.R")
source("src/within_style_mfa/write_q2_summary.R")

WS_TABLES <- "results/within_style_mfa/tables"
WS_FIGURES <- "results/within_style_mfa/figures"

run_within_style_mfa <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  base_seed <- as.integer(cfg$analysis$random_seed)
  set_reproducible_seed(base_seed)
  setup_vi_font(cfg$analysis$figures$font_candidates)
  n_perm <- cfg$analysis$permutation$n_perm
  ws_ncp <- cfg$analysis$within_style$ncp
  per_style_min_n <- if (!is.null(cfg$analysis$within_style$per_style_min_n)) {
    as.integer(cfg$analysis$within_style$per_style_min_n)
  } else {
    10L
  }
  drop_sens_vars <- unlist(cfg$analysis$sensitivity$drop_sensory_vars)
  all_suffix <- if (!is.null(cfg$analysis$sensitivity$drop_sensory_all_suffix)) {
    cfg$analysis$sensitivity$drop_sensory_all_suffix
  } else {
    "_all"
  }
  ensure_dir(WS_TABLES)
  ensure_dir(WS_FIGURES)

  inp <- load_within_style_inputs(cfg)
  chem_vars <- inp$chem_vars
  sens_vars <- inp$sens_vars
  groups <- list(chemical = chem_vars, sensory = sens_vars)
  style <- inp$style

  # Explicit dependency on Module 02 output: fail loudly if missing so the
  # outlier sensitivity scenario can never silently drop zero beers.
  pca_infl_path <- "results/pca/tables/pca_chemical_influential_individuals.csv"
  if (!file.exists(pca_infl_path)) {
    stop("Missing required Module 02 output: ", pca_infl_path,
         ". Run scripts/02_anova_pca/run_anova_pca.R before within-style MFA.")
  }
  tbl_i <- readr::read_csv(
    pca_infl_path, show_col_types = FALSE,
    col_types = readr::cols(beer_id = readr::col_character())
  )
  infl_ids <- unique(tbl_i$beer_id[tbl_i$dimension == 1])
  if (length(infl_ids) == 0L) {
    stop("No Dim 1 influential chemical beers found in ", pca_infl_path)
  }

  readr::write_csv(
    data.frame(
      variable = c(chem_vars, sens_vars),
      group = c(rep("chemical", length(chem_vars)), rep("sensory", length(sens_vars)))
    ),
    file.path(WS_TABLES, "within_style_variable_groups.csv")
  )

  # ---- Q1 scale: Q1 data divided by Q1 SD, never re-standardized -----------
  q1_sd <- q1_scale_sd(inp$global_imputed)
  global_z <- to_q1_scale(inp$global_imputed, q1_sd)
  global_rv <- compute_rv_stats(global_z[, chem_vars, drop = FALSE], global_z[, sens_vars, drop = FALSE])
  global_rv2 <- rv2_value(global_z[, chem_vars, drop = FALSE], global_z[, sens_vars, drop = FALSE])
  q1_rv_mfa <- readr::read_csv("results/mfa/tables/mfa_rv_global.csv", show_col_types = FALSE)$rv_global[1]

  # ---- Missing-data & style-size scenarios (all on the fixed Q1 scale) -----
  complete_rows <- stats::complete.cases(inp$raw)
  complete_style_sizes <- table(factor(style[complete_rows], levels = unique(style)))
  min_style_size <- cfg$analysis$sample_filters$min_samples_per_style
  complete_min_rows <- complete_rows & unname(complete_style_sizes[style]) >= min_style_size
  complete_scenario <- function(rows, description, seed_offset) {
    list(
      description = description,
      z = to_q1_scale(style_center(inp$raw[rows, , drop = FALSE], style[rows], impute_style_mean = FALSE), q1_sd),
      style = style[rows],
      seed = base_seed + seed_offset
    )
  }
  scenarios <- list(
    q1_imputation = list(
      description = "Baseline: Q1 data (global-mean imputed), style-centered, Q1 scale",
      z = to_q1_scale(style_center(inp$global_imputed, style, impute_style_mean = FALSE), q1_sd),
      style = style,
      seed = base_seed
    ),
    style_mean_impute = list(
      description = "Missing values imputed with style mean (residual 0), style-centered, Q1 scale",
      z = to_q1_scale(style_center(inp$raw, style, impute_style_mean = TRUE), q1_sd),
      style = style,
      seed = base_seed + 10L
    ),
    complete_case = complete_scenario(
      complete_rows, "Beers with any missing active value dropped, style-centered, Q1 scale", 20L
    )
  )
  if (any(complete_min_rows) && any(complete_rows & !complete_min_rows)) {
    scenarios$complete_case_min_style <- complete_scenario(
      complete_min_rows, sprintf("Complete cases in styles with at least %d remaining beers", min_style_size), 30L
    )
  }

  # Each scenario uses its own isolated deterministic seed so adding/reordering
  # scenarios cannot alter permutation draws of any other scenario.
  tests <- lapply(scenarios, function(sc) {
    rv_block_test(sc$z, chem_vars, sens_vars, sc$style, n_perm, seed = sc$seed)
  })
  base <- tests$q1_imputation

  # ---- Within-style MFA on the baseline scenario ----------------------------
  # type = "c": data are already on the Q1 scale; "s" would re-standardize.
  residual_z <- scenarios$q1_imputation$z
  inertia <- within_style_block_inertia(global_z, residual_z, style, groups)
  X <- as.data.frame(residual_z)
  cv <- chem_vars
  sv <- sens_vars
  mfa_ws <- FactoMineR::MFA(
    X[, c(cv, sv)],
    group = c(length(cv), length(sv)),
    type = c("c", "c"),
    name.group = names(groups),
    ncp = ws_ncp,
    graph = FALSE
  )
  mfa_rv <- mfa_ws$group$RV["chemical", "sensory"]
  if (abs(mfa_rv - base$rv) > 1e-6) {
    stop(sprintf("MFA group RV (%.6f) differs from block RV (%.6f)", mfa_rv, base$rv))
  }

  # ---- Individual contributions on within-style Dim 1 and Dim 2 -------------
  # Export BOTH (a) top-10 contributors per residual axis with membership flag
  # and (b) exact contributions of the 6 extreme chemical PC1 beers so reports
  # never conflate the two distinct sets.
  ws_ind_contrib <- as.data.frame(mfa_ws$ind$contrib)
  id_chr <- as.character(inp$id)
  ws_infl <- dplyr::bind_rows(lapply(1:2, function(d) {
    ctr <- ws_ind_contrib[[paste0("Dim.", d)]]
    ord <- order(ctr, decreasing = TRUE)
    top_idx <- ord[seq_len(min(10L, length(ord)))]
    data.frame(
      dimension = d,
      rank = seq_along(top_idx),
      beer_id = id_chr[top_idx],
      style = style[top_idx],
      is_chem_pc1_influential = id_chr[top_idx] %in% infl_ids,
      coord = mfa_ws$ind$coord[top_idx, d],
      contrib_pct = ctr[top_idx],
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }))
  readr::write_csv(ws_infl, file.path(WS_TABLES, "within_style_influential_individuals.csv"))

  chem_pc1_idx <- match(infl_ids, id_chr)
  if (anyNA(chem_pc1_idx)) stop("Some chemical PC1 influential beer_ids not found in Q2 inputs")
  r1_all <- rank(-ws_ind_contrib$Dim.1, ties.method = "first")
  r2_all <- rank(-ws_ind_contrib$Dim.2, ties.method = "first")
  chem_pc1_ws_tbl <- data.frame(
    beer_id = id_chr[chem_pc1_idx],
    style = style[chem_pc1_idx],
    ws_dim1_rank = as.integer(r1_all[chem_pc1_idx]),
    ws_dim1_coord = mfa_ws$ind$coord[chem_pc1_idx, 1],
    ws_dim1_contrib_pct = ws_ind_contrib$Dim.1[chem_pc1_idx],
    ws_dim2_rank = as.integer(r2_all[chem_pc1_idx]),
    ws_dim2_coord = mfa_ws$ind$coord[chem_pc1_idx, 2],
    ws_dim2_contrib_pct = ws_ind_contrib$Dim.2[chem_pc1_idx],
    stringsAsFactors = FALSE
  )
  readr::write_csv(chem_pc1_ws_tbl, file.path(WS_TABLES, "within_style_chem_pc1_influential_contrib.csv"))

  # ---- Extended Q2 sensitivity (outliers, log1p, median impute, drop vars) ---
  keep_no_infl <- !(id_chr %in% infl_ids)
  drop_sens_all <- sens_vars[endsWith(sens_vars, all_suffix)]
  ws_congruence_rows <- list()
  base_var_coord5 <- mfa_ws$quanti.var$coord[, 1:5, drop = FALSE]

  eval_restandardized_scenario <- function(df_raw, style_vec, label, desc,
                                           impute_method = c("mean", "median", "log1p"),
                                           drop_sens = character(),
                                           seed = base_seed) {
    impute_method <- match.arg(impute_method)
    active_sens <- setdiff(sens_vars, drop_sens)
    tr_chem <- transform_then_impute(
      df_raw[, chem_vars, drop = FALSE],
      method = impute_method,
      log_min_skewness = cfg$analysis$pca$log_min_skewness,
      log_exclude = cfg$analysis$pca$log_exclude
    )
    n_log <- if (impute_method == "log1p") length(tr_chem$transformed_vars) else 0L
    df_sens_imp <- mean_impute_df(df_raw[, active_sens, drop = FALSE])
    df_imp <- dplyr::bind_cols(tr_chem$data, df_sens_imp)

    sds <- q1_scale_sd(df_imp)
    z_glob <- to_q1_scale(df_imp, sds)
    z_ws <- to_q1_scale(style_center(df_imp, style_vec, impute_style_mean = FALSE), sds)

    g_c <- gram(z_glob[, chem_vars, drop = FALSE])
    g_s <- gram(z_glob[, active_sens, drop = FALSE])
    rv_g <- rv_from_gram(g_c, g_s)
    rv2_g <- rv2_from_gram(g_c, g_s)

    perm_res <- rv_block_test(z_ws, chem_vars, active_sens, style_vec, n_perm, seed = seed)
    mfa_sub <- FactoMineR::MFA(
      as.data.frame(z_ws)[, c(chem_vars, active_sens)],
      group = c(length(chem_vars), length(active_sens)),
      type = c("c", "c"),
      name.group = names(groups),
      ncp = 5,
      graph = FALSE
    )
    part_sub <- within_style_partial_results(mfa_sub, seq_len(nrow(z_ws)), style_vec, names(groups))
    # Match scenario Q2 axes against baseline Q2 axes via Tucker's |phi|
    # on shared variable loadings so rotated/reordered axes are never conflated.
    phi <- abs(tucker_congruence(base_var_coord5, mfa_sub$quanti.var$coord[, 1:5, drop = FALSE]))
    ws_congruence_rows[[length(ws_congruence_rows) + 1L]] <<- data.frame(
      scenario = label,
      baseline_dim = rep(seq_len(nrow(phi)), times = ncol(phi)),
      scenario_dim = rep(seq_len(ncol(phi)), each = nrow(phi)),
      abs_tucker_phi = as.vector(phi),
      scenario_eig_pct = rep(mfa_sub$eig[seq_len(ncol(phi)), 2], each = nrow(phi)),
      scenario_chem_contrib_pct = rep(mfa_sub$group$contrib["chemical", seq_len(ncol(phi))], each = nrow(phi)),
      scenario_partial_r = rep(part_sub$agreement$pearson_r[seq_len(ncol(phi))], each = nrow(phi)),
      stringsAsFactors = FALSE
    )
    data.frame(
      scenario = label,
      description = desc,
      n_samples = nrow(df_imp),
      n_excluded_beers = nrow(inp$raw) - nrow(df_imp),
      n_styles = length(unique(style_vec)),
      n_chem = length(chem_vars),
      n_sens = length(active_sens),
      n_log_transformed = n_log,
      rv_global = rv_g,
      rv2_global = rv2_g,
      rv_within_style = perm_res$rv,
      rv2_within_style = perm_res$rv2,
      delta_within_minus_global = perm_res$rv - rv_g,
      rv_perm_mean = perm_res$rv_perm_mean,
      rv_perm_sd = perm_res$rv_perm_sd,
      perm_z_score = perm_res$perm_z_score,
      p_value_perm = perm_res$p_value_perm,
      ws_dim1_pct = mfa_sub$eig[1, 2],
      ws_dim2_pct = mfa_sub$eig[2, 2],
      ws_dim1_chem_pct = mfa_sub$group$contrib["chemical", 1],
      ws_dim2_chem_pct = mfa_sub$group$contrib["chemical", 2],
      ws_dim1_pearson_r = part_sub$agreement$pearson_r[1],
      ws_dim2_pearson_r = part_sub$agreement$pearson_r[2],
      ws_max_dim1_5_pearson_r = max(part_sub$agreement$pearson_r),
      ws_dim1_phi_same = phi[1, 1],
      ws_dim2_phi_same = phi[2, 2],
      ws_base_dim2_max_phi = max(phi[2, ]),
      ws_new_dim2_best_base_dim = which.max(phi[, 2]),
      ws_new_dim2_best_base_phi = max(phi[, 2]),
      stringsAsFactors = FALSE
    )
  }

  outliers_log_tbl <- dplyr::bind_rows(
    eval_restandardized_scenario(
      inp$raw[keep_no_infl, , drop = FALSE],
      style[keep_no_infl],
      "omit_influential_6",
      sprintf("Exclude %d influential chemical PC1 beers (re-imputed & re-standardized)", length(infl_ids)),
      impute_method = "mean",
      seed = base_seed + 40L
    ),
    eval_restandardized_scenario(
      inp$raw,
      style,
      "log1p_chemical",
      "log1p on raw non-negative right-skewed chemical variables (excluding pH), then mean-imputed on log scale",
      impute_method = "log1p",
      seed = base_seed + 50L
    ),
    eval_restandardized_scenario(
      inp$raw,
      style,
      "median_impute",
      "Median imputation on raw chemical variables (robust to skew > 10), re-standardized",
      impute_method = "median",
      seed = base_seed + 60L
    ),
    eval_restandardized_scenario(
      inp$raw,
      style,
      "drop_overall_barnyard",
      sprintf("Drop sensory variables %s (hedonic/near-duplicate check), re-standardized",
              paste(drop_sens_vars, collapse = " & ")),
      impute_method = "mean",
      drop_sens = drop_sens_vars,
      seed = base_seed + 70L
    ),
    eval_restandardized_scenario(
      inp$raw,
      style,
      "drop_sensory_all",
      sprintf("Drop %d composite sensory *%s variables, re-standardized", length(drop_sens_all), all_suffix),
      impute_method = "mean",
      drop_sens = drop_sens_all,
      seed = base_seed + 80L
    ),
    eval_restandardized_scenario(
      inp$raw,
      style,
      "drop_all_overall_barnyard",
      sprintf("Drop %d composite *%s + overall & barnyard sensory variables, re-standardized",
              length(drop_sens_all), all_suffix),
      impute_method = "mean",
      drop_sens = unique(c(drop_sens_vars, drop_sens_all)),
      seed = base_seed + 90L
    )
  )
  readr::write_csv(outliers_log_tbl, file.path(WS_TABLES, "sensitivity_outliers_log.csv"))
  ws_congruence_tbl <- dplyr::bind_rows(ws_congruence_rows)
  readr::write_csv(ws_congruence_tbl, file.path(WS_TABLES, "within_style_sensitivity_axis_congruence.csv"))

  # ---- Exploratory per-style RV for large styles (n >= per_style_min_n) ----
  # Assign one fixed deterministic seed per style name so unchanged styles in
  # the n=244 Q1-scale sensitivity run keep identical permutation p-values
  # instead of drifting from a different seed offset.
  style_counts_full <- table(style)
  eligible_styles <- sort(names(style_counts_full)[style_counts_full >= per_style_min_n])
  style_seeds <- setNames(as.integer(base_seed + 1000L + seq_along(eligible_styles)), eligible_styles)

  per_style_tbl <- per_style_rv_tests(
    global_z, chem_vars, sens_vars, style,
    min_n = per_style_min_n, n_perm = n_perm, style_seeds = style_seeds
  )
  # Sensitivity 1 (primary): same Q1 scale after removing only the PRE-SPECIFIED
  # set of 6 chemical PC1 influential beers (infl_ids, identical to Q1/PCA).
  per_style_excl <- per_style_rv_tests(
    global_z[keep_no_infl, , drop = FALSE], chem_vars, sens_vars, style[keep_no_infl],
    min_n = per_style_min_n, n_perm = n_perm, style_seeds = style_seeds
  )
  # Sensitivity 2 (scale check): same n=244 subset re-imputed & re-standardized
  # on n=244 to check sensitivity of per-style RV (notably Stout/Porter) to scaling.
  df_244_imp <- dplyr::bind_cols(
    transform_then_impute(
      inp$raw[keep_no_infl, chem_vars, drop = FALSE], method = "mean",
      log_min_skewness = cfg$analysis$pca$log_min_skewness,
      log_exclude = cfg$analysis$pca$log_exclude
    )$data,
    mean_impute_df(inp$raw[keep_no_infl, sens_vars, drop = FALSE])
  )
  global_z_244_restd <- to_q1_scale(df_244_imp, q1_scale_sd(df_244_imp))
  per_style_restd <- per_style_rv_tests(
    global_z_244_restd, chem_vars, sens_vars, style[keep_no_infl],
    min_n = per_style_min_n, n_perm = n_perm, style_seeds = style_seeds
  )

  excl_by_style <- vapply(per_style_tbl$style, function(st) {
    paste(id_chr[!keep_no_infl & style == st], collapse = ";")
  }, character(1))
  m_ex <- match(per_style_tbl$style, per_style_excl$style)
  m_rs <- match(per_style_tbl$style, per_style_restd$style)
  per_style_tbl$excluded_pc1_beers <- unname(excl_by_style)
  per_style_tbl$n_samples_excl_pc1 <- per_style_excl$n_samples[m_ex]
  per_style_tbl$rv_excl_pc1 <- per_style_excl$rv[m_ex]
  per_style_tbl$rv2_excl_pc1 <- per_style_excl$rv2[m_ex]
  per_style_tbl$p_value_perm_excl_pc1 <- per_style_excl$p_value_perm[m_ex]
  per_style_tbl$p_value_holm_excl_pc1 <- per_style_excl$p_value_holm[m_ex]
  per_style_tbl$rv_excl_pc1_restd <- per_style_restd$rv[m_rs]
  per_style_tbl$p_value_perm_excl_pc1_restd <- per_style_restd$p_value_perm[m_rs]
  per_style_tbl$p_value_holm_excl_pc1_restd <- per_style_restd$p_value_holm[m_rs]
  readr::write_csv(per_style_tbl, file.path(WS_TABLES, "within_style_rv_by_style.csv"))

  # ---- Tables ---------------------------------------------------------------
  eig <- as.data.frame(mfa_ws$eig)
  names(eig) <- c("eigenvalue", "percent_variance", "cumulative_percent")
  eig <- cbind(dimension = seq_len(nrow(eig)), eig)
  readr::write_csv(eig, file.path(WS_TABLES, "within_style_mfa_eigenvalues.csv"))

  grp_contrib <- as.data.frame(mfa_ws$group$contrib)
  grp_contrib <- cbind(group = rownames(grp_contrib), grp_contrib)
  readr::write_csv(grp_contrib, file.path(WS_TABLES, "within_style_mfa_group_contribution.csv"))

  grp_rv <- as.data.frame(mfa_ws$group$RV)
  readr::write_csv(cbind(group = rownames(grp_rv), grp_rv), file.path(WS_TABLES, "within_style_mfa_group_rv.csv"))

  var_contrib <- as.data.frame(mfa_ws$quanti.var$contrib)
  var_contrib <- cbind(
    variable = rownames(var_contrib),
    group = ifelse(rownames(var_contrib) %in% cv, "chemical", "sensory"),
    var_contrib
  )
  readr::write_csv(var_contrib, file.path(WS_TABLES, "within_style_mfa_variable_contribution.csv"))

  var_coord <- as.data.frame(mfa_ws$quanti.var$coord)
  var_coord <- cbind(variable = rownames(var_coord), group = var_contrib$group, var_coord)
  readr::write_csv(var_coord, file.path(WS_TABLES, "within_style_mfa_variable_coordinates.csv"))

  ind_coord <- as.data.frame(mfa_ws$ind$coord)
  ind_coord <- cbind(beer_id = inp$id, style = style, ind_coord)
  readr::write_csv(ind_coord, file.path(WS_TABLES, "within_style_mfa_individual_coordinates.csv"))
  partial <- within_style_partial_results(mfa_ws, inp$id, style, names(groups))
  readr::write_csv(partial$coordinates, file.path(WS_TABLES, "within_style_mfa_partial_individuals.csv"))
  readr::write_csv(partial$agreement, file.path(WS_TABLES, "within_style_mfa_axis_agreement.csv"))
  readr::write_csv(inertia, file.path(WS_TABLES, "within_style_block_inertia.csv"))

  rv_cmp <- data.frame(
    basis = "Q1 scale: global-mean imputed, divided by Q1 SD, not re-standardized",
    rv_global_q1_scale = global_rv$rv,
    rv_within_style = base$rv,
    delta_within_minus_global = base$rv - global_rv$rv,
    rv2_global_q1_scale = global_rv2,
    rv2_within_style = base$rv2,
    delta_rv2_within_minus_global = base$rv2 - global_rv2,
    rv_global_mfa_module = q1_rv_mfa
  )
  readr::write_csv(rv_cmp, file.path(WS_TABLES, "rv_global_vs_within_style.csv"))

  readr::write_csv(
    data.frame(perm_id = seq_len(n_perm), rv_perm = base$rv_perm),
    file.path(WS_TABLES, "permutation_rv_distribution.csv")
  )
  perm_summary <- data.frame(
    rv_observed_within = base$rv,
    rv2_observed_within = base$rv2,
    p_value_one_sided = base$p_value_perm,
    n_perm = n_perm,
    n_perm_ge_observed = base$n_ge_observed,
    rv_perm_mean = base$rv_perm_mean,
    rv_perm_sd = base$rv_perm_sd,
    perm_z_score = base$perm_z_score,
    rv_perm_q95 = as.numeric(stats::quantile(base$rv_perm, 0.95)),
    rv_perm_max = max(base$rv_perm),
    p_value_asymptotic_unstratified = base$p_value_asymptotic_unstratified
  )
  readr::write_csv(perm_summary, file.path(WS_TABLES, "permutation_test_summary.csv"))

  sensitivity_tbl <- data.frame(
    scenario = names(tests),
    description = vapply(scenarios, `[[`, character(1), "description"),
    n_samples = vapply(tests, `[[`, numeric(1), "n_samples"),
    n_styles = vapply(scenarios, function(sc) length(unique(sc$style)), integer(1)),
    n_chem = vapply(tests, `[[`, numeric(1), "n_chem"),
    n_sens = vapply(tests, `[[`, numeric(1), "n_sens"),
    rv = vapply(tests, `[[`, numeric(1), "rv"),
    rv2 = vapply(tests, `[[`, numeric(1), "rv2"),
    rv_perm_mean = vapply(tests, `[[`, numeric(1), "rv_perm_mean"),
    rv_perm_sd = vapply(tests, `[[`, numeric(1), "rv_perm_sd"),
    perm_z_score = vapply(tests, `[[`, numeric(1), "perm_z_score"),
    p_value_perm = vapply(tests, `[[`, numeric(1), "p_value_perm"),
    row.names = NULL
  )
  readr::write_csv(sensitivity_tbl, file.path(WS_TABLES, "sensitivity_rv_scenarios.csv"))

  # ---- Figures (explicit beer_id alignment & named columns) -----------------
  global_coord <- readr::read_csv(
    "results/mfa/tables/mfa_individual_coordinates.csv",
    show_col_types = FALSE,
    col_types = readr::cols(beer_id = readr::col_character())
  )
  global_eig <- readr::read_csv("results/mfa/tables/mfa_eigenvalues.csv", show_col_types = FALSE)
  idx_g <- match(id_chr, as.character(global_coord$beer_id))
  if (anyNA(idx_g)) stop("Global MFA individual coordinates missing beer_id matches")
  ind_global_df <- data.frame(
    style = style,
    Dim.1 = global_coord$Dim.1[idx_g],
    Dim.2 = global_coord$Dim.2[idx_g]
  )
  global_pct <- as.numeric(global_eig[["percentage of variance"]][1:2])

  plot_within_style_figures(
    out_dir = WS_FIGURES,
    rv_cmp = rv_cmp,
    perm_summary = perm_summary,
    rv_perm = base$rv_perm,
    sensitivity_tbl = sensitivity_tbl,
    eig = eig,
    grp_contrib = grp_contrib,
    var_contrib = var_contrib,
    axis_agreement = partial$agreement,
    ind_within = ind_coord,
    ind_global = ind_global_df,
    global_pct = global_pct
  )

  # ---- Q2 summary -----------------------------------------------------------
  missing_by_block <- vapply(groups, function(vars) sum(is.na(inp$raw[, vars, drop = FALSE])), integer(1))
  missing_by_style <- vapply(split(seq_along(style), style), function(rows) {
    colSums(!is.na(inp$raw[rows, , drop = FALSE])) == 0L
  }, logical(ncol(inp$raw)))
  all_missing <- which(missing_by_style, arr.ind = TRUE)
  missing_style_variables <- data.frame(
    style = colnames(missing_by_style)[all_missing[, "col"]],
    variable = names(inp$raw)[all_missing[, "row"]]
  )
  write_q2_summary(
    path = file.path(WS_TABLES, "q2_summary.md"),
    missing_by_block = missing_by_block,
    missing_style_variables = missing_style_variables,
    style_sizes = table(style),
    complete_style_sizes = complete_style_sizes,
    min_style_size = min_style_size,
    rv_cmp = rv_cmp,
    perm_summary = perm_summary,
    sensitivity_tbl = sensitivity_tbl,
    outliers_log_tbl = outliers_log_tbl,
    ws_infl = ws_infl,
    chem_pc1_ws_tbl = chem_pc1_ws_tbl,
    per_style_tbl = per_style_tbl,
    per_style_min_n = per_style_min_n,
    eig = eig,
    grp_contrib = grp_contrib,
    var_contrib = var_contrib,
    axis_agreement = partial$agreement,
    inertia = inertia
  )

  invisible(mfa_ws)
}
