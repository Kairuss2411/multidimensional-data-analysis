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
source("src/within_style_mfa/within_style_helpers.R")
source("src/within_style_mfa/plot_within_style.R")
source("src/within_style_mfa/write_q2_summary.R")

WS_TABLES <- "results/within_style_mfa/tables"
WS_FIGURES <- "results/within_style_mfa/figures"

run_within_style_mfa <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  set_reproducible_seed(cfg$analysis$random_seed)
  n_perm <- cfg$analysis$permutation$n_perm
  ensure_dir(WS_TABLES)
  ensure_dir(WS_FIGURES)

  inp <- load_within_style_inputs(cfg)
  chem_vars <- inp$chem_vars
  sens_vars <- inp$sens_vars
  groups <- list(chemical = chem_vars, sensory = sens_vars)
  style <- inp$style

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
  q1_rv_raw <- readr::read_csv("results/mfa/tables/mfa_rv_global.csv", show_col_types = FALSE)$rv_global[1]

  # ---- Scenarios (all on the Q1 scale) -------------------------------------
  complete_rows <- stats::complete.cases(inp$raw)
  complete_style_sizes <- table(factor(style[complete_rows], levels = unique(style)))
  min_style_size <- cfg$analysis$sample_filters$min_samples_per_style
  complete_min_rows <- complete_rows & unname(complete_style_sizes[style]) >= min_style_size
  complete_scenario <- function(rows, description) {
    list(
      description = description,
      z = to_q1_scale(style_center(inp$raw[rows, , drop = FALSE], style[rows], impute_style_mean = FALSE), q1_sd),
      style = style[rows]
    )
  }
  scenarios <- list(
    q1_imputation = list(
      description = "Baseline: Q1 data (global-mean imputed), style-centered, Q1 scale",
      z = to_q1_scale(style_center(inp$global_imputed, style, impute_style_mean = FALSE), q1_sd),
      style = style
    ),
    style_mean_impute = list(
      description = "Missing values imputed with style mean (residual 0), style-centered, Q1 scale",
      z = to_q1_scale(style_center(inp$raw, style, impute_style_mean = TRUE), q1_sd),
      style = style
    ),
    complete_case = complete_scenario(
      complete_rows, "Beers with any missing active value dropped, style-centered, Q1 scale"
    )
  )
  if (any(complete_min_rows) && any(complete_rows & !complete_min_rows)) {
    scenarios$complete_case_min_style <- complete_scenario(
      complete_min_rows, sprintf("Complete cases in styles with at least %d remaining beers", min_style_size)
    )
  }

  tests <- lapply(scenarios, function(sc) rv_block_test(sc$z, chem_vars, sens_vars, sc$style, n_perm))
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
    ncp = 10,
    graph = FALSE
  )
  mfa_rv <- mfa_ws$group$RV["chemical", "sensory"]
  if (abs(mfa_rv - base$rv) > 1e-6) {
    stop(sprintf("MFA group RV (%.6f) differs from block RV (%.6f)", mfa_rv, base$rv))
  }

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
    rv_global_raw_q1 = q1_rv_raw
  )
  readr::write_csv(rv_cmp, file.path(WS_TABLES, "rv_global_vs_within_style.csv"))

  readr::write_csv(
    data.frame(perm_id = seq_len(n_perm), rv_perm = base$rv_perm),
    file.path(WS_TABLES, "permutation_rv_distribution.csv")
  )
  perm_summary <- data.frame(
    rv_observed_within = base$rv,
    p_value_one_sided = base$p_value_perm,
    n_perm = n_perm,
    n_perm_ge_observed = base$n_ge_observed,
    rv_perm_mean = mean(base$rv_perm),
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
    rv_perm_mean = vapply(tests, `[[`, numeric(1), "rv_perm_mean"),
    p_value_perm = vapply(tests, `[[`, numeric(1), "p_value_perm"),
    row.names = NULL
  )
  readr::write_csv(sensitivity_tbl, file.path(WS_TABLES, "sensitivity_rv_scenarios.csv"))

  # ---- Figures --------------------------------------------------------------
  global_coord <- readr::read_csv("results/mfa/tables/mfa_individual_coordinates.csv", show_col_types = FALSE)
  global_eig <- readr::read_csv("results/mfa/tables/mfa_eigenvalues.csv", show_col_types = FALSE)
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
    ind_global = data.frame(style = style, Dim.1 = global_coord[[1]], Dim.2 = global_coord[[2]]),
    global_pct = as.numeric(global_eig[[2]][1:2])
  )

  # ---- Q2 summary -----------------------------------------------------------
  write_q2_summary(
    path = file.path(WS_TABLES, "q2_summary.md"),
    n_missing = sum(is.na(inp$raw)),
    style_sizes = table(style),
    complete_style_sizes = complete_style_sizes,
    min_style_size = min_style_size,
    rv_cmp = rv_cmp,
    perm_summary = perm_summary,
    sensitivity_tbl = sensitivity_tbl,
    eig = eig,
    grp_contrib = grp_contrib,
    var_contrib = var_contrib,
    axis_agreement = partial$agreement,
    inertia = inertia
  )

  invisible(mfa_ws)
}
