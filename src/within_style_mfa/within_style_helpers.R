# Data preparation and statistics for the within-style MFA (Q2).
#
# Design choices (see results/within_style_mfa/tables/q2_summary.md):
# - Same beers and same chemical/sensory variable split as the global MFA (Q1).
# - Style effect removed by centering every variable on its style mean.
# - Baseline uses the Q1 data (global-mean imputed) so both RVs share the
#   same beers, variables and missing-value handling; other imputations are
#   sensitivity scenarios only.
# - Every variable is divided by its Q1 standard deviation and is NOT
#   re-standardized after style-centering, so global and within-style RV are
#   on the original Q1 scale (proposal section 5.2). The within-style MFA
#   therefore uses type = "c" (centre only).

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

# Load the analysis set of the global MFA plus the raw (non-imputed) values.
load_within_style_inputs <- function(cfg) {
  processed <- cfg$paths$data_processed
  id_cols <- unlist(cfg$input$id_columns)
  id_col <- id_cols[[1]]
  style_col <- cfg$input$style_column

  analysis <- readr::read_csv(file.path(processed, "mfa_analysis_dataset.csv"), show_col_types = FALSE)
  raw <- readr::read_csv(file.path(processed, "master_dataset.csv"), show_col_types = FALSE)
  chem_block <- readr::read_csv(file.path(processed, "chemical_block.csv"), show_col_types = FALSE)
  scaling_ref <- readr::read_csv("results/mfa/tables/mfa_baseline_scaling_reference.csv", show_col_types = FALSE)

  active_vars <- scaling_ref$variable
  chem_cols <- setdiff(names(chem_block)[vapply(chem_block, is.numeric, logical(1))], id_cols)
  chem_vars <- intersect(active_vars, chem_cols)
  sens_vars <- setdiff(active_vars, chem_vars)

  if (!identical(active_vars, c(chem_vars, sens_vars))) {
    stop("Active variable order does not match the global MFA chemical/sensory split")
  }
  missing_raw <- setdiff(active_vars, names(raw))
  if (length(missing_raw) > 0) {
    stop("master_dataset.csv lacks active variables: ", paste(missing_raw, collapse = ", "))
  }
  if (anyDuplicated(analysis[[id_col]]) > 0) stop("Duplicate IDs in mfa_analysis_dataset.csv")
  style <- as.character(analysis[[style_col]])
  if (length(style) != nrow(analysis) || anyNA(style) || any(!nzchar(trimws(style)))) {
    stop("Every Q1 beer must have a style for within-style MFA and permutation")
  }

  raw_aligned <- raw[match(analysis[[id_col]], raw[[id_col]]), active_vars]
  if (any(is.na(match(analysis[[id_col]], raw[[id_col]])))) {
    stop("Some MFA beers are missing from master_dataset.csv")
  }

  list(
    id = analysis[[id_col]],
    style = style,
    chem_vars = chem_vars,
    sens_vars = sens_vars,
    global_imputed = as.data.frame(analysis[, active_vars]),
    raw = as.data.frame(raw_aligned)
  )
}

# Subtract the style mean from every column. Missing cells become 0 when
# impute_style_mean = TRUE (equivalent to imputing the style mean).
style_center <- function(df, style, impute_style_mean = TRUE) {
  out <- df
  for (nm in names(out)) {
    x <- out[[nm]]
    mu <- stats::ave(x, style, FUN = function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE))
    r <- x - mu
    if (impute_style_mean) r[is.na(r)] <- 0
    out[[nm]] <- r
  }
  out
}

# Standard deviations of the Q1 (global MFA) data; the fixed scale for Q2.
q1_scale_sd <- function(global_imputed) {
  sds <- vapply(global_imputed, stats::sd, numeric(1))
  if (any(is.na(sds) | sds <= 0)) {
    stop("Q1 variables without variance: ", paste(names(sds)[is.na(sds) | sds <= 0], collapse = ", "))
  }
  sds
}

# Divide each column by its Q1 SD (no re-standardization).
to_q1_scale <- function(df, sds) {
  sweep(as.matrix(df[, names(sds), drop = FALSE]), 2, sds, "/")
}

within_style_block_inertia <- function(global_z, residual_z, style, groups) {
  n_obs <- nrow(global_z)
  n_styles <- length(unique(style))
  style_means <- rowsum(residual_z, style, reorder = FALSE) / as.numeric(table(style)[unique(style)])
  dplyr::bind_rows(lapply(names(groups), function(group) {
    cols <- groups[[group]]
    total <- sum(scale(global_z[, cols, drop = FALSE], scale = FALSE)^2)
    within <- sum(residual_z[, cols, drop = FALSE]^2)
    within_frac <- within / total
    between_frac <- 1 - within_frac
    between_frac_adj <- 1 - within_frac * (n_obs - 1) / (n_obs - n_styles)
    data.frame(
      group = group,
      total_inertia = total,
      within_inertia = within,
      within_fraction = within_frac,
      between_fraction = between_frac,
      between_fraction_adj = between_frac_adj,
      n_obs = n_obs,
      n_styles = n_styles,
      max_abs_style_mean = max(abs(style_means[, cols, drop = FALSE]))
    )
  }))
}

within_style_partial_results <- function(mfa, id, style, groups) {
  partial <- mfa$ind$coord.partiel
  beer_rows <- rownames(mfa$ind$coord)
  scores <- lapply(groups, function(group) {
    partial[paste(beer_rows, group, sep = "."), , drop = FALSE]
  })
  coordinates <- dplyr::bind_rows(lapply(seq_along(groups), function(i) {
    data.frame(beer_id = id, style = style, group = groups[i], scores[[i]], row.names = NULL)
  }))
  list(
    coordinates = coordinates,
    agreement = data.frame(
      dimension = seq_len(ncol(partial)),
      pearson_r = unname(diag(stats::cor(scores[[1]], scores[[2]]))),
      spearman_rho = unname(diag(stats::cor(scores[[1]], scores[[2]], method = "spearman")))
    )
  )
}

# Fast RV from Gram matrices: RV = tr(W1 W2) / sqrt(tr(W1^2) tr(W2^2)).
gram <- function(m) tcrossprod(scale(m, scale = FALSE))
rv_from_gram <- function(w1, w2) sum(w1 * w2) / sqrt(sum(w1 * w1) * sum(w2 * w2))

# Stratified permutation null: shuffle sensory rows within each style.
# Computes both primary RV and secondary RV2 on the exact same permutations.
within_style_permutation <- function(zc, zs, style, n_perm) {
  w1 <- gram(zc)
  w2 <- gram(zs)
  strata <- split(seq_len(nrow(zs)), style)
  rv_perm <- numeric(n_perm)
  rv2_perm <- numeric(n_perm)
  for (b in seq_len(n_perm)) {
    idx <- seq_len(nrow(zs))
    for (s in strata) {
      if (length(s) > 1) idx[s] <- s[sample.int(length(s))]
    }
    w2p <- w2[idx, idx]
    rv_perm[b] <- rv_from_gram(w1, w2p)
    rv2_perm[b] <- rv2_from_gram(w1, w2p)
  }
  list(
    observed = rv_from_gram(w1, w2),
    rv_perm = rv_perm,
    rv2_observed = rv2_from_gram(w1, w2),
    rv2_perm = rv2_perm
  )
}

# RV + stratified permutation p-value for one data set already on the Q1 scale.
# The asymptotic p-value of coeffRV assumes all rows are exchangeable, which
# ignores the style strata; it is kept for reference only.
rv_block_test <- function(z, chem_vars, sens_vars, style, n_perm, seed = NULL) {
  if (!is.null(seed)) set_reproducible_seed(seed)
  zc <- z[, chem_vars, drop = FALSE]
  zs <- z[, sens_vars, drop = FALSE]
  asym <- compute_rv_stats(zc, zs)
  perm <- within_style_permutation(zc, zs, style, n_perm)
  if (!is.finite(perm$observed) || !is.finite(asym$rv) ||
      abs(perm$observed - asym$rv) > 1e-8) {
    stop("Fast RV does not match FactoMineR::coeffRV")
  }
  rv2_obs <- perm$rv2_observed
  perm_mean <- mean(perm$rv_perm)
  perm_sd <- stats::sd(perm$rv_perm)
  perm_z <- if (is.finite(perm_sd) && perm_sd > 0) (perm$observed - perm_mean) / perm_sd else NA_real_
  # Count numerical ties in the upper tail, including an unchanged permutation.
  n_ge_observed <- sum(perm$rv_perm >= perm$observed - 1e-12)
  rv2_perm_mean <- mean(perm$rv2_perm)
  rv2_perm_sd <- stats::sd(perm$rv2_perm)
  rv2_perm_z <- if (is.finite(rv2_perm_sd) && rv2_perm_sd > 0) (rv2_obs - rv2_perm_mean) / rv2_perm_sd else NA_real_
  n_ge_rv2 <- sum(perm$rv2_perm >= rv2_obs - 1e-12)
  list(
    rv = perm$observed,
    rv2 = rv2_obs,
    rv_perm_mean = perm_mean,
    rv_perm_sd = perm_sd,
    perm_z_score = perm_z,
    rv2_perm_mean = rv2_perm_mean,
    rv2_perm_sd = rv2_perm_sd,
    rv2_perm_z_score = rv2_perm_z,
    p_value_rv2_perm = (1 + n_ge_rv2) / (n_perm + 1),
    p_value_asymptotic_unstratified = asym$p_value_asymptotic,
    rv_perm = perm$rv_perm,
    n_ge_observed = n_ge_observed,
    p_value_perm = (1 + n_ge_observed) / (n_perm + 1),
    n_samples = nrow(z),
    n_chem = length(chem_vars),
    n_sens = length(sens_vars)
  )
}

# Exploratory per-style RV and permutation test for styles with n >= min_n.
# Uses the same Q1-standardized matrix; gram() centers columns within each style.
# Passing style_seeds ensures unchanged styles share the exact same seed across
# baseline and sensitivity runs instead of drifting from an arbitrary offset.
per_style_rv_tests <- function(z, chem_vars, sens_vars, style, min_n = 10L,
                               n_perm = 999L, base_seed = 20262203L,
                               style_seeds = NULL) {
  counts <- table(style)
  eligible <- sort(names(counts)[counts >= min_n])
  rows <- lapply(seq_along(eligible), function(idx_s) {
    st <- eligible[idx_s]
    rows_st <- which(style == st)
    st_seed <- if (!is.null(style_seeds) && st %in% names(style_seeds)) {
      as.integer(style_seeds[[st]])
    } else {
      as.integer(base_seed) + idx_s
    }
    res <- rv_block_test(
      z[rows_st, , drop = FALSE],
      chem_vars, sens_vars,
      style = rep(st, length(rows_st)),
      n_perm = n_perm,
      seed = st_seed
    )
    data.frame(
      style = st,
      n_samples = length(rows_st),
      rv = res$rv,
      rv2 = res$rv2,
      rv_perm_mean = res$rv_perm_mean,
      rv_perm_sd = res$rv_perm_sd,
      perm_z_score = res$perm_z_score,
      n_perm_ge_observed = res$n_ge_observed,
      p_value_perm = res$p_value_perm,
      rv2_perm_z_score = res$rv2_perm_z_score,
      p_value_rv2_perm = res$p_value_rv2_perm,
      stringsAsFactors = FALSE
    )
  })
  out <- dplyr::bind_rows(rows)
  if (nrow(out) > 0L) {
    out$p_value_holm <- stats::p.adjust(out$p_value_perm, method = "holm")
    out$p_value_rv2_holm <- stats::p.adjust(out$p_value_rv2_perm, method = "holm")
    out <- out[order(out$p_value_perm, -out$rv), , drop = FALSE]
    rownames(out) <- NULL
  }
  out
}

# Readable labels for workbook variable names (e.g. "X2.3.butanedione").
pretty_var <- function(x) {
  x <- gsub("^X(?=[0-9.])", "", x, perl = TRUE)
  x <- gsub("\\.+", " ", x)
  trimws(x)
}
