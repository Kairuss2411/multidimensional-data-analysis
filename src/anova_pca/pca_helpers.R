# Computation helpers for the block-wise PCA (member 2, tasks 3.5-3.7).
#
# Design choices (see results/pca/tables/pca_summary.md):
# - Same 250 beers and the same 70 chemical / 50 sensory variables as the
#   global MFA (Q1). Identifier columns (`beer`, `beer_id`) are excluded even
#   though they are numeric.
# - Missing values filled with the global variable mean, as in Q1.
# - Standardized PCA (scale.unit = TRUE): the variables have very different
#   units, so each one gets unit variance.
# - Number of axes judged by three criteria: Kaiser (eigenvalue > 1), broken
#   stick and Horn's parallel analysis (column-wise permutations).

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(FactoMineR)
})

# Load one block as a numeric matrix with beer IDs as row names.
load_pca_block <- function(cfg, block) {
  processed <- cfg$paths$data_processed
  id_cols <- unlist(cfg$input$id_columns)
  style_col <- cfg$input$style_column

  df <- readr::read_csv(file.path(processed, paste0(block, "_block.csv")), show_col_types = FALSE,
                        col_types = readr::cols(beer_id = readr::col_character()))
  style_df <- readr::read_csv(file.path(processed, "style_metadata.csv"), show_col_types = FALSE,
                              col_types = readr::cols(beer_id = readr::col_character()))
  if (anyDuplicated(df$beer_id) > 0) stop("Duplicate beer_id in ", block, "_block.csv")

  vars <- setdiff(names(df)[vapply(df, is.numeric, logical(1))], c(id_cols, style_col))
  X_raw <- as.data.frame(df[, vars])
  n_missing <- sum(is.na(X_raw))
  X <- as.data.frame(mean_impute_df(X_raw))
  X <- X[, vapply(X, function(x) stats::sd(x) > 0, logical(1)), drop = FALSE]
  rownames(X) <- df$beer_id

  style <- as.character(style_df[[style_col]][match(df$beer_id, style_df$beer_id)])
  if (anyNA(style)) stop("Some beers in ", block, "_block.csv have no style")

  list(block = block, X = X, X_raw = X_raw, id = df$beer_id, style = style, n_missing = n_missing)
}

fit_pca <- function(X, ncp, ind_sup = NULL) {
  FactoMineR::PCA(X, scale.unit = TRUE, ncp = min(ncp, ncol(X)), ind.sup = ind_sup, graph = FALSE)
}

# Eigenvalues of the correlation matrix after permuting every column
# independently: the eigenvalues expected when variables are unrelated but keep
# their own (often skewed) distributions.
parallel_analysis <- function(X, n_iter, quantile_p) {
  X <- as.matrix(X)
  sims <- replicate(n_iter, {
    Z <- apply(X, 2, sample)
    eigen(stats::cor(Z), symmetric = TRUE, only.values = TRUE)$values
  })
  data.frame(
    component = seq_len(nrow(sims)),
    parallel_mean = rowMeans(sims),
    parallel_quantile = apply(sims, 1, stats::quantile, probs = quantile_p)
  )
}

# Expected eigenvalue of component k under the broken-stick model, on the
# eigenvalue scale (sum = number of variables).
broken_stick <- function(p) {
  vapply(seq_len(p), function(k) sum(1 / (k:p)), numeric(1))
}

# Leading run of TRUE values: number of axes retained by a sequential rule.
n_leading_true <- function(x) {
  if (!x[1]) return(0L)
  first_false <- which(!x)
  if (length(first_false) == 0) length(x) else first_false[1] - 1L
}

# Full eigenvalue table. FactoMineR keeps only `ncp` eigenvalues when ncp is
# set, so the spectrum is taken from the correlation matrix itself; the leading
# values equal pca$eig.
eigen_table <- function(X, pca, pa) {
  ev <- eigen(stats::cor(as.matrix(X)), symmetric = TRUE, only.values = TRUE)$values
  k <- nrow(pca$eig)
  if (max(abs(ev[seq_len(k)] - pca$eig[, 1])) > 1e-8) stop("Eigenvalues disagree with FactoMineR::PCA")
  p <- length(ev)
  out <- data.frame(
    component = seq_len(p),
    eigenvalue = ev,
    `percentage of variance` = 100 * ev / sum(ev),
    `cumulative percentage of variance` = 100 * cumsum(ev) / sum(ev),
    check.names = FALSE
  )
  out$broken_stick <- broken_stick(p)
  out$parallel_mean <- pa$parallel_mean[seq_len(p)]
  out$parallel_quantile <- pa$parallel_quantile[seq_len(p)]
  out$above_kaiser <- out$eigenvalue > 1
  out$above_broken_stick <- out$eigenvalue > out$broken_stick
  out$above_parallel <- out$eigenvalue > out$parallel_quantile
  out
}

retention_row <- function(block, eig, n_vars, n_obs, n_missing) {
  data.frame(
    block = block,
    n_beers = n_obs,
    n_variables = n_vars,
    n_missing_cells_imputed = n_missing,
    n_kaiser = n_leading_true(eig$above_kaiser),
    n_parallel = n_leading_true(eig$above_parallel),
    n_broken_stick = n_leading_true(eig$above_broken_stick),
    pct_dim1 = eig$`percentage of variance`[1],
    pct_dim2 = eig$`percentage of variance`[2],
    pct_dim1_2 = eig$`cumulative percentage of variance`[2],
    n_dims_50pct = which(eig$`cumulative percentage of variance` >= 50)[1],
    n_dims_70pct = which(eig$`cumulative percentage of variance` >= 70)[1]
  )
}

# Long table of loadings (correlation of each variable with each axis),
# squared cosines and contributions.
variable_long_table <- function(pca, n_dims) {
  dims <- seq_len(min(n_dims, ncol(pca$var$coord)))
  dplyr::bind_rows(lapply(dims, function(d) {
    data.frame(
      dimension = d,
      variable = rownames(pca$var$coord),
      loading = pca$var$coord[, d],
      cos2 = pca$var$cos2[, d],
      contrib_pct = pca$var$contrib[, d],
      row.names = NULL
    )
  })) %>%
    group_by(dimension) %>%
    mutate(rank = rank(-contrib_pct, ties.method = "first")) %>%
    ungroup() %>%
    arrange(dimension, rank)
}

wide_with_variable <- function(m) {
  out <- as.data.frame(m)
  cbind(variable = rownames(m), out, row.names = NULL)
}

individual_table <- function(pca, id, style) {
  coord <- as.data.frame(pca$ind$coord)
  contrib <- as.data.frame(pca$ind$contrib)
  names(contrib) <- paste0(names(contrib), "_contrib_pct")
  cbind(beer_id = id, style = style, coord, contrib, row.names = NULL)
}

# Share of each axis's score variance explained by style (one-way ANOVA eta^2).
style_eta2_table <- function(pca, style, n_dims) {
  dims <- seq_len(min(n_dims, ncol(pca$ind$coord)))
  dplyr::bind_rows(lapply(dims, function(d) {
    fit <- stats::lm(pca$ind$coord[, d] ~ factor(style))
    a <- stats::anova(fit)
    data.frame(
      dimension = d,
      eta2_style = a$`Sum Sq`[1] / sum(a$`Sum Sq`),
      f_value = a$`F value`[1],
      df_style = a$Df[1],
      df_residual = a$Df[2],
      p_value = a$`Pr(>F)`[1]
    )
  }))
}

# Style means and medians of the scores. Means of small styles can be driven
# by a single beer, so medians and a small-style flag are kept alongside.
style_centroid_table <- function(pca, style, n_dims, min_style_size) {
  dims <- seq_len(min(n_dims, ncol(pca$ind$coord)))
  coord <- as.data.frame(pca$ind$coord[, dims, drop = FALSE])
  coord$style <- style
  means <- coord %>% group_by(style) %>% summarise(n_beers = n(), across(starts_with("Dim."), mean), .groups = "drop")
  medians <- coord %>% group_by(style) %>% summarise(across(starts_with("Dim."), stats::median), .groups = "drop")
  names(medians)[-1] <- paste0(names(medians)[-1], "_median")
  means %>%
    left_join(medians, by = "style") %>%
    mutate(below_min_style_size = n_beers < min_style_size) %>%
    arrange(desc(n_beers), style)
}

# Pairs of variables that are nearly the same measurement (|r| >= threshold);
# proposal 5.1 asks to check redundancy by definition before interpreting axes.
redundant_pairs <- function(X, threshold) {
  r <- stats::cor(X)
  idx <- which(abs(r) >= threshold & upper.tri(r), arr.ind = TRUE)
  out <- data.frame(variable_1 = rownames(r)[idx[, 1]], variable_2 = colnames(r)[idx[, 2]], pearson_r = r[idx])
  # Spearman shows whether a high Pearson r is a shared trend or is created by
  # a few extreme beers.
  out$spearman_rho <- vapply(seq_len(nrow(out)), function(i) {
    stats::cor(X[[out$variable_1[i]]], X[[out$variable_2[i]]], method = "spearman")
  }, numeric(1))
  out[order(-abs(out$pearson_r)), , drop = FALSE]
}

influential_table <- function(pca, id, style, threshold_pct, n_dims = 2) {
  dims <- seq_len(min(n_dims, ncol(pca$ind$contrib)))
  empty <- data.frame(dimension = integer(), beer_id = character(), style = character(),
                      coord = numeric(), contrib_pct = numeric())
  dplyr::bind_rows(empty, lapply(dims, function(d) {
    ctr <- pca$ind$contrib[, d]
    keep <- which(ctr > threshold_pct)
    data.frame(dimension = rep(d, length(keep)), beer_id = id[keep], style = style[keep],
               coord = pca$ind$coord[keep, d], contrib_pct = ctr[keep], row.names = NULL)
  })) %>%
    arrange(dimension, desc(contrib_pct))
}

# Pearson correlations between the PC scores of two blocks (same beers).
cross_block_correlation <- function(pca_a, pca_b, n_dims) {
  d <- seq_len(min(n_dims, ncol(pca_a$ind$coord), ncol(pca_b$ind$coord)))
  r <- stats::cor(pca_a$ind$coord[, d], pca_b$ind$coord[, d])
  expand.grid(chemical_dim = d, sensory_dim = d) %>%
    mutate(pearson_r = r[cbind(chemical_dim, sensory_dim)])
}

# Variables eligible for the log sensitivity check (proposal 5.1: log only
# where the value range and metadata justify it): non-negative, right-skewed
# beyond `log_min_skewness`, and not already on a log scale (`log_exclude`).
log_eligible <- function(X, cfg_pca) {
  log_eligible_vars(X, min_skewness = cfg_pca$log_min_skewness, exclude = cfg_pca$log_exclude)
}

# Re-fit a block PCA under alternative choices and compare its axes with the
# baseline. Axis similarity is |phi|, Tucker's congruence coefficient between
# loading vectors (the sign of an axis is arbitrary). Axes can swap order when
# influential beers are removed, so each baseline axis is matched to the most
# congruent of the first `ncp` re-fitted axes; the same-numbered |phi| is kept
# as well. When beers become supplementary, missing cells are re-imputed with
# the means of the active beers only (as in the MFA modules).
sensitivity_scenarios <- function(inp, baseline, cfg_pca, influential) {
  ncp <- cfg_pca$ncp
  n_dims <- cfg_pca$sensitivity_dims
  X <- inp$X
  scenarios <- list(baseline = list(X = X, ind_sup = NULL))
  X_raw_active <- inp$X_raw[, names(X), drop = FALSE]
  reimpute <- function(sup) {
    out <- mean_impute_active(X_raw_active, setdiff(seq_len(nrow(X_raw_active)), sup))
    rownames(out) <- rownames(X)
    out
  }

  top1 <- order(baseline$ind$contrib[, 1], decreasing = TRUE)[1]
  scenarios$top_dim1_beer_supplementary <- list(X = reimpute(top1), ind_sup = top1)

  infl_ids <- unique(influential$beer_id)
  if (length(infl_ids) > 1) {
    sup <- match(infl_ids, inp$id)
    scenarios$influential_beers_supplementary <- list(X = reimpute(sup), ind_sup = sup)
  }

  log_res <- transform_then_impute(
    X_raw_active,
    method = "log1p",
    log_min_skewness = cfg_pca$log_min_skewness,
    log_exclude = cfg_pca$log_exclude
  )
  n_log_vars <- length(log_res$transformed_vars)
  if (inp$block == "chemical" && n_log_vars > 0L) {
    L <- log_res$data
    rownames(L) <- rownames(X)
    scenarios$log1p_skewed_concentrations <- list(X = L, ind_sup = NULL)
  }

  dplyr::bind_rows(lapply(names(scenarios), function(nm) {
    s <- scenarios[[nm]]
    fit <- fit_pca(s$X, ncp, ind_sup = s$ind_sup)
    r <- abs(tucker_congruence(baseline$var$coord, fit$var$coord))
    dplyr::bind_rows(lapply(seq_len(n_dims), function(d) {
      m <- which.max(r[d, ])
      data.frame(
        block = inp$block,
        scenario = nm,
        n_active_beers = nrow(s$X) - length(s$ind_sup),
        supplementary_beer_ids = if (is.null(s$ind_sup)) "" else paste(inp$id[s$ind_sup], collapse = ";"),
        n_log_transformed_variables = if (startsWith(nm, "log1p")) n_log_vars else 0L,
        baseline_dimension = d,
        abs_phi_same_dimension = r[d, d],
        matched_dimension = m,
        abs_phi_matched = r[d, m],
        pct_variance_matched = fit$eig[m, 2],
        max_individual_contrib_pct_matched = max(fit$ind$contrib[, m]),
        max_individual_contrib_pct_any_top_dims = max(fit$ind$contrib[, seq_len(n_dims)])
      )
    }))
  }))
}
