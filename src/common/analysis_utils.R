suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

mean_impute_df <- function(df) {
  out <- df
  for (nm in names(out)) {
    if (is.numeric(out[[nm]])) {
      miss <- is.na(out[[nm]])
      if (any(miss)) {
        out[[nm]][miss] <- mean(out[[nm]], na.rm = TRUE)
      }
    }
  }
  out
}

median_impute_df <- function(df) {
  out <- df
  for (nm in names(out)) {
    if (is.numeric(out[[nm]])) {
      miss <- is.na(out[[nm]])
      if (any(miss)) {
        out[[nm]][miss] <- stats::median(out[[nm]], na.rm = TRUE)
      }
    }
  }
  out
}

zscale_with_reference <- function(df, ref_tbl) {
  out <- df
  for (i in seq_len(nrow(ref_tbl))) {
    nm <- ref_tbl$variable[i]
    if (!nm %in% names(out)) next
    mu <- ref_tbl$mean[i]
    sdv <- ref_tbl$sd[i]
    if (is.na(sdv) || sdv == 0) {
      out[[nm]] <- 0
    } else {
      out[[nm]] <- (out[[nm]] - mu) / sdv
    }
  }
  out
}

compute_rv_stats <- function(X, Y) {
  res <- FactoMineR::coeffRV(as.matrix(X), as.matrix(Y))
  data.frame(
    rv = as.numeric(res$rv),
    rv_std = as.numeric(res$rvstd),
    rv_null_mean = as.numeric(res$mean),
    rv_null_variance = as.numeric(res$variance),
    rv_null_skewness = as.numeric(res$skewness),
    p_value_asymptotic = as.numeric(res$p.value)
  )
}

rv_value <- function(X, Y) {
  as.numeric(FactoMineR::coeffRV(as.matrix(X), as.matrix(Y))$rv)
}

# RV2 hiệu chỉnh đường chéo (Smilde et al., 2009) để giảm phụ thuộc cỡ mẫu
rv2_from_gram <- function(w1, w2) {
  diag(w1) <- 0
  diag(w2) <- 0
  denom <- sqrt(sum(w1 * w1) * sum(w2 * w2))
  if (!is.finite(denom) || denom <= 0) return(NA_real_)
  sum(w1 * w2) / denom
}

rv2_value <- function(X, Y) {
  w1 <- tcrossprod(scale(as.matrix(X), scale = FALSE))
  w2 <- tcrossprod(scale(as.matrix(Y), scale = FALSE))
  rv2_from_gram(w1, w2)
}

# Đo độ tương đồng giữa các trục (dùng để ghép trục khi chạy sensitivity)
tucker_congruence <- function(A, B) {
  A <- as.matrix(A)
  B <- as.matrix(B)
  common <- intersect(rownames(A), rownames(B))
  if (length(common) > 0L) {
    A <- A[common, , drop = FALSE]
    B <- B[common, , drop = FALSE]
  }
  stopifnot(nrow(A) == nrow(B))
  crossprod(A, B) / sqrt(outer(colSums(A^2), colSums(B^2)))
}

mean_impute_active <- function(df, active_rows) {
  out <- as.data.frame(df, check.names = FALSE)
  for (nm in names(out)) {
    if (is.numeric(out[[nm]])) {
      miss <- is.na(out[[nm]])
      if (any(miss)) out[[nm]][miss] <- mean(out[[nm]][active_rows], na.rm = TRUE)
    }
  }
  out
}

adjusted_rand_index <- function(a, b) {
  tab <- table(a, b)
  comb2 <- function(n) sum(n * (n - 1) / 2)
  sum_comb <- comb2(tab)
  sum_a <- comb2(rowSums(tab))
  sum_b <- comb2(colSums(tab))
  n_comb <- comb2(sum(tab))
  if (n_comb == 0) return(NA_real_)
  expected <- sum_a * sum_b / n_comb
  max_idx <- 0.5 * (sum_a + sum_b)
  if (max_idx == expected) return(0)
  (sum_comb - expected) / (max_idx - expected)
}

build_descriptive_table <- function(df, block_name, exclude_cols = character()) {
  num_cols <- setdiff(names(df)[sapply(df, is.numeric)], exclude_cols)
  dplyr::bind_rows(lapply(num_cols, function(v) {
    x <- df[[v]]
    data.frame(
      block = block_name,
      variable = v,
      n = sum(!is.na(x)),
      missing_n = sum(is.na(x)),
      mean = mean(x, na.rm = TRUE),
      sd = sd(x, na.rm = TRUE),
      p25 = as.numeric(stats::quantile(x, 0.25, na.rm = TRUE)),
      median = as.numeric(stats::quantile(x, 0.5, na.rm = TRUE)),
      p75 = as.numeric(stats::quantile(x, 0.75, na.rm = TRUE)),
      min = min(x, na.rm = TRUE),
      max = max(x, na.rm = TRUE)
    )
  }))
}

log_eligible_vars <- function(X, min_skewness = 1, exclude = character()) {
  skew <- vapply(X, function(x) {
    xv <- x[!is.na(x)]
    if (length(xv) < 3L) return(NA_real_)
    s <- stats::sd(xv)
    if (!is.finite(s) || s <= 0) return(0)
    mean((xv - mean(xv))^3) / s^3
  }, numeric(1))
  nonneg <- vapply(X, function(x) {
    xv <- x[!is.na(x)]
    length(xv) > 0L && min(xv) >= 0
  }, logical(1))
  !is.na(skew) & nonneg & skew > min_skewness & !names(X) %in% unlist(exclude)
}

# Biến đổi trên dữ liệu raw trước rồi mới impute để tránh sai lệch thang đo
transform_then_impute <- function(df_raw,
                                  method = c("mean", "median", "log1p", "winsor", "rank"),
                                  log_min_skewness = 1,
                                  log_exclude = character(),
                                  winsor_probs = c(0.01, 0.99)) {
  method <- match.arg(method)
  out <- as.data.frame(df_raw, check.names = FALSE)
  transformed_vars <- character(0)

  if (method == "mean") {
    out <- mean_impute_df(out)
  } else if (method == "median") {
    out <- median_impute_df(out)
  } else if (method == "log1p") {
    elig <- log_eligible_vars(out, min_skewness = log_min_skewness, exclude = log_exclude)
    transformed_vars <- names(elig)[elig]
    for (nm in transformed_vars) {
      v <- out[[nm]]
      ok <- !is.na(v)
      v[ok] <- log1p(v[ok])
      out[[nm]] <- v
    }
    out <- mean_impute_df(out)
  } else if (method == "winsor") {
    num_cols <- names(out)[vapply(out, is.numeric, logical(1))]
    transformed_vars <- num_cols
    for (nm in num_cols) {
      v <- out[[nm]]
      ok <- !is.na(v)
      lim <- stats::quantile(v[ok], probs = winsor_probs, names = FALSE)
      v[ok] <- pmin(pmax(v[ok], lim[1]), lim[2])
      out[[nm]] <- v
    }
    out <- mean_impute_df(out)
  } else if (method == "rank") {
    num_cols <- names(out)[vapply(out, is.numeric, logical(1))]
    transformed_vars <- num_cols
    for (nm in num_cols) {
      out[[nm]] <- rank(out[[nm]], na.last = "keep")
    }
    out <- mean_impute_df(out)
  }

  list(data = out, transformed_vars = transformed_vars)
}

safe_ggsave <- function(path_png, path_pdf, plot_obj, width = 8, height = 5, dpi = 300) {
  dir.create(dirname(path_png), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(path_pdf), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(path_png, plot_obj, width = width, height = height, dpi = dpi)
  ggplot2::ggsave(path_pdf, plot_obj, width = width, height = height)
}

outlier_iqr_count <- function(x) {
  if (!is.numeric(x)) return(NA_integer_)
  q <- stats::quantile(x, probs = c(0.25, 0.75), na.rm = TRUE)
  iqr <- q[[2]] - q[[1]]
  lo <- q[[1]] - 1.5 * iqr
  hi <- q[[2]] + 1.5 * iqr
  sum(x < lo | x > hi, na.rm = TRUE)
}
