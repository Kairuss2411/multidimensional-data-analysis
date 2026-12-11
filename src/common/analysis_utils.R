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

# FactoMineR::coeffRV() returns a named list (rv, rvstd, mean, variance,
# skewness, p.value). Extract the named fields explicitly: flattening the list
# with as.numeric() mixes the RV with its null-distribution moments.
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

build_descriptive_table <- function(df, block_name) {
  num_cols <- names(df)[sapply(df, is.numeric)]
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
