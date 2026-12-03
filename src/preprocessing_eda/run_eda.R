suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tidyr)
})

source("src/common/config_utils.R")
source("src/common/path_utils.R")
source("src/common/analysis_utils.R")

run_eda <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  processed_dir <- cfg$paths$data_processed

  df <- readr::read_csv(file.path(processed_dir, "master_dataset.csv"), show_col_types = FALSE)
  chem <- readr::read_csv(file.path(processed_dir, "chemical_block.csv"), show_col_types = FALSE)
  sens <- readr::read_csv(file.path(processed_dir, "sensory_block.csv"), show_col_types = FALSE)
  style_col <- cfg$input$style_column

  num_cols <- names(df)[sapply(df, is.numeric)]
  summary_tbl <- data.frame(
    variable = num_cols,
    missing_n = sapply(df[num_cols], function(x) sum(is.na(x))),
    mean = sapply(df[num_cols], function(x) mean(x, na.rm = TRUE)),
    sd = sapply(df[num_cols], function(x) sd(x, na.rm = TRUE))
  )

  chem_desc <- build_descriptive_table(chem, "chemical")
  sens_desc <- build_descriptive_table(sens, "sensory")
  style_count <- df %>% count(.data[[style_col]], name = "n") %>% arrange(desc(n))

  out_tbl <- "results/preprocessing_eda/tables/eda_numeric_summary.csv"
  ensure_dir(dirname(out_tbl))
  readr::write_csv(summary_tbl, out_tbl)
  readr::write_csv(bind_rows(chem_desc, sens_desc), "results/preprocessing_eda/tables/descriptive_by_block.csv")
  readr::write_csv(style_count, "results/preprocessing_eda/tables/style_counts.csv")

  # Correlation heatmaps (top 25 variables by variance in each block)
  corr_plot <- function(data_block, out_prefix) {
    num_df <- data_block %>% select(where(is.numeric))
    if (ncol(num_df) < 2) return(invisible(NULL))
    variances <- sapply(num_df, stats::var, na.rm = TRUE)
    keep <- names(sort(variances, decreasing = TRUE))[seq_len(min(25, length(variances)))]
    cmat <- stats::cor(num_df[, keep], use = "pairwise.complete.obs")
    corr_long <- as.data.frame(cmat) %>%
      tibble::rownames_to_column("var_x") %>%
      pivot_longer(-var_x, names_to = "var_y", values_to = "corr")

    p_corr <- ggplot(corr_long, aes(x = var_x, y = var_y, fill = corr)) +
      geom_tile() +
      scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0) +
      theme_minimal(base_size = 8) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
      labs(title = paste("Correlation heatmap -", out_prefix), x = NULL, y = NULL)

    safe_ggsave(
      path_png = file.path("results/preprocessing_eda/figures", paste0("corr_heatmap_", out_prefix, ".png")),
      path_pdf = file.path("results/preprocessing_eda/figures", paste0("corr_heatmap_", out_prefix, ".pdf")),
      plot_obj = p_corr,
      width = 10,
      height = 8
    )
  }

  corr_plot(chem, "chemical_top25var")
  corr_plot(sens, "sensory_top25var")

  if (length(num_cols) > 0) {
    p <- ggplot(df, aes(x = .data[[num_cols[[1]]]])) +
      geom_histogram(bins = 30) +
      theme_minimal() +
      labs(title = paste("Histogram:", num_cols[[1]]), x = num_cols[[1]], y = "Count")

    safe_ggsave(
      path_png = "results/preprocessing_eda/figures/hist_first_numeric.png",
      path_pdf = "results/preprocessing_eda/figures/hist_first_numeric.pdf",
      plot_obj = p
    )
  }

  # Proposal-specific EDA figures
  for (v in c("ethanol..v.v.", "pH", "bitterness", "body")) {
    if (!v %in% names(df)) next
    p_hist <- ggplot(df, aes(x = .data[[v]])) +
      geom_histogram(bins = 30, fill = "#3182bd", color = "white") +
      theme_minimal() +
      labs(title = paste("Histogram -", v), x = v, y = "Count")

    safe_ggsave(
      path_png = file.path("results/preprocessing_eda/figures", paste0("hist_", v, ".png")),
      path_pdf = file.path("results/preprocessing_eda/figures", paste0("hist_", v, ".pdf")),
      plot_obj = p_hist
    )

    if (style_col %in% names(df)) {
      p_box <- ggplot(df, aes(x = .data[[style_col]], y = .data[[v]])) +
        geom_boxplot(outlier.alpha = 0.3) +
        theme_minimal(base_size = 9) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(title = paste("Boxplot by style -", v), x = "Style", y = v)

      safe_ggsave(
        path_png = file.path("results/preprocessing_eda/figures", paste0("box_style_", v, ".png")),
        path_pdf = file.path("results/preprocessing_eda/figures", paste0("box_style_", v, ".pdf")),
        plot_obj = p_box,
        width = 10,
        height = 5
      )
    }
  }

  invisible(summary_tbl)
}
