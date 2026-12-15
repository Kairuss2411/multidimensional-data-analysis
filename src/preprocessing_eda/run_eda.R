suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tidyr)
})

source("src/common/config_utils.R")
source("src/common/path_utils.R")
source("src/common/analysis_utils.R")
source("src/common/plot_utils.R")

run_eda <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  processed_dir <- cfg$paths$data_processed
  setup_vi_font(cfg$analysis$figures$font_candidates)

  df <- readr::read_csv(file.path(processed_dir, "master_dataset.csv"), show_col_types = FALSE)
  chem <- readr::read_csv(file.path(processed_dir, "chemical_block.csv"), show_col_types = FALSE)
  sens <- readr::read_csv(file.path(processed_dir, "sensory_block.csv"), show_col_types = FALSE)
  style_col <- cfg$input$style_column
  id_cols <- unlist(cfg$input$id_columns)
  exclude_cols <- unique(c(id_cols, style_col))

  num_cols <- setdiff(names(df)[vapply(df, is.numeric, logical(1))], exclude_cols)
  summary_tbl <- data.frame(
    variable = num_cols,
    missing_n = vapply(df[num_cols], function(x) sum(is.na(x)), integer(1)),
    negative_n = vapply(df[num_cols], function(x) sum(x < 0, na.rm = TRUE), integer(1)),
    mean = vapply(df[num_cols], function(x) mean(x, na.rm = TRUE), numeric(1)),
    sd = vapply(df[num_cols], function(x) stats::sd(x, na.rm = TRUE), numeric(1)),
    min = vapply(df[num_cols], function(x) min(x, na.rm = TRUE), numeric(1)),
    max = vapply(df[num_cols], function(x) max(x, na.rm = TRUE), numeric(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  chem_desc <- build_descriptive_table(chem, "chemical", exclude_cols = exclude_cols)
  sens_desc <- build_descriptive_table(sens, "sensory", exclude_cols = exclude_cols)
  style_count <- df %>% count(.data[[style_col]], name = "n") %>% arrange(desc(n))

  out_tbl <- "results/preprocessing_eda/tables/eda_numeric_summary.csv"
  ensure_dir(dirname(out_tbl))
  readr::write_csv(summary_tbl, out_tbl)
  readr::write_csv(dplyr::bind_rows(chem_desc, sens_desc), "results/preprocessing_eda/tables/descriptive_by_block.csv")
  readr::write_csv(style_count, "results/preprocessing_eda/tables/style_counts.csv")

  vn_axis <- scales::label_number(decimal.mark = ",", big.mark = ".", style_negative = "minus")
  eda_theme <- function(base_size = 11) {
    ggplot2::theme_minimal(base_size = base_size, base_family = VI_FONT) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", colour = "#191919", size = base_size + 2),
        plot.subtitle = ggplot2::element_text(colour = "#666666", margin = ggplot2::margin(b = 8)),
        axis.title = ggplot2::element_text(colour = "#333333"),
        axis.text = ggplot2::element_text(colour = "#444444"),
        panel.grid.minor = ggplot2::element_blank(),
        panel.grid.major = ggplot2::element_line(colour = "#ececec", linewidth = 0.4)
      )
  }

  # Correlation heatmaps on active variables only (top 25 by mean |r| with other
  # variables in the same block, which is scale-invariant and never selects IDs).
  corr_plot <- function(data_block, out_prefix, block_label) {
    active_cols <- setdiff(names(data_block)[vapply(data_block, is.numeric, logical(1))], exclude_cols)
    num_df <- data_block[, active_cols, drop = FALSE]
    if (ncol(num_df) < 2) return(invisible(NULL))
    cmat_full <- stats::cor(num_df, use = "pairwise.complete.obs")
    diag(cmat_full) <- NA_real_
    mean_abs_r <- apply(abs(cmat_full), 1, mean, na.rm = TRUE)
    keep <- names(sort(mean_abs_r, decreasing = TRUE))[seq_len(min(25, length(mean_abs_r)))]
    cmat <- stats::cor(num_df[, keep, drop = FALSE], use = "pairwise.complete.obs")
    corr_long <- as.data.frame(cmat) %>%
      tibble::rownames_to_column("var_x") %>%
      tidyr::pivot_longer(-var_x, names_to = "var_y", values_to = "corr")

    p_corr <- ggplot2::ggplot(corr_long, ggplot2::aes(x = var_x, y = var_y, fill = corr)) +
      ggplot2::geom_tile() +
      ggplot2::scale_fill_gradient2(
        low = "#2166ac", mid = "white", high = "#b2182b",
        midpoint = 0, limits = c(-1, 1), labels = vn_axis, name = "r"
      ) +
      eda_theme(base_size = 8) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)) +
      ggplot2::labs(
        title = sprintf("Ma trận tương quan: %s (25 biến liên kết mạnh nhất)", block_label),
        x = NULL, y = NULL
      )

    save_vi_fig("results/preprocessing_eda/figures", paste0("corr_heatmap_", out_prefix), p_corr, width = 10, height = 8)
  }

  corr_plot(chem, "chemical_top25_mean_abs_r", "Khối hóa học")
  corr_plot(sens, "sensory_top25_mean_abs_r", "Khối cảm quan")

  # Pre-specified proposal indicators from config (no hard-coded variable list)
  indicator_labels <- unlist(cfg$analysis$anova$variables)
  for (v in names(indicator_labels)) {
    if (!v %in% names(df)) next
    v_label <- indicator_labels[[v]]

    v_vals <- df[[v]]
    hist_layer <- if (all(v_vals >= 0, na.rm = TRUE)) {
      ggplot2::geom_histogram(bins = 30, boundary = 0, closed = "left",
                              fill = "#257de0", color = "white", linewidth = 0.25)
    } else {
      ggplot2::geom_histogram(bins = 30, fill = "#257de0", color = "white", linewidth = 0.25)
    }
    p_hist <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[v]])) +
      hist_layer +
      ggplot2::scale_x_continuous(labels = vn_axis) +
      ggplot2::scale_y_continuous(labels = vn_axis, expand = ggplot2::expansion(mult = c(0, 0.08))) +
      eda_theme(base_size = 11) +
      ggplot2::labs(
        title = sprintf("Phân bố %s (n = %d)", v_label, sum(!is.na(df[[v]]))),
        x = v_label,
        y = "Số sản phẩm"
      )

    save_vi_fig("results/preprocessing_eda/figures", paste0("hist_", v), p_hist, width = 8, height = 4.8)

    if (style_col %in% names(df)) {
      ord_styles <- df %>%
        dplyr::group_by(.data[[style_col]]) %>%
        dplyr::summarise(med = stats::median(.data[[v]], na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(med) %>%
        dplyr::pull(.data[[style_col]])
      df_plot <- df %>% dplyr::mutate(.style_ord = factor(.data[[style_col]], levels = ord_styles))

      p_box <- ggplot2::ggplot(df_plot, ggplot2::aes(x = .style_ord, y = .data[[v]])) +
        ggplot2::geom_boxplot(fill = "#dce9f8", colour = "#1c5d99", outlier.alpha = 0.5, width = 0.65) +
        ggplot2::scale_y_continuous(labels = vn_axis) +
        eda_theme(base_size = 10) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)) +
        ggplot2::labs(
          title = sprintf("Phân bố %s theo 22 chủng loại bia", v_label),
          subtitle = "Chủng loại được sắp tăng dần theo trung vị.",
          x = "Chủng loại bia",
          y = v_label
        )

      save_vi_fig("results/preprocessing_eda/figures", paste0("box_style_", v), p_box, width = 10, height = 5.2)
    }
  }

  invisible(summary_tbl)
}
