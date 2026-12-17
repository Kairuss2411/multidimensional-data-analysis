suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
})

source("src/common/config_utils.R")
source("src/common/seed_utils.R")
source("src/common/path_utils.R")
source("src/common/analysis_utils.R")
source("src/common/plot_utils.R")

run_permutation_sensitivity <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  set_reproducible_seed(cfg$analysis$random_seed)
  setup_vi_font(cfg$analysis$figures$font_candidates)

  ensure_dir("results/permutation_sensitivity/tables")
  ensure_dir("results/permutation_sensitivity/figures")

  # Đọc lại kết quả permutation và sensitivity từ module within-style để tổng hợp biểu đồ
  perm_file <- "results/within_style_mfa/tables/permutation_rv_distribution.csv"
  summary_file <- "results/within_style_mfa/tables/permutation_test_summary.csv"
  sens_file <- "results/within_style_mfa/tables/sensitivity_rv_scenarios.csv"
  ol_file <- "results/within_style_mfa/tables/sensitivity_outliers_log.csv"

  missing_inputs <- c(perm_file, summary_file, sens_file)
  missing_inputs <- missing_inputs[!file.exists(missing_inputs)]
  if (length(missing_inputs) > 0) {
    stop("Run within-style MFA first; missing: ", paste(missing_inputs, collapse = ", "))
  }

  perm <- readr::read_csv(perm_file, show_col_types = FALSE)
  summ <- readr::read_csv(summary_file, show_col_types = FALSE)
  sens <- readr::read_csv(sens_file, show_col_types = FALSE)
  ol <- if (file.exists(ol_file)) readr::read_csv(ol_file, show_col_types = FALSE) else NULL

  readr::write_csv(perm, "results/permutation_sensitivity/tables/permutation_rv_distribution.csv")
  readr::write_csv(summ, "results/permutation_sensitivity/tables/permutation_test_summary.csv")
  readr::write_csv(sens, "results/permutation_sensitivity/tables/sensitivity_rv_scenarios.csv")
  if (!is.null(ol)) {
    readr::write_csv(ol, "results/permutation_sensitivity/tables/sensitivity_outliers_log.csv")
  }

  vn <- function(x, d = 4) formatC(x, digits = d, format = "f", decimal.mark = ",")
  vn_axis <- scales::label_number(decimal.mark = ",", big.mark = ".", style_negative = "minus")

  p <- ggplot2::ggplot(perm, ggplot2::aes(x = rv_perm)) +
    ggplot2::geom_histogram(bins = 35, fill = "#cfcfcf", color = "white", linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = summ$rv_observed_within[1], color = "#1C5D99", linewidth = 1.1) +
    ggplot2::scale_x_continuous(labels = vn_axis) +
    ggplot2::scale_y_continuous(labels = vn_axis, expand = ggplot2::expansion(mult = c(0, 0.2))) +
    ggplot2::theme_minimal(base_size = 11, base_family = VI_FONT) +
    ggplot2::labs(
      title = "Phân phối RV hoán vị trong từng chủng loại",
      subtitle = sprintf("RV quan sát = %s; p một phía = %s (%d/%d lượt)",
                         vn(summ$rv_observed_within[1], 4), vn(summ$p_value_one_sided[1], 3),
                         as.integer(summ$n_perm_ge_observed[1]), as.integer(summ$n_perm[1])),
      x = "RV dưới phân phối hoán vị",
      y = "Số lượt"
    )
  save_vi_fig("results/permutation_sensitivity/figures", "permutation_rv_histogram", p, width = 8.5, height = 4.8)

  sens_lbl_map <- c(
    q1_imputation = "Điền TB toàn mẫu (Q1)",
    style_mean_impute = "Điền TB chủng loại",
    complete_case = "Chỉ giữ mẫu đủ dữ liệu",
    complete_case_min_style = "Mẫu đủ DL, nhóm >= 3"
  )
  all_sens <- data.frame(
    label = ifelse(sens$scenario %in% names(sens_lbl_map), unname(sens_lbl_map[sens$scenario]), sens$scenario),
    rv = sens$rv,
    rv_perm_mean = sens$rv_perm_mean,
    p_value_perm = sens$p_value_perm,
    stringsAsFactors = FALSE
  )
  if (!is.null(ol) && nrow(ol) > 0) {
    ol_lbl <- c(
      omit_influential_6 = "Loại 6 mẫu cực đoan PC1",
      log1p_chemical = "Biến đổi log1p hóa học",
      median_impute = "Điền trung vị hóa học",
      drop_overall_barnyard = "Loại overall & barnyard",
      drop_sensory_all = "Loại 6 biến cảm quan *_all",
      drop_all_overall_barnyard = "Loại *_all, overall & barnyard"
    )
    all_sens <- dplyr::bind_rows(
      all_sens,
      data.frame(
        label = ifelse(ol$scenario %in% names(ol_lbl), unname(ol_lbl[ol$scenario]), ol$scenario),
        rv = ol$rv_within_style,
        rv_perm_mean = ol$rv_perm_mean,
        p_value_perm = ol$p_value_perm,
        stringsAsFactors = FALSE
      )
    )
  }
  all_sens$label <- factor(all_sens$label, levels = rev(all_sens$label))

  p_min <- min(all_sens$p_value_perm, na.rm = TRUE)
  p_max <- max(all_sens$p_value_perm, na.rm = TRUE)
  p_note <- if (abs(p_max - p_min) < 1e-12) {
    sprintf("mọi kịch bản p = %s", vn(p_max, 3))
  } else {
    sprintf("p từ %s đến %s", vn(p_min, 3), vn(p_max, 3))
  }

  p2 <- ggplot2::ggplot(all_sens, ggplot2::aes(x = rv, y = label)) +
    ggplot2::geom_segment(ggplot2::aes(x = rv_perm_mean, xend = rv, yend = label), colour = "#bdbdbd", linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(x = rv_perm_mean), shape = 21, fill = "white", colour = "#555555", size = 3) +
    ggplot2::geom_point(colour = "#1C5D99", size = 4) +
    ggplot2::geom_text(ggplot2::aes(label = vn(rv, 4)), hjust = -0.35, size = 3.3, family = VI_FONT) +
    ggplot2::scale_x_continuous(limits = c(0, max(all_sens$rv) * 1.25), labels = vn_axis) +
    ggplot2::theme_minimal(base_size = 11, base_family = VI_FONT) +
    ggplot2::labs(
      title = "Tổng hợp độ nhạy RV phần dư trên các kịch bản",
      subtitle = sprintf("Chấm xanh: RV phần dư quan sát; chấm rỗng: RV trung bình hoán vị (%s).", p_note),
      x = "Hệ số RV phần dư",
      y = NULL
    )
  save_vi_fig("results/permutation_sensitivity/figures", "sensitivity_rv_scenarios", p2, width = 9.5, height = 5.4)

  out <- data.frame(
    status = "ok",
    n_perm = nrow(perm),
    n_scenarios_total = nrow(all_sens),
    p_value = summ$p_value_one_sided[1]
  )
  readr::write_csv(out, "results/permutation_sensitivity/tables/permutation_module_status.csv")

  invisible(out)
}
