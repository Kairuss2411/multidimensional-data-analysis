# Figures for the style ANOVA / Welch ANOVA (member 2, tasks 3.2-3.4).
# Reuses the theme, palette, Vietnamese font and number format from plot_pca.R.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

save_anova_fig <- function(name, p, width, height) save_vi_fig("results/anova_welch/figures", name, p, width, height)

var_label_factor <- function(v, labels) factor(unname(labels[v]), levels = unname(labels))

# p-values with a decimal comma; very small values as "< 0,001".
vn_p <- function(p) ifelse(p < 0.001, "< 0,001", paste("=", vn(p, 3)))

# 1. How do styles differ on each indicator? --------------------------------
plot_anova_styles <- function(d, desc, labels, min_n) {
  vars <- names(labels)
  pts <- dplyr::bind_rows(lapply(vars, function(v) {
    data.frame(variable = v, style = d$style, value = d[[v]])
  })) %>% filter(!is.na(value))
  desc <- desc %>% mutate(se = sd / sqrt(n), ci_half = stats::qt(0.975, df = n - 1) * se)
  key <- function(style, variable) paste(style, variable, sep = "___")
  ord <- desc %>% arrange(variable, mean) %>% mutate(k = key(style, variable))
  pts <- pts %>% mutate(k = factor(key(style, variable), levels = ord$k), facet = var_label_factor(variable, labels))
  desc <- desc %>% mutate(k = factor(key(style, variable), levels = ord$k), facet = var_label_factor(variable, labels))

  ggplot(pts, aes(x = value, y = k)) +
    geom_point(colour = PCA_COL$point, alpha = 0.45, size = 1.3) +
    geom_errorbar(data = desc, aes(x = mean, xmin = mean - ci_half, xmax = mean + ci_half),
                  width = 0, orientation = "y", colour = PCA_COL$chemical, linewidth = 0.7) +
    geom_point(data = desc, aes(x = mean), colour = PCA_COL$chemical, size = 2.2) +
    facet_wrap(~facet, scales = "free", nrow = 1) +
    scale_x_continuous(labels = vn_axis) +
    scale_y_discrete(labels = function(x) {
      s <- sub("___.*$", "", x)
      n <- desc$n[match(x, as.character(desc$k))]
      sprintf("%s (%d)", s, n)
    }) +
    labs(
      title = "Bốn chỉ tiêu xác định trước theo kiểu bia",
      subtitle = "Chấm xám: từng chai. Chấm xanh: trung bình của kiểu bia kèm khoảng tin cậy 95% theo phân phối Student t (trung bình ± t(0,975; n−1) × sai số chuẩn). Trong mỗi ô, kiểu bia được sắp theo trung bình.",
      x = NULL, y = NULL,
      caption = sprintf("Số chai của mỗi kiểu ghi trong ngoặc. Chỉ hiển thị các kiểu có ít nhất %d chai (phân tích chính). Vị đắng và body là điểm cảm quan đã chuẩn hóa.", min_n)
    ) +
    theme_pca(base_size = 11) +
    theme(panel.grid.major.y = element_blank())
}

# 2. Are the residuals close to normal? -------------------------------------
plot_anova_qq <- function(resid, tests, labels) {
  q <- resid %>%
    group_by(variable) %>%
    # Standardize by the model residual SE sqrt(SS_within / (N - k)).
    mutate(z = residual / sqrt(sum(residual^2) / (n() - dplyr::n_distinct(style)))) %>%
    arrange(z, .by_group = TRUE) %>%
    mutate(theoretical = stats::qnorm(stats::ppoints(n()))) %>%
    ungroup() %>%
    mutate(facet = var_label_factor(variable, labels))
  ann <- tests %>%
    mutate(facet = var_label_factor(variable, labels),
           label = sprintf("Shapiro–Wilk: p %s\nđộ lệch = %s", vn_p(shapiro_resid_p),
                           sub("^-", "−", vn(resid_skewness, 2))))
  ggplot(q, aes(theoretical, z)) +
    geom_abline(slope = 1, intercept = 0, colour = PCA_COL$text2, linetype = "dashed", linewidth = 0.4) +
    geom_point(colour = PCA_COL$chemical, alpha = 0.6, size = 1.4) +
    geom_text(data = ann, aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.2,
              size = 3.2, colour = PCA_COL$text, inherit.aes = FALSE, family = VI_FONT) +
    facet_wrap(~facet, nrow = 1) +
    scale_x_continuous(labels = vn_axis) +
    scale_y_continuous(labels = vn_axis) +
    labs(
      title = "Biểu đồ Q-Q chuẩn của phần dư ANOVA một yếu tố",
      subtitle = "Phần dư (giá trị trừ trung bình kiểu bia) chia cho sai số chuẩn phần dư của ANOVA, so với phân vị của phân phối chuẩn.",
      x = "Phân vị lý thuyết của phân phối chuẩn", y = "Phần dư chuẩn hóa"
    ) +
    theme_pca(base_size = 11)
}

# 3. How large is the style effect? ----------------------------------------
plot_anova_effects <- function(tests, labels) {
  d <- dplyr::bind_rows(
    data.frame(variable = tests$variable, measure = "eta2", value = tests$eta2_anova, ci_low = NA, ci_high = NA),
    data.frame(variable = tests$variable, measure = "omega2", value = tests$omega2_anova,
               ci_low = tests$omega2_anova_ci_low, ci_high = tests$omega2_anova_ci_high),
    data.frame(variable = tests$variable, measure = "omega2_welch", value = tests$omega2_welch,
               ci_low = tests$omega2_welch_ci_low, ci_high = tests$omega2_welch_ci_high),
    data.frame(variable = tests$variable, measure = "epsilon2_kw", value = tests$epsilon2_kruskal, ci_low = NA, ci_high = NA)
  ) %>%
    mutate(
      facet = var_label_factor(variable, labels),
      measure = factor(measure, levels = rev(c("eta2", "omega2", "omega2_welch", "epsilon2_kw")),
                       labels = rev(c("η² (ANOVA)", "ω² (ANOVA)", "ω² (Welch)", "ε² (Kruskal–Wallis)")))
    )
  ggplot(d, aes(x = value, y = measure)) +
    # Cohen's >= 0.14 "large" band applies only to classic variance-explained
    # ANOVA measures (top two rows: eta^2 and omega^2 ANOVA), not Welch omega^2
    # or rank-based Kruskal-Wallis epsilon^2.
    annotate("rect", xmin = 0.14, xmax = Inf, ymin = 2.5, ymax = 4.5, fill = "#f0f0f0") +
    geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, orientation = "y", colour = PCA_COL$text2,
                  linewidth = 0.6, na.rm = TRUE) +
    geom_point(colour = PCA_COL$sensory, size = 2.8) +
    geom_text(aes(label = vn(value, 2)), vjust = -1, size = 3.2, colour = PCA_COL$text, family = VI_FONT) +
    facet_wrap(~facet, nrow = 1) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.14, 0.5, 1), labels = vn_axis) +
    labs(
      title = "Kích thước hiệu ứng của kiểu bia trên từng chỉ tiêu",
      subtitle = "Đoạn thẳng: khoảng tin cậy 95% từ phân phối F không trung tâm (ω² ANOVA: effectsize; ω² Welch: Steiger, xấp xỉ). Nền xám: mức 'lớn' của Cohen (≥ 0,14), chỉ áp dụng cho η² và ω² (ANOVA).",
      x = "Kích thước hiệu ứng", y = NULL,
      caption = "η² và ω² (ANOVA) là tỉ lệ phương sai do kiểu bia. ω² Welch cho mỗi kiểu trọng số n/s², nên không cùng thang với ngưỡng 0,14. ε² dựa trên hạng (H / (N − 1))."
    ) +
    theme_pca(base_size = 11) +
    theme(panel.grid.major.y = element_blank())
}
