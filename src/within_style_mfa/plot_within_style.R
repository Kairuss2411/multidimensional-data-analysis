# Figures for the within-style MFA (Q2). All labels are Vietnamese with decimal
# commas and rendered via save_vi_fig() so PNG/PDF stay consistent with report.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

WS_COL <- list(
  chemical = "#1C5D99",
  sensory = "#A44718",
  global = "#9c9c9c",
  within = "#1C5D99",
  null = "#cfcfcf",
  other = "#d9d9d9",
  text = "#191919",
  text2 = "#555555",
  styles = c("#1C5D99", "#D95F02", "#1B9E77")
)

ws_vn <- function(x, digits = 2) formatC(x, format = "f", digits = digits, decimal.mark = ",")
ws_vn_axis <- scales::label_number(decimal.mark = ",", big.mark = ".", style_negative = "minus")

theme_ws <- function(base_size = 12) {
  theme_minimal(base_size = base_size, base_family = VI_FONT) +
    theme(
      plot.title = element_text(face = "bold", colour = WS_COL$text, size = base_size + 2),
      plot.subtitle = element_text(colour = WS_COL$text2, margin = margin(b = 10)),
      plot.caption = element_text(colour = WS_COL$text2, hjust = 0, size = base_size - 3),
      axis.title = element_text(colour = WS_COL$text2),
      axis.text = element_text(colour = WS_COL$text2),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#ececec", linewidth = 0.4),
      legend.position = "top",
      legend.justification = "left",
      legend.title = element_blank(),
      strip.text = element_text(face = "bold", colour = WS_COL$text, hjust = 0),
      plot.title.position = "plot",
      plot.caption.position = "plot"
    )
}

save_ws <- function(out_dir, name, p, width, height) {
  save_vi_fig(out_dir, name, p, width = width, height = height)
}

fmt_p_label <- function(p, n_perm) {
  if (p <= 1 / (n_perm + 1) + 1e-12) {
    sprintf("p = %s (nhỏ nhất có thể với %d lượt hoán vị)", ws_vn(p, 3), n_perm)
  } else {
    sprintf("p = %s", ws_vn(p, 3))
  }
}

# 1. RV before vs after removing style -------------------------------------
plot_ws_rv_comparison <- function(rv_cmp, perm_summary) {
  d <- data.frame(
    label = factor(
      c("Toàn cục (mọi biến động)", "Sau khi trừ trung bình theo chủng loại"),
      levels = c("Sau khi trừ trung bình theo chủng loại", "Toàn cục (mọi biến động)")
    ),
    rv = c(rv_cmp$rv_global_q1_scale, rv_cmp$rv_within_style),
    fill = c("global", "within")
  )
  ggplot(d, aes(x = rv, y = label, fill = fill)) +
    geom_col(width = 0.55) +
    geom_vline(xintercept = perm_summary$rv_perm_q95, linetype = "dashed", colour = WS_COL$text2, linewidth = 0.5) +
    annotate("text", x = perm_summary$rv_perm_q95, y = 0.45,
             label = sprintf("  Phân vị 95%% hoán vị nội nhóm: %s", ws_vn(perm_summary$rv_perm_q95, 4)),
             hjust = 0, vjust = 0.5, size = 3.5, colour = WS_COL$text2, family = VI_FONT) +
    geom_text(aes(label = ws_vn(rv, 4)), hjust = -0.18, size = 4.2, colour = WS_COL$text, family = VI_FONT) +
    scale_fill_manual(values = c(global = WS_COL$global, within = WS_COL$within), guide = "none") +
    scale_x_continuous(limits = c(0, max(d$rv) * 1.25), labels = ws_vn_axis, expand = expansion(mult = c(0, 0.02))) +
    scale_y_discrete(expand = expansion(add = c(0.9, 0.5))) +
    labs(
      title = "Đồng thuận hóa học và cảm quan trước và sau khi trừ trung bình chủng loại",
      subtitle = sprintf("RV giảm từ %s xuống %s; kiểm định hoán vị nội nhóm: %s",
                         ws_vn(rv_cmp$rv_global_q1_scale, 4), ws_vn(rv_cmp$rv_within_style, 4),
                         fmt_p_label(perm_summary$p_value_one_sided, perm_summary$n_perm)),
      x = "Hệ số RV", y = NULL,
      caption = "Cả hai giá trị RV đều dùng cùng thang chuẩn hóa Q1 (chia cho SD của Q1, không chuẩn hóa lại phần dư)."
    ) +
    theme_ws() +
    theme(panel.grid.major.y = element_blank())
}

# 2. Observed RV against the permutation null ------------------------------
plot_ws_permutation <- function(rv_perm, perm_summary) {
  obs <- perm_summary$rv_observed_within
  ggplot(data.frame(rv = rv_perm), aes(x = rv)) +
    geom_histogram(bins = 35, fill = WS_COL$null, colour = "white", linewidth = 0.3) +
    geom_vline(xintercept = obs, colour = WS_COL$within, linewidth = 1.1) +
    annotate("text", x = obs - 0.003, y = Inf, vjust = 1.8, hjust = 1,
             label = sprintf("RV quan sát = %s", ws_vn(obs, 4)),
             colour = WS_COL$within, fontface = "bold", size = 4.0, family = VI_FONT) +
    annotate("text", x = 0.042, y = Inf, vjust = 2.0, hjust = 0.5, size = 3.5,
             colour = WS_COL$text2, family = VI_FONT,
             label = sprintf("Hoán vị trong từng chủng loại\n(RV trung bình = %s)", ws_vn(perm_summary$rv_perm_mean, 4))) +
    scale_x_continuous(labels = ws_vn_axis, breaks = seq(0, 0.16, 0.04), expand = expansion(mult = c(0, 0.02))) +
    scale_y_continuous(labels = ws_vn_axis, expand = expansion(mult = c(0, 0.22))) +
    coord_cartesian(xlim = c(0, max(obs, max(rv_perm)) * 1.08)) +
    labs(
      title = "So sánh RV phần dư quan sát với phân phối hoán vị nội nhóm",
      subtitle = sprintf("%d/%d lượt hoán vị đạt hoặc vượt RV quan sát; %s",
                         as.integer(perm_summary$n_perm_ge_observed), as.integer(perm_summary$n_perm),
                         fmt_p_label(perm_summary$p_value_one_sided, perm_summary$n_perm)),
      x = "RV khi xáo hồ sơ cảm quan trong từng chủng loại",
      y = "Số lượt hoán vị"
    ) +
    theme_ws()
}

# 3. Beer map before vs after style-centering -------------------------------
plot_ws_style_removed <- function(ind_global, ind_within, global_pct, within_pct, n_highlight = 3) {
  top <- names(sort(table(ind_within$style), decreasing = TRUE))[seq_len(n_highlight)]
  other_lbl <- "Các chủng loại khác"
  lv <- c(top, other_lbl)
  prep <- function(d, panel) {
    data.frame(
      panel = panel,
      x = d$Dim.1, y = d$Dim.2,
      style_hl = factor(ifelse(d$style %in% top, d$style, other_lbl), levels = lv)
    )
  }
  panel_a <- sprintf("A. MFA toàn cục (Chiều 1: %s%%, Chiều 2: %s%%)", ws_vn(global_pct[1], 2), ws_vn(global_pct[2], 2))
  panel_b <- sprintf("B. MFA trên phần dư (Trục 1: %s%%, Trục 2: %s%%)", ws_vn(within_pct[1], 2), ws_vn(within_pct[2], 2))
  d <- rbind(
    prep(ind_global, panel_a),
    prep(ind_within, panel_b)
  )
  d <- d[order(d$style_hl == other_lbl, decreasing = TRUE), ]
  cent <- d %>%
    filter(style_hl != other_lbl) %>%
    group_by(panel, style_hl) %>%
    summarise(x = mean(x), y = mean(y), .groups = "drop")
  cent_a <- cent[cent$panel == panel_a, , drop = FALSE]
  cent_b <- cent[cent$panel == panel_b, , drop = FALSE]
  cent_b$ring_size <- seq(8.0, 3.6, length.out = nrow(cent_b))
  origin_note <- data.frame(
    panel = panel_b,
    x = 0, y = 0,
    label = "Cả 3 tâm trùng tại (0; 0)"
  )
  pal <- c(setNames(WS_COL$styles[seq_len(n_highlight)], top), setNames(WS_COL$other, other_lbl))

  ggplot(d, aes(x, y)) +
    geom_hline(yintercept = 0, colour = "#bdbdbd", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "#bdbdbd", linewidth = 0.4) +
    geom_point(aes(colour = style_hl), size = 2.0, alpha = 0.85) +
    geom_point(data = cent_a, aes(fill = style_hl), shape = 21, size = 5.6, colour = "white", stroke = 1.4) +
    geom_point(data = cent_b, aes(colour = style_hl, size = ring_size), shape = 21, fill = NA, stroke = 1.8, show.legend = FALSE) +
    scale_size_identity() +
    ggrepel::geom_label_repel(
      data = origin_note, aes(x, y, label = label),
      nudge_x = 2.0, nudge_y = 2.4, size = 3.2, fontface = "bold",
      colour = WS_COL$text, fill = scales::alpha("white", 0.90),
      label.size = 0.25, label.padding = grid::unit(0.18, "lines"),
      min.segment.length = 0, segment.colour = "#555555", segment.size = 0.45,
      family = VI_FONT, inherit.aes = FALSE
    ) +
    scale_colour_manual(values = pal, drop = FALSE) +
    scale_fill_manual(values = pal, guide = "none") +
    scale_x_continuous(labels = ws_vn_axis) +
    scale_y_continuous(labels = ws_vn_axis) +
    facet_wrap(~panel, scales = "free") +
    labs(
      title = "Bản đồ MFA trước và sau khi trừ trung bình theo chủng loại bia",
      subtitle = "Chấm nhỏ là từng sản phẩm bia; dấu lớn ở (A) là tâm từng chủng loại, còn các vòng đồng tâm ở (B) thể hiện cả ba tâm cùng hội tụ tại gốc (0; 0).",
      x = "Trục 1", y = "Trục 2",
      caption = sprintf("Tô màu %d chủng loại có cỡ mẫu lớn nhất; các chủng loại còn lại hiển thị màu xám.", n_highlight)
    ) +
    guides(colour = guide_legend(override.aes = list(size = 3.8))) +
    theme_ws()
}

# 4. Scree ---------------------------------------------------------------
plot_ws_scree <- function(eig, k = 10) {
  d <- head(eig, k)
  ggplot(d, aes(x = factor(dimension), y = percent_variance)) +
    geom_col(fill = WS_COL$within, width = 0.65) +
    geom_text(aes(label = paste0(ws_vn(percent_variance, 2), "%")), vjust = -0.4, size = 3.3, colour = WS_COL$text, family = VI_FONT) +
    scale_y_continuous(labels = ws_vn_axis, expand = expansion(mult = c(0, 0.14))) +
    labs(
      title = "Tỷ lệ phương sai giải thích của 10 trục đầu MFA phần dư",
      subtitle = sprintf("Hai trục đầu tích lũy %s%% tổng quán tính phần dư.", ws_vn(d$cumulative_percent[2], 2)),
      x = "Trục MFA phần dư", y = "Phương sai giải thích (%)"
    ) +
    theme_ws() +
    theme(panel.grid.major.x = element_blank())
}

# 5. Group contribution per dimension -------------------------------------
plot_ws_group_contribution <- function(grp_contrib, k = 5) {
  dims <- paste0("Dim.", seq_len(k))
  dims <- intersect(dims, names(grp_contrib))
  d <- do.call(rbind, lapply(dims, function(dc) {
    data.frame(dimension = sub("Dim.", "Trục ", dc, fixed = TRUE), group = grp_contrib$group, contrib = grp_contrib[[dc]])
  }))
  d$dimension <- factor(d$dimension, levels = sub("Dim.", "Trục ", dims, fixed = TRUE))
  ggplot(d, aes(x = dimension, y = contrib, fill = group)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    geom_hline(yintercept = 50, linetype = "dashed", colour = WS_COL$text2, linewidth = 0.4) +
    geom_text(aes(label = paste0(ws_vn(contrib, 1), "%")), position = position_dodge(width = 0.75),
              vjust = -0.4, size = 3.3, colour = WS_COL$text, family = VI_FONT) +
    scale_fill_manual(values = c(chemical = WS_COL$chemical, sensory = WS_COL$sensory),
                      labels = c(chemical = "Khối hóa học", sensory = "Khối cảm quan")) +
    scale_y_continuous(limits = c(0, 102), labels = ws_vn_axis, expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "Đóng góp của từng khối vào 5 trục đầu MFA phần dư",
      subtitle = "Đường đứt nét tại 50% đánh dấu mức đóng góp ngang nhau giữa hai khối.",
      x = NULL, y = "Đóng góp vào trục (%)"
    ) +
    theme_ws() +
    theme(panel.grid.major.x = element_blank())
}

# 6. Top variables on Dim1 and Dim2 ---------------------------------------
plot_ws_top_variables <- function(var_contrib, k = 10) {
  d <- do.call(rbind, lapply(c("Dim.1", "Dim.2"), function(dc) {
    v <- var_contrib[order(-var_contrib[[dc]]), ][seq_len(k), ]
    data.frame(dimension = sub("Dim.", "Trục ", dc, fixed = TRUE), variable = pretty_var(v$variable),
               group = v$group, contrib = v[[dc]])
  }))
  d$key <- paste(d$dimension, d$variable, sep = "__")
  d$key <- factor(d$key, levels = d$key[order(d$dimension, d$contrib)])
  uniform <- 100 / nrow(var_contrib)
  ggplot(d, aes(x = contrib, y = key, fill = group)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = uniform, linetype = "dashed", colour = WS_COL$text2, linewidth = 0.4) +
    geom_text(aes(label = ws_vn(contrib, 1)), hjust = -0.2, size = 3.2, colour = WS_COL$text, family = VI_FONT) +
    scale_y_discrete(labels = function(x) sub("^.*__", "", x)) +
    scale_x_continuous(labels = ws_vn_axis, expand = expansion(mult = c(0, 0.16))) +
    scale_fill_manual(values = c(chemical = WS_COL$chemical, sensory = WS_COL$sensory),
                      labels = c(chemical = "Hóa học", sensory = "Cảm quan")) +
    facet_wrap(~dimension, scales = "free") +
    labs(
      title = sprintf("%d biến đóng góp lớn nhất cho hai trục đầu MFA phần dư", k),
      subtitle = sprintf("Đường đứt nét: mức đóng góp đều nếu cả %d biến ngang nhau (%s%%).", nrow(var_contrib), ws_vn(uniform, 2)),
      x = "Mức đóng góp (%)", y = NULL
    ) +
    theme_ws() +
    theme(panel.grid.major.y = element_blank())
}

# 7. Sensitivity -----------------------------------------------------------
plot_ws_sensitivity <- function(sensitivity_tbl, rv_cmp) {
  lab <- c(
    q1_imputation = "Điền trung bình toàn mẫu (Q1, chính)",
    style_mean_impute = "Điền trung bình theo chủng loại",
    complete_case = "Chỉ giữ mẫu đủ dữ liệu",
    complete_case_min_style = "Mẫu đủ dữ liệu, nhóm còn tối thiểu 3 mẫu"
  )
  d <- sensitivity_tbl
  d$label <- ifelse(d$scenario %in% names(lab), lab[d$scenario], d$scenario)
  d$label <- sprintf("%s\n(n = %d mẫu)", d$label, as.integer(d$n_samples))
  d$label <- factor(d$label, levels = rev(d$label))
  d$p_txt <- sprintf("RV = %s  |  p = %s", ws_vn(d$rv, 4), ws_vn(d$p_value_perm, 3))
  ggplot(d, aes(x = rv, y = label)) +
    geom_vline(xintercept = rv_cmp$rv_global_q1_scale, colour = WS_COL$global, linewidth = 0.8) +
    annotate("text", x = rv_cmp$rv_global_q1_scale, y = Inf, vjust = 1.3, hjust = -0.05, size = 3.4,
             colour = WS_COL$text2, family = VI_FONT,
             label = sprintf("RV toàn cục: %s", ws_vn(rv_cmp$rv_global_q1_scale, 4))) +
    geom_segment(aes(x = rv_perm_mean, xend = rv, yend = label), colour = "#bdbdbd", linewidth = 0.8) +
    geom_point(aes(x = rv_perm_mean), shape = 21, fill = "white", colour = WS_COL$text2, size = 3) +
    geom_point(colour = WS_COL$within, size = 4.2) +
    geom_text(aes(label = p_txt), vjust = -1.2, size = 3.4, colour = WS_COL$text, family = VI_FONT) +
    scale_x_continuous(limits = c(0, max(c(d$rv, rv_cmp$rv_global_q1_scale)) * 1.25),
                       labels = ws_vn_axis, expand = expansion(mult = c(0, 0.02))) +
    scale_y_discrete(expand = expansion(add = c(0.6, 1))) +
    labs(
      title = "Độ nhạy của RV phần dư theo kịch bản dữ liệu thiếu và cỡ nhóm",
      subtitle = "Chấm xanh: RV phần dư quan sát; chấm rỗng: RV trung bình dưới hoán vị nội nhóm.",
      x = "Hệ số RV", y = NULL
    ) +
    theme_ws() +
    theme(panel.grid.major.y = element_blank())
}

# 8. Axis agreement --------------------------------------------------------
plot_ws_axis_agreement <- function(axis_agreement) {
  y_min <- min(0, floor(min(axis_agreement$pearson_r) * 10) / 10 - 0.05)
  y_max <- max(0.55, ceiling(max(axis_agreement$pearson_r) * 10) / 10 + 0.08)
  ggplot(axis_agreement, aes(x = factor(dimension), y = pearson_r)) +
    geom_hline(yintercept = 0, colour = WS_COL$text2, linewidth = 0.5) +
    geom_col(width = 0.65, fill = WS_COL$within) +
    geom_text(aes(label = ws_vn(pearson_r, 2),
                  vjust = ifelse(pearson_r >= 0, -0.45, 1.4)),
              size = 3.4, colour = WS_COL$text, family = VI_FONT) +
    scale_y_continuous(breaks = seq(0, ceiling(y_max * 10) / 10, 0.1),
                       limits = c(y_min, y_max),
                       labels = ws_vn_axis, expand = expansion(mult = c(0.02, 0.04))) +
    labs(
      title = "Tương quan điểm chiếu riêng phần giữa hai khối trên từng trục phần dư",
      subtitle = "Điểm chiếu của khối hóa học và cảm quan ghép theo mã sản phẩm (miền dương quan sát được).",
      x = "Trục MFA trên phần dư", y = "Tương quan Pearson (r)"
    ) +
    theme_ws() +
    theme(panel.grid.major.x = element_blank())
}

plot_within_style_figures <- function(out_dir, rv_cmp, perm_summary, rv_perm, sensitivity_tbl, eig,
                                      grp_contrib, var_contrib, axis_agreement,
                                      ind_within, ind_global, global_pct) {
  save_ws(out_dir, "ws01_rv_global_vs_within", plot_ws_rv_comparison(rv_cmp, perm_summary), 9, 4.2)
  save_ws(out_dir, "ws02_permutation_null", plot_ws_permutation(rv_perm, perm_summary), 9, 5)
  save_ws(out_dir, "ws03_style_effect_removed",
          plot_ws_style_removed(ind_global, ind_within, global_pct, eig$percent_variance[1:2]), 12, 6)
  save_ws(out_dir, "ws04_scree", plot_ws_scree(eig), 8.5, 4.5)
  save_ws(out_dir, "ws05_group_contribution", plot_ws_group_contribution(grp_contrib), 9, 5)
  save_ws(out_dir, "ws06_top_variables", plot_ws_top_variables(var_contrib), 12, 6)
  save_ws(out_dir, "ws07_sensitivity", plot_ws_sensitivity(sensitivity_tbl, rv_cmp), 10, 5.5)
  save_ws(out_dir, "ws08_axis_agreement", plot_ws_axis_agreement(axis_agreement), 9, 5)
  invisible(TRUE)
}
