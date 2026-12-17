# Figures for the block-wise PCA (member 2, task 3.8). Each figure answers
# one question and is saved as PNG + PDF.
#
# All labels are Vietnamese (the report is in Vietnamese) with decimal commas.
# Text is drawn with showtext so the diacritics survive in both PNG and PDF:
# the default pdf() device cannot encode characters such as U+1EC5.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
})

PCA_COL <- list(
  chemical = "#257de0",
  sensory = "#f47230",
  muted = "#cfcfcf",
  point = "#9c9c9c",
  text = "#191919",
  text2 = "#666666",
  neg = "#257de0",
  pos = "#f47230",
  mid = "#f2f2f2"
)

PCA_BLOCK_LABEL <- c(chemical = "Khối hóa học", sensory = "Khối cảm quan")

source("src/common/plot_utils.R")

save_pca_fig <- function(name, p, width, height) save_vi_fig("results/pca/figures", name, p, width, height)

# Number formatting with a decimal comma.
vn <- function(x, digits = 2) formatC(x, format = "f", digits = digits, decimal.mark = ",")
vn_axis <- scales::label_number(decimal.mark = ",", big.mark = ".", style_negative = "minus")

theme_pca <- function(base_size = 13) {
  theme_minimal(base_size = base_size, base_family = VI_FONT) +
    theme(
      plot.title = element_text(face = "bold", colour = PCA_COL$text, size = base_size + 2),
      plot.subtitle = element_text(colour = PCA_COL$text2, margin = margin(b = 10)),
      plot.caption = element_text(colour = PCA_COL$text2, hjust = 0, size = base_size - 3),
      axis.title = element_text(colour = PCA_COL$text2),
      axis.text = element_text(colour = PCA_COL$text2),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#ececec", linewidth = 0.4),
      legend.position = "top",
      legend.justification = "left",
      legend.title = element_blank(),
      strip.text = element_text(face = "bold", colour = PCA_COL$text, hjust = 0),
      plot.title.position = "plot",
      plot.caption.position = "plot"
    )
}

axis_label <- function(eig, d) sprintf("Trục %d (%s%%)", d, vn(eig$`percentage of variance`[d], 1))

# 1. How many axes carry structure? -----------------------------------------
plot_pca_scree <- function(eig, block, retention, quantile_p, n_interpret, n_show = 15) {
  d <- head(eig, n_show)
  col <- PCA_COL[[block]]
  y_top <- max(d$eigenvalue) * 1.13
  ggplot(d, aes(x = component)) +
    # Components interpreted in the report, marked separately from the
    # parallel-analysis colouring of the bars.
    annotate("rect", xmin = 0.5, xmax = n_interpret + 0.5, ymin = 0, ymax = y_top,
             fill = col, alpha = 0.07) +
    annotate("text", x = 0.6, y = y_top, hjust = 0, vjust = 1.4, size = 3.6, fontface = "bold",
             family = VI_FONT, colour = PCA_COL$text, label = sprintf("Báo cáo diễn giải PC1–PC%d", n_interpret)) +
    geom_col(aes(y = eigenvalue, fill = above_parallel), width = 0.7) +
    geom_line(aes(y = parallel_quantile), colour = PCA_COL$text2, linewidth = 0.6, linetype = "dashed") +
    geom_point(aes(y = parallel_quantile), colour = PCA_COL$text2, size = 1.6) +
    geom_hline(yintercept = 1, colour = PCA_COL$text2, linewidth = 0.4, linetype = "dotted") +
    geom_line(aes(y = broken_stick), colour = PCA_COL$text2, linewidth = 0.5, linetype = "longdash") +
    geom_text(
      data = d[d$above_parallel, ],
      aes(y = pmax(eigenvalue, broken_stick), label = paste0(vn(`percentage of variance`, 1), "%")),
      vjust = -0.55, size = 3.2, colour = PCA_COL$text, family = VI_FONT
    ) +
    scale_fill_manual(values = c(`TRUE` = col, `FALSE` = PCA_COL$muted),
                      labels = c(`TRUE` = "Vượt ngưỡng hoán vị (phân tích song song)", `FALSE` = "Không vượt ngưỡng"),
                      breaks = c("TRUE", "FALSE")) +
    scale_x_continuous(breaks = d$component, expand = expansion(add = 0.4)) +
    scale_y_continuous(labels = vn_axis, expand = expansion(mult = c(0, 0.08))) +
    labs(
      title = sprintf("%s: giá trị riêng của PCA chuẩn hóa", PCA_BLOCK_LABEL[[block]]),
      subtitle = sprintf("%d biến. Số trục vượt ngưỡng phân tích song song: %d (mô hình que gãy: %d; Kaiser: %d).\nBáo cáo diễn giải PC1–PC%d, chiếm %s%% phương sai.",
                         retention$n_variables, retention$n_parallel, retention$n_broken_stick,
                         retention$n_kaiser, n_interpret, vn(sum(head(eig$`percentage of variance`, n_interpret)), 1)),
      x = "Thành phần chính", y = "Giá trị riêng",
      caption = sprintf("Màu cột: vượt / không vượt ngưỡng hoán vị; nhãn trên cột: %% phương sai. Dải nền: các trục được diễn giải trong báo cáo.\nĐường đứt nét có chấm: phân tích song song (phân vị %d%% của giá trị riêng sau hoán vị).\nĐường gạch dài: mô hình que gãy. Đường chấm: ngưỡng Kaiser (giá trị riêng = 1).", round(100 * quantile_p))
    ) +
    theme_pca() +
    theme(panel.grid.major.x = element_blank())
}

# 2. Which variables define Dim 1 and Dim 2? (correlation circle) ----------
plot_pca_variables <- function(var_long, eig, block, top_n, dims = c(1, 2)) {
  wide <- var_long %>%
    filter(dimension %in% dims) %>%
    select(variable, dimension, loading, contrib_pct) %>%
    tidyr::pivot_wider(names_from = dimension, values_from = c(loading, contrib_pct))
  names(wide) <- c("variable", "x", "y", "cx", "cy")
  # Contribution to the plane, weighted by axis eigenvalue.
  ev <- eig$eigenvalue[dims]
  wide$c_plane <- (wide$cx * ev[1] + wide$cy * ev[2]) / sum(ev)
  wide$top <- rank(-wide$c_plane, ties.method = "first") <= top_n
  col <- PCA_COL[[block]]
  circle <- data.frame(t = seq(0, 2 * pi, length.out = 200))

  ggplot(wide) +
    geom_path(data = circle, aes(cos(t), sin(t)), colour = "#d9d9d9", linewidth = 0.4) +
    geom_hline(yintercept = 0, colour = "#d9d9d9", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "#d9d9d9", linewidth = 0.4) +
    geom_segment(data = filter(wide, !top), aes(x = 0, y = 0, xend = x, yend = y),
                 colour = PCA_COL$muted, linewidth = 0.4) +
    geom_segment(data = filter(wide, top), aes(x = 0, y = 0, xend = x, yend = y),
                 colour = col, linewidth = 0.8, arrow = arrow(length = unit(0.12, "cm"))) +
    ggrepel::geom_text_repel(data = filter(wide, top), aes(x, y, label = variable),
                             size = 3.4, colour = PCA_COL$text, max.overlaps = Inf, family = VI_FONT,
                             min.segment.length = 0, segment.colour = "#bdbdbd", seed = 1) +
    scale_x_continuous(labels = vn_axis) +
    scale_y_continuous(labels = vn_axis) +
    coord_equal(xlim = c(-1.05, 1.05), ylim = c(-1.05, 1.05)) +
    labs(
      title = sprintf("%s: các biến trên trục %d–%d", PCA_BLOCK_LABEL[[block]], dims[1], dims[2]),
      subtitle = sprintf("Mũi tên = tương quan của biến với hai trục. Gắn nhãn: %d biến đóng góp nhiều nhất cho mặt phẳng.", top_n),
      x = axis_label(eig, dims[1]), y = axis_label(eig, dims[2]),
      caption = "Đường xám: các biến còn lại. Mũi tên càng gần vòng tròn đơn vị, biến càng được biểu diễn tốt trên mặt phẳng này."
    ) +
    theme_pca()
}

# 3. Top contributing variables per axis ------------------------------------
plot_pca_top_contrib <- function(var_long, block, top_n, n_dims = 3) {
  d <- var_long %>%
    filter(dimension <= n_dims, rank <= top_n) %>%
    mutate(
      facet = factor(sprintf("Trục %d", dimension), levels = sprintf("Trục %d", seq_len(n_dims))),
      sign = ifelse(loading >= 0, "Hệ số tải dương", "Hệ số tải âm"),
      variable_f = tidytext_reorder(variable, contrib_pct, facet)
    )
  n_var <- length(unique(var_long$variable))
  uniform <- 100 / n_var
  ggplot(d, aes(x = contrib_pct, y = variable_f, fill = sign)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = uniform, linetype = "dashed", colour = PCA_COL$text2, linewidth = 0.4) +
    geom_text(aes(label = paste0(ifelse(loading >= 0, "+", "−"), vn(abs(loading), 2))),
              hjust = -0.15, size = 3, colour = PCA_COL$text, family = VI_FONT) +
    facet_wrap(~facet, scales = "free_y", nrow = 1) +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    scale_x_continuous(labels = vn_axis, expand = expansion(mult = c(0, 0.25))) +
    scale_fill_manual(values = c(`Hệ số tải dương` = PCA_COL$pos, `Hệ số tải âm` = PCA_COL$neg)) +
    labs(
      title = sprintf("%s: các biến đóng góp nhiều nhất cho từng trục", PCA_BLOCK_LABEL[[block]]),
      subtitle = sprintf("%d biến dẫn đầu mỗi trục; độ dài cột = mức đóng góp (%%), nhãn = hệ số tải (tương quan với trục).", top_n),
      x = "Mức đóng góp (%)", y = NULL,
      caption = sprintf("Đường đứt nét: mức đóng góp đều 100 / %d = %s%%.", n_var, vn(uniform, 2))
    ) +
    theme_pca() +
    theme(panel.grid.major.y = element_blank())
}

# Order bars within each facet without extra packages.
tidytext_reorder <- function(x, by, within) {
  key <- paste(x, within, sep = "___")
  stats::reorder(key, by)
}

# 4. Where do beers and styles sit on Dim 1-2? ------------------------------
plot_pca_individuals <- function(ind, centroids, influential, eig, block, eta2, min_style_size) {
  col <- PCA_COL[[block]]
  centroids <- centroids %>%
    mutate(Dim.1 = Dim.1_median, Dim.2 = Dim.2_median,
           style = ifelse(below_min_style_size, paste0(style, "*"), style))
  infl <- ind %>% filter(beer_id %in% influential$beer_id[influential$dimension <= 2])
  ggplot(ind, aes(Dim.1, Dim.2)) +
    geom_hline(yintercept = 0, colour = "#d9d9d9", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "#d9d9d9", linewidth = 0.4) +
    geom_point(colour = PCA_COL$point, alpha = 0.55, size = 1.8) +
    geom_point(data = infl, colour = PCA_COL$text, shape = 21, fill = "white", size = 2.6, stroke = 0.8) +
    ggrepel::geom_text_repel(data = infl, aes(label = sprintf("%s (%s)", beer_id, style)),
                             size = 3, colour = PCA_COL$text2, seed = 1, min.segment.length = 0,
                             segment.colour = "#bdbdbd", family = VI_FONT) +
    geom_point(data = centroids, aes(Dim.1, Dim.2), colour = col, size = 2.8) +
    ggrepel::geom_text_repel(data = centroids, aes(Dim.1, Dim.2, label = style), size = 3.2,
                             colour = PCA_COL$text, seed = 2, max.overlaps = Inf, family = VI_FONT,
                             min.segment.length = 0, segment.colour = col, box.padding = 0.3) +
    scale_x_continuous(labels = vn_axis) +
    scale_y_continuous(labels = vn_axis) +
    labs(
      title = sprintf("%s: các chai và trung vị kiểu bia trên trục 1–2", PCA_BLOCK_LABEL[[block]]),
      subtitle = sprintf("Tỉ lệ phương sai của điểm do kiểu bia (η²): trục 1 = %s; trục 2 = %s.",
                         vn(eta2$eta2_style[1]), vn(eta2$eta2_style[2])),
      x = axis_label(eig, 1), y = axis_label(eig, 2),
      caption = sprintf("Chấm xám: từng chai. Chấm màu: trung vị của kiểu bia (ít bị ảnh hưởng bởi một chai cực đoan). * = kiểu có dưới %d chai.\nVòng tròn rỗng: chai vượt ngưỡng ảnh hưởng trên trục 1 hoặc trục 2, ghi mã chai và kiểu bia.", min_style_size)
    ) +
    theme_pca()
}

# 5. Biplot: individuals and leading variables together ---------------------
plot_pca_biplot <- function(pca, eig, block, var_long, top_n) {
  col <- PCA_COL[[block]]
  ind <- data.frame(Dim.1 = pca$ind$coord[, 1], Dim.2 = pca$ind$coord[, 2])
  wide <- var_long %>%
    filter(dimension %in% 1:2) %>%
    select(variable, dimension, loading, contrib_pct) %>%
    tidyr::pivot_wider(names_from = dimension, values_from = c(loading, contrib_pct))
  names(wide) <- c("variable", "x", "y", "cx", "cy")
  ev <- eig$eigenvalue[1:2]
  wide$c_plane <- (wide$cx * ev[1] + wide$cy * ev[2]) / sum(ev)
  top <- wide %>% filter(rank(-c_plane, ties.method = "first") <= top_n)
  # Stretch loadings uniformly so arrows are legible while keeping true 1:1
  # angular geometry via coord_equal().
  mult <- 0.8 * min(diff(range(ind$Dim.1)), diff(range(ind$Dim.2))) / 2
  top <- top %>%
    mutate(
      xe = x * mult,
      ye = y * mult,
      norm_xy = pmax(sqrt(xe^2 + ye^2), 1e-6),
      nudge_x = 0.18 * mult * xe / norm_xy,
      nudge_y = 0.18 * mult * ye / norm_xy
    )
  ggplot(ind, aes(Dim.1, Dim.2)) +
    geom_hline(yintercept = 0, colour = "#d9d9d9", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "#d9d9d9", linewidth = 0.4) +
    geom_point(colour = PCA_COL$point, alpha = 0.5, size = 1.6) +
    geom_segment(data = top, aes(x = 0, y = 0, xend = xe, yend = ye), colour = col, linewidth = 0.7,
                 arrow = arrow(length = unit(0.12, "cm")), inherit.aes = FALSE) +
    ggrepel::geom_label_repel(
      data = top,
      aes(xe, ye, label = variable),
      nudge_x = top$nudge_x,
      nudge_y = top$nudge_y,
      size = 3.1, colour = PCA_COL$text, fill = scales::alpha("white", 0.85),
      label.size = NA, label.padding = unit(0.12, "lines"),
      box.padding = 0.35, point.padding = 0.15, force = 6, force_pull = 0.4,
      max.iter = 10000, inherit.aes = FALSE, seed = 42, max.overlaps = Inf,
      min.segment.length = 0, segment.colour = "#9e9e9e", segment.size = 0.35,
      family = VI_FONT
    ) +
    scale_x_continuous(labels = vn_axis, expand = expansion(mult = c(0.08, 0.10))) +
    scale_y_continuous(labels = vn_axis, expand = expansion(mult = c(0.08, 0.10))) +
    coord_equal() +
    labs(
      title = sprintf("%s: biểu đồ kép chai – biến trên trục 1–2", PCA_BLOCK_LABEL[[block]]),
      subtitle = sprintf("Chấm xám: %d chai. Mũi tên: %d biến đóng góp nhiều nhất cho mặt phẳng (tỉ lệ hai trục 1:1).", nrow(ind), top_n),
      x = axis_label(eig, 1), y = axis_label(eig, 2),
      caption = sprintf("Mũi tên là hệ số tải nhân với %s để khớp thang điểm của các chai;\nchỉ so sánh hướng (đã khóa tỉ lệ 1:1), không so độ dài mũi tên với vị trí các điểm.", vn(mult, 1))
    ) +
    theme_pca()
}

# 6. Do chemical and sensory axes line up? ---------------------------------
plot_pca_cross_block <- function(cross) {
  d <- cross %>%
    mutate(chem = factor(sprintf("Hóa học – trục %d", chemical_dim),
                         levels = rev(sprintf("Hóa học – trục %d", sort(unique(chemical_dim))))),
           sens = factor(sprintf("Cảm quan – trục %d", sensory_dim),
                         levels = sprintf("Cảm quan – trục %d", sort(unique(sensory_dim)))))
  ggplot(d, aes(sens, chem, fill = pearson_r)) +
    geom_tile(colour = "white", linewidth = 2) +
    geom_text(aes(label = sub("^-", "−", vn(pearson_r, 2))), size = 4, colour = PCA_COL$text, family = VI_FONT) +
    scale_fill_gradient2(low = PCA_COL$neg, mid = PCA_COL$mid, high = PCA_COL$pos, midpoint = 0,
                         limits = c(-1, 1), labels = vn_axis, name = "Hệ số tương quan r") +
    labs(
      title = "Tương quan giữa điểm thành phần chính của hai khối",
      subtitle = "Mỗi ô là tương quan giữa một trục hóa học và một trục cảm quan, tính trên cùng 250 chai.",
      x = NULL, y = NULL,
      caption = "Dấu của một trục PCA là tùy ý, chỉ đọc độ lớn. PCA riêng từng khối không tối đa hóa sự đồng thuận giữa hai khối;\nMFA (Q1) làm việc đó khi phân tích đồng thời cả hai khối."
    ) +
    theme_pca() +
    theme(panel.grid = element_blank(), legend.title = element_text(colour = PCA_COL$text2),
          axis.text.x = element_text(angle = 20, hjust = 1))
}
