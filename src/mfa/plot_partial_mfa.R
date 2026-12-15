plot_partial_mfa <- function(mfa, chemical, sensory, beer_labels, seed, n_pcs, n_individuals) {
  vn_axis <- scales::label_number(decimal.mark = ",", big.mark = ".", style_negative = "minus")
  axis_labels <- sprintf("Chiều %d (%s%%)", 1:2, formatC(mfa$eig[1:2, 2], digits = 2, format = "f", decimal.mark = ","))
  palette <- c("Hóa học" = "#1C5D99", "Cảm quan" = "#A44718")
  plot_theme <- ggplot2::theme_minimal(base_size = 11, base_family = VI_FONT) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", colour = "#143455", size = 13),
      plot.subtitle = ggplot2::element_text(colour = "#555555", margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(colour = "#666666", hjust = 0, size = 9),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", colour = "#143455", hjust = 0)
    )
  reference_lines <- list(
    ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.35),
    ggplot2::geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.35)
  )

  # 1. Partial axes correlation circle: push labels of short near-origin PCs
  # radially outward with crisp leader segments so zero text crosses arrows
  # or sits on top of the origin.
  axes <- as.data.frame(mfa$partial.axes$coord[, 1:2])
  axes$group <- ifelse(endsWith(tolower(rownames(axes)), ".chemical"), "Hóa học", "Cảm quan")
  pc <- as.integer(sub("^Dim([0-9]+)\\..*$", "\\1", rownames(axes)))
  axes <- axes[pc <= n_pcs, , drop = FALSE]
  axes$label <- paste0("PC", pc[pc <= n_pcs], ifelse(axes$group == "Hóa học", " hóa học", " cảm quan"))
  axes$r <- sqrt(axes$Dim.1^2 + axes$Dim.2^2)
  # Targeted outward nudges for short inner vectors to keep them clear of (0,0) and long arrows
  axes$nx <- ifelse(axes$r >= 0.5, 0.08 * axes$Dim.1, 0)
  axes$ny <- ifelse(axes$r >= 0.5, 0.08 * axes$Dim.2, 0)
  inner <- axes$r < 0.5
  if (any(inner)) {
    ang <- atan2(axes$Dim.2[inner], axes$Dim.1[inner])
    # Place inner labels around radius ~0.62 along their own angular direction
    target_r <- 0.62
    axes$nx[inner] <- target_r * cos(ang) - axes$Dim.1[inner]
    axes$ny[inner] <- target_r * sin(ang) - axes$Dim.2[inner]
    # Separate near-vertical positive-y PCs cleanly left/right of PC1 chemical
    for (i in which(inner)) {
      if (axes$Dim.1[i] < 0 && axes$Dim.2[i] >= 0) {
        axes$nx[i] <- min(axes$nx[i], -0.45 - axes$Dim.1[i])
      } else if (axes$Dim.1[i] >= 0 && axes$Dim.2[i] > 0) {
        axes$nx[i] <- max(axes$nx[i], 0.45 - axes$Dim.1[i])
      } else if (axes$Dim.2[i] <= 0 && axes$Dim.1[i] <= 0) {
        axes$ny[i] <- min(axes$ny[i], -0.35 - axes$Dim.2[i])
        axes$nx[i] <- min(axes$nx[i], -0.42 - axes$Dim.1[i])
      } else {
        axes$ny[i] <- min(axes$ny[i], -0.35 - axes$Dim.2[i])
      }
    }
  }
  theta <- seq(0, 2 * pi, length.out = 181)
  circle <- data.frame(x = cos(theta), y = sin(theta))
  axes_plot <- ggplot2::ggplot(axes, ggplot2::aes(Dim.1, Dim.2, colour = group)) +
    reference_lines +
    ggplot2::geom_path(data = circle, ggplot2::aes(x, y), inherit.aes = FALSE, colour = "grey75") +
    ggplot2::geom_segment(ggplot2::aes(xend = Dim.1, yend = Dim.2), x = 0, y = 0,
                          linewidth = 0.75, arrow = grid::arrow(length = grid::unit(2.2, "mm"))) +
    ggrepel::geom_label_repel(
      ggplot2::aes(label = label),
      nudge_x = axes$nx, nudge_y = axes$ny,
      fill = scales::alpha("white", 0.90), label.size = NA,
      label.padding = grid::unit(0.14, "lines"),
      box.padding = 0.40, point.padding = 0.15, force = 6, force_pull = 0.35,
      max.iter = 10000, seed = seed, family = VI_FONT, size = 3.1,
      max.overlaps = Inf, min.segment.length = 0,
      segment.colour = "grey55", segment.size = 0.35, show.legend = FALSE
    ) +
    ggplot2::scale_x_continuous(labels = vn_axis) +
    ggplot2::scale_y_continuous(labels = vn_axis) +
    ggplot2::coord_equal(xlim = c(-1.18, 1.18), ylim = c(-1.12, 1.15)) +
    ggplot2::scale_colour_manual(values = palette) +
    ggplot2::labs(
      title = "Tương quan năm PC đầu của từng khối với hai chiều đầu MFA",
      subtitle = "Mũi tên càng gần vòng tròn đơn vị càng gắn chặt với mặt phẳng MFA.",
      x = axis_labels[1], y = axis_labels[2], colour = NULL
    ) +
    plot_theme

  # 2. Partial individuals: two-panel layout (full view + zoomed bottom-left
  # cluster) so #177 at y ~ 20 never crushes the dense 7-beer cluster.
  plane <- mfa$ind$contrib[, 1:2, drop = FALSE] %*% mfa$eig[1:2, 1]
  top <- head(order(as.vector(plane), decreasing = TRUE), n_individuals)
  scores <- mfa$ind$coord[top, 1:2, drop = FALSE]
  pairs <- data.frame(
    beer = paste0("#", as.character(beer_labels[top])),
    global_x = scores[, 1], global_y = scores[, 2],
    chem_x = chemical[top, 1], chem_y = chemical[top, 2],
    sens_x = sensory[top, 1], sens_y = sensory[top, 2],
    stringsAsFactors = FALSE
  )
  in_bl <- pairs$global_x < -1.0 & pairs$global_y < 3.5
  pan_full <- "A. Toàn bộ 15 sản phẩm đóng góp lớn nhất"
  pan_zoom <- "B. Phóng lớn cụm góc trái dưới (vùng khung nét đứt)"
  pairs_full <- transform(pairs, panel = pan_full, show_label = !in_bl)
  pairs_zoom <- transform(pairs[in_bl, , drop = FALSE], panel = pan_zoom, show_label = TRUE)
  pairs_both <- rbind(pairs_full, pairs_zoom)
  pairs_both$panel <- factor(pairs_both$panel, levels = c(pan_full, pan_zoom))

  zoom_box <- data.frame(
    panel = factor(pan_full, levels = c(pan_full, pan_zoom)),
    xmin = min(c(pairs_zoom$chem_x, pairs_zoom$sens_x)) - 0.18,
    xmax = max(c(pairs_zoom$chem_x, pairs_zoom$sens_x)) + 0.18,
    ymin = min(c(pairs_zoom$chem_y, pairs_zoom$sens_y)) - 0.55,
    ymax = max(c(pairs_zoom$chem_y, pairs_zoom$sens_y)) + 0.55
  )

  individuals_plot <- ggplot2::ggplot(pairs_both) +
    reference_lines +
    ggplot2::geom_rect(
      data = zoom_box,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = NA, colour = "grey45", linetype = "dashed", linewidth = 0.45
    ) +
    ggplot2::geom_segment(ggplot2::aes(chem_x, chem_y, xend = sens_x, yend = sens_y),
                          colour = "grey60", linewidth = 0.55) +
    ggplot2::geom_point(ggplot2::aes(chem_x, chem_y, colour = "Hóa học"), size = 2.1) +
    ggplot2::geom_point(ggplot2::aes(sens_x, sens_y, colour = "Cảm quan"), size = 2.1) +
    ggplot2::geom_point(ggplot2::aes(global_x, global_y), size = 1.5, colour = "grey20") +
    ggrepel::geom_label_repel(
      data = pairs_both[pairs_both$show_label, , drop = FALSE],
      ggplot2::aes(global_x, global_y, label = beer),
      seed = seed, family = VI_FONT, size = 3.1, colour = "#191919",
      fill = scales::alpha("white", 0.85), label.size = NA,
      label.padding = grid::unit(0.10, "lines"), box.padding = 0.38,
      point.padding = 0.18, force = 6, max.iter = 10000, max.overlaps = Inf,
      min.segment.length = 0, segment.colour = "grey55", segment.size = 0.35
    ) +
    ggplot2::facet_wrap(~panel, scales = "free") +
    ggplot2::scale_x_continuous(labels = vn_axis, expand = ggplot2::expansion(mult = c(0.08, 0.08))) +
    ggplot2::scale_y_continuous(labels = vn_axis, expand = ggplot2::expansion(mult = c(0.08, 0.08))) +
    ggplot2::scale_colour_manual(values = palette) +
    ggplot2::labs(
      title = "Điểm chiếu riêng phần của 15 sản phẩm đóng góp lớn nhất (MFA toàn cục)",
      subtitle = "Chấm đậm ở giữa là tọa độ MFA chung; đoạn nối thể hiện khoảng cách giữa điểm chiếu hóa học và cảm quan.",
      x = axis_labels[1], y = axis_labels[2], colour = NULL,
      caption = "Nhãn ghi mã sản phẩm (#beer) theo bảng gốc. Panel B phóng lớn 7 sản phẩm tập trung ở vùng Chiều 1 âm để tránh chồng nhãn."
    ) +
    plot_theme

  figure_dir <- "results/mfa/figures"
  save_vi_fig(figure_dir, "mfa_partial_axes_dim1_dim2", axes_plot, width = 7.6, height = 6.2)
  save_vi_fig(figure_dir, "mfa_partial_individuals_dim1_dim2", individuals_plot, width = 10.6, height = 5.4)
}
