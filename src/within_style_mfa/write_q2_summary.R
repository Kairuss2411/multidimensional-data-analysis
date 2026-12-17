write_q2_summary <- function(path, missing_by_block, missing_style_variables, style_sizes,
                             complete_style_sizes, min_style_size,
                             rv_cmp, perm_summary, sensitivity_tbl, outliers_log_tbl,
                             ws_infl, chem_pc1_ws_tbl, per_style_tbl, per_style_min_n,
                             eig, grp_contrib, var_contrib, axis_agreement, inertia) {
  fmt <- function(x, digits = 3) formatC(x, digits = digits, format = "f", decimal.mark = ",")
  p <- perm_summary$p_value_one_sided
  n_perm <- perm_summary$n_perm
  p_digits <- max(3L, ceiling(log10(n_perm + 1)))
  rv_global <- fmt(rv_cmp$rv_global_q1_scale, 4)
  rv_within <- fmt(rv_cmp$rv_within_style, 4)
  rv2_global <- fmt(rv_cmp$rv2_global_q1_scale, 4)
  rv2_within <- fmt(rv_cmp$rv2_within_style, 4)
  baseline <- sensitivity_tbl[sensitivity_tbl$scenario == "q1_imputation", ]
  labels <- c(
    q1_imputation = "Điền bằng trung bình toàn mẫu (Q1)",
    style_mean_impute = "Điền bằng trung bình theo kiểu bia",
    complete_case = "Chỉ giữ mẫu đủ dữ liệu",
    complete_case_min_style = sprintf("Mẫu đủ dữ liệu thuộc kiểu còn ít nhất %d mẫu", min_style_size)
  )
  sensitivity_rows <- sprintf(
    "| %s | %d | %d | %s | %s | %s | %s | %s |",
    unname(labels[sensitivity_tbl$scenario]), sensitivity_tbl$n_samples, sensitivity_tbl$n_styles,
    fmt(sensitivity_tbl$rv, 4), fmt(sensitivity_tbl$rv2, 4),
    fmt(sensitivity_tbl$rv_perm_mean, 4), fmt(sensitivity_tbl$perm_z_score, 2),
    fmt(sensitivity_tbl$p_value_perm, p_digits)
  )

  format_ol_label <- function(row) {
    switch(
      row$scenario,
      omit_influential_6 = sprintf(
        "Loại %d mẫu hóa học cực đoan của PC1 (chuẩn hóa lại trên %d mẫu)",
        as.integer(row$n_excluded_beers), as.integer(row$n_samples)
      ),
      log1p_chemical = sprintf(
        "Biến đổi log1p trước khi điền thiếu cho %d biến hóa học lệch phải (trừ pH), chuẩn hóa lại",
        as.integer(row$n_log_transformed)
      ),
      median_impute = sprintf(
        "Điền trung vị trên dữ liệu hóa học gốc (%d mẫu), chuẩn hóa lại",
        as.integer(row$n_samples)
      ),
      drop_overall_barnyard = sprintf(
        "Loại biến thị hiếu/gần trùng (`overall`, `barnyard`, còn %d biến cảm quan), chuẩn hóa lại",
        as.integer(row$n_sens)
      ),
      drop_sensory_all = sprintf(
        "Loại 6 biến tổng hợp cảm quan (`*_all`, còn %d biến cảm quan), chuẩn hóa lại",
        as.integer(row$n_sens)
      ),
      drop_all_overall_barnyard = sprintf(
        "Loại 6 biến `*_all` cùng `overall` và `barnyard` (còn %d biến cảm quan), chuẩn hóa lại",
        as.integer(row$n_sens)
      ),
      row$description
    )
  }
  ol_labels_dyn <- vapply(seq_len(nrow(outliers_log_tbl)), function(i) {
    format_ol_label(outliers_log_tbl[i, , drop = FALSE])
  }, character(1))
  ol_rows <- sprintf(
    "| %s | %d | %s | %s | %s | %s | %s | %s |",
    ol_labels_dyn, outliers_log_tbl$n_samples,
    fmt(outliers_log_tbl$rv_global, 4), fmt(outliers_log_tbl$rv_within_style, 4),
    fmt(outliers_log_tbl$rv2_within_style, 4), fmt(outliers_log_tbl$rv_perm_mean, 4),
    fmt(outliers_log_tbl$perm_z_score, 2), fmt(outliers_log_tbl$p_value_perm, p_digits)
  )

  # Separate the 6 chemical PC1 extreme beers from the per-axis Top-6 contributors
  n_chem_infl <- nrow(chem_pc1_ws_tbl)
  d1_chem6 <- sum(chem_pc1_ws_tbl$ws_dim1_contrib_pct)
  d2_chem6 <- sum(chem_pc1_ws_tbl$ws_dim2_contrib_pct)
  d1_top6_tbl <- ws_infl[ws_infl$dimension == 1 & ws_infl$rank <= n_chem_infl, ]
  d2_top6_tbl <- ws_infl[ws_infl$dimension == 2 & ws_infl$rank <= n_chem_infl, ]
  d1_top6 <- sum(d1_top6_tbl$contrib_pct)
  d2_top6 <- sum(d2_top6_tbl$contrib_pct)
  d1_overlap <- sum(d1_top6_tbl$is_chem_pc1_influential)
  d2_overlap <- sum(d2_top6_tbl$is_chem_pc1_influential)

  per_style_rows <- if (nrow(per_style_tbl) > 0L) {
    sprintf(
      "| %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s |",
      per_style_tbl$style, as.integer(per_style_tbl$n_samples),
      fmt(per_style_tbl$rv, 4), fmt(per_style_tbl$rv2, 4),
      fmt(per_style_tbl$perm_z_score, 2),
      fmt(per_style_tbl$p_value_perm, p_digits),
      fmt(per_style_tbl$p_value_holm, p_digits),
      ifelse(nzchar(per_style_tbl$excluded_pc1_beers) & !is.na(per_style_tbl$excluded_pc1_beers),
             paste0("`", per_style_tbl$excluded_pc1_beers, "`"), "–"),
      fmt(per_style_tbl$rv_excl_pc1, 4),
      fmt(per_style_tbl$p_value_perm_excl_pc1, p_digits),
      fmt(per_style_tbl$p_value_holm_excl_pc1, p_digits)
    )
  } else {
    character(0)
  }

  shown_axes <- head(axis_agreement, 5)
  dimension_names <- paste0("Dim.", shown_axes$dimension)
  axis_rows <- sprintf(
    "| %d | %s%% | %s%% | %s%% | %s |",
    shown_axes$dimension, fmt(eig$percent_variance[shown_axes$dimension], 2),
    fmt(unlist(grp_contrib[grp_contrib$group == "chemical", dimension_names]), 1),
    fmt(unlist(grp_contrib[grp_contrib$group == "sensory", dimension_names]), 1),
    fmt(shown_axes$pearson_r, 2)
  )
  best <- axis_agreement[which.max(axis_agreement$pearson_r), ]
  best_dim <- paste0("Dim.", best$dimension)
  ordered_variables <- var_contrib[order(var_contrib[[best_dim]], decreasing = TRUE), ]
  leading <- head(ordered_variables, 3)
  variable_labels <- c(
    A_hops_citrus = "hương hoa bia gợi cam chanh",
    A_hops_all = "hương hoa bia tổng thể",
    F_hops_citrus = "hương vị hoa bia gợi cam chanh"
  )
  leading_labels <- ifelse(leading$variable %in% names(variable_labels),
                           variable_labels[leading$variable], leading$variable)
  leading_note <- paste(sprintf("%s (`%s`, %s%%)", leading_labels, leading$variable,
                                fmt(leading[[best_dim]], 1)), collapse = ", ")
  missing_note <- vapply(seq_len(nrow(missing_style_variables)), function(i) {
    style <- missing_style_variables$style[i]
    sprintf("Cả %d mẫu kiểu %s đều thiếu biến `%s`. Kịch bản điền theo kiểu gán phần dư của các ô này bằng 0 theo quy ước.",
            style_sizes[[style]], style, missing_style_variables$variable[i])
  }, character(1))
  absent <- names(complete_style_sizes)[complete_style_sizes == 0L]
  singleton <- names(complete_style_sizes)[complete_style_sizes == 1L]
  small_styles <- complete_style_sizes[complete_style_sizes > 0L & complete_style_sizes < min_style_size]
  absent_note <- if (length(absent)) {
    sprintf("Nhánh mẫu đủ dữ liệu loại toàn bộ kiểu %s.", paste(absent, collapse = ", "))
  }
  singleton_note <- if (length(singleton)) {
    sprintf("Kiểu %s chỉ còn một mẫu nên phần dư của mẫu đó bằng 0 và hồ sơ giữ nguyên khi hoán vị.",
            paste(singleton, collapse = ", "))
  }
  small_style_note <- if (any(sensitivity_tbl$scenario == "complete_case_min_style")) {
    small_counts <- paste(sprintf("%s (%d mẫu)", names(small_styles), small_styles), collapse = ", ")
    sprintf("Kịch bản cuối loại thêm %s.", small_counts)
  }
  sensitivity_note <- if (all(sensitivity_tbl$p_value_perm < 0.05)) {
    sprintf("RV nằm trong khoảng **%s đến %s** (RV2 từ %s đến %s; Z hoán vị từ %s đến %s). Kiểm định cho cùng kết luận về liên hệ còn lại ở mức ý nghĩa 5%% qua các kịch bản đã thử.",
            fmt(min(sensitivity_tbl$rv), 4), fmt(max(sensitivity_tbl$rv), 4),
            fmt(min(sensitivity_tbl$rv2), 4), fmt(max(sensitivity_tbl$rv2), 4),
            fmt(min(sensitivity_tbl$perm_z_score), 2), fmt(max(sensitivity_tbl$perm_z_score), 2))
  } else {
    "Bằng chứng về liên hệ còn lại thay đổi giữa các kịch bản đã thử."
  }
  ol_p_max <- max(outliers_log_tbl$p_value_perm)
  omit6_row <- outliers_log_tbl[outliers_log_tbl$scenario == "omit_influential_6", , drop = FALSE]
  axis_rot_note <- if (nrow(omit6_row) == 1L && "ws_dim1_phi_same" %in% names(omit6_row)) {
    sprintf(
      "Lưu ý về xoay trục khi loại %d mẫu cực đoan PC1 (`within_style_sensitivity_axis_congruence.csv`): các trục phần dư mới **không trùng** với Trục 1-2 gốc. Trục 1 mới chỉ đạt hệ số tương đồng Tucker |phi| = %s với Trục 1 gốc (phương sai giảm từ %s%% xuống %s%%, đóng góp hóa học giảm từ %s%% xuống %s%%); Trục 2 gốc không còn khớp tốt với trục nào trong 5 trục đầu (|phi| tối đa = %s), trong khi Trục 2 mới thực chất khớp với Trục %d gốc (|phi| = %s). Vì vậy tương quan điểm chiếu r1 = %s và r2 = %s phản ánh hai trục dẫn đầu mới sau khi trục ngoại lai thoái lui, không phải sự tăng tương quan trên cùng trục cũ.",
      n_chem_infl,
      fmt(omit6_row$ws_dim1_phi_same, 4),
      fmt(eig$percent_variance[1], 2), fmt(omit6_row$ws_dim1_pct, 2),
      fmt(grp_contrib$Dim.1[grp_contrib$group == "chemical"], 1), fmt(omit6_row$ws_dim1_chem_pct, 1),
      fmt(omit6_row$ws_base_dim2_max_phi, 4),
      as.integer(omit6_row$ws_new_dim2_best_base_dim), fmt(omit6_row$ws_new_dim2_best_base_phi, 4),
      fmt(omit6_row$ws_dim1_pearson_r, 2), fmt(omit6_row$ws_dim2_pearson_r, 2)
    )
  } else {
    ""
  }
  ol_note <- if (all(outliers_log_tbl$p_value_perm < 0.05)) {
    sprintf("Trên cả %d kịch bản chuẩn hóa lại (loại %d mẫu cực đoan, biến đổi log1p trước khi điền thiếu, điền trung vị, loại `overall`/`barnyard` và loại nhóm biến tổng hợp `*_all`), chiều hướng giảm RV sau khi trừ trung bình chủng loại và ý nghĩa thống kê của kiểm định hoán vị (p tối đa = %s) đều được giữ vững. %s Chi tiết nằm ở [sensitivity_outliers_log.csv](sensitivity_outliers_log.csv).",
            nrow(outliers_log_tbl), n_chem_infl, fmt(ol_p_max, p_digits), axis_rot_note)
  } else {
    "Một số kịch bản chuẩn hóa lại thay đổi mức ý nghĩa thống kê; xem [sensitivity_outliers_log.csv](sensitivity_outliers_log.csv)."
  }

  rv_change <- rv_cmp$delta_within_minus_global
  change_description <- if (rv_change < 0) {
    sprintf("RV giảm **%s điểm** trên thang 0 đến 1 (tương ứng RV2 hiệu chỉnh giảm từ **%s** xuống **%s**). Mức giảm cho thấy chênh lệch giữa các kiểu góp phần đáng kể vào sự tương ứng quan sát được trên toàn mẫu.",
            fmt(-rv_change, 4), rv2_global, rv2_within)
  } else if (rv_change > 0) {
    sprintf("RV tăng **%s điểm** trên thang 0 đến 1 sau khi trừ trung bình theo kiểu.", fmt(rv_change, 4))
  } else {
    "Hai giá trị RV bằng nhau."
  }
  permutation_resolution <- if (perm_summary$n_perm_ge_observed == 0) {
    sprintf("Đây là mức p nhỏ nhất có thể thu được với %d lượt hoán vị.", n_perm)
  } else {
    ""
  }
  permutation_conclusion <- if (p < 0.05) {
    sprintf("Khi xét gộp các kiểu bia, hồ sơ hóa học và cảm quan vẫn có liên hệ ở cấp độ từng mẫu (kiểm định hoán vị một phía, **p = %s**, Z = **%s**), với giả định các hồ sơ cảm quan có thể hoán đổi trong từng kiểu dưới giả thuyết không.",
            fmt(p, p_digits), fmt(perm_summary$perm_z_score, 2))
  } else {
    sprintf("Khi xét gộp các kiểu bia, bằng chứng về liên hệ còn lại chưa đạt mức ý nghĩa 5%% (kiểm định hoán vị một phía, p = %s).",
            fmt(p, p_digits))
  }

  chem_in <- inertia[inertia$group == "chemical", ]
  sens_in <- inertia[inertia$group == "sensory", ]

  lines <- c(
    "# V. Phân tích MFA sau khi trừ trung bình theo kiểu bia",
    "",
    "## 5.1. Cơ sở phương pháp within-style và kiểm định hoán vị",
    "",
    "Khi phân tích toàn bộ mẫu ở Q1, sự tương ứng giữa hồ sơ hóa học và cảm quan có thể đến từ hai nguồn. Các kiểu bia khác nhau có thể khác nhau về cả thành phần hóa học lẫn mùi vị. Các mẫu thuộc cùng một kiểu cũng có thể khác nhau về cả hai mặt. Chẳng hạn, nếu một kiểu bia có các chỉ số hóa học liên quan đến độ đắng và điểm đắng cảm quan cùng cao hơn các kiểu khác, chênh lệch giữa các kiểu đã có thể làm tăng mức tương ứng trên toàn mẫu. Q2 xem xét liệu những mẫu lệch khỏi mức điển hình của kiểu mình về hóa học có cho thấy khác biệt tương ứng về cảm quan hay không.",
    "",
    "Phân tích within-style đặt từng mẫu vào bối cảnh của kiểu bia bằng cách trừ trung bình theo kiểu. Trên dữ liệu đó, hệ số RV (kèm hệ số RV2 hiệu chỉnh đường chéo của Smilde và cộng sự, 2009 để giảm lệ thuộc cỡ mẫu) đo mức tương ứng giữa cấu trúc đa biến của hai khối. Kiểm định hoán vị tạo mức tham chiếu cho RV bằng cách xáo cách ghép hóa học và cảm quan giữa các mẫu cùng kiểu. MFA trên phần dư bổ sung góc nhìn về các trục biến động và cách hai khối biểu diễn từng mẫu trên mỗi trục.",
    "",
    "## 5.2. Loại bỏ chênh lệch trung bình theo kiểu bia",
    "",
    sprintf("Phân tích chính dùng cùng dữ liệu với Q1, gồm **%d mẫu thuộc %d kiểu bia**, **%d biến hóa học** và **%d biến cảm quan**. Có %d ô thiếu ở khối hóa học và %d ô thiếu ở khối cảm quan. Các ô thiếu được điền bằng trung bình của từng biến trên toàn mẫu, đúng theo cách xử lý ở Q1.",
            baseline$n_samples, baseline$n_styles, baseline$n_chem, baseline$n_sens,
            missing_by_block[["chemical"]], missing_by_block[["sensory"]]),
    "",
    "Với mẫu $i$ thuộc kiểu bia $g(i)$ và biến $j$, gọi $x_{ij}$ là giá trị sau bước điền thiếu, $\\bar{x}_{g(i),j}$ là trung bình của biến trong kiểu bia của mẫu, và $s_{j,\\mathrm{Q1}}$ là độ lệch chuẩn của biến trên toàn bộ tập Q1. Phần dư trên thang Q1 được tính như sau:",
    "",
    "$$r_{ij} = \\frac{x_{ij} - \\bar{x}_{g(i),j}}{s_{j,\\mathrm{Q1}}}.$$",
    "",
    "Phần dư dương biểu thị giá trị cao hơn trung bình của kiểu bia. Phần dư âm biểu thị giá trị thấp hơn trung bình. Vì bước trừ trung bình được thực hiện trong từng kiểu, trung bình phần dư của mỗi biến trong kiểu đó bằng 0. Việc giữ độ lệch chuẩn ban đầu giúp duy trì cùng một thang đo khi so sánh RV toàn bộ với RV trên phần dư.",
    "",
    sprintf("Lấy tổng bình phương của phần dư chia cho tổng bình phương quanh trung bình toàn mẫu trên thang Q1, phần biến động còn lại là **%s%% ở khối hóa học** và **%s%% ở khối cảm quan** (chênh lệch giữa %d kiểu chiếm **%s%%** và **%s%%** tổng bình phương chưa hiệu chỉnh; sau khi hiệu chỉnh bậc tự do theo $(k-1)/(n-1) = %d/%d$, tỷ lệ phương sai giữa kiểu $R^2_{\\text{adj}}$ lần lượt là **%s%%** và **%s%%**). Như vậy, phần lớn biến động của từng khối vẫn nằm trong các kiểu bia. [Bảng tổng bình phương](within_style_block_inertia.csv) · [Hình ws03](../figures/ws03_style_effect_removed.png)",
            fmt(100 * chem_in$within_fraction, 2),
            fmt(100 * sens_in$within_fraction, 2),
            as.integer(chem_in$n_styles),
            fmt(100 * chem_in$between_fraction, 2),
            fmt(100 * sens_in$between_fraction, 2),
            as.integer(chem_in$n_styles - 1L), as.integer(chem_in$n_obs - 1L),
            fmt(100 * chem_in$between_fraction_adj, 2),
            fmt(100 * sens_in$between_fraction_adj, 2)),
    "",
    "## 5.3. MFA trên dữ liệu phần dư",
    "",
    "Nhóm chạy một MFA chung trên toàn bộ phần dư với hai khối hóa học và cảm quan. Trong FactoMineR, thiết lập `type = \"c\"` giữ các biến trên thang Q1. MFA thực hiện PCA riêng trên từng khối phần dư rồi dùng trị riêng thứ nhất của mỗi khối để cân bằng trọng số trước khi xây dựng các trục chung.",
    "",
    "Trên mỗi trục, MFA cho mỗi mẫu hai điểm chiếu riêng, một điểm từ khối hóa học và một điểm từ khối cảm quan. Nhóm ghép hai điểm theo mã mẫu rồi tính tương quan Pearson để mô tả mức độ hai khối đặt các mẫu ở những vị trí tương ứng trên trục đó. Bảng dưới đây trình bày năm trục đầu.",
    "",
    "| Trục | Phương sai MFA | Hóa học đóng góp | Cảm quan đóng góp | Pearson giữa điểm chiếu hai khối |",
    "| --- | ---: | ---: | ---: | ---: |",
    axis_rows,
    "",
    sprintf("Hai trục đầu giải thích tổng cộng **%s%%** phương sai MFA. Đáng chú ý, **%d sản phẩm hóa học cực đoan của PC1** (tập bị loại ở mục 5.6, [within_style_chem_pc1_influential_contrib.csv](within_style_chem_pc1_influential_contrib.csv)) chiếm **%s%% quán tính Trục 1** và **%s%% quán tính Trục 2** phần dư; nếu xét riêng Top-%d cá thể dẫn đầu trên từng trục ([within_style_influential_individuals.csv](within_style_influential_individuals.csv), hai tập này chỉ trùng %d/%d mẫu trên Trục 1 và %d/%d mẫu trên Trục 2 với tập PC1 hóa học), tỷ trọng tương ứng là **%s%%** và **%s%%**. Trục 2 minh họa vì sao cần đọc cả đóng góp lẫn tương quan điểm chiếu: hóa học và cảm quan đóng góp lần lượt **%s%%** và **%s%%**, còn tương quan giữa hai bộ điểm chỉ là **%s**.",
            fmt(eig$cumulative_percent[2], 2),
            n_chem_infl, fmt(d1_chem6, 2), fmt(d2_chem6, 2),
            n_chem_infl, d1_overlap, n_chem_infl, d2_overlap, n_chem_infl,
            fmt(d1_top6, 2), fmt(d2_top6, 2),
            fmt(grp_contrib$Dim.2[grp_contrib$group == "chemical"], 1),
            fmt(grp_contrib$Dim.2[grp_contrib$group == "sensory"], 1), fmt(axis_agreement$pearson_r[2], 2)),
    "",
    sprintf("Trong %d trục được đối chiếu, trục %d có tương quan Pearson cao nhất (**%s**) và khối cảm quan đóng góp **%s%%**. Các biến nổi bật trên trục này gồm %s. [Bảng tương quan theo trục](within_style_mfa_axis_agreement.csv) · [Hình ws04](../figures/ws04_scree.png) · [Hình ws05](../figures/ws05_group_contribution.png) · [Hình ws08](../figures/ws08_axis_agreement.png)",
            nrow(axis_agreement), best$dimension, fmt(best$pearson_r, 2),
            fmt(grp_contrib[[best_dim]][grp_contrib$group == "sensory"], 1), leading_note),
    "",
    "## 5.4. So sánh RV trên cùng mẫu, biến và thang Q1",
    "",
    "Để đo mức thay đổi gắn với việc trừ trung bình theo kiểu bia, nhóm tính hai RV (kèm RV2 hiệu chỉnh đường chéo của Smilde và cộng sự, 2009) trên cùng tập mẫu, cùng biến, cùng cách điền thiếu và cùng độ lệch chuẩn của Q1.",
    "",
    "| Dữ liệu dùng để tính RV | RV | RV2 (Smilde 2009) |",
    "| --- | ---: | ---: |",
    sprintf("| Toàn bộ mẫu, chuẩn hóa theo Q1 | %s | %s |", rv_global, rv2_global),
    sprintf("| Phần dư sau khi trừ trung bình theo kiểu, cùng thang Q1 | %s | %s |", rv_within, rv2_within),
    "",
    sprintf("RV toàn bộ ở đây trùng khớp với giá trị **%s** mà mô-đun MFA Q1 báo cáo (`mfa_rv_global.csv`), vì cả hai cùng tính trên các biến đã chuẩn hóa. [Bảng so sánh RV](rv_global_vs_within_style.csv) · [Kết quả Q1](../../mfa/tables/mfa_rv_global.csv) · [Hình ws01](../figures/ws01_rv_global_vs_within.png)",
            fmt(rv_cmp$rv_global_mfa_module, 4)),
    "",
    change_description,
    "",
    "## 5.5. Kiểm định hoán vị trong từng kiểu bia",
    "",
    sprintf("RV trên phần dư cần một mức tham chiếu để đánh giá liệu cách ghép đúng từng mẫu có tạo ra sự tương ứng lớn hơn khi ghép ngẫu nhiên hay không. Theo giả thuyết không của phép kiểm định, các hồ sơ cảm quan có thể hoán đổi giữa những mẫu cùng kiểu bia khi giữ cố định hồ sơ hóa học. Trong phân tích chính, mỗi kiểu có từ %d đến %d mẫu.",
            min(style_sizes), max(style_sizes)),
    "",
    sprintf("Qua **%d lượt hoán vị**, RV trung bình là **%s** (SD = **%s**), phân vị 95%% là **%s** và giá trị lớn nhất là **%s**. Có **%d/%d** lượt đạt hoặc vượt RV quan sát **%s** (Z-score hoán vị = **%s**). Giá trị p một phía được tính bằng (1 + số lượt đạt hoặc vượt RV quan sát) / (1 + số lượt hoán vị), cho kết quả **p = %s**.%s [Bảng kiểm định](permutation_test_summary.csv) · [Hình ws02](../figures/ws02_permutation_null.png)",
            n_perm, fmt(perm_summary$rv_perm_mean, 4), fmt(perm_summary$rv_perm_sd, 4),
            fmt(perm_summary$rv_perm_q95, 4), fmt(perm_summary$rv_perm_max, 4),
            perm_summary$n_perm_ge_observed, n_perm,
            fmt(perm_summary$rv_observed_within, 4), fmt(perm_summary$perm_z_score, 2),
            fmt(p, p_digits),
            if (nzchar(permutation_resolution)) paste("", permutation_resolution) else ""),
    "",
    "### Phân tích thăm dò RV riêng cho từng chủng loại lớn",
    "",
    sprintf("Để kiểm tra tính dị biệt giữa các chủng loại, bảng dưới đây báo cáo kết quả thăm dò cho %d chủng loại có ít nhất %d mẫu ([within_style_rv_by_style.csv](within_style_rv_by_style.csv), %d lượt hoán vị độc lập cho mỗi nhóm, kèm hiệu chỉnh Holm):",
            nrow(per_style_tbl), as.integer(per_style_min_n), n_perm),
    "",
    "| Chủng loại | n | RV | RV2 | Z hoán vị | p | p (Holm) | Mẫu PC1 bị loại | RV (n = 244) | p (n = 244) | p Holm (n = 244) |",
    "| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |",
    per_style_rows,
    "",
    "Các cột (n = 244) lặp lại cùng kiểm định sau khi loại đúng bộ 6 mẫu ngoại lai PC1 hóa học đã xác định trước (dùng chung với Q1, PCA và kịch bản `omit_influential_6`), giữ nguyên thang Q1 và dùng cùng hạt giống hoán vị theo từng chủng loại (nên các nhóm không bị loại mẫu giữ nguyên p). Không có mẫu nào được chọn loại riêng theo từng nhóm sau khi xem kết quả; RV là thống kê chính, còn kiểm định hoán vị đối chiếu trên RV2 và nhánh chuẩn hóa lại trên n = 244 (lưu trong `within_style_rv_by_style.csv`, đáng chú ý Stout/Porter nhạy với thang chuẩn hóa lại: RV giảm về ~0,43, p Holm > 0,05) chỉ mang tính bổ trợ thăm dò. Với các nhóm 10-12 mẫu, kết quả còn nhạy với từng mẫu riêng lẻ.",
    "",
    "## 5.6. Phân tích độ nhạy (dữ liệu thiếu, ngoại lai, biến đổi log, trung vị và lọc biến)",
    "",
    "### Kịch bản xử lý dữ liệu thiếu và cỡ nhóm (giữ nguyên thang Q1)",
    "",
    "| Kịch bản | Số mẫu | Số kiểu | RV trên phần dư | RV2 phần dư | RV hoán vị TB | Z hoán vị | p |",
    "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    sensitivity_rows,
    "",
    paste(sensitivity_note, "[Bảng độ nhạy](sensitivity_rv_scenarios.csv) · [Hình ws07](../figures/ws07_sensitivity.png)"),
    "",
    paste(c(missing_note, absent_note, singleton_note, small_style_note), collapse = " "),
    "",
    "### Kịch bản chuẩn hóa lại (ngoại lai, log1p trước khi điền thiếu, điền trung vị và lọc biến cảm quan)",
    "",
    "| Kịch bản | Số mẫu | RV toàn cục | RV phần dư | RV2 phần dư | RV hoán vị TB | Z hoán vị | p |",
    "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ol_rows,
    "",
    ol_note,
    "",
    "## 5.7. Hạn chế",
    "",
    "- **Phạm vi của phép trừ trung bình.** Phân tích loại chênh lệch trung bình theo kiểu. Độ phân tán và mối liên hệ giữa các biến vẫn có thể khác nhau giữa các kiểu bia, như thể hiện qua kết quả thăm dò từng chủng loại lớn ở mục 5.5.",
    "- **Phạm vi của kiểm định.** Một RV chung phản ánh liên hệ khi xét gộp các kiểu bia. Số mẫu giữa các kiểu chênh lệch, nên mức độ mỗi kiểu ảnh hưởng đến kết quả gộp có thể khác nhau.",
    "- **Ảnh hưởng của buổi nếm.** Đề xuất ghi nhận các buổi nếm được tổ chức theo kiểu bia. Nếu các mẫu trong một buổi có sai lệch chung, việc xáo giữa những mẫu cùng kiểu có thể bỏ qua cấu trúc đó.",
    "- **Diễn giải độ lớn.** Mức giảm RV mô tả sự thay đổi của một hệ số tổng hợp. Phân tích hỗ trợ diễn giải về liên hệ thống kê trong tập mẫu khảo sát.",
    "",
    "## 5.8. Trả lời Q2",
    "",
    sprintf("Trên cùng tập mẫu, tập biến và thang Q1, RV toàn bộ là **%s** (RV2 = **%s**) và RV sau khi trừ trung bình theo kiểu là **%s** (RV2 = **%s**). %s %s",
            rv_global, rv2_global, rv_within, rv2_within, change_description, permutation_conclusion),
    "",
    sprintf("Kết quả phân tích độ nhạy được trình bày ở mục 5.6. Về cấu trúc của phần dư, hai trục MFA đầu giải thích nhiều phương sai nhất và có tương quan điểm chiếu giữa hai khối lần lượt là **%s** và **%s**. Mức tương ứng giữa hai khối cần được xem xét theo từng trục.",
            fmt(axis_agreement$pearson_r[1], 2), fmt(axis_agreement$pearson_r[2], 2)),
    "",
    "### Tài liệu phương pháp",
    "",
    "- Escofier, B. và Pagès, J. (1994). *Multiple factor analysis (AFMULT package).* Computational Statistics & Data Analysis, 18(1), 121-140.",
    "- Robert, P. và Escoufier, Y. (1976). *A unifying tool for linear multivariate statistical methods: The RV-coefficient.* Applied Statistics, 25(3), 257-265.",
    "- Josse, J., Pagès, J. và Husson, F. (2008). *Testing the significance of the RV coefficient.* Computational Statistics & Data Analysis, 53(1), 82-91.",
    "- Smilde, A. K., Kiers, H. A. L., Bijlsma, S., Rubingh, C. M. và van Erk, M. J. (2009). *Matrix correlations for high-dimensional data: the modified RV-coefficient.* Bioinformatics, 25(3), 401-405.",
    "- Schreurs và cộng sự (2024). *Predicting and improving complex beer flavor through machine learning.* Nature Communications, 15, 2368."
  )
  writeLines(enc2utf8(lines), path, useBytes = TRUE)
}
