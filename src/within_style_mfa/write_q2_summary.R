write_q2_summary <- function(path, n_missing, style_sizes, complete_style_sizes, min_style_size,
                             rv_cmp, perm_summary, sensitivity_tbl, eig, grp_contrib,
                             var_contrib, axis_agreement, inertia) {
  fmt <- function(x, digits = 3) formatC(x, digits = digits, format = "f", decimal.mark = ",")
  p <- perm_summary$p_value_one_sided
  n_perm <- perm_summary$n_perm
  p_digits <- max(3L, ceiling(log10(n_perm + 1)))
  rv_global <- fmt(rv_cmp$rv_global_q1_scale)
  rv_within <- fmt(rv_cmp$rv_within_style)
  baseline <- sensitivity_tbl[sensitivity_tbl$scenario == "q1_imputation", ]
  labels <- c(
    q1_imputation = "Điền bằng trung bình toàn mẫu (Q1)",
    style_mean_impute = "Điền bằng trung bình theo kiểu bia",
    complete_case = "Chỉ giữ mẫu đủ dữ liệu",
    complete_case_min_style = sprintf("Mẫu đủ dữ liệu thuộc kiểu còn ít nhất %d mẫu", min_style_size)
  )
  sensitivity_rows <- sprintf(
    "| %s | %d | %d | %s | %s | %s |",
    unname(labels[sensitivity_tbl$scenario]), sensitivity_tbl$n_samples, sensitivity_tbl$n_styles,
    fmt(sensitivity_tbl$rv, 4), fmt(sensitivity_tbl$rv_perm_mean, 4), fmt(sensitivity_tbl$p_value_perm, p_digits)
  )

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
  leading <- paste(sprintf("`%s`", head(ordered_variables$variable, 3)), collapse = ", ")
  absent <- names(complete_style_sizes)[complete_style_sizes == 0L]
  singleton <- names(complete_style_sizes)[complete_style_sizes == 1L]
  if (length(absent)) {
    absent_note <- sprintf("Nhánh mẫu đủ dữ liệu loại toàn bộ kiểu %s.", paste(absent, collapse = ", "))
  } else {
    absent_note <- NULL
  }
  if (length(singleton)) {
    singleton_note <- sprintf("Kiểu %s chỉ còn một mẫu, có phần dư bằng 0 và giữ nguyên khi hoán vị.",
                              paste(singleton, collapse = ", "))
  } else {
    singleton_note <- NULL
  }
  sensitivity_note <- if (all(sensitivity_tbl$p_value_perm < 0.05)) {
    "Kết luận về liên hệ còn lại giữ được qua các kịch bản đã thử."
  } else {
    "Bằng chứng về liên hệ còn lại thay đổi giữa các kịch bản đã thử."
  }
  permutation_conclusion <- if (p < 0.05) {
    "Xét gộp các kiểu bia, hồ sơ hóa học và cảm quan vẫn có liên hệ theo kiểm định hoán vị."
  } else {
    "Kiểm định hoán vị chưa cho thấy bằng chứng về liên hệ còn lại khi xét gộp các kiểu bia."
  }

  lines <- c(
    "# V. Phân tích MFA sau khi trừ trung bình theo kiểu bia",
    "",
    "## 5.1. Cơ sở phương pháp within-style và kiểm định hoán vị",
    "",
    "Hai hồ sơ có thể tương ứng trên toàn bộ mẫu vì các kiểu bia khác nhau về cả thành phần hóa học lẫn cảm quan. Ví dụ, một kiểu bia có thể có cả độ đắng đo được lẫn điểm đắng cảm quan trung bình cao. Câu hỏi Q2 đặt ra là liệu các mẫu lệch khỏi mức điển hình của kiểu bia mình về hóa học có đồng thời khác biệt về cảm quan hay không.",
    "",
    "Phân tích within-style loại chênh lệch trung bình theo kiểu bia trước khi so sánh. Hệ số RV đo sự tương ứng giữa hai hồ sơ đa biến. Kiểm định hoán vị tạo mức tham chiếu cho RV bằng cách xáo cách ghép hai hồ sơ trong từng kiểu bia. MFA giúp mô tả các hướng biến động nổi bật của phần dư.",
    "",
    "## 5.2. Loại bỏ chênh lệch trung bình theo kiểu bia",
    "",
    sprintf("Phân tích chính dùng cùng dữ liệu đã điền thiếu với Q1, gồm **%d mẫu thuộc %d kiểu bia**, **%d biến hóa học** và **%d biến cảm quan**. Q1 điền %d ô thiếu bằng trung bình của biến trên toàn mẫu.",
            baseline$n_samples, baseline$n_styles, baseline$n_chem, baseline$n_sens, n_missing),
    "",
    "Với mỗi giá trị đo, nhóm trừ trung bình của biến trong kiểu bia tương ứng rồi chia cho độ lệch chuẩn ban đầu của biến ở Q1. Phần dư dương nghĩa là mẫu cao hơn mức trung bình của kiểu bia đó. Trung bình phần dư của mỗi biến trong mỗi kiểu bằng 0.",
    "",
    sprintf("Tính bằng tổng bình phương trên thang Q1, phần dư giữ lại **%s%% biến động hóa học** và **%s%% biến động cảm quan**. Hình ws03 minh họa việc đưa tâm từng kiểu bia về gốc trong MFA trên phần dư. [Bảng tổng bình phương](within_style_block_inertia.csv) · [Hình ws03](../figures/ws03_style_effect_removed.png)",
            fmt(100 * inertia$within_fraction[inertia$group == "chemical"], 1),
            fmt(100 * inertia$within_fraction[inertia$group == "sensory"], 1)),
    "",
    "## 5.3. MFA trên dữ liệu phần dư",
    "",
    "Nhóm chạy một MFA chung trên tất cả các mẫu sau khi trừ trung bình theo kiểu bia, với hai khối hóa học và cảm quan. Dữ liệu đã ở thang Q1 nên dùng `type = \"c\"` để giữ thang đó. MFA cân bằng các khối theo trị riêng thứ nhất của PCA riêng từng khối trên dữ liệu phần dư.",
    "",
    "| Trục | Phương sai MFA | Hóa học đóng góp | Cảm quan đóng góp | Pearson giữa điểm chiếu hai khối |",
    "| --- | ---: | ---: | ---: | ---: |",
    axis_rows,
    "",
    sprintf("Tỷ lệ đóng góp mô tả vai trò của mỗi khối khi hình thành một trục. Tương quan điểm chiếu cho biết vị trí của từng mẫu trên trục giống nhau đến mức nào giữa hai khối. Chẳng hạn, trên trục 2, hai khối đóng góp %s%% và %s%%, còn tương quan điểm chiếu là %s.",
            fmt(grp_contrib$Dim.2[grp_contrib$group == "chemical"], 1),
            fmt(grp_contrib$Dim.2[grp_contrib$group == "sensory"], 1), fmt(axis_agreement$pearson_r[2], 2)),
    "",
    sprintf("Trong %d trục được đối chiếu, trục %d có tương quan Pearson cao nhất (%s). Các biến đóng góp nhiều nhất trên trục này gồm %s. Các tương quan theo trục mang tính mô tả. [Bảng tương quan theo trục](within_style_mfa_axis_agreement.csv) · [Hình ws04](../figures/ws04_scree.png) · [Hình ws05](../figures/ws05_group_contribution.png) · [Hình ws08](../figures/ws08_axis_agreement.png)",
            nrow(axis_agreement), best$dimension, fmt(best$pearson_r, 2), leading),
    "",
    "## 5.4. So sánh RV trên cùng mẫu, biến và thang Q1",
    "",
    sprintf("RV giảm từ **%s** xuống **%s** sau khi trừ trung bình theo kiểu bia. Cả hai phép tính dùng cùng mẫu, cùng biến, cùng dữ liệu đã điền thiếu và cùng độ lệch chuẩn của Q1. Giá trị RV toàn bộ trong mục này được tính trên các biến đã chuẩn hóa để đối chiếu trực tiếp với RV trên phần dư. [Bảng so sánh RV](rv_global_vs_within_style.csv) · [Hình ws01](../figures/ws01_rv_global_vs_within.png)",
            rv_global, rv_within),
    "",
    "## 5.5. Kiểm định hoán vị trong từng kiểu bia",
    "",
    sprintf("Nhóm giữ nguyên hồ sơ hóa học, xáo toàn bộ hồ sơ cảm quan giữa các mẫu cùng kiểu và tính lại RV sau mỗi lượt. Cách làm này giữ nguyên phân bố của từng khối trong mỗi kiểu và thay đổi cách ghép hai hồ sơ ở cấp độ từng mẫu. Trong phân tích chính, mỗi kiểu có từ %d đến %d mẫu. Điều kiện để dùng phép kiểm định là dưới giả thuyết không, các hồ sơ cảm quan có thể hoán đổi giữa các mẫu trong cùng kiểu.", min(style_sizes), max(style_sizes)),
    "",
    sprintf("Sau **%d lượt xáo**, RV trung bình là **%s**, phân vị 95%% là **%s** và lớn nhất là **%s**. Có **%d/%d** lượt đạt hoặc vượt RV quan sát. Giá trị p một phía bằng **%s**, tính bằng cách cộng 1 vào số lượt đạt hoặc vượt RV quan sát và chia cho tổng số lượt cộng 1. [Bảng kiểm định](permutation_test_summary.csv) · [Hình ws02](../figures/ws02_permutation_null.png)",
            n_perm, fmt(perm_summary$rv_perm_mean, 4), fmt(perm_summary$rv_perm_q95, 4),
            fmt(perm_summary$rv_perm_max, 4), perm_summary$n_perm_ge_observed, n_perm, fmt(p, p_digits)),
    "",
    "## 5.6. Phân tích độ nhạy",
    "",
    "Các kịch bản đều dùng độ lệch chuẩn ban đầu của Q1. Ở mỗi kịch bản, nhóm tính lại trung bình theo kiểu trên các mẫu được giữ và dựng lại phân phối RV hoán vị.",
    "",
    "| Kịch bản | Số mẫu | Số kiểu | RV trên phần dư | RV hoán vị trung bình | p |",
    "| --- | ---: | ---: | ---: | ---: | ---: |",
    sensitivity_rows,
    "",
    paste(c(sensitivity_note, absent_note, singleton_note,
            "[Bảng độ nhạy](sensitivity_rv_scenarios.csv) · [Hình ws07](../figures/ws07_sensitivity.png)"), collapse = " "),
    "",
    "## 5.7. Hạn chế",
    "",
    "- Phân tích loại các chênh lệch trung bình. Độ phân tán và mối liên hệ giữa các biến vẫn có thể khác nhau giữa các kiểu bia.",
    "- Kiểm định đánh giá liên hệ gộp qua các kiểu bia. Số mẫu chênh lệch giữa các kiểu và những kiểu ít mẫu có ít cách hoán vị hơn.",
    "- Các buổi nếm được tổ chức theo kiểu bia. Nếu mẫu trong cùng buổi có sai lệch chung, giả định hoán đổi trong kiểu có thể bị ảnh hưởng.",
    "- Mức giảm RV và tỷ lệ phương sai còn lại đo các đại lượng khác nhau. Chúng mô tả liên hệ trong mẫu khảo sát và chỉ ra mức thay đổi sau khi trừ trung bình theo kiểu.",
    "",
    "## 5.8. Trả lời Q2",
    "",
    sprintf("Sự tương ứng giữa hồ sơ hóa học và cảm quan giảm rõ sau khi loại chênh lệch trung bình giữa các kiểu bia. Trên cùng thang Q1, RV chuyển từ **%s** xuống **%s**. %s Kết quả mô tả liên hệ thống kê trong tập mẫu khảo sát.", rv_global, rv_within, permutation_conclusion),
    "",
    "### Tài liệu phương pháp",
    "",
    "- Escofier, B. và Pagès, J. (1994). *Multiple factor analysis (AFMULT package).* [Tài liệu FactoMineR về MFA](https://search.r-project.org/CRAN/refmans/FactoMineR/html/MFA.html)",
    "- *Testing the significance of the RV coefficient*, Computational Statistics & Data Analysis, 53, 82–91. [Tài liệu FactoMineR về RV](https://search.r-project.org/CRAN/refmans/FactoMineR/html/coeffRV.html)",
    "- Schreurs và cộng sự (2024). *Predicting and improving complex beer flavor through machine learning.* [Bài báo nguồn dữ liệu](https://doi.org/10.1038/s41467-024-46346-0)"
  )
  writeLines(enc2utf8(lines), path, useBytes = TRUE)
}
