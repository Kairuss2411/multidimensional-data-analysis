# Vietnamese write-up of the block-wise PCA (member 2, tasks 3.5-3.8).
# Every number is taken from the fitted objects passed in; nothing is typed by
# hand. Axis interpretations are tied to an anchor variable: if a re-run moves
# that variable out of the axis's top contributors, the writer stops so the
# text cannot silently go stale.

AXIS_NOTES <- list(
  chemical = list(
    list(dim = 1, anchor = "Z.nerolidol",
         text = "các hợp chất thơm dạng vết: sesquiterpen (nerolidol, caryophyllene), styrene, ester mạch ngắn (ethyl butyrate, hexyl acetate) và hợp chất 'xanh' (3Z-hexenol). Đây là trục của **vài chai có nồng độ hợp chất vết rất cao**, không phải một xu hướng chung của mẫu (xem bên dưới và mục 3.9)"),
    list(dim = 2, anchor = "ethanol..v.v.",
         text = "**cường độ lên men**: ethanol, năng lượng (kcal), rượu bậc cao (isoamyl alcohol, isobutanol), ester acetate (isopentyl, isobutyl acetate) và glycerol cùng tăng"),
    list(dim = 3, anchor = "lactic_acid.mg.L.",
         text = "**độ chua**: acid lactic, acid acetic, ethyl isovalerate tăng và pH giảm")
  ),
  sensory = list(
    list(dim = 1, anchor = "alcohol",
         text = "**độ mạnh và độ đắng**: cảm nhận cồn, thân bia (body), vị đắng, hương vị hoa bia và hậu vị cùng tăng"),
    list(dim = 2, anchor = "F_esters_all",
         text = "**ester – ngọt – caramel** đối lập với **hoa bia (cam chanh, tổng thể, noble), vị đắng và mùi barnyard**"),
    list(dim = 3, anchor = "A_esters_all",
         text = "**hương trái cây/nhiệt đới** (ester, hoa bia nhiệt đới) đối lập với **hương mạch nha**")
  )
)

write_pca_summary <- function(path, res, retention, sensitivity, cross, cfg_pca) {
  fmt <- function(x, digits = 2) formatC(x, digits = digits, format = "f", decimal.mark = ",")
  pct <- function(x, digits = 1) paste0(fmt(x, digits), "%")
  rt <- function(block) retention[retention$block == block, ]
  n_int <- cfg_pca$n_dims_interpret
  cum_int <- function(block) sum(head(res[[block]]$eig$`percentage of variance`, n_int))
  # Best sensory match of chemical PC3 (the acidity axis kept despite the elbow).
  chem3 <- cross[cross$chemical_dim == 3, ]
  chem3_match <- chem3[which.max(abs(chem3$pearson_r)), ]
  ch_eig <- res$chemical$eig$eigenvalue
  if (which.max(-diff(ch_eig[1:6]) / ch_eig[1:5]) != 2) {
    stop("The largest relative eigenvalue drop of the chemical block is no longer PC2 -> PC3; update the elbow text")
  }
  se_eig <- res$sensory$eig$eigenvalue
  if (which.max(-diff(se_eig[1:6]) / se_eig[1:5]) != 3) {
    stop("The largest relative eigenvalue drop of the sensory block is no longer PC3 -> PC4; update the elbow text")
  }
  ch <- res$chemical
  se <- res$sensory
  n_report <- cfg_pca$n_dims_report
  top_n <- cfg_pca$top_n_variables

  top_vars <- function(r, d, k = 5) {
    v <- r$var_long[r$var_long$dimension == d & r$var_long$rank <= k, ]
    paste(sprintf("`%s` (%s)", v$variable, sub(".", ",", sprintf("%+.2f", v$loading), fixed = TRUE)), collapse = ", ")
  }
  check_anchor <- function(block, r) {
    for (note in AXIS_NOTES[[block]]) {
      v <- r$var_long[r$var_long$dimension == note$dim & r$var_long$rank <= 5, "variable", drop = TRUE]
      if (!note$anchor %in% v) {
        stop(sprintf("PCA %s Dim %d: anchor '%s' is no longer a top-5 contributor; update AXIS_NOTES",
                     block, note$dim, note$anchor))
      }
    }
  }
  check_anchor("chemical", ch)
  check_anchor("sensory", se)

  min_n <- cfg_pca$min_style_size
  ends <- function(r, d, k = 3) {
    c <- r$centroids[!r$centroids$below_min_style_size, ]
    col <- paste0("Dim.", d, "_median")
    o <- order(c[[col]])
    lo <- c[o[seq_len(k)], ]
    hi <- c[rev(o)[seq_len(k)], ]
    list(
      low = paste(sprintf("%s (%s)", lo$style, fmt(lo[[col]])), collapse = ", "),
      high = paste(sprintf("%s (%s)", hi$style, fmt(hi[[col]])), collapse = ", ")
    )
  }

  eig_rows <- function(r, k = 6) {
    e <- head(r$eig, k)
    sprintf("| %d | %s | %s | %s | %s | %s |", e$component, fmt(e$eigenvalue), pct(e$`percentage of variance`),
            pct(e$`cumulative percentage of variance`), fmt(e$parallel_quantile), fmt(e$broken_stick))
  }

  axis_rows <- function(block, r) {
    vapply(AXIS_NOTES[[block]], function(note) {
      d <- note$dim
      e <- ends(r, d)
      sprintf("| %d | %s | %s | %s | %s → %s |", d, pct(r$eig$`percentage of variance`[d]),
              fmt(r$eta2$eta2_style[d]), top_vars(r, d, 4), e$low, e$high)
    }, character(1))
  }
  axis_text <- function(block, r) {
    vapply(AXIS_NOTES[[block]], function(note) {
      sprintf("- **Dim %d** (%s phương sai): %s.", note$dim, pct(r$eig$`percentage of variance`[note$dim]), note$text)
    }, character(1))
  }

  infl <- ch$influential
  infl_d1 <- infl[infl$dimension == 1, ]
  top1 <- infl_d1[1, ]
  sens_infl_n <- nrow(se$influential)
  sens_max_ctr <- max(se$pca$ind$contrib[, 1:2])
  uniform_ctr <- 100 / nrow(ch$inp$X)

  sens_tbl <- sensitivity[sensitivity$block == "chemical", ]
  scen <- function(name, d) sens_tbl[sens_tbl$scenario == name & sens_tbl$baseline_dimension == d, ]
  scen_labels <- c(
    baseline = "Gốc (250 mẫu, thang chuẩn hóa)",
    top_dim1_beer_supplementary = sprintf("Đưa chai đóng góp nhiều nhất cho Dim 1 (`%s`) thành cá thể bổ sung", top1$beer_id),
    influential_beers_supplementary = sprintf("Đưa cả %d chai có ảnh hưởng lớn thành cá thể bổ sung", length(unique(infl$beer_id))),
    log1p_skewed_concentrations = sprintf("log(1 + x) trước khi điền trung bình trên thang log cho %d biến không âm, lệch phải (skewness > %s), trừ pH", max(sens_tbl$n_log_transformed_variables), fmt(cfg_pca$log_min_skewness, 0))
  )
  sens_rows <- unlist(lapply(names(scen_labels), function(nm) {
    s <- sens_tbl[sens_tbl$scenario == nm, ]
    if (nrow(s) == 0) return(NULL)
    sprintf("| %s | %d | %s | %s |", scen_labels[[nm]], s$n_active_beers[1],
            paste(sprintf("Dim %d / %s", s$matched_dimension, fmt(s$abs_phi_matched)), collapse = " · "),
            pct(s$max_individual_contrib_pct_any_top_dims[1], 1))
  }))
  log1 <- scen("log1p_skewed_concentrations", 1)
  infl1 <- scen("influential_beers_supplementary", 1)
  infl2 <- scen("influential_beers_supplementary", 2)
  top1s <- scen("top_dim1_beer_supplementary", 1)
  sens_se <- sensitivity[sensitivity$block == "sensory" & sensitivity$scenario == "top_dim1_beer_supplementary", ]
  red_ch <- ch$redundant
  red_se <- se$redundant
  red_rows <- function(red, block) {
    if (nrow(red) == 0) return(character(0))
    sprintf("| %s | `%s` – `%s` | %s | %s |", block, red$variable_1, red$variable_2, fmt(red$pearson_r, 3), fmt(red$spearman_rho, 3))
  }
  fb <- ch$centroids[ch$centroids$style == top1$style, ]
  z_top1 <- scale(ch$inp$X)[match(top1$beer_id, ch$inp$id), ]
  n_z5 <- sum(z_top1 > 5)
  # Robustness of each chemical axis across all non-baseline scenarios.
  rob <- sens_tbl[sens_tbl$scenario != "baseline", ]
  min_r <- tapply(rob$abs_phi_matched, rob$baseline_dimension, min)
  robust_dims <- as.integer(names(min_r)[min_r >= 0.9])
  fragile <- rob[rob$abs_phi_matched < 0.9, ]
  fragile_txt <- paste(sprintf("Dim %d (|φ| = %s khi %s)", fragile$baseline_dimension, fmt(fragile$abs_phi_matched),
                               ifelse(fragile$scenario == "influential_beers_supplementary", "bỏ các chai ảnh hưởng lớn",
                                      ifelse(fragile$scenario == "top_dim1_beer_supplementary", "bỏ chai cực đoan nhất", "biến đổi log"))),
                       collapse = "; ")
  if (nrow(red_ch) > 0 && any(red_ch$spearman_rho >= 0.5)) stop("A chemical redundant pair is now rank-correlated; update the text")
  if (!(nrow(red_se) == 1 && setequal(c(red_se$variable_1, red_se$variable_2), c("stale_hops", "barnyard")) && red_se$spearman_rho > 0.9)) {
    stop("Sensory near-duplicate pairs changed; update the text")
  }
  agg <- vapply(c("A_hops", "F_hops", "A_malt", "F_malt", "A_esters", "F_esters"), function(g) {
    sub <- setdiff(grep(paste0("^", g, "_"), names(se$inp$X), value = TRUE), paste0(g, "_all"))
    stats::cor(se$inp$X[[paste0(g, "_all")]], rowMeans(se$inp$X[, sub]))
  }, numeric(1))
  r_kcal <- stats::cor(ch$inp$X$kcalperc, ch$inp$X$`ethanol..v.v.`)

  cr <- cross
  cr$abs_r <- abs(cr$pearson_r)
  cr <- cr[order(-cr$abs_r), ]
  best <- cr[1, ]
  second <- cr[2, ]
  third <- cr[3, ]
  cr_chem1 <- max(abs(cross$pearson_r[cross$chemical_dim == 1]))

  skew <- function(X) vapply(X, function(x) mean((x - mean(x))^3) / stats::sd(x)^3, numeric(1))
  n_skew3 <- c(chemical = sum(skew(ch$inp$X) > 3), sensory = sum(skew(se$inp$X) > 3))
  sens_dim4 <- se$var_long[se$var_long$dimension == 4 & se$var_long$rank <= 3, "variable", drop = TRUE]
  if (!"acetic" %in% sens_dim4) stop("Sensory Dim 4 is no longer led by `acetic`; update the cross-block text")
  if (!(best$chemical_dim == 2 && best$sensory_dim == 1 && second$chemical_dim == 3 && second$sensory_dim == 4)) {
    stop("Strongest cross-block PC pairs changed; update the cross-block interpretation text")
  }
  pair_text <- function(r) sprintf("hóa học Dim %d [%s] × cảm quan Dim %d [%s], r = %s",
                                   r$chemical_dim, top_vars(ch, r$chemical_dim, 3), r$sensory_dim,
                                   top_vars(se, r$sensory_dim, 3), fmt(r$pearson_r))
  lambda1 <- c(chemical = ch$eig$eigenvalue[1], sensory = se$eig$eigenvalue[1])

  lines <- c(
    "# III. PHÂN TÍCH THÀNH PHẦN CHÍNH (PCA) TỪNG KHỐI",
    "",
    "> Tệp này do `src/anova_pca/write_pca_summary.R` sinh tự động khi chạy `run_all.R`. Mọi con số lấy từ các bảng trong `results/pca/tables/`.",
    "> Hình nằm trong `results/pca/figures/` (PNG và PDF cùng tên). Cơ sở lý thuyết PCA ở mục 3.1.6 của [`anova_summary.md`](../../anova_welch/tables/anova_summary.md).",
    "",
    "## Mở đầu: vai trò của PCA trong đề tài",
    "",
    "PCA được chạy **riêng cho từng khối** trước khi chạy MFA, nhằm ba mục đích:",
    "",
    "1. Mô tả cấu trúc bên trong mỗi khối: những nhóm biến nào cùng biến thiên, và các kiểu bia tách nhau theo hướng nào.",
    "2. Phát hiện các trục bị một vài mẫu chi phối, trước khi đưa dữ liệu vào MFA.",
    sprintf("3. Cung cấp trọng số khối cho MFA. MFA chia mỗi khối cho √λ₁, với λ₁ là eigenvalue đầu tiên của PCA khối đó. Ở đây λ₁ = %s (hóa học) và %s (cảm quan), khớp với `separate.analyses` của MFA ở Q1.",
            fmt(lambda1[["chemical"]], 4), fmt(lambda1[["sensory"]], 4)),
    "",
    "### Dữ liệu và thiết lập",
    "",
    "| Thành phần | Khối hóa học | Khối cảm quan |",
    "| --- | --- | --- |",
    sprintf("| Số mẫu | %d | %d |", rt("chemical")$n_beers, rt("sensory")$n_beers),
    sprintf("| Số biến hoạt động | %d | %d |", rt("chemical")$n_variables, rt("sensory")$n_variables),
    sprintf("| Ô thiếu (điền bằng trung bình toàn mẫu, như Q1) | %d | %d |", rt("chemical")$n_missing_cells_imputed, rt("sensory")$n_missing_cells_imputed),
    "| Chuẩn hóa | Mỗi biến về phương sai 1 | Mỗi biến về phương sai 1 |",
    "",
    "- PCA chuẩn hóa (`scale.unit = TRUE`) là bắt buộc vì các biến hóa học có đơn vị rất khác nhau (mg/L, g/L, % v/v, EBC, pH).",
    "- Hai cột mã số `beer` và `beer_id` được loại khỏi tập biến. Phiên bản trước của `run_pca.R` vô tình đưa hai cột này vào làm biến PCA, nên khối hóa học có 72 biến, khối cảm quan 52 biến, và eigenvalue bị lệch. Phiên bản hiện tại dùng đúng tập biến của MFA ở Q1.",
    "- `kiểu bia` (`tasting_category_fine`) **không** tham gia dựng trục. Biến này chỉ dùng sau khi dựng trục để đọc kết quả, qua η² và trung vị điểm của từng kiểu.",
    "",
    "## 3.5. PCA khối hóa học",
    "",
    "### Eigenvalue",
    "",
    "| Trục | Eigenvalue | % phương sai | % tích lũy | Ngưỡng song song (95%) | Broken stick |",
    "| --- | --- | --- | --- | --- | --- |",
    eig_rows(ch),
    "",
    "### Các trục chính",
    "",
    "| Trục | % phương sai | η² theo kiểu bia | Biến đóng góp nhiều nhất (hệ số tải) | Kiểu bia thấp nhất → cao nhất (trung vị điểm, kiểu có ≥ 5 mẫu) |",
    "| --- | --- | --- | --- | --- |",
    axis_rows("chemical", ch),
    "",
    axis_text("chemical", ch),
    "",
    sprintf("**Dim 1 bị vài chai chi phối.** Nếu mọi chai đóng góp như nhau, mỗi chai chiếm %s của một trục. Ở Dim 1, %d chai vượt ngưỡng %s%%. Riêng chai `%s` (%s) đóng góp %s. Chai này có điểm z lớn hơn 5 trên %d biến hóa học cùng lúc. Trong khi đó, η² của Dim 1 theo kiểu bia chỉ là %s. Ngay cả kiểu bia của chai này cũng không nằm cao trên trục: trung bình Dim 1 của %s là %s nhưng trung vị chỉ %s (%d mẫu), vì một chai kéo cả trung bình lên. Vậy Dim 1 **không** phải một hướng phân biệt các kiểu bia mà là hướng của vài sản phẩm cá biệt (mục 3.9). Vì lý do này, bảng trên xếp kiểu bia theo **trung vị** và chỉ xét các kiểu có ít nhất %d mẫu.",
            pct(uniform_ctr, 1), nrow(infl_d1), cfg_pca$influential_contrib_pct, top1$beer_id, top1$style,
            pct(top1$contrib_pct, 1), n_z5, fmt(ch$eta2$eta2_style[1]), top1$style, fmt(fb$Dim.1), fmt(fb$Dim.1_median), fb$n_beers, min_n),
    "",
    sprintf("**Dim 2 và Dim 3 gắn chặt với kiểu bia** (η² = %s và %s). Dim 2 tách các kiểu bia nhẹ hoặc không cồn khỏi các kiểu bia mạnh. Dim 3 tách nhóm bia chua lên men tự nhiên (Kriek, Lambic, West Flanders ale) khỏi phần còn lại. Đây là hai trục hóa học có ý nghĩa sản phẩm rõ nhất (độ vững của từng trục ở mục 3.9).",
            fmt(ch$eta2$eta2_style[2]), fmt(ch$eta2$eta2_style[3])),
    "",
    "## 3.6. PCA khối cảm quan",
    "",
    "### Eigenvalue",
    "",
    "| Trục | Eigenvalue | % phương sai | % tích lũy | Ngưỡng song song (95%) | Broken stick |",
    "| --- | --- | --- | --- | --- | --- |",
    eig_rows(se),
    "",
    "### Các trục chính",
    "",
    "| Trục | % phương sai | η² theo kiểu bia | Biến đóng góp nhiều nhất (hệ số tải) | Kiểu bia thấp nhất → cao nhất (trung vị điểm, kiểu có ≥ 5 mẫu) |",
    "| --- | --- | --- | --- | --- |",
    axis_rows("sensory", se),
    "",
    axis_text("sensory", se),
    "",
    sprintf("Khác với khối hóa học, **không có chai nào chi phối khối cảm quan**: đóng góp lớn nhất của một chai cho Dim 1–2 chỉ là %s, %s. Điều này phù hợp với hình dạng phân phối: chỉ %d/%d biến cảm quan có hệ số bất đối xứng (skewness) > 3, so với %d/%d biến hóa học. Dim 1 cảm quan gắn mạnh với kiểu bia (η² = %s), tức hội đồng nếm phân biệt các kiểu bia trước hết theo độ mạnh, độ đắng và thân bia.",
            pct(sens_max_ctr, 1),
            if (sens_infl_n == 0) sprintf("không chai nào vượt ngưỡng %s%%", cfg_pca$influential_contrib_pct) else sprintf("%d chai vượt ngưỡng %s%%", sens_infl_n, cfg_pca$influential_contrib_pct),
            n_skew3[["sensory"]], rt("sensory")$n_variables, n_skew3[["chemical"]], rt("chemical")$n_variables, fmt(se$eta2$eta2_style[1])),
    "",
    "## 3.7. Eigenvalue, phương sai giải thích và đóng góp của biến",
    "",
    "### Số trục theo từng tiêu chí và số trục được diễn giải",
    "",
    "| Tiêu chí | Hóa học | Cảm quan |",
    "| --- | --- | --- |",
    sprintf("| Số trục vượt ngưỡng phân tích song song (Horn, %d hoán vị, phân vị %d%%) | %d | %d |", cfg_pca$n_parallel,
            round(100 * cfg_pca$parallel_quantile), rt("chemical")$n_parallel, rt("sensory")$n_parallel),
    sprintf("| **Số trục được diễn giải trong báo cáo** | **%d** | **%d** |", n_int, n_int),
    sprintf("| Kaiser (eigenvalue > 1) | %d | %d |", rt("chemical")$n_kaiser, rt("sensory")$n_kaiser),
    sprintf("| Broken stick | %d | %d |", rt("chemical")$n_broken_stick, rt("sensory")$n_broken_stick),
    sprintf("| Số trục để đạt 50%% phương sai | %d | %d |", rt("chemical")$n_dims_50pct, rt("sensory")$n_dims_50pct),
    sprintf("| Số trục để đạt 70%% phương sai | %d | %d |", rt("chemical")$n_dims_70pct, rt("sensory")$n_dims_70pct),
    "",
    "**Nhận xét.**",
    "",
    sprintf("- Hai trục đầu chỉ giải thích %s phương sai của khối hóa học và %s của khối cảm quan. Phương sai trải trên nhiều trục, đúng với dữ liệu gồm nhiều hợp chất đo độc lập. Mặt phẳng Dim 1–2 chỉ là một lát cắt, không phải bức tranh đầy đủ.",
            pct(rt("chemical")$pct_dim1_2), pct(rt("sensory")$pct_dim1_2)),
    sprintf("- Phân tích song song cho thấy %d thành phần hóa học và %d thành phần cảm quan vượt ngưỡng tham chiếu từ dữ liệu hoán vị. Báo cáo tập trung diễn giải ba thành phần đầu của mỗi khối, giải thích lần lượt %s và %s phương sai. Riêng ở khối hóa học, dù eigenvalue giảm mạnh từ PC2 sang PC3, PC3 vẫn được trình bày vì các hệ số tải gợi ý một hướng liên quan đến độ chua. Điểm trên trục này cũng tương quan với PC%d cảm quan (|r| = %s).",
            rt("chemical")$n_parallel, rt("sensory")$n_parallel, pct(cum_int("chemical")), pct(cum_int("sensory")),
            chem3_match$sensory_dim, fmt(abs(chem3_match$pearson_r))),
    sprintf("- **Điểm gãy trên scree plot.** Vị trí điểm gãy phụ thuộc cách đọc đồ thị, nên chỉ được mô tả bằng lời. Ở khối hóa học, eigenvalue giảm mạnh nhất từ PC2 sang PC3 (%s → %s); các mức giảm sau đó đều nhỏ hơn. Ở khối cảm quan, ba eigenvalue đầu (%s; %s; %s) tách khỏi phần còn lại, và mức giảm lớn nhất nằm giữa PC3 và PC4 (%s → %s).",
            fmt(ch$eig$eigenvalue[2]), fmt(ch$eig$eigenvalue[3]), fmt(se$eig$eigenvalue[1]), fmt(se$eig$eigenvalue[2]),
            fmt(se$eig$eigenvalue[3]), fmt(se$eig$eigenvalue[3]), fmt(se$eig$eigenvalue[4])),
    sprintf("- Tiêu chí Kaiser giữ tới %d và %d trục. Với số biến lớn, tiêu chí này giữ quá nhiều trục, vì nhiễu thuần cũng tạo ra eigenvalue lớn hơn 1: ngưỡng song song cho trục 1 của khối hóa học đã là %s. Broken stick (%d và %d trục) là một cận dưới thận trọng.",
            rt("chemical")$n_kaiser, rt("sensory")$n_kaiser, fmt(ch$eig$parallel_quantile[1]),
            rt("chemical")$n_broken_stick, rt("sensory")$n_broken_stick),
    "- Hệ số tải, cos² và mức đóng góp của mọi trục có trong `pca_*_variable_loadings.csv`, `pca_*_variable_cos2.csv`, `pca_*_variable_contrib.csv`; các trục 4–5 được tóm tắt trong `pca_*_top_variables.csv`.",
    "",
    sprintf("- **Đóng góp của biến.** Nếu mọi biến đóng góp như nhau, mỗi biến chiếm 100/%d = %s (hóa học) hoặc 100/%d = %s (cảm quan) của một trục. Ở hóa học Dim 1, biến dẫn đầu đóng góp %s; ở cảm quan Dim 1, %s. Như vậy mỗi trục được tạo bởi một nhóm biến cùng biến thiên, không phải bởi một biến đơn lẻ.",
            rt("chemical")$n_variables, pct(100 / rt("chemical")$n_variables, 2), rt("sensory")$n_variables,
            pct(100 / rt("sensory")$n_variables, 2), pct(ch$var_long$contrib_pct[ch$var_long$dimension == 1 & ch$var_long$rank == 1], 1),
            pct(se$var_long$contrib_pct[se$var_long$dimension == 1 & se$var_long$rank == 1], 1)),
    "",
    "### Biến gần trùng nhau (kiểm tra dư thừa theo đề cương 5.1)",
    "",
    sprintf("Các cặp biến có |r| Pearson ≥ %s trong cùng một khối (`pca_*_redundant_pairs.csv`):", fmt(cfg_pca$redundancy_abs_r, 1)),
    "",
    "| Khối | Cặp biến | Pearson r | Spearman ρ |",
    "| --- | --- | --- | --- |",
    red_rows(red_ch, "Hóa học"),
    red_rows(red_se, "Cảm quan"),
    "",
    "- **Cặp hóa học**: Pearson rất cao nhưng Spearman thấp. Tương quan tuyến tính này không phải một xu hướng chung mà do vài chai có nồng độ cực cao của cả hai hợp chất cùng lúc. Đây cũng chính là các biến dẫn đầu Dim 1 hóa học.",
    "- **Cặp cảm quan**: Pearson và Spearman đều gần 1, và giá trị hai biến gần như trùng nhau ở mọi chai. Hai thuộc tính có nghĩa khác nhau (hoa bia cũ / mùi chuồng trại) mà gần như trùng hệt là điều bất thường. Cần đối chiếu lại với sheet gốc; nhóm giữ nguyên dữ liệu thô theo quy định của dự án. Trong PCA chuẩn hóa, cặp này tương đương một biến được tính hai lần.",
    sprintf("- Các thuộc tính tổng hợp `*_all` (ví dụ `A_hops_all`) tương quan %s–%s với trung bình các thuộc tính con của chúng, và `kcalperc` tương quan %s với ethanol. Đây là trùng lặp một phần theo định nghĩa nhưng không phải bản sao. Nhóm giữ cả hai để dùng đúng tập biến của MFA ở Q1, và lưu ý rằng các nhóm thuộc tính này vì thế có trọng số lớn hơn trong PCA.", fmt(min(agg)), fmt(max(agg)), fmt(r_kcal)),
    "- Khối cảm quan có thuộc tính `overall` (đánh giá tổng thể), mang tính thị hiếu hơn là mô tả. Biến này vẫn được giữ vì nằm trong tập biến của MFA ở Q1; hệ số tải của nó có trong `pca_sensory_variable_loadings.csv`.",
    "",
    "## 3.8. Scree plot, biplot và các hình khác",
    "",
    "| Hình | Nội dung |",
    "| --- | --- |",
    "| `pca_chemical_scree`, `pca_sensory_scree` | Eigenvalue, % phương sai, ngưỡng phân tích song song, broken stick và Kaiser |",
    sprintf("| `pca_*_variables_dim1_dim2` | Vòng tròn tương quan; gắn nhãn %d biến đóng góp nhiều nhất cho mặt phẳng Dim 1–2 |", top_n),
    sprintf("| `pca_*_top_contrib` | %d biến đóng góp nhiều nhất cho Dim 1–3, kèm hệ số tải và mức đóng góp đều |", top_n),
    "| `pca_*_biplot_dim1_dim2` | Biplot: các chai và các biến dẫn đầu trên cùng mặt phẳng |",
    "| `pca_*_individuals_style` | Các chai, trung vị điểm của từng kiểu bia (đánh dấu * kiểu dưới 5 mẫu), và các chai có ảnh hưởng lớn |",
    "| `pca_cross_block_score_correlation` | Tương quan giữa điểm PC của hai khối |",
    "",
    "## 3.9. Bổ sung: độ nhạy của PCA hóa học",
    "",
    "Khi bỏ bớt mẫu hoặc đổi thang đo, các trục có thể đổi thứ tự. Vì vậy mỗi trục gốc được ghép với trục **giống nó nhất** trong PCA mới, đo bằng hệ số tương đồng Tucker |φ| giữa hai vectơ hệ số tải (cosin không trừ trung bình, chuẩn mực để so trục PCA/FA). Mỗi ô ghi `trục ghép được / |φ|`; |φ| ≥ 0,95 nghĩa là hai trục gần như trùng hướng, |φ| < 0,85 là khác biệt rõ.",
    "",
    sprintf("| Kịch bản | Số mẫu dựng trục | Dim 1 · Dim 2 · Dim %d gốc → trục mới | Đóng góp lớn nhất của 1 chai (Dim 1–%d) |", cfg_pca$sensitivity_dims, cfg_pca$sensitivity_dims),
    "| --- | --- | --- | --- |",
    sens_rows,
    "",
    sprintf("- **Bỏ chai cực đoan nhất**: Dim 1 vẫn tương tự (|φ| = %s), nhưng chai kế tiếp lại đóng góp %s cho trục này.",
            fmt(top1s$abs_phi_matched), pct(top1s$max_individual_contrib_pct_matched, 1)),
    if (nrow(infl1) > 0) sprintf("- **Bỏ cả %d chai có ảnh hưởng lớn** (%s mẫu): Dim 1 gốc **không còn tương ứng với trục nào** (|φ| tốt nhất = %s, với Dim %d mới). Dim 2 gốc trở thành Dim %d mới (|φ| = %s), tức trục cường độ lên men. Như vậy trục hợp chất vết gần như chỉ tồn tại nhờ %d chai này. Trong kịch bản này, Dim %d mới lại bị một chai khác chi phối (%s).",
                                 length(unique(infl$beer_id)), pct(100 * length(unique(infl$beer_id)) / nrow(ch$inp$X), 1),
                                 fmt(infl1$abs_phi_matched), infl1$matched_dimension, infl2$matched_dimension, fmt(infl2$abs_phi_matched),
                                 length(unique(infl$beer_id)), infl1$matched_dimension, pct(infl1$max_individual_contrib_pct_matched, 1)) else NULL,
    sprintf("- **Biến đổi log** cho các nồng độ lệch phải: Dim 1 vẫn giữ hướng (|φ| = %s), nhưng một chai vẫn đóng góp %s. Log làm giảm ảnh hưởng của các chai cực đoan nhưng không loại bỏ được nó, nên kịch bản này **không** chứng minh rằng trục 1 tồn tại độc lập với các chai đó.",
            fmt(log1$abs_phi_matched), pct(log1$max_individual_contrib_pct_matched, 1)),
    sprintf("- **Kết luận**: %s giữ hướng trong mọi kịch bản (|φ| ≥ 0,9). Không vững: %s. Dim 1 là trục mô tả %d sản phẩm cá biệt, không phải cấu trúc chung của bia Bỉ. Các chai này là sản phẩm thật chứ không phải lỗi đo, nên phân tích chính vẫn giữ chúng, nhưng không nên diễn giải Dim 1 như một chiều hương vị chung.%s",
            if (length(robust_dims) > 0) paste(sprintf("Dim %d", robust_dims), collapse = ", ") else "Không trục nào",
            fragile_txt, length(unique(infl$beer_id)),
            if (3 %in% fragile$baseline_dimension) " Dim 3 (độ chua) cũng nên được đọc thận trọng hơn Dim 2." else ""),
    sprintf("- Khối cảm quan: bỏ chai đóng góp nhiều nhất cho Dim 1 không làm đổi các trục (|φ| ≥ %s cho Dim 1–%d).",
            fmt(min(sens_se$abs_phi_matched), 3), cfg_pca$sensitivity_dims),
    "",
    "**Hệ quả cho MFA.** MFA gán cho mỗi biến của khối hóa học trọng số 1/λ₁ (tương đương chia dữ liệu cho √λ₁), mà λ₁ chính là eigenvalue của Dim 1 hóa học, tức trục bị vài chai chi phối. Do đó trọng số khối hóa học trong MFA cũng phụ thuộc một phần vào các chai đó. Nhóm MFA (Q1) nên nêu điều này khi diễn giải mức đóng góp của khối hóa học.",
    "",
    "## 3.10. Bổ sung: liên hệ giữa hai khối, cầu nối sang MFA",
    "",
    sprintf("Bảng `pca_cross_block_score_correlation.csv` cho tương quan giữa %d trục hóa học và %d trục cảm quan, tính trên cùng 250 chai. Dấu của một trục PCA là tùy ý, nên chỉ đọc độ lớn.", n_report, n_report),
    "",
    sprintf("- Cặp mạnh nhất: **%s**. Cường độ lên men đo bằng hóa học trùng với độ mạnh, thân bia và độ đắng mà hội đồng nếm cảm nhận được.", pair_text(best)),
    sprintf("- Cặp thứ hai: **%s**. Độ chua đo được (acid lactic, acid acetic) tương ứng với vị chua mà hội đồng nếm cảm nhận được.", pair_text(second)),
    sprintf("- Cặp thứ ba: %s.", pair_text(third)),
    sprintf("- Hóa học Dim 1, trục lớn nhất của khối hóa học, gần như **không tương ứng** với trục cảm quan nào trong %d trục đầu (|r| lớn nhất = %s). Nồng độ cực cao của các hợp chất vết ở vài chai không chuyển thành một hướng cảm nhận chung của hội đồng nếm.",
            n_report, fmt(cr_chem1)),
    "",
    "Hai PCA riêng lẻ không được thiết kế để tối đa hóa sự đồng thuận giữa hai khối. Thứ tự các trục ở mỗi khối chỉ phản ánh phương sai nội khối, nên trục mạnh nhất của khối này có thể ghép với trục thứ hai của khối kia. Đây chính là lý do đề tài cần MFA: MFA cân bằng hai khối rồi tìm các trục chung. Kết quả PCA ở đây cho thấy trước phần cấu trúc chung mà MFA (Q1) cần tìm lại: trục cường độ lên men / độ mạnh, và trục độ chua.",
    "",
    "## 3.11. Hạn chế",
    "",
    "- PCA chuẩn hóa cho mọi biến trọng số như nhau. Các hợp chất vết có phân phối lệch nặng có thể tạo ra trục lớn chỉ từ vài mẫu (mục 3.9). Đề cương cho phép biến đổi log các chỉ tiêu phù hợp; nhóm chỉ dùng log làm kiểm tra độ nhạy để giữ cùng thang dữ liệu với MFA ở Q1, và kết quả cho thấy log không đủ để loại bỏ ảnh hưởng của các chai cực đoan.",
    sprintf("- Ô thiếu được điền bằng trung bình toàn mẫu (%d ô hóa học, %d ô cảm quan). Cách này kéo các mẫu thiếu về gốc tọa độ và làm giảm nhẹ phương sai.", rt("chemical")$n_missing_cells_imputed, rt("sensory")$n_missing_cells_imputed),
    sprintf("- η² theo kiểu bia mang tính mô tả. Có %d kiểu bia với cỡ mẫu không đều (%d–%d mẫu), nên trọng tâm của các kiểu nhỏ kém chính xác. Giá trị p trong `pca_*_style_eta2.csv` chỉ để tham khảo.",
            nrow(ch$centroids), min(ch$centroids$n_beers), max(ch$centroids$n_beers)),
    "- Tương quan giữa điểm PC của hai khối là thống kê mô tả. Kiểm định chính thức sự đồng thuận giữa hai khối là hệ số RV và kiểm định hoán vị ở phần MFA (Q1) và within-style (Q2)."
  )

  writeLines(lines, path, useBytes = TRUE)
  invisible(path)
}
