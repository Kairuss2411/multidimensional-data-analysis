# Vietnamese write-up for member 2, tasks 3.1-3.4 (theory, assumptions,
# ANOVA / Welch ANOVA, Holm correction and effect sizes). Every number comes
# from the objects passed in; the theory section is method description only.

write_anova_summary <- function(path, tests, sens, normality, excluded, desc, labels, cfg_a, method, ratio_sim) {
  fmt <- function(x, digits = 2) {
    xr <- ifelse(is.na(x), NA_real_, sign(x) * floor(abs(x) * 10^digits + 0.5 + 1e-12) / 10^digits)
    formatC(xr, digits = digits, format = "f", decimal.mark = ",")
  }
  sup <- function(x) chartr("-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079", x)
  fmt_p <- function(p) {
    vapply(p, function(x) {
      if (x >= 1e-4) return(fmt(x, 4))
      e <- floor(log10(x))
      sprintf("%s × 10%s", fmt(x / 10^e, 1), sup(as.character(e)))
    }, character(1))
  }
  # Vietnamese labels from config analysis.anova.variables (shared with the figures).
  vl <- function(v) ifelse(v %in% names(labels), labels[v], v)
  alpha <- cfg_a$alpha
  n_main <- tests$n_beers[1]
  k_main <- tests$n_styles[1]
  n_all <- sens$all_n_beers[1]
  k_all <- sens$scenario_all_n_styles[1]

  levene_rows <- sprintf("| %s | %s | %s | %s (%s) | %s (%s) | %s | %s |",
                         vl(tests$variable), fmt(tests$levene_f), fmt_p(tests$levene_p),
                         fmt(tests$sd_min, 3), tests$sd_min_style, fmt(tests$sd_max, 3), tests$sd_max_style,
                         fmt(tests$sd_ratio, 1), fmt(tests$sd_ratio_null_p_exceed, 2))
  norm_rows <- sprintf("| %s | %s | %s | %s | %s | %d/%d |",
                       vl(normality$variable), fmt(normality$shapiro_resid_w, 3), fmt_p(normality$shapiro_resid_p),
                       fmt(normality$resid_skewness), fmt(normality$resid_excess_kurtosis),
                       normality$n_styles_shapiro_p_below_alpha, normality$n_styles_tested)
  test_rows <- sprintf("| %s | F(%d; %d) = %s | %s | F(%d; %s) = %s | %s | H(%d) = %s | %s |",
                       vl(tests$variable), tests$df1_anova, tests$df2_anova, fmt(tests$f_anova, 1), fmt_p(tests$p_anova_holm),
                       as.integer(tests$df1_welch), fmt(tests$df2_welch, 1), fmt(tests$f_welch, 1), fmt_p(tests$p_welch_holm),
                       tests$df1_anova, fmt(tests$h_kruskal, 1), fmt_p(tests$p_kruskal_holm))
  effect_rows <- sprintf("| %s | %s | %s [%s; %s] | %s [%s; %s] | [%s; %s] | %s | %s |",
                         vl(tests$variable), fmt(tests$eta2_anova), fmt(tests$omega2_anova), fmt(tests$omega2_anova_ci_low),
                         fmt(tests$omega2_anova_ci_high), fmt(tests$omega2_welch), fmt(tests$omega2_welch_ci_low),
                         fmt(tests$omega2_welch_ci_high), fmt(tests$omega2_welch_boot_ci_low),
                         fmt(tests$omega2_welch_boot_ci_high), fmt(tests$epsilon2_kruskal), fmt(tests$cohen_f_anova))
  ends_rows <- vapply(tests$variable, function(v) {
    d <- desc[desc$variable == v, ]
    d <- d[order(d$mean), ]
    lo <- head(d, 2)
    hi <- tail(d, 2)[2:1, ]
    sprintf("| %s | %s | %s |", vl(v),
            paste(sprintf("%s (%s)", hi$style, fmt(hi$mean)), collapse = ", "),
            paste(sprintf("%s (%s)", lo$style, fmt(lo$mean)), collapse = ", "))
  }, character(1))
  sens_rows <- sprintf("| %s | %s | %s | %s | %s |", vl(sens$variable), fmt_p(sens$main_p_primary_holm),
                       fmt_p(sens$all_p_welch_holm), fmt(sens$main_omega2_welch), fmt(sens$all_omega2_welch))

  nmin <- min(ratio_sim$style_sizes); nmax <- max(ratio_sim$style_sizes)
  n_pairs <- k_main * (k_main - 1) / 2
  levene_sig <- tests$variable[tests$levene_p < alpha]
  sw_sig <- normality$variable[normality$shapiro_resid_p < alpha]
  sw_ok <- normality$variable[normality$shapiro_resid_p >= alpha]
  max_p_primary <- max(tests$p_primary_holm)
  ord <- tests[order(-tests$omega2_welch), ]
  # Guards for the data-dependent sentences below.
  bottom2 <- function(v) { d <- desc[desc$variable == v, ]; d$style[order(d$mean)][1:2] }
  for (v in c("ethanol..v.v.", "bitternes", "body")) {
    if (!setequal(bottom2(v), c("Low/No alcohol", "Fruitbeer"))) stop("Lowest styles changed for ", v, "; update the text")
  }
  if (any(tests$p_primary_holm >= alpha) || any(tests$p_kruskal_holm >= alpha) || any(tests$p_anova_holm >= alpha)) {
    stop("Some test is no longer significant; update the text")
  }
  chem_v <- intersect(c("ethanol..v.v.", "pH"), tests$variable)
  sens_v <- intersect(c("bitternes", "body"), tests$variable)
  w <- function(v, col) tests[[col]][match(v, tests$variable)]
  chem_higher <- min(w(chem_v, "omega2_welch")) > max(w(sens_v, "omega2_welch"))
  pair_grid <- expand.grid(c = chem_v, s = sens_v, stringsAsFactors = FALSE)
  pair_grid$overlap <- w(pair_grid$c, "omega2_welch_ci_low") <= w(pair_grid$s, "omega2_welch_ci_high") &
    w(pair_grid$s, "omega2_welch_ci_low") <= w(pair_grid$c, "omega2_welch_ci_high")
  pair_txt <- function(g) paste(sprintf("%s – %s", vl(g$c), vl(g$s)), collapse = "; ")

  lines <- c(
    "# III. PHÂN TÍCH THỐNG KÊ: ANOVA, WELCH ANOVA (THÀNH VIÊN 2, NHIỆM VỤ 3.1–3.4)",
    "",
    "> Tệp này do `src/anova_pca/write_anova_summary.R` sinh tự động khi chạy `run_all.R`. Số liệu lấy từ `results/anova_welch/tables/`, hình nằm trong `results/anova_welch/figures/`.",
    "> Phần PCA (nhiệm vụ 3.5–3.8) nằm trong [`results/pca/tables/pca_summary.md`](../../pca/tables/pca_summary.md).",
    "",
    "## 3.1. Cơ sở lý thuyết",
    "",
    "### 3.1.1. ANOVA một yếu tố",
    "",
    "ANOVA một yếu tố kiểm định giả thuyết H₀: μ₁ = μ₂ = … = μₖ (trung bình của k kiểu bia bằng nhau) với một biến định lượng Y. Tổng bình phương toàn phần được tách thành hai phần:",
    "",
    "SS_total = SS_between + SS_within,  F = [SS_between / (k − 1)] / [SS_within / (N − k)].",
    "",
    "Dưới H₀, F tuân theo phân phối F(k − 1; N − k). Ba giả định của mô hình là: (1) các quan sát độc lập; (2) phần dư trong mỗi nhóm có phân phối chuẩn; (3) phương sai bằng nhau giữa các nhóm.",
    "",
    "### 3.1.2. Welch ANOVA",
    "",
    "Khi phương sai các nhóm khác nhau, và nhất là khi cỡ nhóm cũng khác nhau, F cổ điển có thể sai mức ý nghĩa danh nghĩa. Welch (1951) cho mỗi nhóm trọng số wᵢ = nᵢ / sᵢ², so sánh các trung bình với trung bình có trọng số, rồi hiệu chỉnh bậc tự do của mẫu số (thường không nguyên). Welch không cần giả định (3) và vẫn giữ mức sai lầm loại I tốt khi cỡ nhóm không đều; khi phương sai thực sự bằng nhau, Welch chỉ mất rất ít lực so với F cổ điển. Vì vậy nhiều tác giả khuyên dùng Welch làm mặc định (Delacre và cộng sự, 2019). Welch vẫn giả định phân phối chuẩn trong từng nhóm.",
    "",
    "### 3.1.3. Kiểm tra giả định",
    "",
    "- **Chuẩn:** kiểm định Shapiro–Wilk trên *phần dư* của mô hình (giá trị trừ trung bình kiểu bia), kèm biểu đồ Q-Q. Với N lớn, Shapiro–Wilk bác bỏ cả những sai lệch nhỏ, nên cần đọc cùng độ lệch (skewness) và hình Q-Q. Kiểm định F khá vững với sai lệch chuẩn vừa phải khi N lớn.",
    "- **Đồng nhất phương sai:** kiểm định Levene, phiên bản lấy trung vị (Brown–Forsythe) để vững với phân phối lệch, kèm tỉ số SD lớn nhất/nhỏ nhất giữa các nhóm (chỉ để mô tả).",
    "- **Đối chiếu phi tham số:** Kruskal–Wallis so sánh phân phối hạng, không cần giả định chuẩn.",
    "",
    "### 3.1.4. Hiệu chỉnh nhiều kiểm định (Holm)",
    "",
    "Khi làm m kiểm định, xác suất có ít nhất một kết luận dương tính giả (FWER) tăng lên. Thủ tục Holm (1979) sắp các p-value tăng dần p₍₁₎ ≤ … ≤ p₍ₘ₎ và so p₍ᵢ₎ với α / (m − i + 1), dừng ở lần không bác bỏ đầu tiên. Holm kiểm soát FWER ≤ α như Bonferroni nhưng luôn có lực cao hơn hoặc bằng. Giá trị p hiệu chỉnh: p̃₍ᵢ₎ = maxⱼ≤ᵢ min(1, (m − j + 1) p₍ⱼ₎).",
    "",
    "### 3.1.5. Kích thước hiệu ứng",
    "",
    "- η² = SS_between / SS_total: tỉ lệ phương sai do kiểu bia, nhưng bị chệch lên ở mẫu nhỏ.",
    "- ω² = (SS_between − (k − 1)·MS_within) / (SS_total + MS_within): ước lượng ít chệch hơn của tỉ lệ phương sai trong tổng thể.",
    "- ω² Welch = (k − 1)(F_W − 1) / [(k − 1)(F_W − 1) + N]: phiên bản dùng thống kê Welch.",
    "- ε² = H / (N − 1): phiên bản dựa trên hạng của Kruskal–Wallis.",
    "- Công cụ: η², ω² (kèm khoảng tin cậy 95%), Cohen's f và ε² được tính bằng package `effectsize` (Ben-Shachar và cộng sự, 2020). Khoảng tin cậy của ω² cổ điển dựa trên phân phối F không trung tâm, dựng quanh giá trị ω² đã hiệu chỉnh chệch.",
    "- `effectsize` không có ω² Welch. Hàm `F_to_omega2()` thay N bằng bậc tự do mẫu số của Welch, nên kết quả không so được với ω² cổ điển. Vì vậy ω² Welch được tính trực tiếp theo công thức trên. Khoảng tin cậy của nó được ước lượng bằng hai cách đối chiếu: (i) xấp xỉ phân phối F không trung tâm (Steiger, 2004: tìm λ sao cho F Welch nằm ở phân vị 97,5% và 2,5%, rồi đổi sang λ / (λ + N), mang tính xấp xỉ dưới phương sai không đồng nhất do bậc tự do mẫu số không nguyên và N chưa trọng số); và (ii) bootstrap phân tầng theo từng kiểu bia (2.000 lượt), **chỉ dùng để chẩn đoán**. Khi tái chọn mẫu có hoàn lại trong các nhóm 5–8 mẫu, phương sai nội nhóm sᵢ*² nhiều lúc gần 0; vì trọng số Welch là nᵢ/sᵢ*², F_W* bị thổi phồng và ω²* bị đẩy lên. Khoảng phân vị bootstrap vì thế bị chệch lên và **không có độ phủ 95% hợp lệ**; khoảng tin cậy được báo cáo là khoảng Steiger (i).",
    "- Hai khoảng tin cậy dùng hai quy ước khác nhau, nên chỉ so sánh khoảng tin cậy **trong cùng một loại** ω².",
    "- ω² và η² cổ điển là tỉ lệ phương sai do kiểu bia. ω² Welch thì không hẳn: Welch cho mỗi kiểu trọng số nᵢ/sᵢ², nên chỉ số này nghiêng về các kiểu đồng nhất bên trong.",
    "- Ngưỡng tham khảo của Cohen cho η²/ω²: 0,01 (nhỏ), 0,06 (trung bình), 0,14 (lớn). Ngưỡng này chỉ áp dụng cho η² và ω² cổ điển (tỉ lệ phương sai); ω² Welch không cùng thang (ví dụ có thể vượt η²), nên không đối chiếu trực tiếp với 0,14.",
    "",
    "### 3.1.6. PCA",
    "",
    "PCA tìm các tổ hợp tuyến tính trực giao của p biến chuẩn hóa sao cho tổ hợp thứ nhất có phương sai lớn nhất, tổ hợp thứ hai có phương sai lớn nhất trong phần còn lại, và cứ thế tiếp tục. Lời giải là phân tích phổ của ma trận tương quan R = VΛVᵀ:",
    "",
    "- eigenvalue λⱼ là phương sai của thành phần j, với Σλⱼ = p;",
    "- hệ số tải (loading) của biến i trên trục j là tương quan giữa biến và trục, bằng vᵢⱼ√λⱼ;",
    "- đóng góp (%) của biến i cho trục j là 100·vᵢⱼ²; cos² (bình phương hệ số tải) đo chất lượng biểu diễn của biến trên trục.",
    "",
    "Số trục vượt mức nhiễu được đánh giá bằng phân tích song song của Horn (so λ với phân phối eigenvalue khi các biến bị hoán vị độc lập), kèm tiêu chí Kaiser (λ > 1) và mô hình broken stick để tham chiếu. Số trục được diễn giải là một lựa chọn riêng, dựa trên điểm gãy của scree plot và khả năng diễn giải hệ số tải. Trong MFA, mỗi khối được chia cho √λ₁ của PCA riêng khối đó, nên PCA từng khối là bước nền của MFA. Chi tiết và kết quả ở `pca_summary.md`.",
    "",
    "## 3.2. Dữ liệu và kiểm tra giả định",
    "",
    "### 3.2.1. Thiết kế",
    "",
    "| Thành phần | Mô tả |",
    "| --- | --- |",
    sprintf("| Chỉ tiêu xác định trước (đề cương mục 5.3) | %s |", paste(vl(names(labels)), collapse = "; ")),
    "| Dữ liệu | Giá trị gốc trong `master_dataset.csv`, không dùng dữ liệu đã điền ô thiếu. Cả 4 chỉ tiêu đều không thiếu ô nào |",
    sprintf("| Kiểu bia đưa vào phân tích chính | %d kiểu có ít nhất %d mẫu, gồm %d mẫu |", k_main, cfg_a$min_style_size, n_main),
    sprintf("| Kiểu bia bị loại (quá ít mẫu để ước lượng phương sai) | %s |", paste(sprintf("%s (%d mẫu)", excluded$style, excluded$n_beers), collapse = ", ")),
    sprintf("| Họ kiểm định cho Holm | %d chỉ tiêu, hiệu chỉnh riêng cho từng loại kiểm định (ANOVA, Welch, Kruskal–Wallis) |", nrow(tests)),
    sprintf("| Mức ý nghĩa | α = %s |", fmt(alpha)),
    "",
    "Ghi chú: phiên bản trước của `run_anova_welch.R` kiểm định cột `bitterness`, là độ đắng *đo bằng thiết bị* thuộc khối hóa học. Đề cương yêu cầu kiểm định *vị đắng* do hội đồng nếm đánh giá, tức cột `bitternes` (giữ đúng chính tả của dữ liệu gốc) thuộc khối cảm quan. Phiên bản trước cũng dùng dữ liệu đã điền ô thiếu và kiểm tra chuẩn trên giá trị gốc thay vì trên phần dư. Các điểm này đã được sửa.",
    "",
    "### 3.2.2. Tính độc lập",
    "",
    "Mỗi dòng dữ liệu là một sản phẩm bia khác nhau, nên các quan sát độc lập về mặt thiết kế. Tuy vậy, đề cương ghi nhận rằng các buổi nếm được tổ chức theo kiểu bia. Hiệu ứng buổi nếm (nếu có) vì thế trùng với hiệu ứng kiểu bia ở hai chỉ tiêu cảm quan, và ANOVA không tách được hai hiệu ứng này.",
    "",
    "### 3.2.3. Phân phối chuẩn của phần dư",
    "",
    "| Chỉ tiêu | Shapiro–Wilk W | p | Độ lệch | Độ nhọn dư | Số kiểu bia có Shapiro p < α |",
    "| --- | --- | --- | --- | --- | --- |",
    norm_rows,
    "",
    sprintf("Phần dư của %s lệch chuẩn có ý nghĩa thống kê. Hình `anova_residual_qq` cho thấy sai lệch chủ yếu nằm ở đuôi phải: vài chai có giá trị cao hơn hẳn trung bình kiểu bia của chúng, còn phần thân phân phối bám sát đường chuẩn. %s Với N = %d, kiểm định F chịu được mức lệch này. Dù vậy, Kruskal–Wallis vẫn được chạy để đối chiếu (mục 3.3).",
            paste(vl(sw_sig), collapse = ", "),
            if (length(sw_ok) > 0) sprintf("Phần dư của %s không lệch chuẩn đáng kể.", paste(vl(sw_ok), collapse = ", ")) else "",
            n_main),
    "",
    sprintf("Shapiro–Wilk theo từng kiểu bia (`assumption_shapiro_by_style.csv`) chỉ mang tính mô tả: mỗi kiểu chỉ có %d–%d mẫu, nên lực kiểm định rất thấp.", nmin, nmax),
    "",
    "### 3.2.4. Đồng nhất phương sai",
    "",
    "| Chỉ tiêu | Levene F | p | SD nhỏ nhất (kiểu) | SD lớn nhất (kiểu) | Tỉ số SD | P(tỉ số ≥ quan sát \\| phương sai bằng nhau) |",
    "| --- | --- | --- | --- | --- | --- | --- |",
    levene_rows,
    "",
    sprintf("Levene (α = %s) bác bỏ giả thuyết phương sai đồng nhất ở %s; ở các chỉ tiêu còn lại không có bằng chứng phương sai khác nhau.",
            fmt(alpha), if (length(levene_sig) > 0) paste(vl(levene_sig), collapse = ", ") else "không chỉ tiêu nào"),
    "",
    sprintf("Tỉ số SD lớn nhất/nhỏ nhất (%s–%s) **không** phải bằng chứng về phương sai không đồng nhất. Mô phỏng %d lần với dữ liệu chuẩn có phương sai **bằng nhau** và đúng cỡ mẫu các kiểu bia ở đây (%d–%d mẫu) cho thấy tỉ số này vượt 2 trong %s số lần, trung vị %s. Cột `sd_ratio_null_p_exceed` trong `assumption_levene.csv` ghi xác suất gặp tỉ số lớn như quan sát khi phương sai bằng nhau.",
            fmt(min(tests$sd_ratio), 1), fmt(max(tests$sd_ratio), 1), cfg_a$n_sd_ratio_sim, nmin, nmax,
            paste0(fmt(100 * ratio_sim$p_ratio_gt2, 0), "%"), fmt(ratio_sim$median_ratio)),
    "",
    sprintf("**Lựa chọn kiểm định:** Welch ANOVA được chọn **trước** làm kiểm định chính cho cả %d chỉ tiêu. Lý do không phải vì dữ liệu cho thấy phương sai khác nhau, mà vì cỡ nhóm rất không đều (%d–%d): khi đó F cổ điển nhạy với cả sai lệch phương sai nhỏ mà Levene không phát hiện được, còn Welch mất rất ít lực nếu phương sai thật sự bằng nhau. ANOVA cổ điển và Kruskal–Wallis được báo cáo song song để đối chiếu.",
            nrow(tests), nmin, nmax),
    "",
    "## 3.3. ANOVA và Welch ANOVA",
    "",
    sprintf("Giá trị p trong bảng đã hiệu chỉnh Holm (m = %d) riêng cho từng loại kiểm định.", nrow(tests)),
    "",
    "| Chỉ tiêu | ANOVA cổ điển | p (Holm) | Welch ANOVA | p (Holm) | Kruskal–Wallis | p (Holm) |",
    "| --- | --- | --- | --- | --- | --- | --- |",
    test_rows,
    "",
    sprintf("Cả ba kiểm định đều bác bỏ H₀ cho cả 4 chỉ tiêu. Giá trị p hiệu chỉnh lớn nhất của kiểm định chính (Welch) là %s, nhỏ hơn α = %s rất nhiều bậc. **Ở mọi chỉ tiêu, các kiểu bia không có cùng trung bình.** Kết luận vững trước các lựa chọn phương pháp: Welch không cần phương sai bằng nhau, Kruskal–Wallis (so sánh phân phối hạng) không cần phân phối chuẩn, và cả ba đều cho p cực nhỏ.",
            fmt_p(max_p_primary), fmt(alpha)),
    "",
    "Các kiểu bia ở hai đầu của mỗi chỉ tiêu (trung bình theo kiểu, xem hình `anova_style_distributions`):",
    "",
    "| Chỉ tiêu | Cao nhất | Thấp nhất |",
    "| --- | --- | --- |",
    ends_rows,
    "",
    sprintf("Đề cương không yêu cầu so sánh hậu kiểm (post hoc) từng cặp. Với %d kiểu bia, số cặp phải so là %d cho mỗi chỉ tiêu. Bảng `anova_style_descriptives.csv` cung cấp trung bình, SD và cỡ mẫu từng kiểu nếu cần so sánh cụ thể.", k_main, as.integer(n_pairs)),
    "",
    "## 3.4. Hiệu chỉnh Holm và kích thước hiệu ứng",
    "",
    "| Chỉ tiêu | η² | ω² ANOVA [CI 95%] | ω² Welch [CI F không trung tâm] | Bootstrap phân tầng (chẩn đoán, chệch lên) | ε² Kruskal–Wallis | Cohen's f |",
    "| --- | --- | --- | --- | --- | --- | --- |",
    effect_rows,
    "",
    sprintf("- **Hiệu chỉnh Holm không làm thay đổi kết luận nào**: p chưa hiệu chỉnh nhỏ tới mức nhân với tối đa m = %d vẫn còn rất xa ngưỡng α.", nrow(tests)),
    sprintf("- **Kiểu bia giải thích phần lớn biến thiên của cả 4 chỉ tiêu.** Cận dưới nhỏ nhất của khoảng tin cậy 95%% của ω² cổ điển (tỉ lệ phương sai) là %s, vẫn gấp %s lần ngưỡng 'lớn' 0,14 của Cohen. Xếp theo ω² Welch (chỉ số có trọng số nᵢ/sᵢ², không đối chiếu với ngưỡng Cohen): %s.",
            fmt(min(tests$omega2_anova_ci_low)), fmt(min(tests$omega2_anova_ci_low) / 0.14, 1), paste(sprintf("%s (%s)", vl(ord$variable), fmt(ord$omega2_welch)), collapse = " > ")),
    sprintf("- **Bootstrap phân tầng chỉ để chẩn đoán:** tỉ lệ lượt bootstrap lớn hơn ước lượng điểm ω² Welch là %s (đúng ra phải quanh 50%%), trung vị bootstrap %s so với ước lượng điểm %s; số lượt suy biến (có sᵢ*² = 0) lần lượt %s trên 2.000. Khoảng phân vị bootstrap vì vậy chệch lên và không được dùng làm khoảng tin cậy.",
            paste(sprintf("%s %s%%", vl(tests$variable), fmt(100 * tests$omega2_welch_boot_share_above_point, 1)), collapse = "; "),
            paste(fmt(tests$omega2_welch_boot_median), collapse = "/"), paste(fmt(tests$omega2_welch), collapse = "/"),
            paste(tests$omega2_welch_boot_n_degenerate, collapse = "/")),
    sprintf("- %s Khoảng tin cậy 95%% của ω² Welch chồng nhau ở các cặp %s%s. Hai khoảng tin cậy riêng rẽ, tính trên cùng các chai, không thay được một kiểm định so sánh chính thức, nên nhóm **không kết luận** chỉ tiêu nào gắn với kiểu bia chặt hơn.",
            if (chem_higher) "Ước lượng điểm của hai chỉ tiêu hóa học cao hơn hai chỉ tiêu cảm quan." else "Ước lượng điểm của các chỉ tiêu hóa học và cảm quan xen kẽ nhau.",
            if (any(pair_grid$overlap)) pair_txt(pair_grid[pair_grid$overlap, ]) else "(không có)",
            if (any(!pair_grid$overlap)) sprintf(", nhưng không chồng nhau ở %s", pair_txt(pair_grid[!pair_grid$overlap, ])) else ""),
    sprintf("- Các thước đo hiệu ứng (η², ω², ω² Welch, ε²) cho cùng một kết luận: hiệu ứng lớn ở cả 4 chỉ tiêu. Chênh lệch lớn nhất giữa ω² cổ điển và ω² Welch là ở %s (%s so với %s). Welch cho mỗi kiểu bia trọng số nᵢ/sᵢ², nên các kiểu bia đồng nhất bên trong (SD nhỏ) được tính nặng hơn. Hai thước đo vì vậy trả lời hai câu hỏi hơi khác nhau, và cả hai đều được báo cáo.",
            vl(tests$variable[which.max(abs(tests$omega2_welch - tests$omega2_anova))]),
            fmt(tests$omega2_anova[which.max(abs(tests$omega2_welch - tests$omega2_anova))]),
            fmt(tests$omega2_welch[which.max(abs(tests$omega2_welch - tests$omega2_anova))])),
    "",
    "### Độ nhạy: đưa lại tất cả các kiểu bia",
    "",
    sprintf("| Chỉ tiêu | p Welch (Holm), %d kiểu | p Welch (Holm), %d kiểu | ω² Welch, %d kiểu | ω² Welch, %d kiểu |", k_main, k_all, k_main, k_all),
    "| --- | --- | --- | --- | --- |",
    sens_rows,
    "",
    sprintf("Đưa lại các kiểu bia nhỏ (%d mẫu, %d kiểu) không làm đổi kết luận, và kích thước hiệu ứng gần như giữ nguyên.", n_all, k_all),
    "",
    "## Ý nghĩa cho đề tài",
    "",
    sprintf("- Cả hai chỉ tiêu hóa học và cả hai chỉ tiêu cảm quan đều khác biệt rất mạnh giữa các kiểu bia (ω² Welch từ %s đến %s). Đây chính là tiền đề của **Q2**: vì kiểu bia chi phối cả hai khối, mức đồng thuận hóa học – cảm quan ở Q1 có thể phần lớn đến từ khác biệt giữa các kiểu bia. Phần within-style (Thành viên 4) kiểm tra điều này bằng cách trừ trung bình theo kiểu bia.", fmt(min(tests$omega2_welch)), fmt(max(tests$omega2_welch))),
    "- Thứ tự các kiểu bia nhất quán giữa hai khối: Low/No alcohol và Fruitbeer là hai kiểu thấp nhất về ethanol (đo bằng thiết bị) và cũng là hai kiểu thấp nhất về vị đắng và body (hội đồng nếm). Kết quả này phù hợp với trục cường độ lên men (hóa học Dim 2) và trục độ mạnh/độ đắng (cảm quan Dim 1) trong PCA.",
    "- ANOVA ở đây chỉ mô tả khác biệt trung bình giữa các kiểu bia, không phải quan hệ nhân quả.",
    "",
    "## Hạn chế",
    "",
    sprintf("- Cỡ mẫu theo kiểu bia không đều (%d–%d sau khi lọc). Trung bình của các kiểu nhỏ kém chính xác, thể hiện qua khoảng tin cậy rộng trên hình `anova_style_distributions`.", nmin, nmax),
    "- Kiểu bia gắn liền với buổi nếm, nên hiệu ứng kiểu bia trên hai chỉ tiêu cảm quan có thể lẫn hiệu ứng buổi nếm.",
    "- Bốn chỉ tiêu được chọn trước theo đề cương. Kết luận không mở rộng cho toàn bộ 120 biến.",
    "",
    "## Tài liệu tham khảo",
    "",
    "- Welch, B. L. (1951). On the comparison of several mean values: an alternative approach. *Biometrika*, 38, 330–336.",
    "- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6, 65–70.",
    "- Brown, M. B., & Forsythe, A. B. (1974). Robust tests for the equality of variances. *JASA*, 69, 364–367.",
    "- Delacre, M., Leys, C., Mora, Y. L., & Lakens, D. (2019). Taking parametric assumptions seriously: arguments for the use of Welch's F-test instead of the classical F-test in one-way ANOVA. *International Review of Social Psychology*, 32(1), 13.",
    "- Ben-Shachar, M. S., Lüdecke, D., & Makowski, D. (2020). effectsize: Estimation of effect size indices and standardized parameters. *Journal of Open Source Software*, 5(56), 2815.",
    "- Steiger, J. H. (2004). Beyond the F test: effect size confidence intervals and tests of close fit in the analysis of variance and contrast analysis. *Psychological Methods*, 9, 164–182.",
    "- Horn, J. L. (1965). A rationale and test for the number of factors in factor analysis. *Psychometrika*, 30, 179–185.",
    "- Jolliffe, I. T., & Cadima, J. (2016). Principal component analysis: a review and recent developments. *Phil. Trans. R. Soc. A*, 374, 20150202.",
    "- Escofier, B., & Pagès, J. (1994). Multiple factor analysis (AFMULT package). *Computational Statistics & Data Analysis*, 18, 121–140."
  )
  writeLines(lines, path, useBytes = TRUE)
  invisible(path)
}
