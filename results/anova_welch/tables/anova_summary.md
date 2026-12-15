# III. PHÂN TÍCH THỐNG KÊ: ANOVA, WELCH ANOVA (THÀNH VIÊN 2, NHIỆM VỤ 3.1–3.4)

> Tệp này do `src/anova_pca/write_anova_summary.R` sinh tự động khi chạy `run_all.R`. Số liệu lấy từ `results/anova_welch/tables/`, hình nằm trong `results/anova_welch/figures/`.
> Phần PCA (nhiệm vụ 3.5–3.8) nằm trong [`results/pca/tables/pca_summary.md`](../../pca/tables/pca_summary.md).

## 3.1. Cơ sở lý thuyết

### 3.1.1. ANOVA một yếu tố

ANOVA một yếu tố kiểm định giả thuyết H₀: μ₁ = μ₂ = … = μₖ (trung bình của k kiểu bia bằng nhau) với một biến định lượng Y. Tổng bình phương toàn phần được tách thành hai phần:

SS_total = SS_between + SS_within,  F = [SS_between / (k − 1)] / [SS_within / (N − k)].

Dưới H₀, F tuân theo phân phối F(k − 1; N − k). Ba giả định của mô hình là: (1) các quan sát độc lập; (2) phần dư trong mỗi nhóm có phân phối chuẩn; (3) phương sai bằng nhau giữa các nhóm.

### 3.1.2. Welch ANOVA

Khi phương sai các nhóm khác nhau, và nhất là khi cỡ nhóm cũng khác nhau, F cổ điển có thể sai mức ý nghĩa danh nghĩa. Welch (1951) cho mỗi nhóm trọng số wᵢ = nᵢ / sᵢ², so sánh các trung bình với trung bình có trọng số, rồi hiệu chỉnh bậc tự do của mẫu số (thường không nguyên). Welch không cần giả định (3) và vẫn giữ mức sai lầm loại I tốt khi cỡ nhóm không đều; khi phương sai thực sự bằng nhau, Welch chỉ mất rất ít lực so với F cổ điển. Vì vậy nhiều tác giả khuyên dùng Welch làm mặc định (Delacre và cộng sự, 2019). Welch vẫn giả định phân phối chuẩn trong từng nhóm.

### 3.1.3. Kiểm tra giả định

- **Chuẩn:** kiểm định Shapiro–Wilk trên *phần dư* của mô hình (giá trị trừ trung bình kiểu bia), kèm biểu đồ Q-Q. Với N lớn, Shapiro–Wilk bác bỏ cả những sai lệch nhỏ, nên cần đọc cùng độ lệch (skewness) và hình Q-Q. Kiểm định F khá vững với sai lệch chuẩn vừa phải khi N lớn.
- **Đồng nhất phương sai:** kiểm định Levene, phiên bản lấy trung vị (Brown–Forsythe) để vững với phân phối lệch, kèm tỉ số SD lớn nhất/nhỏ nhất giữa các nhóm (chỉ để mô tả).
- **Đối chiếu phi tham số:** Kruskal–Wallis so sánh phân phối hạng, không cần giả định chuẩn.

### 3.1.4. Hiệu chỉnh nhiều kiểm định (Holm)

Khi làm m kiểm định, xác suất có ít nhất một kết luận dương tính giả (FWER) tăng lên. Thủ tục Holm (1979) sắp các p-value tăng dần p₍₁₎ ≤ … ≤ p₍ₘ₎ và so p₍ᵢ₎ với α / (m − i + 1), dừng ở lần không bác bỏ đầu tiên. Holm kiểm soát FWER ≤ α như Bonferroni nhưng luôn có lực cao hơn hoặc bằng. Giá trị p hiệu chỉnh: p̃₍ᵢ₎ = maxⱼ≤ᵢ min(1, (m − j + 1) p₍ⱼ₎).

### 3.1.5. Kích thước hiệu ứng

- η² = SS_between / SS_total: tỉ lệ phương sai do kiểu bia, nhưng bị chệch lên ở mẫu nhỏ.
- ω² = (SS_between − (k − 1)·MS_within) / (SS_total + MS_within): ước lượng ít chệch hơn của tỉ lệ phương sai trong tổng thể.
- ω² Welch = (k − 1)(F_W − 1) / [(k − 1)(F_W − 1) + N]: phiên bản dùng thống kê Welch.
- ε² = H / (N − 1): phiên bản dựa trên hạng của Kruskal–Wallis.
- Công cụ: η², ω² (kèm khoảng tin cậy 95%), Cohen's f và ε² được tính bằng package `effectsize` (Ben-Shachar và cộng sự, 2020). Khoảng tin cậy của ω² cổ điển dựa trên phân phối F không trung tâm, dựng quanh giá trị ω² đã hiệu chỉnh chệch.
- `effectsize` không có ω² Welch. Hàm `F_to_omega2()` thay N bằng bậc tự do mẫu số của Welch, nên kết quả không so được với ω² cổ điển. Vì vậy ω² Welch được tính trực tiếp theo công thức trên. Khoảng tin cậy của nó được ước lượng bằng hai cách đối chiếu: (i) xấp xỉ phân phối F không trung tâm (Steiger, 2004: tìm λ sao cho F Welch nằm ở phân vị 97,5% và 2,5%, rồi đổi sang λ / (λ + N), mang tính xấp xỉ dưới phương sai không đồng nhất do bậc tự do mẫu số không nguyên và N chưa trọng số); và (ii) bootstrap phân tầng theo từng kiểu bia (2.000 lượt), **chỉ dùng để chẩn đoán**. Khi tái chọn mẫu có hoàn lại trong các nhóm 5–8 mẫu, phương sai nội nhóm sᵢ*² nhiều lúc gần 0; vì trọng số Welch là nᵢ/sᵢ*², F_W* bị thổi phồng và ω²* bị đẩy lên. Khoảng phân vị bootstrap vì thế bị chệch lên và **không có độ phủ 95% hợp lệ**; khoảng tin cậy được báo cáo là khoảng Steiger (i).
- Hai khoảng tin cậy dùng hai quy ước khác nhau, nên chỉ so sánh khoảng tin cậy **trong cùng một loại** ω².
- ω² và η² cổ điển là tỉ lệ phương sai do kiểu bia. ω² Welch thì không hẳn: Welch cho mỗi kiểu trọng số nᵢ/sᵢ², nên chỉ số này nghiêng về các kiểu đồng nhất bên trong.
- Ngưỡng tham khảo của Cohen cho η²/ω²: 0,01 (nhỏ), 0,06 (trung bình), 0,14 (lớn). Ngưỡng này chỉ áp dụng cho η² và ω² cổ điển (tỉ lệ phương sai); ω² Welch không cùng thang (ví dụ có thể vượt η²), nên không đối chiếu trực tiếp với 0,14.

### 3.1.6. PCA

PCA tìm các tổ hợp tuyến tính trực giao của p biến chuẩn hóa sao cho tổ hợp thứ nhất có phương sai lớn nhất, tổ hợp thứ hai có phương sai lớn nhất trong phần còn lại, và cứ thế tiếp tục. Lời giải là phân tích phổ của ma trận tương quan R = VΛVᵀ:

- eigenvalue λⱼ là phương sai của thành phần j, với Σλⱼ = p;
- hệ số tải (loading) của biến i trên trục j là tương quan giữa biến và trục, bằng vᵢⱼ√λⱼ;
- đóng góp (%) của biến i cho trục j là 100·vᵢⱼ²; cos² (bình phương hệ số tải) đo chất lượng biểu diễn của biến trên trục.

Số trục vượt mức nhiễu được đánh giá bằng phân tích song song của Horn (so λ với phân phối eigenvalue khi các biến bị hoán vị độc lập), kèm tiêu chí Kaiser (λ > 1) và mô hình broken stick để tham chiếu. Số trục được diễn giải là một lựa chọn riêng, dựa trên điểm gãy của scree plot và khả năng diễn giải hệ số tải. Trong MFA, mỗi khối được chia cho √λ₁ của PCA riêng khối đó, nên PCA từng khối là bước nền của MFA. Chi tiết và kết quả ở `pca_summary.md`.

## 3.2. Dữ liệu và kiểm tra giả định

### 3.2.1. Thiết kế

| Thành phần | Mô tả |
| --- | --- |
| Chỉ tiêu xác định trước (đề cương mục 5.3) | Ethanol (% v/v, hóa học); pH (hóa học); Vị đắng (cảm quan); Body (cảm quan) |
| Dữ liệu | Giá trị gốc trong `master_dataset.csv`, không dùng dữ liệu đã điền ô thiếu. Cả 4 chỉ tiêu đều không thiếu ô nào |
| Kiểu bia đưa vào phân tích chính | 20 kiểu có ít nhất 5 mẫu, gồm 243 mẫu |
| Kiểu bia bị loại (quá ít mẫu để ước lượng phương sai) | Brut (4 mẫu), Faro (3 mẫu) |
| Họ kiểm định cho Holm | 4 chỉ tiêu, hiệu chỉnh riêng cho từng loại kiểm định (ANOVA, Welch, Kruskal–Wallis) |
| Mức ý nghĩa | α = 0,05 |

Ghi chú: phiên bản trước của `run_anova_welch.R` kiểm định cột `bitterness`, là độ đắng *đo bằng thiết bị* thuộc khối hóa học. Đề cương yêu cầu kiểm định *vị đắng* do hội đồng nếm đánh giá, tức cột `bitternes` (giữ đúng chính tả của dữ liệu gốc) thuộc khối cảm quan. Phiên bản trước cũng dùng dữ liệu đã điền ô thiếu và kiểm tra chuẩn trên giá trị gốc thay vì trên phần dư. Các điểm này đã được sửa.

### 3.2.2. Tính độc lập

Mỗi dòng dữ liệu là một sản phẩm bia khác nhau, nên các quan sát độc lập về mặt thiết kế. Tuy vậy, đề cương ghi nhận rằng các buổi nếm được tổ chức theo kiểu bia. Hiệu ứng buổi nếm (nếu có) vì thế trùng với hiệu ứng kiểu bia ở hai chỉ tiêu cảm quan, và ANOVA không tách được hai hiệu ứng này.

### 3.2.3. Phân phối chuẩn của phần dư

| Chỉ tiêu | Shapiro–Wilk W | p | Độ lệch | Độ nhọn dư | Số kiểu bia có Shapiro p < α |
| --- | --- | --- | --- | --- | --- |
| Ethanol (% v/v, hóa học) | 0,982 | 0,0040 | 0,35 | 1,15 | 5/20 |
| pH (hóa học) | 0,961 | 3,6 × 10⁻⁶ | 0,85 | 1,83 | 5/20 |
| Vị đắng (cảm quan) | 0,966 | 1,4 × 10⁻⁵ | 0,68 | 2,05 | 2/20 |
| Body (cảm quan) | 0,997 | 0,9503 | -0,01 | 0,17 | 1/20 |

Phần dư của Ethanol (% v/v, hóa học), pH (hóa học), Vị đắng (cảm quan) lệch chuẩn có ý nghĩa thống kê. Hình `anova_residual_qq` cho thấy sai lệch chủ yếu nằm ở đuôi phải: vài chai có giá trị cao hơn hẳn trung bình kiểu bia của chúng, còn phần thân phân phối bám sát đường chuẩn. Phần dư của Body (cảm quan) không lệch chuẩn đáng kể. Với N = 243, kiểm định F chịu được mức lệch này. Dù vậy, Kruskal–Wallis vẫn được chạy để đối chiếu (mục 3.3).

Shapiro–Wilk theo từng kiểu bia (`assumption_shapiro_by_style.csv`) chỉ mang tính mô tả: mỗi kiểu chỉ có 5–31 mẫu, nên lực kiểm định rất thấp.

### 3.2.4. Đồng nhất phương sai

| Chỉ tiêu | Levene F | p | SD nhỏ nhất (kiểu) | SD lớn nhất (kiểu) | Tỉ số SD | P(tỉ số ≥ quan sát \| phương sai bằng nhau) |
| --- | --- | --- | --- | --- | --- | --- |
| Ethanol (% v/v, hóa học) | 1,93 | 0,0133 | 0,500 (Scotch) | 1,916 (Amber) | 3,8 | 0,12 |
| pH (hóa học) | 0,88 | 0,6028 | 0,045 (Scotch) | 0,160 (Stout/Porter) | 3,6 | 0,16 |
| Vị đắng (cảm quan) | 1,02 | 0,4413 | 0,154 (West Flanders ale) | 0,673 (Saison) | 4,4 | 0,06 |
| Body (cảm quan) | 0,65 | 0,8603 | 0,228 (Lambic) | 0,510 (Christmas) | 2,2 | 0,79 |

Levene (α = 0,05) bác bỏ giả thuyết phương sai đồng nhất ở Ethanol (% v/v, hóa học); ở các chỉ tiêu còn lại không có bằng chứng phương sai khác nhau.

Tỉ số SD lớn nhất/nhỏ nhất (2,2–4,4) **không** phải bằng chứng về phương sai không đồng nhất. Mô phỏng 5000 lần với dữ liệu chuẩn có phương sai **bằng nhau** và đúng cỡ mẫu các kiểu bia ở đây (5–31 mẫu) cho thấy tỉ số này vượt 2 trong 92% số lần, trung vị 2,67. Cột `sd_ratio_null_p_exceed` trong `assumption_levene.csv` ghi xác suất gặp tỉ số lớn như quan sát khi phương sai bằng nhau.

**Lựa chọn kiểm định:** Welch ANOVA được chọn **trước** làm kiểm định chính cho cả 4 chỉ tiêu. Lý do không phải vì dữ liệu cho thấy phương sai khác nhau, mà vì cỡ nhóm rất không đều (5–31): khi đó F cổ điển nhạy với cả sai lệch phương sai nhỏ mà Levene không phát hiện được, còn Welch mất rất ít lực nếu phương sai thật sự bằng nhau. ANOVA cổ điển và Kruskal–Wallis được báo cáo song song để đối chiếu.

## 3.3. ANOVA và Welch ANOVA

Giá trị p trong bảng đã hiệu chỉnh Holm (m = 4) riêng cho từng loại kiểm định.

| Chỉ tiêu | ANOVA cổ điển | p (Holm) | Welch ANOVA | p (Holm) | Kruskal–Wallis | p (Holm) |
| --- | --- | --- | --- | --- | --- | --- |
| Ethanol (% v/v, hóa học) | F(19; 223) = 34,1 | 1,2 × 10⁻⁵⁴ | F(19; 61,0) = 35,9 | 1,3 × 10⁻²⁵ | H(19) = 165,6 | 8,3 × 10⁻²⁵ |
| pH (hóa học) | F(19; 223) = 29,4 | 1,0 × 10⁻⁴⁹ | F(19; 61,5) = 39,1 | 1,2 × 10⁻²⁶ | H(19) = 153,9 | 1,2 × 10⁻²² |
| Vị đắng (cảm quan) | F(19; 223) = 15,1 | 2,0 × 10⁻³⁰ | F(19; 62,1) = 28,1 | 3,4 × 10⁻²³ | H(19) = 139,7 | 4,1 × 10⁻²⁰ |
| Body (cảm quan) | F(19; 223) = 17,3 | 1,1 × 10⁻³³ | F(19; 60,9) = 14,3 | 8,4 × 10⁻¹⁶ | H(19) = 136,2 | 9,9 × 10⁻²⁰ |

Cả ba kiểm định đều bác bỏ H₀ cho cả 4 chỉ tiêu. Giá trị p hiệu chỉnh lớn nhất của kiểm định chính (Welch) là 8,4 × 10⁻¹⁶, nhỏ hơn α = 0,05 rất nhiều bậc. **Ở mọi chỉ tiêu, các kiểu bia không có cùng trung bình.** Kết luận vững trước các lựa chọn phương pháp: Welch không cần phương sai bằng nhau, Kruskal–Wallis (so sánh phân phối hạng) không cần phân phối chuẩn, và cả ba đều cho p cực nhỏ.

Các kiểu bia ở hai đầu của mỗi chỉ tiêu (trung bình theo kiểu, xem hình `anova_style_distributions`):

| Chỉ tiêu | Cao nhất | Thấp nhất |
| --- | --- | --- |
| Ethanol (% v/v, hóa học) | Strong ale (9,96), Tripel (8,79) | Low/No alcohol (1,21), Fruitbeer (3,34) |
| pH (hóa học) | Stout/Porter (4,38), Low/No alcohol (4,28) | Lambic (3,78), Fruitbeer (3,87) |
| Vị đắng (cảm quan) | Hoppy (1,01), Brett/cofermented (0,63) | Fruitbeer (-1,10), Low/No alcohol (-1,05) |
| Body (cảm quan) | Christmas (0,76), Strong ale (0,71) | Low/No alcohol (-1,19), Fruitbeer (-0,75) |

Đề cương không yêu cầu so sánh hậu kiểm (post hoc) từng cặp. Với 20 kiểu bia, số cặp phải so là 190 cho mỗi chỉ tiêu. Bảng `anova_style_descriptives.csv` cung cấp trung bình, SD và cỡ mẫu từng kiểu nếu cần so sánh cụ thể.

## 3.4. Hiệu chỉnh Holm và kích thước hiệu ứng

| Chỉ tiêu | η² | ω² ANOVA [CI 95%] | ω² Welch [CI F không trung tâm] | Bootstrap phân tầng (chẩn đoán, chệch lên) | ε² Kruskal–Wallis | Cohen's f |
| --- | --- | --- | --- | --- | --- | --- |
| Ethanol (% v/v, hóa học) | 0,74 | 0,72 [0,66; 0,76] | 0,73 [0,64; 0,80] | [0,71; 0,96] | 0,68 | 1,70 |
| pH (hóa học) | 0,71 | 0,69 [0,62; 0,73] | 0,75 [0,66; 0,81] | [0,72; 0,93] | 0,64 | 1,58 |
| Vị đắng (cảm quan) | 0,56 | 0,52 [0,42; 0,58] | 0,68 [0,57; 0,75] | [0,66; 0,85] | 0,58 | 1,14 |
| Body (cảm quan) | 0,60 | 0,56 [0,46; 0,61] | 0,51 [0,38; 0,61] | [0,50; 0,77] | 0,56 | 1,21 |

- **Hiệu chỉnh Holm không làm thay đổi kết luận nào**: p chưa hiệu chỉnh nhỏ tới mức nhân với tối đa m = 4 vẫn còn rất xa ngưỡng α.
- **Kiểu bia giải thích phần lớn biến thiên của cả 4 chỉ tiêu.** Cận dưới nhỏ nhất của khoảng tin cậy 95% của ω² cổ điển (tỉ lệ phương sai) là 0,42, vẫn gấp 3,0 lần ngưỡng 'lớn' 0,14 của Cohen. Xếp theo ω² Welch (chỉ số có trọng số nᵢ/sᵢ², không đối chiếu với ngưỡng Cohen): pH (hóa học) (0,75) > Ethanol (% v/v, hóa học) (0,73) > Vị đắng (cảm quan) (0,68) > Body (cảm quan) (0,51).
- **Bootstrap phân tầng chỉ để chẩn đoán:** tỉ lệ lượt bootstrap lớn hơn ước lượng điểm ω² Welch là Ethanol (% v/v, hóa học) 94,0%; pH (hóa học) 88,5%; Vị đắng (cảm quan) 92,7%; Body (cảm quan) 96,5% (đúng ra phải quanh 50%), trung vị bootstrap 0,84/0,81/0,76/0,61 so với ước lượng điểm 0,73/0,75/0,68/0,51; số lượt suy biến (có sᵢ*² = 0) lần lượt 5/3/5/7 trên 2.000. Khoảng phân vị bootstrap vì vậy chệch lên và không được dùng làm khoảng tin cậy.
- Ước lượng điểm của hai chỉ tiêu hóa học cao hơn hai chỉ tiêu cảm quan. Khoảng tin cậy 95% của ω² Welch chồng nhau ở các cặp Ethanol (% v/v, hóa học) – Vị đắng (cảm quan); pH (hóa học) – Vị đắng (cảm quan), nhưng không chồng nhau ở Ethanol (% v/v, hóa học) – Body (cảm quan); pH (hóa học) – Body (cảm quan). Hai khoảng tin cậy riêng rẽ, tính trên cùng các chai, không thay được một kiểm định so sánh chính thức, nên nhóm **không kết luận** chỉ tiêu nào gắn với kiểu bia chặt hơn.
- Các thước đo hiệu ứng (η², ω², ω² Welch, ε²) cho cùng một kết luận: hiệu ứng lớn ở cả 4 chỉ tiêu. Chênh lệch lớn nhất giữa ω² cổ điển và ω² Welch là ở Vị đắng (cảm quan) (0,52 so với 0,68). Welch cho mỗi kiểu bia trọng số nᵢ/sᵢ², nên các kiểu bia đồng nhất bên trong (SD nhỏ) được tính nặng hơn. Hai thước đo vì vậy trả lời hai câu hỏi hơi khác nhau, và cả hai đều được báo cáo.

### Độ nhạy: đưa lại tất cả các kiểu bia

| Chỉ tiêu | p Welch (Holm), 20 kiểu | p Welch (Holm), 22 kiểu | ω² Welch, 20 kiểu | ω² Welch, 22 kiểu |
| --- | --- | --- | --- | --- |
| Ethanol (% v/v, hóa học) | 1,3 × 10⁻²⁵ | 5,2 × 10⁻²³ | 0,73 | 0,73 |
| pH (hóa học) | 1,2 × 10⁻²⁶ | 1,3 × 10⁻²³ | 0,75 | 0,74 |
| Vị đắng (cảm quan) | 3,4 × 10⁻²³ | 2,4 × 10⁻²¹ | 0,68 | 0,68 |
| Body (cảm quan) | 8,4 × 10⁻¹⁶ | 3,5 × 10⁻¹⁵ | 0,51 | 0,53 |

Đưa lại các kiểu bia nhỏ (250 mẫu, 22 kiểu) không làm đổi kết luận, và kích thước hiệu ứng gần như giữ nguyên.

## Ý nghĩa cho đề tài

- Cả hai chỉ tiêu hóa học và cả hai chỉ tiêu cảm quan đều khác biệt rất mạnh giữa các kiểu bia (ω² Welch từ 0,51 đến 0,75). Đây chính là tiền đề của **Q2**: vì kiểu bia chi phối cả hai khối, mức đồng thuận hóa học – cảm quan ở Q1 có thể phần lớn đến từ khác biệt giữa các kiểu bia. Phần within-style (Thành viên 4) kiểm tra điều này bằng cách trừ trung bình theo kiểu bia.
- Thứ tự các kiểu bia nhất quán giữa hai khối: Low/No alcohol và Fruitbeer là hai kiểu thấp nhất về ethanol (đo bằng thiết bị) và cũng là hai kiểu thấp nhất về vị đắng và body (hội đồng nếm). Kết quả này phù hợp với trục cường độ lên men (hóa học Dim 2) và trục độ mạnh/độ đắng (cảm quan Dim 1) trong PCA.
- ANOVA ở đây chỉ mô tả khác biệt trung bình giữa các kiểu bia, không phải quan hệ nhân quả.

## Hạn chế

- Cỡ mẫu theo kiểu bia không đều (5–31 sau khi lọc). Trung bình của các kiểu nhỏ kém chính xác, thể hiện qua khoảng tin cậy rộng trên hình `anova_style_distributions`.
- Kiểu bia gắn liền với buổi nếm, nên hiệu ứng kiểu bia trên hai chỉ tiêu cảm quan có thể lẫn hiệu ứng buổi nếm.
- Bốn chỉ tiêu được chọn trước theo đề cương. Kết luận không mở rộng cho toàn bộ 120 biến.

## Tài liệu tham khảo

- Welch, B. L. (1951). On the comparison of several mean values: an alternative approach. *Biometrika*, 38, 330–336.
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics*, 6, 65–70.
- Brown, M. B., & Forsythe, A. B. (1974). Robust tests for the equality of variances. *JASA*, 69, 364–367.
- Delacre, M., Leys, C., Mora, Y. L., & Lakens, D. (2019). Taking parametric assumptions seriously: arguments for the use of Welch's F-test instead of the classical F-test in one-way ANOVA. *International Review of Social Psychology*, 32(1), 13.
- Ben-Shachar, M. S., Lüdecke, D., & Makowski, D. (2020). effectsize: Estimation of effect size indices and standardized parameters. *Journal of Open Source Software*, 5(56), 2815.
- Steiger, J. H. (2004). Beyond the F test: effect size confidence intervals and tests of close fit in the analysis of variance and contrast analysis. *Psychological Methods*, 9, 164–182.
- Horn, J. L. (1965). A rationale and test for the number of factors in factor analysis. *Psychometrika*, 30, 179–185.
- Jolliffe, I. T., & Cadima, J. (2016). Principal component analysis: a review and recent developments. *Phil. Trans. R. Soc. A*, 374, 20150202.
- Escofier, B., & Pagès, J. (1994). Multiple factor analysis (AFMULT package). *Computational Statistics & Data Analysis*, 18, 121–140.
