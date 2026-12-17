# III. PHÂN TÍCH THỐNG KÊ VÀ PCA TỪNG KHỐI

> Bản nháp báo cáo mục III (Thành viên 2, nhiệm vụ 3.1–3.8). Mọi con số lấy từ `results/anova_welch/tables/` và `results/pca/tables/`, đối chiếu với hai bản tóm tắt sinh tự động `anova_summary.md` và `pca_summary.md`. Nếu chạy lại pipeline, cần đối chiếu lại với hai tệp đó.
> Mọi hình đều ghi nhãn tiếng Việt, số thập phân dùng dấu phẩy; trên hình, "trục 1" tương ứng với Dim 1 / PC1 trong bài. Đường dẫn hình là đường dẫn tương đối từ thư mục `reports/member_2/`. Khi chuyển sang Word, chèn bản PNG; với LaTeX, dùng bản PDF cùng tên.

---

## Mở đầu

Mục này có hai phần, phục vụ hai câu hỏi nghiên cứu.

- **ANOVA / Welch ANOVA (3.1–3.4)** đo mức khác biệt giữa các kiểu bia trên bốn chỉ tiêu xác định trước. Nếu kiểu bia chi phối mạnh cả chỉ tiêu hóa học lẫn cảm quan, thì mức đồng thuận giữa hai khối ở Q1 có thể phần lớn đến từ khác biệt giữa các kiểu bia. Đây là tiền đề của **Q2**.
- **PCA từng khối (3.5–3.8)** mô tả cấu trúc bên trong khối hóa học và khối cảm quan trước khi chạy MFA. PCA cũng phát hiện các trục bị vài mẫu chi phối và cung cấp eigenvalue λ₁ dùng làm trọng số khối trong MFA. Đây là bước nền của **Q1**.

---

## 3.1. Cơ sở lý thuyết

### 3.1.1. ANOVA một yếu tố

ANOVA một yếu tố kiểm định giả thuyết H₀: μ₁ = μ₂ = … = μₖ, tức trung bình của k kiểu bia bằng nhau trên một biến định lượng Y. Tổng bình phương toàn phần được tách thành hai phần:

SS_total = SS_between + SS_within,  F = [SS_between / (k − 1)] / [SS_within / (N − k)].

Dưới H₀, F tuân theo phân phối F(k − 1; N − k). Mô hình có ba giả định: (1) các quan sát độc lập; (2) phần dư trong mỗi nhóm có phân phối chuẩn; (3) phương sai bằng nhau giữa các nhóm.

### 3.1.2. Welch ANOVA

ANOVA cổ điển gộp phương sai của mọi nhóm thành một ước lượng chung. Khi phương sai các nhóm khác nhau, và nhất là khi cỡ nhóm cũng khác nhau, F cổ điển có thể sai lệch so với mức ý nghĩa danh nghĩa:

- nếu nhóm nhỏ có phương sai lớn, sai lầm loại I tăng;
- nếu nhóm lớn có phương sai lớn, kiểm định trở nên quá thận trọng.

Welch (1951) không gộp phương sai. Mỗi nhóm có trọng số wᵢ = nᵢ / sᵢ². Các trung bình được so với trung bình có trọng số, và bậc tự do của mẫu số được hiệu chỉnh (thường không nguyên). Welch không cần giả định (3). Khi phương sai thật sự bằng nhau, Welch chỉ mất rất ít lực so với F cổ điển. Vì vậy nhiều tác giả khuyên dùng Welch làm mặc định (Delacre và cộng sự, 2019). Welch vẫn giả định phân phối chuẩn trong từng nhóm.

### 3.1.3. Kiểm tra giả định

- **Chuẩn:** dùng Shapiro–Wilk trên *phần dư* của mô hình (giá trị trừ trung bình kiểu bia), kèm biểu đồ Q-Q. Với N lớn, Shapiro–Wilk bác bỏ cả những sai lệch nhỏ, nên cần đọc kèm độ lệch và hình Q-Q.
- **Đồng nhất phương sai:** dùng kiểm định Levene, phiên bản lấy trung vị (Brown & Forsythe, 1974) để vững với phân phối lệch.
- **Đối chiếu phi tham số:** Kruskal–Wallis so sánh phân phối hạng và không cần giả định chuẩn.

### 3.1.4. Hiệu chỉnh nhiều kiểm định (Holm)

Khi làm m kiểm định, xác suất có ít nhất một kết luận dương tính giả (FWER) tăng lên. Thủ tục Holm (1979) làm như sau:

1. sắp các p-value tăng dần: p₍₁₎ ≤ … ≤ p₍ₘ₎;
2. so p₍ᵢ₎ với α / (m − i + 1);
3. dừng ở lần đầu tiên không bác bỏ.

Holm kiểm soát FWER ≤ α như Bonferroni nhưng luôn có lực cao hơn hoặc bằng.

### 3.1.5. Kích thước hiệu ứng

| Chỉ số | Công thức | Ý nghĩa |
| --- | --- | --- |
| η² | SS_between / SS_total | Tỉ lệ phương sai do kiểu bia trong mẫu; chệch lên ở mẫu nhỏ |
| ω² | (SS_between − (k − 1)·MS_within) / (SS_total + MS_within) | Ước lượng ít chệch hơn của tỉ lệ đó trong tổng thể |
| ω² Welch | (k − 1)(F_W − 1) / [(k − 1)(F_W − 1) + N] | Phiên bản dùng thống kê Welch; trọng số nᵢ/sᵢ² nên nghiêng về các kiểu đồng nhất bên trong |
| ε² | H / (N − 1) | Phiên bản dựa trên hạng của Kruskal–Wallis |

**Công cụ tính.**
- η², ω² (kèm khoảng tin cậy 95%), Cohen's f và ε² được tính bằng package `effectsize` (Ben-Shachar và cộng sự, 2020).
- `effectsize` không có ω² Welch, nên ω² Welch được tính trực tiếp theo công thức trên. Khoảng tin cậy của nó dựa trên phân phối F không trung tâm (Steiger, 2004). Vì bậc tự do mẫu số của Welch không nguyên, khoảng này chỉ là xấp xỉ.

**Cách đọc.** Ngưỡng tham khảo của Cohen: 0,01 (nhỏ), 0,06 (trung bình), 0,14 (lớn).

### 3.1.6. Phân tích thành phần chính (PCA)

PCA tìm các tổ hợp tuyến tính trực giao của p biến chuẩn hóa. Tổ hợp thứ nhất có phương sai lớn nhất; tổ hợp thứ hai có phương sai lớn nhất trong phần còn lại; và cứ thế tiếp tục. Lời giải là phân tích phổ của ma trận tương quan R = VΛVᵀ:

- **eigenvalue** λⱼ là phương sai của thành phần j, với Σλⱼ = p;
- **hệ số tải (loading)** của biến i trên trục j là tương quan giữa biến và trục, bằng vᵢⱼ√λⱼ;
- **đóng góp (%)** của biến i cho trục j bằng 100·vᵢⱼ²;
- **cos²**, tức bình phương hệ số tải, đo chất lượng biểu diễn của biến trên trục.

Báo cáo tách hai câu hỏi khác nhau:
- **Bao nhiêu trục vượt mức nhiễu?** Câu hỏi này được trả lời bằng phân tích song song của Horn (1965): so λ với phân phối eigenvalue khi các biến bị hoán vị độc lập. Tiêu chí Kaiser (λ > 1) và mô hình broken stick được báo cáo để tham chiếu.
- **Bao nhiêu trục được diễn giải?** Câu hỏi này dựa trên điểm gãy (elbow) của scree plot và khả năng diễn giải các hệ số tải. Vị trí điểm gãy phụ thuộc cách đọc đồ thị, nên báo cáo mô tả nó bằng lời.

Trong MFA, mỗi khối được chia cho √λ₁ của PCA riêng khối đó (Escofier & Pagès, 1994), nên PCA từng khối là bước nền của MFA.

---

## 3.2. Dữ liệu và kiểm tra giả định

### 3.2.1. Thiết kế phân tích ANOVA

| Thành phần | Mô tả |
| --- | --- |
| Chỉ tiêu xác định trước (đề cương, mục 5, phương pháp 3) | Ethanol (% v/v) và pH thuộc khối hóa học; vị đắng (`bitternes`) và body thuộc khối cảm quan |
| Dữ liệu | Giá trị gốc trong `master_dataset.csv`; cả 4 chỉ tiêu đều không thiếu ô nào |
| Kiểu bia trong phân tích chính | 20 kiểu có ít nhất 5 mẫu, tổng 243 mẫu |
| Kiểu bia bị loại | Brut (4 mẫu), Faro (3 mẫu): quá ít mẫu để ước lượng phương sai của kiểu. Hai kiểu này được đưa lại trong phân tích độ nhạy |
| Kiểm định chính | Welch ANOVA, chọn trước khi xem dữ liệu |
| Kiểm định đối chiếu | ANOVA cổ điển, Kruskal–Wallis |
| Hiệu chỉnh nhiều kiểm định | Holm, m = 4 chỉ tiêu, áp dụng riêng cho từng loại kiểm định |
| Mức ý nghĩa | α = 0,05 |

Bốn chỉ tiêu được chọn trước, mỗi khối hai chỉ tiêu, để tránh chọn lọc kết quả trong 120 biến. Vì vậy kết luận chỉ áp dụng cho bốn chỉ tiêu này. Dữ liệu có hai cột "đắng": `bitterness` là độ đắng đo bằng thiết bị, thuộc khối hóa học; `bitternes` (giữ đúng chính tả của dữ liệu gốc) là vị đắng do hội đồng nếm đánh giá. Đề cương yêu cầu *vị đắng*, nên nhóm dùng cột cảm quan `bitternes`.

**Vì sao chọn ngưỡng 5 mẫu.** Với giả định phân phối chuẩn, khoảng 95% của SD ước lượng từ n mẫu là:

| n | khoảng 95% của SD ước lượng |
| --- | --- |
| 3 | 0,16σ – 1,92σ |
| 5 | 0,35σ – 1,67σ |
| 10 | 0,55σ – 1,45σ |

Welch dùng phương sai riêng của từng kiểu làm trọng số, nên các kiểu quá nhỏ làm kiểm định kém ổn định. Ngưỡng 5 là lựa chọn thực hành, không phải quy tắc chuẩn. Phân tích độ nhạy (mục 3.4) cho thấy kết luận không phụ thuộc vào ngưỡng này.

### 3.2.2. Tính độc lập

Mỗi dòng dữ liệu là một sản phẩm bia khác nhau, nên các quan sát độc lập về mặt thiết kế. Tuy vậy, đề cương ghi nhận rằng các buổi nếm được tổ chức theo kiểu bia. Ở hai chỉ tiêu cảm quan, hiệu ứng buổi nếm (nếu có) vì thế trùng với hiệu ứng kiểu bia, và ANOVA không tách được hai hiệu ứng này.

### 3.2.3. Phân phối chuẩn của phần dư

**Bảng 3.1.** Shapiro–Wilk trên phần dư của mô hình ANOVA.

| Chỉ tiêu | Shapiro–Wilk W | p | Độ lệch | Độ nhọn dư |
| --- | --- | --- | --- | --- |
| Ethanol | 0,982 | 0,0040 | 0,35 | 1,15 |
| pH | 0,961 | 3,6 × 10⁻⁶ | 0,85 | 1,83 |
| Vị đắng | 0,966 | 1,4 × 10⁻⁵ | 0,68 | 2,05 |
| Body | 0,997 | 0,950 | −0,01 | 0,17 |

![Hình 3.1](../../results/anova_welch/figures/anova_residual_qq.png)

**Hình 3.1.** Biểu đồ Q-Q của phần dư, chuẩn hóa theo sai số chuẩn của ANOVA.

*Đọc hình:*
- Phần dư của ethanol, pH và vị đắng lệch chuẩn có ý nghĩa thống kê. Sai lệch chủ yếu nằm ở đuôi phải: vài chai có giá trị cao hơn hẳn trung bình kiểu bia của chúng, còn phần thân phân phối bám sát đường chuẩn.
- Phần dư của body không lệch chuẩn đáng kể.
- Với N = 243, ANOVA và Welch chịu được mức lệch này. Kruskal–Wallis, vốn không cần giả định chuẩn, được chạy kèm để đối chiếu.

Shapiro–Wilk chạy riêng cho từng kiểu bia (`assumption_shapiro_by_style.csv`) chỉ mang tính mô tả. Mỗi kiểu chỉ có 5–31 mẫu, nên lực kiểm định rất thấp; ngoài ra 80 kiểm định ở α = 0,05 sẽ cho khoảng 4 kết quả dương tính giả ngay cả khi dữ liệu chuẩn.

### 3.2.4. Đồng nhất phương sai

**Bảng 3.2.** Levene (Brown–Forsythe) và tỉ số SD lớn nhất/nhỏ nhất giữa các kiểu bia.

| Chỉ tiêu | Levene F | p | SD nhỏ nhất (kiểu) | SD lớn nhất (kiểu) | Tỉ số SD | P(tỉ số ≥ quan sát khi phương sai bằng nhau) |
| --- | --- | --- | --- | --- | --- | --- |
| Ethanol | 1,93 | 0,013 | 0,500 (Scotch) | 1,916 (Amber) | 3,8 | 0,12 |
| pH | 0,88 | 0,603 | 0,045 (Scotch) | 0,160 (Stout/Porter) | 3,6 | 0,16 |
| Vị đắng | 1,02 | 0,441 | 0,154 (West Flanders ale) | 0,673 (Saison) | 4,4 | 0,06 |
| Body | 0,65 | 0,860 | 0,228 (Lambic) | 0,510 (Christmas) | 2,2 | 0,79 |

**Levene.** Kiểm định bác bỏ giả thuyết phương sai đồng nhất ở ethanol. Ở ba chỉ tiêu còn lại không có bằng chứng phương sai khác nhau. Tuy vậy, với các kiểu chỉ có 5–10 mẫu, Levene có lực thấp, nên "không bác bỏ" không có nghĩa là phương sai bằng nhau.

**Tỉ số SD.** Quy tắc kinh nghiệm "tỉ số SD > 2 thì vi phạm" không áp dụng được ở đây. Nhóm mô phỏng 5000 lần dữ liệu chuẩn có phương sai **bằng nhau**, với đúng cỡ mẫu các kiểu bia (5–31). Tỉ số SD vẫn vượt 2 trong 92% số lần, với trung vị 2,67. Cột cuối Bảng 3.2 cho thấy các tỉ số quan sát (2,2–4,4) không bất thường so với mức ngẫu nhiên.

**Lựa chọn kiểm định.** Welch ANOVA được chọn **trước** làm kiểm định chính. Lý do không phải kết quả Levene, mà là cỡ nhóm rất không đều (5–31 mẫu): trong điều kiện đó, F cổ điển nhạy với cả sai lệch phương sai nhỏ mà Levene không phát hiện được. Cách "chạy Levene rồi mới chọn kiểm định" cũng làm sai lệch mức sai lầm tổng thể, nên nhóm không dùng. Đề cương cũng ghi rõ "dùng Welch khi phương sai không đồng nhất".

---

## 3.3. Kết quả ANOVA và Welch ANOVA

**Bảng 3.3.** Ba kiểm định trên 20 kiểu bia (243 mẫu). Giá trị p đã hiệu chỉnh Holm (m = 4), riêng cho từng loại kiểm định.

| Chỉ tiêu | ANOVA cổ điển | p (Holm) | **Welch ANOVA** | **p (Holm)** | Kruskal–Wallis | p (Holm) |
| --- | --- | --- | --- | --- | --- | --- |
| Ethanol | F(19; 223) = 34,1 | 1,2 × 10⁻⁵⁴ | F(19; 61,0) = 35,9 | 1,3 × 10⁻²⁵ | H(19) = 165,6 | 8,3 × 10⁻²⁵ |
| pH | F(19; 223) = 29,4 | 1,0 × 10⁻⁴⁹ | F(19; 61,5) = 39,1 | 1,2 × 10⁻²⁶ | H(19) = 153,9 | 1,2 × 10⁻²² |
| Vị đắng | F(19; 223) = 15,1 | 2,0 × 10⁻³⁰ | F(19; 62,1) = 28,1 | 3,4 × 10⁻²³ | H(19) = 139,7 | 4,1 × 10⁻²⁰ |
| Body | F(19; 223) = 17,3 | 1,1 × 10⁻³³ | F(19; 60,9) = 14,3 | 8,4 × 10⁻¹⁶ | H(19) = 136,2 | 9,9 × 10⁻²⁰ |

Cả ba kiểm định đều bác bỏ H₀ ở cả bốn chỉ tiêu. Giá trị p hiệu chỉnh lớn nhất của kiểm định chính (Welch, body) là 8,4 × 10⁻¹⁶. **Ở cả bốn chỉ tiêu, các kiểu bia không có cùng trung bình.**

Kết luận này vững trước các lựa chọn phương pháp. Welch không cần phương sai bằng nhau, Kruskal–Wallis không cần phân phối chuẩn, và cả ba kiểm định đều cho p cực nhỏ.

Bậc tự do mẫu số của Welch (khoảng 61) nhỏ hơn nhiều so với ANOVA cổ điển (223), vì Welch phải ước lượng 20 phương sai riêng thay vì một phương sai chung. Đây là lý do p của Welch lớn hơn p của ANOVA cổ điển nhiều bậc.

![Hình 3.2](../../results/anova_welch/figures/anova_style_distributions.png)

**Hình 3.2.** Phân phối bốn chỉ tiêu theo kiểu bia. Chấm xám là từng chai. Chấm xanh là trung bình của kiểu kèm khoảng tin cậy 95%. Trong mỗi ô, các kiểu bia được sắp theo trung bình.

**Bảng 3.4.** Các kiểu bia ở hai đầu của mỗi chỉ tiêu (trung bình theo kiểu).

| Chỉ tiêu | Cao nhất | Thấp nhất |
| --- | --- | --- |
| Ethanol (% v/v) | Strong ale (9,96), Tripel (8,79) | Low/No alcohol (1,21), Fruitbeer (3,34) |
| pH | Stout/Porter (4,38), Low/No alcohol (4,28) | Lambic (3,78), Fruitbeer (3,87) |
| Vị đắng (điểm chuẩn hóa) | Hoppy (1,01), Brett/cofermented (0,63) | Fruitbeer (−1,10), Low/No alcohol (−1,05) |
| Body (điểm chuẩn hóa) | Christmas (0,76), Strong ale (0,71) | Low/No alcohol (−1,19), Fruitbeer (−0,75) |

Bảng 3.4 chỉ mang tính mô tả. Đề cương không yêu cầu so sánh hậu kiểm (post hoc) từng cặp; với 20 kiểu bia, mỗi chỉ tiêu sẽ có 190 cặp. Vì vậy có thể nói "Strong ale có trung bình ethanol cao nhất", nhưng không khẳng định hai kiểu cụ thể nào khác nhau có ý nghĩa thống kê.

---

## 3.4. Hiệu chỉnh Holm và kích thước hiệu ứng

**Bảng 3.5.** Kích thước hiệu ứng của kiểu bia trên từng chỉ tiêu.

| Chỉ tiêu | η² | ω² ANOVA [CI 95%] | **ω² Welch [CI 95%]** | ε² Kruskal–Wallis | Cohen's f |
| --- | --- | --- | --- | --- | --- |
| Ethanol | 0,74 | 0,72 [0,66; 0,76] | 0,73 [0,64; 0,80] | 0,68 | 1,70 |
| pH | 0,71 | 0,69 [0,62; 0,73] | 0,75 [0,66; 0,81] | 0,64 | 1,58 |
| Vị đắng | 0,56 | 0,52 [0,42; 0,58] | 0,68 [0,57; 0,75] | 0,58 | 1,14 |
| Body | 0,60 | 0,56 [0,46; 0,61] | 0,51 [0,38; 0,61] | 0,56 | 1,21 |

![Hình 3.3](../../results/anova_welch/figures/anova_effect_sizes.png)

**Hình 3.3.** Bốn thước đo kích thước hiệu ứng cho từng chỉ tiêu. Đoạn thẳng là khoảng tin cậy 95%; vùng tô xám là mức "lớn" theo Cohen (≥ 0,14), chỉ áp dụng cho η² và ω² (ANOVA).

*Nhận xét:*

1. **Hiệu chỉnh Holm không làm thay đổi kết luận nào.** Giá trị p chưa hiệu chỉnh nhỏ đến mức nhân với tối đa m = 4 vẫn còn rất xa ngưỡng α.
2. **Kiểu bia giải thích phần lớn biến thiên của cả bốn chỉ tiêu, khoảng 50–75%.** Cận dưới nhỏ nhất của khoảng tin cậy 95% của ω² cổ điển (tỉ lệ phương sai) là 0,42 (vị đắng), vẫn gấp 3,0 lần ngưỡng "lớn" 0,14 của Cohen (ω² Welch dùng trọng số nᵢ/sᵢ² nên không đối chiếu trực tiếp với ngưỡng 0,14). Mọi thước đo (η², ω², ω² Welch, ε²) đều cho cùng một kết luận.
3. **Không xếp hạng các chỉ tiêu.**
   - Theo ước lượng điểm của ω² Welch, thứ tự là pH (0,75) > ethanol (0,73) > vị đắng (0,68) > body (0,51).
   - Khoảng tin cậy của body không chồng với khoảng tin cậy của pH và ethanol. Khoảng tin cậy của vị đắng chồng với cả pH lẫn ethanol.
   - Các khoảng này tính trên cùng các chai nên không độc lập với nhau, và việc chúng có chồng nhau hay không không thay được một kiểm định so sánh trực tiếp. Vì vậy nhóm **không kết luận** chỉ tiêu nào gắn với kiểu bia chặt hơn, và đặc biệt không kết luận rằng khối hóa học gắn với kiểu bia chặt hơn khối cảm quan.
4. **ω² cổ điển và ω² Welch chênh nhau nhiều nhất ở vị đắng** (0,52 so với 0,68). Welch cho trọng số lớn hơn các kiểu bia đồng nhất bên trong (SD nhỏ), nên hai thước đo trả lời hai câu hỏi hơi khác nhau. Nhóm báo cáo cả hai.

### Độ nhạy: đưa lại tất cả các kiểu bia

**Bảng 3.6.** Welch ANOVA trên 20 kiểu (phân tích chính) và trên đủ 22 kiểu (250 mẫu).

| Chỉ tiêu | p Welch (Holm), 20 kiểu | p Welch (Holm), 22 kiểu | ω² Welch, 20 kiểu | ω² Welch, 22 kiểu |
| --- | --- | --- | --- | --- |
| Ethanol | 1,3 × 10⁻²⁵ | 5,2 × 10⁻²³ | 0,73 | 0,73 |
| pH | 1,2 × 10⁻²⁶ | 1,3 × 10⁻²³ | 0,75 | 0,74 |
| Vị đắng | 3,4 × 10⁻²³ | 2,4 × 10⁻²¹ | 0,68 | 0,68 |
| Body | 8,4 × 10⁻¹⁶ | 3,5 × 10⁻¹⁵ | 0,51 | 0,53 |

Đưa lại Brut và Faro không làm đổi kết luận, và kích thước hiệu ứng chênh không quá 0,02. Ngưỡng 5 mẫu giúp phép tính ổn định hơn về phương pháp, nhưng không phải lý do khiến kết quả có ý nghĩa.

---

## 3.5. PCA khối hóa học

### 3.5.1. Dữ liệu và thiết lập PCA

| Thành phần | Khối hóa học | Khối cảm quan |
| --- | --- | --- |
| Số mẫu | 250 | 250 |
| Số biến hoạt động | 70 | 50 |
| Ô thiếu, điền bằng trung bình toàn mẫu (như Q1) | 69 | 0 |
| Chuẩn hóa | Mỗi biến về phương sai 1 | Mỗi biến về phương sai 1 |

- **Chuẩn hóa là bắt buộc** (`scale.unit = TRUE` trong FactoMineR), vì các biến hóa học có đơn vị rất khác nhau: mg/L, g/L, % v/v, EBC, pH.
- **Tập biến** giống hệt tập biến của MFA ở Q1. Các cột mã sản phẩm không tham gia.
- **Kiểu bia không tham gia dựng trục.** Biến này chỉ dùng sau đó để đọc kết quả, qua η² và trung vị điểm của từng kiểu.

### 3.5.2. Các trục chính

**Bảng 3.7.** Ba trục đầu của PCA hóa học.

| Trục | % phương sai | η² theo kiểu bia | Biến dẫn đầu (hệ số tải) | Kiểu bia thấp nhất → cao nhất (trung vị điểm, kiểu ≥ 5 mẫu) |
| --- | --- | --- | --- | --- |
| 1 | 14,8% | 0,13 | `Z.nerolidol` (+0,89), `E.caryophyllene` (+0,84), `styrene` (+0,82), `ethyl.butyrate` (+0,80) | Low/No alcohol (−2,43), Pils/Lager (−1,89) → Strong ale (0,48), Christmas (0,04) |
| 2 | 12,5% | 0,74 | `ethanol..v.v.` (+0,86), `kcalperc` (+0,77), `isopentyl_acetate` (+0,75), `isobutyl_acetate` (+0,73) | Fruitbeer (−6,38), Low/No alcohol (−5,29) → Strong ale (3,97), Tripel (2,35) |
| 3 | 6,8% | 0,65 | `lactic_acid.mg.L.` (+0,73), `acetic_acid.g.L.` (+0,67), `ethyl_isovalerate` (+0,67), `pH` (−0,48) | Low/No alcohol (−2,48), Wheat (−2,36) → Kriek (5,00), Lambic (3,59) |

- **Dim 1, hợp chất thơm dạng vết:** sesquiterpen (nerolidol, caryophyllene), styrene, ester mạch ngắn và hợp chất "xanh" (3Z-hexenol). Đây là trục của **vài chai có nồng độ hợp chất vết rất cao**, không phải một xu hướng chung của mẫu.
- **Dim 2, cường độ lên men:** ethanol, năng lượng, rượu bậc cao, ester acetate và glycerol cùng tăng. Trục này tách các kiểu bia nhẹ hoặc không cồn khỏi các kiểu bia mạnh.
- **Dim 3, độ chua:** acid lactic và acid acetic tăng, pH giảm. Trục này tách nhóm bia chua lên men tự nhiên (Kriek, Lambic, West Flanders ale) khỏi phần còn lại.

![Hình 3.4](../../results/pca/figures/pca_chemical_individuals_style.png)

**Hình 3.4.** Các chai trên mặt phẳng Dim 1–2 của PCA hóa học. Chấm xám là từng chai, chấm xanh là trung vị của từng kiểu bia (dấu * là kiểu dưới 5 mẫu), vòng tròn rỗng là các chai có ảnh hưởng lớn.

**Dim 1 bị vài chai chi phối.** Nếu mọi chai đóng góp như nhau, mỗi chai chiếm 0,4% của một trục. Ở Dim 1:
- có 6 chai vượt ngưỡng 5%, thuộc các kiểu Fruitbeer, Hoppy, Blond, Brut, Christmas và Tripel (Hình 3.4);
- riêng chai `5425100322608` (Fruitbeer) đóng góp 41,9%, và chai này có điểm z lớn hơn 5 trên 15 biến hóa học cùng lúc;
- η² của Dim 1 theo kiểu bia chỉ là 0,13. Ngay cả kiểu Fruitbeer cũng không nằm cao trên trục: trung bình Dim 1 của kiểu là 3,93 nhưng trung vị chỉ là −0,60 (8 mẫu), vì một chai kéo trung bình lên.

Như vậy, Dim 1 **không phải** một hướng phân biệt các kiểu bia. Vì lý do này, trọng tâm kiểu bia được tính bằng **trung vị**, và chỉ các kiểu có ít nhất 5 mẫu được xét. Ngược lại, Dim 2 và Dim 3 gắn chặt với kiểu bia (η² = 0,74 và 0,65). Đây là hai trục hóa học có ý nghĩa sản phẩm rõ nhất.

---

## 3.6. PCA khối cảm quan

**Bảng 3.8.** Ba trục đầu của PCA cảm quan.

| Trục | % phương sai | η² theo kiểu bia | Biến dẫn đầu (hệ số tải) | Kiểu bia thấp nhất → cao nhất (trung vị điểm, kiểu ≥ 5 mẫu) |
| --- | --- | --- | --- | --- |
| 1 | 17,3% | 0,70 | `alcohol` (+0,81), `F_hops_all` (+0,79), `body` (+0,77), `bitternes` (+0,75) | Low/No alcohol (−4,94), Fruitbeer (−4,56) → Strong ale (3,43), Hoppy (3,19) |
| 2 | 13,0% | 0,38 | `F_esters_all` (+0,67), `F_esters_isoaa` (+0,65), `sweetness` (+0,60), `A_esters_all` (+0,60) | Brett/cofermented (−2,92), Hoppy (−2,72) → Scotch (2,99), Christmas (2,51) |
| 3 | 10,8% | 0,28 | `A_esters_all` (+0,58), `F_hops_tropical` (+0,57), `A_hops_tropical` (+0,56), `A_esters_fruity` (+0,52) | Pils/Lager (−2,47), Low/No alcohol (−2,34) → Fruitbeer (2,88), Kriek (2,10) |

- **Dim 1, độ mạnh và độ đắng:** cảm nhận cồn, thân bia (body), vị đắng, hương vị hoa bia và hậu vị cùng tăng. Trục này gắn mạnh với kiểu bia (η² = 0,70). Như vậy hội đồng nếm phân biệt các kiểu bia trước hết theo độ mạnh, độ đắng và thân bia.
- **Dim 2:** nhóm **ester, vị ngọt, caramel** đối lập với nhóm **hoa bia (cam chanh, tổng thể, noble), vị đắng và mùi barnyard**.
- **Dim 3:** **hương trái cây/nhiệt đới** (ester, hoa bia nhiệt đới) đối lập với **hương mạch nha**.

![Hình 3.5](../../results/pca/figures/pca_sensory_individuals_style.png)

**Hình 3.5.** Các chai và trung vị kiểu bia trên mặt phẳng Dim 1–2 của PCA cảm quan. Quy ước như Hình 3.4.

**Khác với khối hóa học, không có chai nào chi phối khối cảm quan.** Đóng góp lớn nhất của một chai cho Dim 1–2 chỉ là 4,8%, và không chai nào vượt ngưỡng 5%. Điều này phù hợp với hình dạng phân phối: chỉ 6/50 biến cảm quan có độ lệch (skewness) > 3, so với 39/70 biến hóa học.

---

## 3.7. Eigenvalue, phương sai giải thích và đóng góp của biến

### 3.7.1. Eigenvalue, số trục vượt ngưỡng và số trục được diễn giải

**Bảng 3.9.** Sáu eigenvalue đầu và các ngưỡng tham chiếu.

| Trục | Hóa học: λ | % (tích lũy) | Ngưỡng song song | Broken stick | Cảm quan: λ | % (tích lũy) | Ngưỡng song song | Broken stick |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 10,36 | 14,8% (14,8%) | 2,53 | 4,83 | 8,65 | 17,3% (17,3%) | 2,11 | 4,50 |
| 2 | 8,77 | 12,5% (27,3%) | 2,27 | 3,83 | 6,51 | 13,0% (30,3%) | 1,97 | 3,50 |
| 3 | 4,74 | 6,8% (34,1%) | 2,15 | 3,33 | 5,42 | 10,8% (41,1%) | 1,88 | 3,00 |
| 4 | 4,23 | 6,0% (40,1%) | 2,05 | 3,00 | 3,32 | 6,6% (47,8%) | 1,80 | 2,67 |
| 5 | 3,06 | 4,4% (44,5%) | 1,99 | 2,75 | 2,71 | 5,4% (53,2%) | 1,74 | 2,42 |
| 6 | 2,52 | 3,6% (48,1%) | 1,93 | 2,55 | 2,05 | 4,1% (57,3%) | 1,68 | 2,22 |

**Bảng 3.10.** Số trục theo từng tiêu chí và số trục được diễn giải.

| Tiêu chí | Hóa học | Cảm quan |
| --- | --- | --- |
| Số trục vượt ngưỡng phân tích song song (Horn; 500 hoán vị; phân vị 95%) | 9 | 8 |
| **Số trục được diễn giải trong báo cáo** | **3** | **3** |
| Kaiser (λ > 1), để tham chiếu | 19 | 12 |
| Broken stick, để tham chiếu | 5 | 5 |
| Số trục để đạt 50% phương sai | 7 | 5 |
| Số trục để đạt 70% phương sai | 16 | 11 |

*Nhận xét:*

- **Hai trục đầu giải thích ít phương sai:** 27,3% ở khối hóa học, 30,3% ở khối cảm quan. Phương sai trải trên nhiều trục, đúng với dữ liệu gồm nhiều hợp chất đo độc lập. Mặt phẳng Dim 1–2 chỉ là một lát cắt, không phải bức tranh đầy đủ.
- **Số trục vượt ngưỡng và số trục được diễn giải.** Phân tích song song cho thấy 9 thành phần hóa học và 8 thành phần cảm quan vượt ngưỡng tham chiếu từ dữ liệu hoán vị. Báo cáo tập trung diễn giải ba thành phần đầu của mỗi khối, giải thích lần lượt 34,1% và 41,1% phương sai. Riêng ở khối hóa học, dù eigenvalue giảm mạnh từ PC2 sang PC3, PC3 vẫn được trình bày vì các hệ số tải gợi ý một hướng liên quan đến độ chua. Điểm trên trục này cũng tương quan với PC4 cảm quan (|r| = 0,59).
- **Điểm gãy trên scree plot** (mô tả bằng lời, vì vị trí của nó phụ thuộc cách đọc đồ thị):
  - Ở khối hóa học, eigenvalue giảm mạnh nhất từ PC2 sang PC3 (8,77 → 4,74). Các mức giảm sau đó đều nhỏ hơn.
  - Ở khối cảm quan, ba eigenvalue đầu (8,65; 6,51; 5,42) tách khỏi phần còn lại, và mức giảm lớn nhất nằm giữa PC3 và PC4 (5,42 → 3,32).
- **Kaiser giữ quá nhiều trục** (19 và 12). Với số biến lớn, nhiễu thuần cũng tạo ra eigenvalue lớn hơn 1; ở khối hóa học, ngưỡng song song cho trục 1 đã là 2,53. Broken stick (5 và 5 trục) là một cận dưới thận trọng.
- **Trọng số MFA:** λ₁ = 10,36 (hóa học) và 8,65 (cảm quan) là các giá trị MFA dùng để cân bằng hai khối ở Q1.

### 3.7.2. Đóng góp của biến

Nếu mọi biến đóng góp như nhau, mỗi biến chiếm 100/70 = 1,43% một trục ở khối hóa học và 100/50 = 2,00% ở khối cảm quan. Trên Dim 1, biến dẫn đầu đóng góp 7,7% ở khối hóa học và 7,6% ở khối cảm quan. Như vậy mỗi trục được tạo bởi một **nhóm biến cùng biến thiên**, không phải bởi một biến đơn lẻ. Hệ số tải, cos² và mức đóng góp của mọi trục có trong các bảng `pca_*_variable_*.csv` (Phụ lục).

### 3.7.3. Biến gần trùng nhau

**Bảng 3.11.** Các cặp biến cùng khối có |r| Pearson ≥ 0,9.

| Khối | Cặp biến | Pearson r | Spearman ρ |
| --- | --- | --- | --- |
| Hóa học | `E.caryophyllene` – `Z.nerolidol` | 0,971 | 0,383 |
| Hóa học | `hexyl.acetate` – `E.caryophyllene` | 0,945 | 0,141 |
| Cảm quan | `stale_hops` – `barnyard` | 0,979 | 0,966 |

- **Cặp hóa học:** Pearson rất cao nhưng Spearman thấp. Tương quan này không phải một xu hướng chung, mà do vài chai có nồng độ cực cao của cả hai hợp chất cùng lúc. Đây cũng chính là các biến dẫn đầu Dim 1 hóa học.
- **Cặp cảm quan:** cả Pearson lẫn Spearman đều gần 1. Hai thuộc tính có nghĩa khác nhau (hoa bia cũ và mùi chuồng trại) mà gần như trùng nhau là điều bất thường, có thể do dữ liệu nguồn. Nhóm giữ nguyên dữ liệu thô và ghi nhận rằng trong PCA chuẩn hóa, cặp này tương đương một biến được tính hai lần.

---

## 3.8. Scree plot và biplot

![Hình 3.6](../../results/pca/figures/pca_chemical_scree.png)

**Hình 3.6.** Scree plot của PCA hóa học. Các ký hiệu:
- cột màu: trục vượt ngưỡng hoán vị (phân tích song song); cột xám: trục không vượt;
- dải nền tô nhạt, ghi "Báo cáo diễn giải PC1–PC3": ba trục được diễn giải trong báo cáo;
- đường đứt nét có chấm: ngưỡng phân tích song song;
- đường gạch dài: kỳ vọng theo mô hình que gãy (broken stick);
- đường chấm: ngưỡng Kaiser.

![Hình 3.7](../../results/pca/figures/pca_sensory_scree.png)

**Hình 3.7.** Scree plot của PCA cảm quan. Quy ước như Hình 3.6.

*Đọc hình:*
- Màu cột cho biết số trục vượt ngưỡng hoán vị: 9 trục ở khối hóa học, 8 trục ở khối cảm quan.
- Dải nền tô nhạt đánh dấu ba trục được diễn giải, chiếm 34,1% phương sai ở khối hóa học và 41,1% ở khối cảm quan.
- Ở khối hóa học, hai trục đầu (14,8% và 12,5%) nổi hẳn so với phần còn lại. PC3 (6,8%) vẫn được diễn giải vì lý do nêu ở mục 3.7.1.
- Ở khối cảm quan, ba trục đầu (17,3%, 13,0%, 10,8%) nổi rõ trước khi đường cong thoải dần.

![Hình 3.8](../../results/pca/figures/pca_chemical_biplot_dim1_dim2.png)

**Hình 3.8.** Biểu đồ kép (biplot) chai – biến trên trục 1–2 của PCA hóa học. Điểm là các chai; mũi tên là 10 biến đóng góp nhiều nhất cho mặt phẳng.

![Hình 3.9](../../results/pca/figures/pca_sensory_biplot_dim1_dim2.png)

**Hình 3.9.** Biểu đồ kép (biplot) chai – biến trên trục 1–2 của PCA cảm quan. Quy ước như Hình 3.8.

*Đọc hình:*
- **Biplot hóa học** có hai nhóm mũi tên gần vuông góc nhau.
  - `ethanol..v.v.` và `kcalperc` hướng theo Dim 2, dọc theo đám mây điểm chính.
  - Tám hợp chất vết (styrene, Z-nerolidol, E-caryophyllene, hexyl acetate, eugenol, ethyl pentanoate, 3Z-hexenol, ethyl butyrate) hướng theo Dim 1, về phía vài chai nằm tách xa đám mây.
  - Hai nhóm gần vuông góc nghĩa là cường độ lên men và nồng độ hợp chất vết gần như không tương quan.
- **Biplot cảm quan**: các chai phân bố đều quanh gốc, không có điểm tách biệt.
  - Cả 10 mũi tên đều hướng về phía dương của Dim 1. Gần trục ngang nhất là `alcohol` và `body`.
  - Theo Dim 2, các mũi tên tách thành hai nhánh. Nhánh trên là ester và mạch nha (`F_esters_all`, `A_malt_all`, `F_malt_all`). Nhánh dưới là hoa bia và vị đắng (`F_hops_all`, `A_hops_all`, `bitternes`).
  - Như vậy Dim 1 là độ mạnh chung, còn Dim 2 phân biệt bia thiên về ester/mạch nha với bia thiên về hoa bia/đắng.

Vòng tròn tương quan và biểu đồ đóng góp của 10 biến dẫn đầu cho Dim 1–3 nằm trong Phụ lục (`pca_*_variables_dim1_dim2`, `pca_*_top_contrib`).

---

## 3.9. Độ nhạy của PCA hóa học

Khi bỏ bớt mẫu hoặc đổi thang đo, các trục có thể đổi thứ tự. Vì vậy mỗi trục gốc được ghép với trục **giống nó nhất** trong PCA mới, đo bằng |r| giữa hai vectơ hệ số tải. |r| gần 1 nghĩa là hướng của trục được giữ lại.

**Bảng 3.12.** Trục ghép được và |r| theo từng kịch bản.

| Kịch bản | Số mẫu dựng trục | Dim 1 gốc → | Dim 2 gốc → | Dim 3 gốc → | Đóng góp lớn nhất của 1 chai |
| --- | --- | --- | --- | --- | --- |
| Gốc | 250 | Dim 1 / 1,00 | Dim 2 / 1,00 | Dim 3 / 1,00 | 41,9% |
| Chai đóng góp nhiều nhất thành cá thể bổ sung | 249 | Dim 1 / 0,83 | Dim 2 / 0,95 | Dim 3 / 0,98 | 26,6% |
| Cả 6 chai ảnh hưởng lớn thành cá thể bổ sung | 244 | Dim 3 / **0,46** | Dim 1 / 0,96 | Dim 3 / 0,71 | 18,5% |
| log(1 + x) cho 59 nồng độ lệch phải (trừ pH) | 250 | Dim 1 / 0,92 | Dim 2 / 0,97 | Dim 3 / 0,96 | 22,5% |

*Nhận xét:*

- **Dim 1 không vững.** Khi đưa 6 chai ảnh hưởng lớn (2,4% mẫu) thành cá thể bổ sung, Dim 1 gốc không còn tương ứng với trục nào (|r| tốt nhất = 0,46). Trục hợp chất vết gần như chỉ tồn tại nhờ 6 chai này. Biến đổi log giữ được hướng của Dim 1 (|r| = 0,92), nhưng một chai vẫn đóng góp 22,5%, nên log không chứng minh được rằng trục này độc lập với các chai đó.
- **Dim 2 vững trong mọi kịch bản** (|r| ≥ 0,95). Khi bỏ 6 chai, Dim 2 gốc trở thành Dim 1 mới (|r| = 0,96). Trục cường độ lên men là cấu trúc hóa học chính của bia Bỉ trong mẫu này.
- **Dim 3 vững vừa phải.** |r| giảm còn 0,71 khi bỏ 6 chai, nên cần đọc thận trọng hơn Dim 2.
- **Khối cảm quan:** bỏ chai đóng góp nhiều nhất không làm đổi các trục (|r| ≥ 0,999 cho Dim 1–3).

Các chai cực đoan là sản phẩm thật chứ không phải lỗi đo, nên phân tích chính vẫn giữ chúng. Tuy vậy, Dim 1 hóa học không được diễn giải như một chiều hương vị chung.

**Hệ quả cho MFA.** MFA gán cho mỗi biến hóa học trọng số 1/λ₁, mà λ₁ chính là eigenvalue của Dim 1 hóa học, tức trục bị vài chai chi phối. Vì vậy trọng số của khối hóa học trong MFA cũng phụ thuộc một phần vào các chai này. Cần lưu ý điểm này khi diễn giải mức đóng góp của khối hóa học ở Q1.

---

## 3.10. Liên hệ giữa hai khối: cầu nối sang MFA

![Hình 3.10](../../results/pca/figures/pca_cross_block_score_correlation.png)

**Hình 3.10.** Tương quan giữa điểm của 5 trục hóa học và 5 trục cảm quan, tính trên cùng 250 chai. Dấu của một trục PCA là tùy ý, nên chỉ đọc độ lớn.

| Cặp trục | r | Diễn giải |
| --- | --- | --- |
| Hóa học Dim 2 × cảm quan Dim 1 | 0,71 | Cường độ lên men đo bằng thiết bị (ethanol, ester acetate) trùng với độ mạnh, thân bia và độ đắng do hội đồng nếm cảm nhận |
| Hóa học Dim 3 × cảm quan Dim 4 | 0,59 | Độ chua đo được (acid lactic, acid acetic) tương ứng với vị chua cảm nhận được (`acetic`, `acidity`, `lactic`) |
| Hóa học Dim 5 × cảm quan Dim 2 | −0,50 | Một nhóm ester hóa học (octyl acetate, ethyl decanoate, ethyl octanoate, có hệ số tải trái dấu nhau) liên hệ với trục ester – ngọt cảm quan; chiều cụ thể khó diễn giải hơn hai cặp trên |
| Hóa học Dim 1 × mọi trục cảm quan | ≤ 0,15 | Nồng độ cực cao của các hợp chất vết ở vài chai không chuyển thành một hướng cảm nhận chung |

PCA của từng khối được dựng riêng, không nhằm tối đa hóa sự đồng thuận giữa hai khối. Thứ tự trục ở mỗi khối chỉ phản ánh phương sai nội khối, nên trục mạnh nhất của khối này có thể ghép với trục thứ hai của khối kia. Đây là lý do đề tài cần MFA, phương pháp cân bằng hai khối rồi tìm trục chung. PCA cho thấy trước hai phần cấu trúc chung mà MFA (Q1) cần tìm lại: **trục cường độ lên men / độ mạnh** và **trục độ chua**.

---

## 3.11. Hạn chế

1. **Hiệu ứng buổi nếm.** Kiểu bia gắn với buổi nếm, nên hiệu ứng kiểu bia trên hai chỉ tiêu cảm quan có thể lẫn hiệu ứng buổi nếm.
2. **Phạm vi chỉ tiêu.** Bốn chỉ tiêu ANOVA được chọn trước theo đề cương, và kết luận không mở rộng cho toàn bộ 120 biến. Không có so sánh hậu kiểm từng cặp kiểu bia.
3. **Cỡ mẫu không đều.** Các kiểu bia có từ 5 đến 31 mẫu sau khi lọc. Trung bình và trọng tâm PCA của các kiểu nhỏ kém chính xác.
4. **Trọng số trong PCA chuẩn hóa.** PCA chuẩn hóa cho mọi biến trọng số như nhau, nên các hợp chất vết có phân phối lệch nặng có thể tạo ra trục lớn chỉ từ vài mẫu (mục 3.9). Biến đổi log chỉ được dùng làm kiểm tra độ nhạy, để giữ cùng thang dữ liệu với MFA ở Q1.
5. **Điền ô thiếu.** 69 ô thiếu hóa học được điền bằng trung bình toàn mẫu. Cách này kéo các mẫu thiếu về gốc tọa độ và làm giảm nhẹ phương sai.
6. **Liên hệ thống kê, không phải nhân quả.** Tương quan điểm PC giữa hai khối là thống kê mô tả. Kiểm định chính thức sự đồng thuận là hệ số RV ở Q1 và Q2.

---

## 3.12. Kết luận mục III

1. **Kiểu bia chi phối mạnh cả hai khối.** Ethanol, pH, vị đắng và body đều khác biệt rất rõ giữa các kiểu bia (Welch, Holm: p ≤ 8,4 × 10⁻¹⁶). Kiểu bia giải thích khoảng 50–75% biến thiên (ω² Welch 0,51–0,75). Kết luận vững với cả ba kiểm định và khi đưa lại mọi kiểu bia.
2. **Cấu trúc hóa học chính là cường độ lên men** (Dim 2, η² = 0,74, vững trong mọi kịch bản), tiếp theo là độ chua (Dim 3). Trục lớn nhất (Dim 1) chỉ mô tả 6 sản phẩm cá biệt.
3. **Cấu trúc cảm quan chính là độ mạnh và độ đắng** (Dim 1, η² = 0,70), tiếp theo là ester/ngọt và hương trái cây. Không có chai nào chi phối khối cảm quan.
4. **Hai khối có phần cấu trúc chung rõ rệt.** Cường độ lên men tương quan với độ mạnh cảm nhận (r = 0,71), và độ chua đo được tương quan với vị chua cảm nhận (r = 0,59).

> **Ý nghĩa cho Q1 và Q2:** Hóa học và cảm quan cùng phản ánh một số chiều chung, và các chiều này gắn chặt với kiểu bia. Vì vậy, cần MFA (Q1) để đo mức đồng thuận một cách cân bằng, và cần phân tích within-style (Q2) để kiểm tra phần đồng thuận còn lại sau khi loại chênh lệch trung bình theo kiểu bia.

---

## Tài liệu tham khảo (mục III)

- Ben-Shachar, M. S., Lüdecke, D., & Makowski, D. (2020). effectsize: Estimation of effect size indices and standardized parameters. *Journal of Open Source Software, 5*(56), 2815. https://doi.org/10.21105/joss.02815
- Brown, M. B., & Forsythe, A. B. (1974). Robust tests for the equality of variances. *Journal of the American Statistical Association, 69*, 364–367.
- Delacre, M., Leys, C., Mora, Y. L., & Lakens, D. (2019). Taking parametric assumptions seriously: Arguments for the use of Welch's F-test instead of the classical F-test in one-way ANOVA. *International Review of Social Psychology, 32*(1), 13.
- Escofier, B., & Pagès, J. (1994). Multiple factor analysis (AFMULT package). *Computational Statistics & Data Analysis, 18*(1), 121–140.
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics, 6*, 65–70.
- Horn, J. L. (1965). A rationale and test for the number of factors in factor analysis. *Psychometrika, 30*, 179–185.
- Jolliffe, I. T., & Cadima, J. (2016). Principal component analysis: A review and recent developments. *Philosophical Transactions of the Royal Society A, 374*, 20150202.
- Lê, S., Josse, J., & Husson, F. (2008). FactoMineR: An R package for multivariate analysis. *Journal of Statistical Software, 25*(1), 1–18.
- Steiger, J. H. (2004). Beyond the F test: Effect size confidence intervals and tests of close fit in the analysis of variance and contrast analysis. *Psychological Methods, 9*, 164–182.
- Welch, B. L. (1951). On the comparison of several mean values: An alternative approach. *Biometrika, 38*, 330–336.

---

## Phụ lục: bảng và hình nguồn

| Nội dung | File |
| --- | --- |
| ANOVA, Welch, Kruskal–Wallis, Holm, kích thước hiệu ứng | `results/anova_welch/tables/anova_welch_summary.csv` |
| Giả định | `assumption_residual_normality.csv`, `assumption_levene.csv`, `assumption_shapiro_by_style.csv` |
| Thống kê mô tả theo kiểu bia; kiểu bị loại | `anova_style_descriptives.csv`, `anova_excluded_styles.csv` |
| Độ nhạy ANOVA | `anova_sensitivity_all_styles.csv` |
| Eigenvalue, số trục vượt ngưỡng | `results/pca/tables/pca_*_eigenvalues.csv`, `pca_retention_summary.csv` |
| Hệ số tải, đóng góp, cos² | `pca_*_variable_loadings.csv`, `pca_*_variable_contrib.csv`, `pca_*_variable_cos2.csv`, `pca_*_top_variables.csv` |
| Kiểu bia trên các trục | `pca_*_style_eta2.csv`, `pca_*_style_centroids.csv` |
| Chai có ảnh hưởng lớn; biến gần trùng | `pca_*_influential_individuals.csv`, `pca_*_redundant_pairs.csv` |
| Độ nhạy PCA; liên hệ hai khối | `pca_sensitivity.csv`, `pca_cross_block_score_correlation.csv` |
| Hình 3.1–3.3 | `results/anova_welch/figures/anova_residual_qq`, `anova_style_distributions`, `anova_effect_sizes` (PNG + PDF) |
| Hình 3.4–3.10 | `results/pca/figures/pca_chemical_individuals_style`, `pca_sensory_individuals_style`, `pca_*_scree`, `pca_*_biplot_dim1_dim2`, `pca_cross_block_score_correlation` (PNG + PDF) |
| Hình bổ sung | `pca_*_variables_dim1_dim2` (vòng tròn tương quan), `pca_*_top_contrib` (10 biến dẫn đầu Dim 1–3) |
