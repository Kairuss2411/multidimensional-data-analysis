# V. PHÂN TÍCH WITHIN-STYLE: ĐỒNG THUẬN HÓA HỌC – CẢM QUAN SAU KHI LOẠI ẢNH HƯỞNG KIỂU BIA (Q2)

> Bản nháp báo cáo mục V. Để xem đầy đủ các bảng mở rộng mới nhất (gồm RV2, 10 kịch bản độ nhạy, ghép trục Tucker và RV riêng 13 chủng loại lớn), đối chiếu trực tiếp với [`results/within_style_mfa/tables/q2_summary.md`](../../results/within_style_mfa/tables/q2_summary.md).
> Đường dẫn hình là đường dẫn tương đối từ thư mục `reports/member_4/`. Khi chuyển sang Word, chèn bản PNG; với LaTeX, dùng bản PDF cùng tên.

---

## 5.1. Đặt vấn đề

Ở Q1, MFA trên 250 mẫu bia cho thấy khối hóa học và khối cảm quan có cấu trúc chung đáng kể: RV = 0,354 trên thang chuẩn hóa của Q1. Tuy nhiên, 250 mẫu này thuộc 22 kiểu bia (style), và các kiểu bia khác nhau đồng thời về cả thành phần lẫn cảm nhận. Ví dụ, trong dữ liệu này, nhóm Hoppy có độ đắng đo được và điểm cảm quan hương hoa bia (`A_hops_all`, `F_hops_all`) cao hơn hẳn các kiểu khác. Nhóm Tripel có hàm lượng ester acetate (isopentyl acetate, isobutyl acetate) cao hơn trung bình.

Vì vậy, mức đồng thuận ở Q1 có thể phản ánh chủ yếu **sự khác biệt giữa các kiểu bia**, chứ chưa chắc phản ánh mối liên hệ giữa thành phần và cảm nhận ở cấp từng sản phẩm. Q2 tách hai khả năng này:

> **Q2.** Mức đồng thuận giữa hồ sơ hóa học và hồ sơ cảm quan chủ yếu gắn với khác biệt giữa các kiểu bia, hay vẫn tồn tại sau khi loại bỏ chênh lệch trung bình theo kiểu bia?

Nói cách khác, Q2 hỏi: giữa hai chai cùng kiểu bia, chai nào lệch khỏi mức điển hình của kiểu đó về hóa học thì có đồng thời lệch về cảm quan hay không?

---

## 5.2. Dữ liệu và thiết kế phân tích

### 5.2.1. Dữ liệu đầu vào

| Thành phần | Mô tả |
| --- | --- |
| Mẫu | 250 bia thương mại Bỉ, giống hệt tập mẫu của Q1 |
| Khối hóa học | 70 biến định lượng |
| Khối cảm quan | 50 thuộc tính do hội đồng nếm đánh giá |
| Biến phân tầng | `tasting_category_fine`, gồm 22 kiểu bia. Chỉ dùng để trừ trung bình và hoán vị, không tham gia dựng trục |
| Dữ liệu thiếu | 69 ô, toàn bộ ở khối hóa học. Riêng `CO2.PSI.` thiếu 39 ô; các biến còn lại thiếu 1–4 ô. Khối cảm quan không thiếu ô nào |

Số mẫu mỗi kiểu dao động từ 3 đến 31. Lớn nhất là Blond (31), Tripel (28), Strong ale (18) và Hoppy (17). Nhỏ nhất là Brut (4) và Faro (3).

### 5.2.2. Quy trình

| Bước | Thao tác | Mục đích |
| --- | --- | --- |
| 1 | Lấy dữ liệu Q1: cùng 250 mẫu, 120 biến, ô thiếu điền bằng trung bình toàn mẫu | Bảo đảm Q2 so sánh được trực tiếp với Q1 |
| 2 | Chia mỗi biến cho độ lệch chuẩn (SD) của nó ở Q1 | Cố định thang đo theo Q1 |
| 3 | Trừ mỗi giá trị cho trung bình của biến trong kiểu bia tương ứng | Loại chênh lệch giữa các kiểu bia |
| 4 | **Không** chuẩn hóa lại phần dư | Giữ nguyên thang Q1 để RV so sánh được |
| 5 | Tính RV giữa hai khối trên phần dư, so với RV toàn bộ | Đo mức thay đổi của sự đồng thuận |
| 6 | Kiểm định hoán vị trong từng kiểu bia, 999 lượt | Kiểm tra liên hệ còn lại có khác ngẫu nhiên không |
| 7 | Chạy MFA trên phần dư (`type = "c"`) | Mô tả các hướng biến động chính bên trong kiểu bia |
| 8 | Phân tích độ nhạy theo cách xử lý dữ liệu thiếu | Kiểm tra độ vững của kết luận |

**Vì sao không chuẩn hóa lại ở bước 4?** Có những biến khác nhau chủ yếu *giữa* các kiểu bia. Bên trong mỗi kiểu, các biến này dao động rất ít. Nếu chia phần dư cho SD mới thì dao động nhỏ đó (phần lớn là nhiễu) sẽ bị phóng to ngang các biến khác, và RV within-style không còn cùng thang với RV toàn bộ. Vì vậy MFA trên phần dư dùng `type = "c"` (chỉ trừ trung bình) thay cho `type = "s"`.

### 5.2.3. Hệ số RV

Hệ số RV (Robert và Escoufier, 1976) đo mức tương đồng giữa hai bảng dữ liệu đo trên cùng tập mẫu, nhận giá trị từ 0 đến 1. Cụ thể, RV so sánh hai ma trận "mẫu nào giống mẫu nào" của khối hóa học và khối cảm quan. RV càng cao thì hai khối càng sắp xếp các mẫu giống nhau.

RV không bằng 0 ngay cả khi hai khối độc lập. Mức nền này phụ thuộc vào số mẫu và cấu trúc từng khối, nên **không** dùng tỷ số hai RV để nói "còn lại bao nhiêu phần trăm đồng thuận". Kết luận về liên hệ còn lại dựa vào kiểm định hoán vị (mục 5.5).

---

## 5.3. Loại bỏ chênh lệch trung bình theo kiểu bia

Sau bước trừ trung bình, trung bình phần dư của mọi biến trong mọi kiểu bia bằng 0 (sai số máy tính dưới 10⁻¹⁴). Phần dư vẫn giữ lại phần lớn biến động của dữ liệu:

| Khối | Tổng biến động (thang Q1) | Biến động trong kiểu bia | Tỷ lệ còn lại |
| --- | ---: | ---: | ---: |
| Hóa học | 17 430 | 12 509 | **71,8%** |
| Cảm quan | 12 450 | 8 516 | **68,4%** |

Như vậy, chênh lệch giữa các kiểu bia chỉ chiếm khoảng 28–32% biến động của mỗi khối. Phần lớn khác biệt giữa các sản phẩm nằm *bên trong* từng kiểu.

![Hình 5.1](../../results/within_style_mfa/figures/ws03_style_effect_removed.png)

**Hình 5.1.** Bản đồ mẫu bia trên hai trục đầu: (A) MFA toàn bộ, (B) MFA trên phần dư within-style. Ba kiểu nhiều mẫu nhất (Blond, Tripel, Strong ale) được tô màu; vòng tròn lớn là tâm của từng kiểu.

*Đọc hình:* Ở panel A, tâm của Blond, Tripel và Strong ale nằm tách nhau dọc trục 1. Đó là khác biệt giữa các kiểu. Ở panel B, cả ba tâm trùng tại gốc (0, 0), các mẫu của ba kiểu đan xen nhau. Hình này xác nhận bước trừ trung bình đã loại đúng phần chênh lệch giữa các kiểu.

---

## 5.4. So sánh RV toàn bộ và RV within-style

| Đại lượng | Giá trị |
| --- | ---: |
| RV toàn bộ (thang Q1) | **0,354** |
| RV within-style (thang Q1) | **0,156** |
| Chênh lệch | −0,198 |

Hai giá trị được tính trên cùng 250 mẫu, cùng 120 biến, cùng cách điền thiếu và cùng độ lệch chuẩn của Q1.

![Hình 5.2](../../results/within_style_mfa/figures/ws01_rv_global_vs_within.png)

**Hình 5.2.** RV giữa khối hóa học và khối cảm quan trước và sau khi trừ trung bình theo kiểu bia. Đường đứt nét là phân vị 95% của RV khi hoán vị trong từng kiểu (0,097).

*Đọc hình:* RV giảm 0,198 điểm trên thang 0 đến 1 (không diễn giải theo tỷ số phần trăm do mức nền RV > 0) dù phần dư vẫn giữ khoảng 70% biến động của mỗi khối. Phần biến động giữa các kiểu bia tuy chỉ chiếm khoảng 28-32% tổng bình phương thô (21,6-25,3% sau hiệu chỉnh bậc tự do) nhưng mang nhiều cấu trúc chung của hai khối. Nói cách khác, kiểu bia nào khác về hóa học thì cũng khác rõ về cảm quan. RV within-style vẫn nằm trên ngưỡng ngẫu nhiên; mục 5.5 kiểm định điều này.

> **Đối chiếu với Q1.** Giá trị 0,354 trùng với RV toàn bộ mà Q1 báo cáo (`mfa_rv_global.csv`), vì cả hai cùng tính trên các biến đã chuẩn hóa.

---

## 5.5. Kiểm định hoán vị trong từng kiểu bia

### 5.5.1. Cách làm

- Giả thuyết H₀: bên trong mỗi kiểu bia, hồ sơ cảm quan không liên quan đến hồ sơ hóa học.
- Giữ nguyên khối hóa học. Ở mỗi lượt, xáo ngẫu nhiên hồ sơ cảm quan **giữa các mẫu cùng kiểu bia** rồi tính lại RV. Lặp lại 999 lượt (seed cố định 20261203).
- Hoán vị trong từng kiểu giữ nguyên cấu trúc kiểu bia và phân bố của từng khối. Chỉ có cách ghép hai hồ sơ ở cấp từng mẫu bị phá vỡ.
- Giá trị p một phía = (1 + số lượt có RV ≥ RV quan sát) / (999 + 1).

### 5.5.2. Kết quả

| Đại lượng | Giá trị |
| --- | ---: |
| RV quan sát (within-style) | 0,156 |
| RV hoán vị: trung bình | 0,083 |
| RV hoán vị: phân vị 95% | 0,097 |
| RV hoán vị: lớn nhất | 0,123 |
| Số lượt đạt hoặc vượt RV quan sát | 0 / 999 |
| **p (một phía)** | **≤ 0,001** |

![Hình 5.3](../../results/within_style_mfa/figures/ws02_permutation_null.png)

**Hình 5.3.** Phân phối RV của 999 lượt hoán vị trong từng kiểu bia (cột xám) và RV quan sát (đường xanh).

*Đọc hình:* Toàn bộ phân phối hoán vị nằm bên trái RV quan sát, và lượt cao nhất (0,123) vẫn thấp hơn 0,156. Giá trị 0,001 là mức p nhỏ nhất đạt được với 999 lượt, nên báo cáo là p ≤ 0,001. Bên trong từng kiểu bia, mẫu lệch về hóa học có xu hướng lệch theo về cảm quan, và xu hướng này khác biệt có ý nghĩa so với mức ngẫu nhiên.

Giá trị p tiệm cận của `FactoMineR::coeffRV` giả định mọi mẫu có thể hoán đổi cho nhau, tức là bỏ qua cấu trúc kiểu bia. Vì vậy nhóm không dùng giá trị này để kết luận.

---

## 5.6. Cấu trúc biến động bên trong kiểu bia (MFA trên phần dư)

### 5.6.1. Phương sai các trục

![Hình 5.4](../../results/within_style_mfa/figures/ws04_scree.png)

**Hình 5.4.** Tỷ lệ phương sai của 10 trục đầu trong MFA trên phần dư.

Trục 1 giải thích 8,9% và trục 2 giải thích 7,7%; hai trục đầu cộng lại 16,7%. Phổ trị riêng giảm dần đều, không có trục nào nổi trội. Mười trục đầu chỉ giải thích 48,6%. So với MFA toàn bộ (trục 1: 12,9%), biến động bên trong kiểu bia phân tán sang nhiều hướng nhỏ hơn.

### 5.6.2. Vai trò của mỗi khối và mức đồng ý giữa hai khối trên từng trục

Cần phân biệt hai đại lượng:
- **Đóng góp của khối:** mỗi khối góp bao nhiêu phần vào việc *hình thành* trục.
- **Tương quan điểm chiếu riêng phần:** trên trục đó, vị trí của từng mẫu nhìn từ khối hóa học và nhìn từ khối cảm quan *giống nhau* đến đâu.

Hai khối có thể cùng đóng góp 50/50 cho một trục mà vẫn xếp các mẫu khác nhau trên trục đó.

| Trục | % phương sai | Hóa học đóng góp | Cảm quan đóng góp | Tương quan điểm chiếu (Pearson) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 8,91% | 47,4% | 52,6% | 0,22 |
| 2 | 7,74% | 49,8% | 50,2% | 0,07 |
| 3 | 6,78% | 9,3% | 90,7% | 0,44 |
| 4 | 5,73% | 17,9% | 82,1% | 0,35 |
| 5 | 4,51% | 17,7% | 82,3% | 0,39 |

![Hình 5.5](../../results/within_style_mfa/figures/ws05_group_contribution.png)

**Hình 5.5.** Đóng góp của khối hóa học và khối cảm quan vào 5 trục đầu.

![Hình 5.6](../../results/within_style_mfa/figures/ws08_axis_agreement.png)

**Hình 5.6.** Tương quan Pearson giữa điểm chiếu riêng phần của hai khối trên 10 trục đầu.

*Đọc hình:*
- Trục 1 và 2 được hai khối đóng góp gần ngang nhau, nhưng mức đồng ý thấp (0,22 và 0,07). Mỗi khối có một hướng biến động lớn riêng, và hai hướng này chỉ cùng nằm trên một trục chứ không xếp mẫu giống nhau.
- Mức đồng ý cao nhất ở trục 3 (0,44), nhưng trục này gần như do khối cảm quan hình thành (90,7%).
- Không có trục nào vừa lớn vừa được hai khối đồng thuận cao. Liên hệ còn lại (mục 5.5) **rải trên nhiều trục nhỏ** thay vì tập trung vào một hướng chung.

### 5.6.3. Biến đóng góp chính

![Hình 5.7](../../results/within_style_mfa/figures/ws06_top_variables.png)

**Hình 5.7.** Mười biến đóng góp nhiều nhất vào trục 1 và trục 2. Đường đứt nét là mức đóng góp trung bình nếu 120 biến đóng góp đều nhau (0,83%).

| Trục | Phía cảm quan | Phía hóa học |
| --- | --- | --- |
| 1 | Ester trái cây theo vị và mùi (`F_esters_isoaa`, `F_esters_all`, `F_esters_fruity`, `A_esters_fruity`), vị ngọt (`sweetness`) | Z-nerolidol, E-caryophyllene, styrene, 3Z-hexenol, γ-nonalactone |
| 2 | Ester theo mùi (`A_esters_all`, `A_esters_isoaa`); ngược hướng là `stale_hops`, `barnyard` | Ethyl butyrate, Z-nerolidol, styrene, E-caryophyllene, ethyl pentanoate |
| 3 | Hoa bia cam chanh và nhiệt đới (`A_hops_citrus`, `A_hops_all`, `F_hops_citrus`, `A_hops_tropical`); ngược hướng là `diacetyl` | Đóng góp nhỏ (mỗi biến dưới 1,5%): CO₂, một số ester và terpene |

Trên trục 1, các biến hóa học chính có tọa độ dương, còn các biến cảm quan ester và vị ngọt có tọa độ âm. Trên trục 2, các biến ester của cả hai khối cùng dương.

*Diễn giải:* Bên trong cùng kiểu bia, các mẫu khác nhau chủ yếu ở nhóm cảm nhận ester/trái cây, vị ngọt và hương hoa bia. Tuy vậy, như mục 5.6.2 cho thấy, mức đồng ý giữa hai khối trên trục 1 và 2 thấp. Các nhóm biến trong bảng mô tả *khối nào biến động theo hướng nào*; chúng không phải bằng chứng rằng một hợp chất cụ thể quyết định một cảm nhận cụ thể. Trục 3, tức hương hoa bia, là hướng có mức đồng ý hai khối cao nhất, nhưng phía hóa học chỉ đi theo ở mức yếu.

---

## 5.7. Phân tích độ nhạy

Mọi kịch bản đều dùng độ lệch chuẩn của Q1. Ở mỗi kịch bản, trung bình theo kiểu bia được tính lại trên các mẫu được giữ, và phân phối hoán vị được dựng lại.

| Kịch bản | Số mẫu | Số kiểu | RV within-style | RV hoán vị trung bình | p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Điền thiếu bằng trung bình toàn mẫu (Q1, **chính**) | 250 | 22 | 0,156 | 0,083 | ≤ 0,001 |
| Điền thiếu bằng trung bình theo kiểu bia | 250 | 22 | 0,156 | 0,083 | ≤ 0,001 |
| Chỉ giữ mẫu đủ dữ liệu | 195 | 21 | 0,170 | 0,101 | ≤ 0,001 |
| Mẫu đủ dữ liệu, kiểu còn ít nhất 3 mẫu | 192 | 19 | 0,171 | 0,102 | ≤ 0,001 |

![Hình 5.8](../../results/within_style_mfa/figures/ws07_sensitivity.png)

**Hình 5.8.** RV within-style (chấm xanh) và RV hoán vị trung bình (chấm rỗng) theo từng kịch bản; đường xám là RV toàn bộ (0,354).

*Đọc hình:* RV within-style nằm trong khoảng 0,156–0,171, luôn cao hơn rõ mức hoán vị và thấp hơn nhiều so với RV toàn bộ. Kết luận không phụ thuộc vào cách xử lý 69 ô thiếu. Ở nhánh "chỉ giữ mẫu đủ dữ liệu", kiểu Brut bị loại hoàn toàn và Kriek chỉ còn 1 mẫu. Nhánh cuối loại thêm các kiểu còn dưới 3 mẫu, và kết quả không đổi.

---

## 5.8. Hạn chế

1. **Chỉ loại chênh lệch trung bình.** Độ phân tán và tương quan giữa các biến vẫn có thể khác nhau giữa các kiểu bia. Phân tích này chưa xét đến các khác biệt đó.
2. **Kiểm định gộp qua các kiểu.** Kết quả cho biết có liên hệ *tính chung* trên các kiểu, không cho biết liên hệ có ở *từng* kiểu riêng lẻ hay không. Các kiểu ít mẫu (Faro 3, Brut 4) có rất ít cách hoán vị.
3. **Hiệu ứng buổi nếm.** Các buổi nếm được tổ chức theo kiểu bia. Nếu các mẫu trong cùng buổi có sai lệch chung, giả định hoán đổi được trong kiểu có thể không còn chặt chẽ.
4. **RV là đại lượng mô tả.** Mức giảm RV cho biết hệ số thay đổi bao nhiêu, không phải "tỷ lệ đồng thuận do kiểu bia".
5. **Liên hệ thống kê, không phải nhân quả.**

---

## 5.9. Kết luận cho Q2

1. **Đồng thuận hóa học – cảm quan gắn mạnh với khác biệt giữa các kiểu bia.** Sau khi trừ trung bình theo kiểu, RV giảm từ 0,354 xuống 0,156 (cùng mẫu, biến và thang Q1), dù phần dư vẫn giữ khoảng 70% biến động của mỗi khối.
2. **Bên trong từng kiểu bia, liên hệ vẫn tồn tại.** Kiểm định hoán vị trong từng kiểu cho p ≤ 0,001 (0/999 lượt đạt RV quan sát), và kết quả ổn định qua 4 kịch bản xử lý dữ liệu thiếu (RV 0,156–0,171).
3. **Liên hệ còn lại yếu và phân tán.** MFA trên phần dư không có trục nổi trội. Hai trục đầu có mức đồng ý giữa hai khối thấp (0,22; 0,07). Hướng đồng ý rõ nhất là trục 3, liên quan đến hương hoa bia (0,44), nhưng trục này do khối cảm quan chi phối.

> **Trả lời Q2:** Mức đồng thuận giữa hồ sơ hóa học và cảm quan **chủ yếu gắn với khác biệt giữa các kiểu bia**, nhưng **không hoàn toàn**. Sau khi loại chênh lệch trung bình theo kiểu, vẫn còn một liên hệ thống kê có ý nghĩa giữa hai khối, ở mức yếu hơn và phân tán trên nhiều hướng biến động nhỏ.

---

## Tài liệu tham khảo (mục V)

- Escofier, B., & Pagès, J. (1994). Multiple factor analysis (AFMULT package). *Computational Statistics & Data Analysis, 18*(1), 121–140. https://doi.org/10.1016/0167-9473(94)90135-X
- Robert, P., & Escoufier, Y. (1976). A unifying tool for linear multivariate statistical methods: The RV-coefficient. *Applied Statistics, 25*(3), 257–265. https://doi.org/10.2307/2347233
- Josse, J., Pagès, J., & Husson, F. (2008). Testing the significance of the RV coefficient. *Computational Statistics & Data Analysis, 53*(1), 82–91.
- Dolédec, S., & Chessel, D. (1989). Rythmes saisonniers et composantes stationnelles en milieu aquatique. II. Prise en compte et élimination d'effets dans un tableau faunistique. *Acta Oecologica, Oecologia Generalis, 10*, 207–232. (Cơ sở của phân tích within-class.)
- Lê, S., Josse, J., & Husson, F. (2008). FactoMineR: An R package for multivariate analysis. *Journal of Statistical Software, 25*(1), 1–18.
- Schreurs, M., et al. (2024). Predicting and improving complex beer flavor through machine learning. *Nature Communications, 15*, 2368. https://doi.org/10.1038/s41467-024-46346-0

---

## Phụ lục: bảng và hình nguồn

| Nội dung | File |
| --- | --- |
| Biến động còn lại | `results/within_style_mfa/tables/within_style_block_inertia.csv` |
| So sánh RV | `results/within_style_mfa/tables/rv_global_vs_within_style.csv` |
| Kiểm định hoán vị | `results/within_style_mfa/tables/permutation_test_summary.csv`, `permutation_rv_distribution.csv` |
| Trị riêng MFA | `results/within_style_mfa/tables/within_style_mfa_eigenvalues.csv` |
| Đóng góp khối / biến | `within_style_mfa_group_contribution.csv`, `within_style_mfa_variable_contribution.csv` |
| Đồng ý theo trục | `within_style_mfa_axis_agreement.csv` |
| Độ nhạy | `sensitivity_rv_scenarios.csv` |
| Hình 5.1–5.8 | `results/within_style_mfa/figures/ws03, ws01, ws02, ws04, ws05, ws08, ws06, ws07` (PNG + PDF) |
