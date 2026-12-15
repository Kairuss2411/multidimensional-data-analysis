# V. Phân tích MFA sau khi trừ trung bình theo kiểu bia

## 5.1. Cơ sở phương pháp within-style và kiểm định hoán vị

Khi phân tích toàn bộ mẫu ở Q1, sự tương ứng giữa hồ sơ hóa học và cảm quan có thể đến từ hai nguồn. Các kiểu bia khác nhau có thể khác nhau về cả thành phần hóa học lẫn mùi vị. Các mẫu thuộc cùng một kiểu cũng có thể khác nhau về cả hai mặt. Chẳng hạn, nếu một kiểu bia có các chỉ số hóa học liên quan đến độ đắng và điểm đắng cảm quan cùng cao hơn các kiểu khác, chênh lệch giữa các kiểu đã có thể làm tăng mức tương ứng trên toàn mẫu. Q2 xem xét liệu những mẫu lệch khỏi mức điển hình của kiểu mình về hóa học có cho thấy khác biệt tương ứng về cảm quan hay không.

Phân tích within-style đặt từng mẫu vào bối cảnh của kiểu bia bằng cách trừ trung bình theo kiểu. Trên dữ liệu đó, hệ số RV (kèm hệ số RV2 hiệu chỉnh đường chéo của Smilde và cộng sự, 2009 để giảm lệ thuộc cỡ mẫu) đo mức tương ứng giữa cấu trúc đa biến của hai khối. Kiểm định hoán vị tạo mức tham chiếu cho RV bằng cách xáo cách ghép hóa học và cảm quan giữa các mẫu cùng kiểu. MFA trên phần dư bổ sung góc nhìn về các trục biến động và cách hai khối biểu diễn từng mẫu trên mỗi trục.

## 5.2. Loại bỏ chênh lệch trung bình theo kiểu bia

Phân tích chính dùng cùng dữ liệu với Q1, gồm **250 mẫu thuộc 22 kiểu bia**, **70 biến hóa học** và **50 biến cảm quan**. Có 69 ô thiếu ở khối hóa học và 0 ô thiếu ở khối cảm quan. Các ô thiếu được điền bằng trung bình của từng biến trên toàn mẫu, đúng theo cách xử lý ở Q1.

Với mẫu $i$ thuộc kiểu bia $g(i)$ và biến $j$, gọi $x_{ij}$ là giá trị sau bước điền thiếu, $\bar{x}_{g(i),j}$ là trung bình của biến trong kiểu bia của mẫu, và $s_{j,\mathrm{Q1}}$ là độ lệch chuẩn của biến trên toàn bộ tập Q1. Phần dư trên thang Q1 được tính như sau:

$$r_{ij} = \frac{x_{ij} - \bar{x}_{g(i),j}}{s_{j,\mathrm{Q1}}}.$$

Phần dư dương biểu thị giá trị cao hơn trung bình của kiểu bia. Phần dư âm biểu thị giá trị thấp hơn trung bình. Vì bước trừ trung bình được thực hiện trong từng kiểu, trung bình phần dư của mỗi biến trong kiểu đó bằng 0. Việc giữ độ lệch chuẩn ban đầu giúp duy trì cùng một thang đo khi so sánh RV toàn bộ với RV trên phần dư.

Lấy tổng bình phương của phần dư chia cho tổng bình phương quanh trung bình toàn mẫu trên thang Q1, phần biến động còn lại là **71,77% ở khối hóa học** và **68,40% ở khối cảm quan** (chênh lệch giữa 22 kiểu chiếm **28,23%** và **31,60%** tổng bình phương chưa hiệu chỉnh; sau khi hiệu chỉnh bậc tự do theo $(k-1)/(n-1) = 21/249$, tỷ lệ phương sai giữa kiểu $R^2_{\text{adj}}$ lần lượt là **21,62%** và **25,30%**). Như vậy, phần lớn biến động của từng khối vẫn nằm trong các kiểu bia. [Bảng tổng bình phương](within_style_block_inertia.csv) · [Hình ws03](../figures/ws03_style_effect_removed.png)

## 5.3. MFA trên dữ liệu phần dư

Nhóm chạy một MFA chung trên toàn bộ phần dư với hai khối hóa học và cảm quan. Trong FactoMineR, thiết lập `type = "c"` giữ các biến trên thang Q1. MFA thực hiện PCA riêng trên từng khối phần dư rồi dùng trị riêng thứ nhất của mỗi khối để cân bằng trọng số trước khi xây dựng các trục chung.

Trên mỗi trục, MFA cho mỗi mẫu hai điểm chiếu riêng, một điểm từ khối hóa học và một điểm từ khối cảm quan. Nhóm ghép hai điểm theo mã mẫu rồi tính tương quan Pearson để mô tả mức độ hai khối đặt các mẫu ở những vị trí tương ứng trên trục đó. Bảng dưới đây trình bày năm trục đầu.

| Trục | Phương sai MFA | Hóa học đóng góp | Cảm quan đóng góp | Pearson giữa điểm chiếu hai khối |
| --- | ---: | ---: | ---: | ---: |
| 1 | 8,91% | 47,4% | 52,6% | 0,22 |
| 2 | 7,74% | 49,8% | 50,2% | 0,07 |
| 3 | 6,78% | 9,3% | 90,7% | 0,44 |
| 4 | 5,73% | 17,9% | 82,1% | 0,35 |
| 5 | 4,51% | 17,7% | 82,3% | 0,39 |

Hai trục đầu giải thích tổng cộng **16,65%** phương sai MFA. Đáng chú ý, **6 sản phẩm hóa học cực đoan của PC1** (tập bị loại ở mục 5.6, [within_style_chem_pc1_influential_contrib.csv](within_style_chem_pc1_influential_contrib.csv)) chiếm **42,59% quán tính Trục 1** và **40,33% quán tính Trục 2** phần dư; nếu xét riêng Top-6 cá thể dẫn đầu trên từng trục ([within_style_influential_individuals.csv](within_style_influential_individuals.csv), hai tập này chỉ trùng 5/6 mẫu trên Trục 1 và 4/6 mẫu trên Trục 2 với tập PC1 hóa học), tỷ trọng tương ứng là **44,70%** và **44,53%**. Trục 2 minh họa vì sao cần đọc cả đóng góp lẫn tương quan điểm chiếu: hóa học và cảm quan đóng góp lần lượt **49,8%** và **50,2%**, còn tương quan giữa hai bộ điểm chỉ là **0,07**.

Trong 10 trục được đối chiếu, trục 3 có tương quan Pearson cao nhất (**0,44**) và khối cảm quan đóng góp **90,7%**. Các biến nổi bật trên trục này gồm hương hoa bia gợi cam chanh (`A_hops_citrus`, 8,1%), hương hoa bia tổng thể (`A_hops_all`, 8,1%), hương vị hoa bia gợi cam chanh (`F_hops_citrus`, 7,4%). [Bảng tương quan theo trục](within_style_mfa_axis_agreement.csv) · [Hình ws04](../figures/ws04_scree.png) · [Hình ws05](../figures/ws05_group_contribution.png) · [Hình ws08](../figures/ws08_axis_agreement.png)

## 5.4. So sánh RV trên cùng mẫu, biến và thang Q1

Để đo mức thay đổi gắn với việc trừ trung bình theo kiểu bia, nhóm tính hai RV (kèm RV2 hiệu chỉnh đường chéo của Smilde và cộng sự, 2009) trên cùng tập mẫu, cùng biến, cùng cách điền thiếu và cùng độ lệch chuẩn của Q1.

| Dữ liệu dùng để tính RV | RV | RV2 (Smilde 2009) |
| --- | ---: | ---: |
| Toàn bộ mẫu, chuẩn hóa theo Q1 | 0,3540 | 0,3521 |
| Phần dư sau khi trừ trung bình theo kiểu, cùng thang Q1 | 0,1565 | 0,1054 |

RV toàn bộ ở đây trùng khớp với giá trị **0,3540** mà mô-đun MFA Q1 báo cáo (`mfa_rv_global.csv`), vì cả hai cùng tính trên các biến đã chuẩn hóa. [Bảng so sánh RV](rv_global_vs_within_style.csv) · [Kết quả Q1](../../mfa/tables/mfa_rv_global.csv) · [Hình ws01](../figures/ws01_rv_global_vs_within.png)

RV giảm **0,1976 điểm** trên thang 0 đến 1 (tương ứng RV2 hiệu chỉnh giảm từ **0,3521** xuống **0,1054**). Mức giảm cho thấy chênh lệch giữa các kiểu góp phần đáng kể vào sự tương ứng quan sát được trên toàn mẫu.

## 5.5. Kiểm định hoán vị trong từng kiểu bia

RV trên phần dư cần một mức tham chiếu để đánh giá liệu cách ghép đúng từng mẫu có tạo ra sự tương ứng lớn hơn khi ghép ngẫu nhiên hay không. Theo giả thuyết không của phép kiểm định, các hồ sơ cảm quan có thể hoán đổi giữa những mẫu cùng kiểu bia khi giữ cố định hồ sơ hóa học. Trong phân tích chính, mỗi kiểu có từ 3 đến 31 mẫu.

Qua **999 lượt hoán vị**, RV trung bình là **0,0830** (SD = **0,0077**), phân vị 95% là **0,0965** và giá trị lớn nhất là **0,1230**. Có **0/999** lượt đạt hoặc vượt RV quan sát **0,1565** (Z-score hoán vị = **9,56**). Giá trị p một phía được tính bằng (1 + số lượt đạt hoặc vượt RV quan sát) / (1 + số lượt hoán vị), cho kết quả **p = 0,001**. Đây là mức p nhỏ nhất có thể thu được với 999 lượt hoán vị. [Bảng kiểm định](permutation_test_summary.csv) · [Hình ws02](../figures/ws02_permutation_null.png)

### Phân tích thăm dò RV riêng cho từng chủng loại lớn

Để kiểm tra tính dị biệt giữa các chủng loại, bảng dưới đây báo cáo kết quả thăm dò cho 13 chủng loại có ít nhất 10 mẫu ([within_style_rv_by_style.csv](within_style_rv_by_style.csv), 999 lượt hoán vị độc lập cho mỗi nhóm, kèm hiệu chỉnh Holm):

| Chủng loại | n | RV | RV2 | Z hoán vị | p | p (Holm) | Mẫu PC1 bị loại | RV (n = 244) | p (n = 244) | p Holm (n = 244) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| Stout/Porter | 13 | 0,6011 | 0,3939 | 3,38 | 0,001 | 0,013 | – | 0,6011 | 0,001 | 0,013 |
| Kriek | 10 | 0,6770 | 0,5621 | 3,59 | 0,002 | 0,024 | – | 0,6770 | 0,002 | 0,022 |
| Blond | 31 | 0,3471 | 0,2188 | 2,43 | 0,006 | 0,066 | `5400000000006` | 0,5285 | 0,001 | 0,013 |
| Pils/Lager | 11 | 0,7705 | 0,4284 | 2,79 | 0,012 | 0,120 | – | 0,7705 | 0,012 | 0,108 |
| Lambic | 11 | 0,6841 | 0,5641 | 2,54 | 0,030 | 0,270 | – | 0,6841 | 0,030 | 0,240 |
| Wheat | 12 | 0,6038 | 0,3616 | 1,76 | 0,059 | 0,472 | – | 0,6038 | 0,059 | 0,413 |
| Strong ale | 18 | 0,5349 | 0,1491 | 1,53 | 0,070 | 0,490 | – | 0,5349 | 0,070 | 0,420 |
| Brown | 12 | 0,6401 | 0,2717 | 1,19 | 0,145 | 0,870 | – | 0,6401 | 0,145 | 0,725 |
| Dubbel | 10 | 0,6832 | 0,3323 | 0,85 | 0,214 | 1,000 | – | 0,6832 | 0,214 | 0,725 |
| Tripel | 28 | 0,2917 | 0,1075 | 0,36 | 0,252 | 1,000 | `5411681038001` | 0,4544 | 0,009 | 0,090 |
| Saison | 10 | 0,5576 | 0,3047 | 0,34 | 0,338 | 1,000 | – | 0,5576 | 0,338 | 0,725 |
| Amber | 12 | 0,3719 | 0,0795 | -0,60 | 0,660 | 1,000 | – | 0,3719 | 0,660 | 0,725 |
| Hoppy | 17 | 0,1902 | 0,0698 | -0,60 | 0,718 | 1,000 | `5411081005368` | 0,4495 | 0,152 | 0,725 |

Các cột (n = 244) lặp lại cùng kiểm định sau khi loại đúng bộ 6 mẫu ngoại lai PC1 hóa học đã xác định trước (dùng chung với Q1, PCA và kịch bản `omit_influential_6`), giữ nguyên thang Q1 và dùng cùng hạt giống hoán vị theo từng chủng loại (nên các nhóm không bị loại mẫu giữ nguyên p). Không có mẫu nào được chọn loại riêng theo từng nhóm sau khi xem kết quả; RV là thống kê chính, còn kiểm định hoán vị đối chiếu trên RV2 và nhánh chuẩn hóa lại trên n = 244 (lưu trong `within_style_rv_by_style.csv`, đáng chú ý Stout/Porter nhạy với thang chuẩn hóa lại: RV giảm về ~0,43, p Holm > 0,05) chỉ mang tính bổ trợ thăm dò. Với các nhóm 10-12 mẫu, kết quả còn nhạy với từng mẫu riêng lẻ.

## 5.6. Phân tích độ nhạy (dữ liệu thiếu, ngoại lai, biến đổi log, trung vị và lọc biến)

### Kịch bản xử lý dữ liệu thiếu và cỡ nhóm (giữ nguyên thang Q1)

| Kịch bản | Số mẫu | Số kiểu | RV trên phần dư | RV2 phần dư | RV hoán vị TB | Z hoán vị | p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Điền bằng trung bình toàn mẫu (Q1) | 250 | 22 | 0,1565 | 0,1054 | 0,0830 | 9,56 | 0,001 |
| Điền bằng trung bình theo kiểu bia | 250 | 22 | 0,1556 | 0,1047 | 0,0829 | 9,55 | 0,001 |
| Chỉ giữ mẫu đủ dữ liệu | 195 | 21 | 0,1696 | 0,0979 | 0,1014 | 6,45 | 0,001 |
| Mẫu đủ dữ liệu thuộc kiểu còn ít nhất 3 mẫu | 192 | 19 | 0,1709 | 0,0991 | 0,1016 | 6,59 | 0,001 |

RV nằm trong khoảng **0,1556 đến 0,1709** (RV2 từ 0,0979 đến 0,1054; Z hoán vị từ 6,45 đến 9,56). Kiểm định cho cùng kết luận về liên hệ còn lại ở mức ý nghĩa 5% qua các kịch bản đã thử. [Bảng độ nhạy](sensitivity_rv_scenarios.csv) · [Hình ws07](../figures/ws07_sensitivity.png)

Cả 4 mẫu kiểu Brut đều thiếu biến `CO2.PSI.`. Kịch bản điền theo kiểu gán phần dư của các ô này bằng 0 theo quy ước. Nhánh mẫu đủ dữ liệu loại toàn bộ kiểu Brut. Kiểu Kriek chỉ còn một mẫu nên phần dư của mẫu đó bằng 0 và hồ sơ giữ nguyên khi hoán vị. Kịch bản cuối loại thêm Kriek (1 mẫu), Faro (2 mẫu).

### Kịch bản chuẩn hóa lại (ngoại lai, log1p trước khi điền thiếu, điền trung vị và lọc biến cảm quan)

| Kịch bản | Số mẫu | RV toàn cục | RV phần dư | RV2 phần dư | RV hoán vị TB | Z hoán vị | p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Loại 6 mẫu hóa học cực đoan của PC1 (chuẩn hóa lại trên 244 mẫu) | 244 | 0,4190 | 0,2031 | 0,1353 | 0,1059 | 13,12 | 0,001 |
| Biến đổi log1p trước khi điền thiếu cho 59 biến hóa học lệch phải (trừ pH), chuẩn hóa lại | 250 | 0,3647 | 0,1517 | 0,0968 | 0,0781 | 10,22 | 0,001 |
| Điền trung vị trên dữ liệu hóa học gốc (250 mẫu), chuẩn hóa lại | 250 | 0,3543 | 0,1566 | 0,1054 | 0,0836 | 9,57 | 0,001 |
| Loại biến thị hiếu/gần trùng (`overall`, `barnyard`, còn 48 biến cảm quan), chuẩn hóa lại | 250 | 0,3566 | 0,1591 | 0,1084 | 0,0834 | 9,57 | 0,001 |
| Loại 6 biến tổng hợp cảm quan (`*_all`, còn 44 biến cảm quan), chuẩn hóa lại | 250 | 0,3592 | 0,1582 | 0,1035 | 0,0863 | 9,41 | 0,001 |
| Loại 6 biến `*_all` cùng `overall` và `barnyard` (còn 42 biến cảm quan), chuẩn hóa lại | 250 | 0,3630 | 0,1616 | 0,1071 | 0,0865 | 9,68 | 0,001 |

Trên cả 6 kịch bản chuẩn hóa lại (loại 6 mẫu cực đoan, biến đổi log1p trước khi điền thiếu, điền trung vị, loại `overall`/`barnyard` và loại nhóm biến tổng hợp `*_all`), chiều hướng giảm RV sau khi trừ trung bình chủng loại và ý nghĩa thống kê của kiểm định hoán vị (p tối đa = 0,001) đều được giữ vững. Lưu ý về xoay trục khi loại 6 mẫu cực đoan PC1 (`within_style_sensitivity_axis_congruence.csv`): các trục phần dư mới **không trùng** với Trục 1-2 gốc. Trục 1 mới chỉ đạt hệ số tương đồng Tucker |phi| = 0,6974 với Trục 1 gốc (phương sai giảm từ 8,91% xuống 6,30%, đóng góp hóa học giảm từ 47,4% xuống 31,5%); Trục 2 gốc không còn khớp tốt với trục nào trong 5 trục đầu (|phi| tối đa = 0,5273), trong khi Trục 2 mới thực chất khớp với Trục 3 gốc (|phi| = 0,8359). Vì vậy tương quan điểm chiếu r1 = 0,45 và r2 = 0,39 phản ánh hai trục dẫn đầu mới sau khi trục ngoại lai thoái lui, không phải sự tăng tương quan trên cùng trục cũ. Chi tiết nằm ở [sensitivity_outliers_log.csv](sensitivity_outliers_log.csv).

## 5.7. Hạn chế

- **Phạm vi của phép trừ trung bình.** Phân tích loại chênh lệch trung bình theo kiểu. Độ phân tán và mối liên hệ giữa các biến vẫn có thể khác nhau giữa các kiểu bia, như thể hiện qua kết quả thăm dò từng chủng loại lớn ở mục 5.5.
- **Phạm vi của kiểm định.** Một RV chung phản ánh liên hệ khi xét gộp các kiểu bia. Số mẫu giữa các kiểu chênh lệch, nên mức độ mỗi kiểu ảnh hưởng đến kết quả gộp có thể khác nhau.
- **Ảnh hưởng của buổi nếm.** Đề xuất ghi nhận các buổi nếm được tổ chức theo kiểu bia. Nếu các mẫu trong một buổi có sai lệch chung, việc xáo giữa những mẫu cùng kiểu có thể bỏ qua cấu trúc đó.
- **Diễn giải độ lớn.** Mức giảm RV mô tả sự thay đổi của một hệ số tổng hợp. Phân tích hỗ trợ diễn giải về liên hệ thống kê trong tập mẫu khảo sát.

## 5.8. Trả lời Q2

Trên cùng tập mẫu, tập biến và thang Q1, RV toàn bộ là **0,3540** (RV2 = **0,3521**) và RV sau khi trừ trung bình theo kiểu là **0,1565** (RV2 = **0,1054**). RV giảm **0,1976 điểm** trên thang 0 đến 1 (tương ứng RV2 hiệu chỉnh giảm từ **0,3521** xuống **0,1054**). Mức giảm cho thấy chênh lệch giữa các kiểu góp phần đáng kể vào sự tương ứng quan sát được trên toàn mẫu. Khi xét gộp các kiểu bia, hồ sơ hóa học và cảm quan vẫn có liên hệ ở cấp độ từng mẫu (kiểm định hoán vị một phía, **p = 0,001**, Z = **9,56**), với giả định các hồ sơ cảm quan có thể hoán đổi trong từng kiểu dưới giả thuyết không.

Kết quả phân tích độ nhạy được trình bày ở mục 5.6. Về cấu trúc của phần dư, hai trục MFA đầu giải thích nhiều phương sai nhất và có tương quan điểm chiếu giữa hai khối lần lượt là **0,22** và **0,07**. Mức tương ứng giữa hai khối cần được xem xét theo từng trục.

### Tài liệu phương pháp

- Escofier, B. và Pagès, J. (1994). *Multiple factor analysis (AFMULT package).* Computational Statistics & Data Analysis, 18(1), 121-140.
- Robert, P. và Escoufier, Y. (1976). *A unifying tool for linear multivariate statistical methods: The RV-coefficient.* Applied Statistics, 25(3), 257-265.
- Josse, J., Pagès, J. và Husson, F. (2008). *Testing the significance of the RV coefficient.* Computational Statistics & Data Analysis, 53(1), 82-91.
- Smilde, A. K., Kiers, H. A. L., Bijlsma, S., Rubingh, C. M. và van Erk, M. J. (2009). *Matrix correlations for high-dimensional data: the modified RV-coefficient.* Bioinformatics, 25(3), 401-405.
- Schreurs và cộng sự (2024). *Predicting and improving complex beer flavor through machine learning.* Nature Communications, 15, 2368.
