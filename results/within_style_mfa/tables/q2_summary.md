# V. Phân tích MFA sau khi trừ trung bình theo kiểu bia

## 5.1. Cơ sở phương pháp within-style và kiểm định hoán vị

Hai hồ sơ có thể tương ứng trên toàn bộ mẫu vì các kiểu bia khác nhau về cả thành phần hóa học lẫn cảm quan. Ví dụ, một kiểu bia có thể có cả độ đắng đo được lẫn điểm đắng cảm quan trung bình cao. Câu hỏi Q2 đặt ra là liệu các mẫu lệch khỏi mức điển hình của kiểu bia mình về hóa học có đồng thời khác biệt về cảm quan hay không.

Phân tích within-style loại chênh lệch trung bình theo kiểu bia trước khi so sánh. Hệ số RV đo sự tương ứng giữa hai hồ sơ đa biến. Kiểm định hoán vị tạo mức tham chiếu cho RV bằng cách xáo cách ghép hai hồ sơ trong từng kiểu bia. MFA giúp mô tả các hướng biến động nổi bật của phần dư.

## 5.2. Loại bỏ chênh lệch trung bình theo kiểu bia

Phân tích chính dùng cùng dữ liệu đã điền thiếu với Q1, gồm **250 mẫu thuộc 22 kiểu bia**, **70 biến hóa học** và **50 biến cảm quan**. Q1 điền 69 ô thiếu bằng trung bình của biến trên toàn mẫu.

Với mỗi giá trị đo, nhóm trừ trung bình của biến trong kiểu bia tương ứng rồi chia cho độ lệch chuẩn ban đầu của biến ở Q1. Phần dư dương nghĩa là mẫu cao hơn mức trung bình của kiểu bia đó. Trung bình phần dư của mỗi biến trong mỗi kiểu bằng 0.

Tính bằng tổng bình phương trên thang Q1, phần dư giữ lại **71,8% biến động hóa học** và **68,4% biến động cảm quan**. Hình ws03 minh họa việc đưa tâm từng kiểu bia về gốc trong MFA trên phần dư. [Bảng tổng bình phương](within_style_block_inertia.csv) · [Hình ws03](../figures/ws03_style_effect_removed.png)

## 5.3. MFA trên dữ liệu phần dư

Nhóm chạy một MFA chung trên tất cả các mẫu sau khi trừ trung bình theo kiểu bia, với hai khối hóa học và cảm quan. Dữ liệu đã ở thang Q1 nên dùng `type = "c"` để giữ thang đó. MFA cân bằng các khối theo trị riêng thứ nhất của PCA riêng từng khối trên dữ liệu phần dư.

| Trục | Phương sai MFA | Hóa học đóng góp | Cảm quan đóng góp | Pearson giữa điểm chiếu hai khối |
| --- | ---: | ---: | ---: | ---: |
| 1 | 8,91% | 47,4% | 52,6% | 0,22 |
| 2 | 7,74% | 49,8% | 50,2% | 0,07 |
| 3 | 6,78% | 9,3% | 90,7% | 0,44 |
| 4 | 5,73% | 17,9% | 82,1% | 0,35 |
| 5 | 4,51% | 17,7% | 82,3% | 0,39 |

Tỷ lệ đóng góp mô tả vai trò của mỗi khối khi hình thành một trục. Tương quan điểm chiếu cho biết vị trí của từng mẫu trên trục giống nhau đến mức nào giữa hai khối. Chẳng hạn, trên trục 2, hai khối đóng góp 49,8% và 50,2%, còn tương quan điểm chiếu là 0,07.

Trong 10 trục được đối chiếu, trục 3 có tương quan Pearson cao nhất (0,44). Các biến đóng góp nhiều nhất trên trục này gồm `A_hops_citrus`, `A_hops_all`, `F_hops_citrus`. Các tương quan theo trục mang tính mô tả. [Bảng tương quan theo trục](within_style_mfa_axis_agreement.csv) · [Hình ws04](../figures/ws04_scree.png) · [Hình ws05](../figures/ws05_group_contribution.png) · [Hình ws08](../figures/ws08_axis_agreement.png)

## 5.4. So sánh RV trên cùng mẫu, biến và thang Q1

RV giảm từ **0,354** xuống **0,156** sau khi trừ trung bình theo kiểu bia. Cả hai phép tính dùng cùng mẫu, cùng biến, cùng dữ liệu đã điền thiếu và cùng độ lệch chuẩn của Q1. Giá trị RV toàn bộ trong mục này được tính trên các biến đã chuẩn hóa để đối chiếu trực tiếp với RV trên phần dư. [Bảng so sánh RV](rv_global_vs_within_style.csv) · [Hình ws01](../figures/ws01_rv_global_vs_within.png)

## 5.5. Kiểm định hoán vị trong từng kiểu bia

Nhóm giữ nguyên hồ sơ hóa học, xáo toàn bộ hồ sơ cảm quan giữa các mẫu cùng kiểu và tính lại RV sau mỗi lượt. Cách làm này giữ nguyên phân bố của từng khối trong mỗi kiểu và thay đổi cách ghép hai hồ sơ ở cấp độ từng mẫu. Trong phân tích chính, mỗi kiểu có từ 3 đến 31 mẫu. Điều kiện để dùng phép kiểm định là dưới giả thuyết không, các hồ sơ cảm quan có thể hoán đổi giữa các mẫu trong cùng kiểu.

Sau **999 lượt xáo**, RV trung bình là **0,0830**, phân vị 95% là **0,0965** và lớn nhất là **0,1230**. Có **0/999** lượt đạt hoặc vượt RV quan sát. Giá trị p một phía bằng **0,001**, tính bằng cách cộng 1 vào số lượt đạt hoặc vượt RV quan sát và chia cho tổng số lượt cộng 1. [Bảng kiểm định](permutation_test_summary.csv) · [Hình ws02](../figures/ws02_permutation_null.png)

## 5.6. Phân tích độ nhạy

Các kịch bản đều dùng độ lệch chuẩn ban đầu của Q1. Ở mỗi kịch bản, nhóm tính lại trung bình theo kiểu trên các mẫu được giữ và dựng lại phân phối RV hoán vị.

| Kịch bản | Số mẫu | Số kiểu | RV trên phần dư | RV hoán vị trung bình | p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Điền bằng trung bình toàn mẫu (Q1) | 250 | 22 | 0,1565 | 0,0830 | 0,001 |
| Điền bằng trung bình theo kiểu bia | 250 | 22 | 0,1556 | 0,0828 | 0,001 |
| Chỉ giữ mẫu đủ dữ liệu | 195 | 21 | 0,1696 | 0,1016 | 0,001 |
| Mẫu đủ dữ liệu thuộc kiểu còn ít nhất 3 mẫu | 192 | 19 | 0,1709 | 0,1013 | 0,001 |

Kết luận về liên hệ còn lại giữ được qua các kịch bản đã thử. Nhánh mẫu đủ dữ liệu loại toàn bộ kiểu Brut. Kiểu Kriek chỉ còn một mẫu, có phần dư bằng 0 và giữ nguyên khi hoán vị. [Bảng độ nhạy](sensitivity_rv_scenarios.csv) · [Hình ws07](../figures/ws07_sensitivity.png)

## 5.7. Hạn chế

- Phân tích loại các chênh lệch trung bình. Độ phân tán và mối liên hệ giữa các biến vẫn có thể khác nhau giữa các kiểu bia.
- Kiểm định đánh giá liên hệ gộp qua các kiểu bia. Số mẫu chênh lệch giữa các kiểu và những kiểu ít mẫu có ít cách hoán vị hơn.
- Các buổi nếm được tổ chức theo kiểu bia. Nếu mẫu trong cùng buổi có sai lệch chung, giả định hoán đổi trong kiểu có thể bị ảnh hưởng.
- Mức giảm RV và tỷ lệ phương sai còn lại đo các đại lượng khác nhau. Chúng mô tả liên hệ trong mẫu khảo sát và chỉ ra mức thay đổi sau khi trừ trung bình theo kiểu.

## 5.8. Trả lời Q2

Sự tương ứng giữa hồ sơ hóa học và cảm quan giảm rõ sau khi loại chênh lệch trung bình giữa các kiểu bia. Trên cùng thang Q1, RV chuyển từ **0,354** xuống **0,156**. Xét gộp các kiểu bia, hồ sơ hóa học và cảm quan vẫn có liên hệ theo kiểm định hoán vị. Kết quả mô tả liên hệ thống kê trong tập mẫu khảo sát.

### Tài liệu phương pháp

- Escofier, B. và Pagès, J. (1994). *Multiple factor analysis (AFMULT package).* [Tài liệu FactoMineR về MFA](https://search.r-project.org/CRAN/refmans/FactoMineR/html/MFA.html)
- *Testing the significance of the RV coefficient*, Computational Statistics & Data Analysis, 53, 82–91. [Tài liệu FactoMineR về RV](https://search.r-project.org/CRAN/refmans/FactoMineR/html/coeffRV.html)
- Schreurs và cộng sự (2024). *Predicting and improving complex beer flavor through machine learning.* [Bài báo nguồn dữ liệu](https://doi.org/10.1038/s41467-024-46346-0)
