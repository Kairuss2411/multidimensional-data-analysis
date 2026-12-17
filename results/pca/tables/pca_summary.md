# III. PHÂN TÍCH THÀNH PHẦN CHÍNH (PCA) TỪNG KHỐI

> Tệp này do `src/anova_pca/write_pca_summary.R` sinh tự động khi chạy `run_all.R`. Mọi con số lấy từ các bảng trong `results/pca/tables/`.
> Hình nằm trong `results/pca/figures/` (PNG và PDF cùng tên). Cơ sở lý thuyết PCA ở mục 3.1.6 của [`anova_summary.md`](../../anova_welch/tables/anova_summary.md).

## Mở đầu: vai trò của PCA trong đề tài

PCA được chạy **riêng cho từng khối** trước khi chạy MFA, nhằm ba mục đích:

1. Mô tả cấu trúc bên trong mỗi khối: những nhóm biến nào cùng biến thiên, và các kiểu bia tách nhau theo hướng nào.
2. Phát hiện các trục bị một vài mẫu chi phối, trước khi đưa dữ liệu vào MFA.
3. Cung cấp trọng số khối cho MFA. MFA chia mỗi khối cho √λ₁, với λ₁ là eigenvalue đầu tiên của PCA khối đó. Ở đây λ₁ = 10,3645 (hóa học) và 8,6475 (cảm quan), khớp với `separate.analyses` của MFA ở Q1.

### Dữ liệu và thiết lập

| Thành phần | Khối hóa học | Khối cảm quan |
| --- | --- | --- |
| Số mẫu | 250 | 250 |
| Số biến hoạt động | 70 | 50 |
| Ô thiếu (điền bằng trung bình toàn mẫu, như Q1) | 69 | 0 |
| Chuẩn hóa | Mỗi biến về phương sai 1 | Mỗi biến về phương sai 1 |

- PCA chuẩn hóa (`scale.unit = TRUE`) là bắt buộc vì các biến hóa học có đơn vị rất khác nhau (mg/L, g/L, % v/v, EBC, pH).
- Hai cột mã số `beer` và `beer_id` được loại khỏi tập biến. Phiên bản trước của `run_pca.R` vô tình đưa hai cột này vào làm biến PCA, nên khối hóa học có 72 biến, khối cảm quan 52 biến, và eigenvalue bị lệch. Phiên bản hiện tại dùng đúng tập biến của MFA ở Q1.
- `kiểu bia` (`tasting_category_fine`) **không** tham gia dựng trục. Biến này chỉ dùng sau khi dựng trục để đọc kết quả, qua η² và trung vị điểm của từng kiểu.

## 3.5. PCA khối hóa học

### Eigenvalue

| Trục | Eigenvalue | % phương sai | % tích lũy | Ngưỡng song song (95%) | Broken stick |
| --- | --- | --- | --- | --- | --- |
| 1 | 10,36 | 14,8% | 14,8% | 2,53 | 4,83 |
| 2 | 8,77 | 12,5% | 27,3% | 2,27 | 3,83 |
| 3 | 4,74 | 6,8% | 34,1% | 2,15 | 3,33 |
| 4 | 4,23 | 6,0% | 40,1% | 2,05 | 3,00 |
| 5 | 3,06 | 4,4% | 44,5% | 1,99 | 2,75 |
| 6 | 2,52 | 3,6% | 48,1% | 1,93 | 2,55 |

### Các trục chính

| Trục | % phương sai | η² theo kiểu bia | Biến đóng góp nhiều nhất (hệ số tải) | Kiểu bia thấp nhất → cao nhất (trung vị điểm, kiểu có ≥ 5 mẫu) |
| --- | --- | --- | --- | --- |
| 1 | 14,8% | 0,13 | `Z.nerolidol` (+0,89), `E.caryophyllene` (+0,84), `styrene` (+0,82), `ethyl.butyrate` (+0,80) | Low/No alcohol (-2,43), Pils/Lager (-1,89), Wheat (-1,11) → Strong ale (0,48), Christmas (0,04), Tripel (-0,13) |
| 2 | 12,5% | 0,74 | `ethanol..v.v.` (+0,86), `kcalperc` (+0,77), `isopentyl_acetate` (+0,75), `isobutyl_acetate` (+0,73) | Fruitbeer (-6,38), Low/No alcohol (-5,29), Kriek (-3,86) → Strong ale (3,97), Tripel (2,35), Christmas (2,10) |
| 3 | 6,8% | 0,65 | `lactic_acid.mg.L.` (+0,73), `acetic_acid.g.L.` (+0,67), `ethyl_isovalerate` (+0,67), `pH` (-0,48) | Low/No alcohol (-2,48), Wheat (-2,36), Saison (-1,78) → Kriek (5,00), Lambic (3,59), West Flanders ale (3,44) |

- **Dim 1** (14,8% phương sai): các hợp chất thơm dạng vết: sesquiterpen (nerolidol, caryophyllene), styrene, ester mạch ngắn (ethyl butyrate, hexyl acetate) và hợp chất 'xanh' (3Z-hexenol). Đây là trục của **vài chai có nồng độ hợp chất vết rất cao**, không phải một xu hướng chung của mẫu (xem bên dưới và mục 3.9).
- **Dim 2** (12,5% phương sai): **cường độ lên men**: ethanol, năng lượng (kcal), rượu bậc cao (isoamyl alcohol, isobutanol), ester acetate (isopentyl, isobutyl acetate) và glycerol cùng tăng.
- **Dim 3** (6,8% phương sai): **độ chua**: acid lactic, acid acetic, ethyl isovalerate tăng và pH giảm.

**Dim 1 bị vài chai chi phối.** Nếu mọi chai đóng góp như nhau, mỗi chai chiếm 0,4% của một trục. Ở Dim 1, 6 chai vượt ngưỡng 5%. Riêng chai `5425100322608` (Fruitbeer) đóng góp 41,9%. Chai này có điểm z lớn hơn 5 trên 15 biến hóa học cùng lúc. Trong khi đó, η² của Dim 1 theo kiểu bia chỉ là 0,13. Ngay cả kiểu bia của chai này cũng không nằm cao trên trục: trung bình Dim 1 của Fruitbeer là 3,93 nhưng trung vị chỉ -0,60 (8 mẫu), vì một chai kéo cả trung bình lên. Vậy Dim 1 **không** phải một hướng phân biệt các kiểu bia mà là hướng của vài sản phẩm cá biệt (mục 3.9). Vì lý do này, bảng trên xếp kiểu bia theo **trung vị** và chỉ xét các kiểu có ít nhất 5 mẫu.

**Dim 2 và Dim 3 gắn chặt với kiểu bia** (η² = 0,74 và 0,65). Dim 2 tách các kiểu bia nhẹ hoặc không cồn khỏi các kiểu bia mạnh. Dim 3 tách nhóm bia chua lên men tự nhiên (Kriek, Lambic, West Flanders ale) khỏi phần còn lại. Đây là hai trục hóa học có ý nghĩa sản phẩm rõ nhất (độ vững của từng trục ở mục 3.9).

## 3.6. PCA khối cảm quan

### Eigenvalue

| Trục | Eigenvalue | % phương sai | % tích lũy | Ngưỡng song song (95%) | Broken stick |
| --- | --- | --- | --- | --- | --- |
| 1 | 8,65 | 17,3% | 17,3% | 2,11 | 4,50 |
| 2 | 6,51 | 13,0% | 30,3% | 1,97 | 3,50 |
| 3 | 5,42 | 10,8% | 41,1% | 1,88 | 3,00 |
| 4 | 3,32 | 6,6% | 47,8% | 1,80 | 2,67 |
| 5 | 2,71 | 5,4% | 53,2% | 1,74 | 2,42 |
| 6 | 2,05 | 4,1% | 57,3% | 1,68 | 2,22 |

### Các trục chính

| Trục | % phương sai | η² theo kiểu bia | Biến đóng góp nhiều nhất (hệ số tải) | Kiểu bia thấp nhất → cao nhất (trung vị điểm, kiểu có ≥ 5 mẫu) |
| --- | --- | --- | --- | --- |
| 1 | 17,3% | 0,70 | `alcohol` (+0,81), `F_hops_all` (+0,79), `body` (+0,77), `bitternes` (+0,75) | Low/No alcohol (-4,94), Fruitbeer (-4,56), Kriek (-4,10) → Strong ale (3,43), Hoppy (3,19), Stout/Porter (2,66) |
| 2 | 13,0% | 0,38 | `F_esters_all` (+0,67), `F_esters_isoaa` (+0,65), `sweetness` (+0,60), `A_esters_all` (+0,60) | Brett/cofermented (-2,92), Hoppy (-2,72), Saison (-2,68) → Scotch (2,99), Christmas (2,51), Flanders old brown (1,56) |
| 3 | 10,8% | 0,28 | `A_esters_all` (+0,58), `F_hops_tropical` (+0,57), `A_hops_tropical` (+0,56), `A_esters_fruity` (+0,52) | Pils/Lager (-2,47), Low/No alcohol (-2,34), Stout/Porter (-1,91) → Fruitbeer (2,88), Kriek (2,10), Hoppy (0,72) |

- **Dim 1** (17,3% phương sai): **độ mạnh và độ đắng**: cảm nhận cồn, thân bia (body), vị đắng, hương vị hoa bia và hậu vị cùng tăng.
- **Dim 2** (13,0% phương sai): **ester – ngọt – caramel** đối lập với **hoa bia (cam chanh, tổng thể, noble), vị đắng và mùi barnyard**.
- **Dim 3** (10,8% phương sai): **hương trái cây/nhiệt đới** (ester, hoa bia nhiệt đới) đối lập với **hương mạch nha**.

Khác với khối hóa học, **không có chai nào chi phối khối cảm quan**: đóng góp lớn nhất của một chai cho Dim 1–2 chỉ là 4,8%, không chai nào vượt ngưỡng 5%. Điều này phù hợp với hình dạng phân phối: chỉ 6/50 biến cảm quan có hệ số bất đối xứng (skewness) > 3, so với 39/70 biến hóa học. Dim 1 cảm quan gắn mạnh với kiểu bia (η² = 0,70), tức hội đồng nếm phân biệt các kiểu bia trước hết theo độ mạnh, độ đắng và thân bia.

## 3.7. Eigenvalue, phương sai giải thích và đóng góp của biến

### Số trục theo từng tiêu chí và số trục được diễn giải

| Tiêu chí | Hóa học | Cảm quan |
| --- | --- | --- |
| Số trục vượt ngưỡng phân tích song song (Horn, 500 hoán vị, phân vị 95%) | 9 | 8 |
| **Số trục được diễn giải trong báo cáo** | **3** | **3** |
| Kaiser (eigenvalue > 1) | 19 | 12 |
| Broken stick | 5 | 5 |
| Số trục để đạt 50% phương sai | 7 | 5 |
| Số trục để đạt 70% phương sai | 16 | 11 |

**Nhận xét.**

- Hai trục đầu chỉ giải thích 27,3% phương sai của khối hóa học và 30,3% của khối cảm quan. Phương sai trải trên nhiều trục, đúng với dữ liệu gồm nhiều hợp chất đo độc lập. Mặt phẳng Dim 1–2 chỉ là một lát cắt, không phải bức tranh đầy đủ.
- Phân tích song song cho thấy 9 thành phần hóa học và 8 thành phần cảm quan vượt ngưỡng tham chiếu từ dữ liệu hoán vị. Báo cáo tập trung diễn giải ba thành phần đầu của mỗi khối, giải thích lần lượt 34,1% và 41,1% phương sai. Riêng ở khối hóa học, dù eigenvalue giảm mạnh từ PC2 sang PC3, PC3 vẫn được trình bày vì các hệ số tải gợi ý một hướng liên quan đến độ chua. Điểm trên trục này cũng tương quan với PC4 cảm quan (|r| = 0,59).
- **Điểm gãy trên scree plot.** Vị trí điểm gãy phụ thuộc cách đọc đồ thị, nên chỉ được mô tả bằng lời. Ở khối hóa học, eigenvalue giảm mạnh nhất từ PC2 sang PC3 (8,77 → 4,74); các mức giảm sau đó đều nhỏ hơn. Ở khối cảm quan, ba eigenvalue đầu (8,65; 6,51; 5,42) tách khỏi phần còn lại, và mức giảm lớn nhất nằm giữa PC3 và PC4 (5,42 → 3,32).
- Tiêu chí Kaiser giữ tới 19 và 12 trục. Với số biến lớn, tiêu chí này giữ quá nhiều trục, vì nhiễu thuần cũng tạo ra eigenvalue lớn hơn 1: ngưỡng song song cho trục 1 của khối hóa học đã là 2,53. Broken stick (5 và 5 trục) là một cận dưới thận trọng.
- Hệ số tải, cos² và mức đóng góp của mọi trục có trong `pca_*_variable_loadings.csv`, `pca_*_variable_cos2.csv`, `pca_*_variable_contrib.csv`; các trục 4–5 được tóm tắt trong `pca_*_top_variables.csv`.

- **Đóng góp của biến.** Nếu mọi biến đóng góp như nhau, mỗi biến chiếm 100/70 = 1,43% (hóa học) hoặc 100/50 = 2,00% (cảm quan) của một trục. Ở hóa học Dim 1, biến dẫn đầu đóng góp 7,7%; ở cảm quan Dim 1, 7,6%. Như vậy mỗi trục được tạo bởi một nhóm biến cùng biến thiên, không phải bởi một biến đơn lẻ.

### Biến gần trùng nhau (kiểm tra dư thừa theo đề cương 5.1)

Các cặp biến có |r| Pearson ≥ 0,9 trong cùng một khối (`pca_*_redundant_pairs.csv`):

| Khối | Cặp biến | Pearson r | Spearman ρ |
| --- | --- | --- | --- |
| Hóa học | `E.caryophyllene` – `Z.nerolidol` | 0,971 | 0,383 |
| Hóa học | `hexyl.acetate` – `E.caryophyllene` | 0,945 | 0,141 |
| Cảm quan | `stale_hops` – `barnyard` | 0,979 | 0,966 |

- **Cặp hóa học**: Pearson rất cao nhưng Spearman thấp. Tương quan tuyến tính này không phải một xu hướng chung mà do vài chai có nồng độ cực cao của cả hai hợp chất cùng lúc. Đây cũng chính là các biến dẫn đầu Dim 1 hóa học.
- **Cặp cảm quan**: Pearson và Spearman đều gần 1, và giá trị hai biến gần như trùng nhau ở mọi chai. Hai thuộc tính có nghĩa khác nhau (hoa bia cũ / mùi chuồng trại) mà gần như trùng hệt là điều bất thường. Cần đối chiếu lại với sheet gốc; nhóm giữ nguyên dữ liệu thô theo quy định của dự án. Trong PCA chuẩn hóa, cặp này tương đương một biến được tính hai lần.
- Các thuộc tính tổng hợp `*_all` (ví dụ `A_hops_all`) tương quan 0,87–0,93 với trung bình các thuộc tính con của chúng, và `kcalperc` tương quan 0,82 với ethanol. Đây là trùng lặp một phần theo định nghĩa nhưng không phải bản sao. Nhóm giữ cả hai để dùng đúng tập biến của MFA ở Q1, và lưu ý rằng các nhóm thuộc tính này vì thế có trọng số lớn hơn trong PCA.
- Khối cảm quan có thuộc tính `overall` (đánh giá tổng thể), mang tính thị hiếu hơn là mô tả. Biến này vẫn được giữ vì nằm trong tập biến của MFA ở Q1; hệ số tải của nó có trong `pca_sensory_variable_loadings.csv`.

## 3.8. Scree plot, biplot và các hình khác

| Hình | Nội dung |
| --- | --- |
| `pca_chemical_scree`, `pca_sensory_scree` | Eigenvalue, % phương sai, ngưỡng phân tích song song, broken stick và Kaiser |
| `pca_*_variables_dim1_dim2` | Vòng tròn tương quan; gắn nhãn 10 biến đóng góp nhiều nhất cho mặt phẳng Dim 1–2 |
| `pca_*_top_contrib` | 10 biến đóng góp nhiều nhất cho Dim 1–3, kèm hệ số tải và mức đóng góp đều |
| `pca_*_biplot_dim1_dim2` | Biplot: các chai và các biến dẫn đầu trên cùng mặt phẳng |
| `pca_*_individuals_style` | Các chai, trung vị điểm của từng kiểu bia (đánh dấu * kiểu dưới 5 mẫu), và các chai có ảnh hưởng lớn |
| `pca_cross_block_score_correlation` | Tương quan giữa điểm PC của hai khối |

## 3.9. Bổ sung: độ nhạy của PCA hóa học

Khi bỏ bớt mẫu hoặc đổi thang đo, các trục có thể đổi thứ tự. Vì vậy mỗi trục gốc được ghép với trục **giống nó nhất** trong PCA mới, đo bằng hệ số tương đồng Tucker |φ| giữa hai vectơ hệ số tải (cosin không trừ trung bình, chuẩn mực để so trục PCA/FA). Mỗi ô ghi `trục ghép được / |φ|`; |φ| ≥ 0,95 nghĩa là hai trục gần như trùng hướng, |φ| < 0,85 là khác biệt rõ.

| Kịch bản | Số mẫu dựng trục | Dim 1 · Dim 2 · Dim 3 gốc → trục mới | Đóng góp lớn nhất của 1 chai (Dim 1–3) |
| --- | --- | --- | --- |
| Gốc (250 mẫu, thang chuẩn hóa) | 250 | Dim 1 / 1,00 · Dim 2 / 1,00 · Dim 3 / 1,00 | 41,9% |
| Đưa chai đóng góp nhiều nhất cho Dim 1 (`5425100322608`) thành cá thể bổ sung | 249 | Dim 1 / 0,91 · Dim 2 / 0,93 · Dim 3 / 0,98 | 26,6% |
| Đưa cả 6 chai có ảnh hưởng lớn thành cá thể bổ sung | 244 | Dim 2 / 0,61 · Dim 1 / 0,95 · Dim 2 / 0,71 | 18,5% |
| log(1 + x) trước khi điền trung bình trên thang log cho 59 biến không âm, lệch phải (skewness > 1), trừ pH | 250 | Dim 1 / 0,96 · Dim 2 / 0,97 · Dim 3 / 0,97 | 22,1% |

- **Bỏ chai cực đoan nhất**: Dim 1 vẫn tương tự (|φ| = 0,91), nhưng chai kế tiếp lại đóng góp 26,6% cho trục này.
- **Bỏ cả 6 chai có ảnh hưởng lớn** (2,4% mẫu): Dim 1 gốc **không còn tương ứng với trục nào** (|φ| tốt nhất = 0,61, với Dim 2 mới). Dim 2 gốc trở thành Dim 1 mới (|φ| = 0,95), tức trục cường độ lên men. Như vậy trục hợp chất vết gần như chỉ tồn tại nhờ 6 chai này. Trong kịch bản này, Dim 2 mới lại bị một chai khác chi phối (18,1%).
- **Biến đổi log** cho các nồng độ lệch phải: Dim 1 vẫn giữ hướng (|φ| = 0,96), nhưng một chai vẫn đóng góp 22,1%. Log làm giảm ảnh hưởng của các chai cực đoan nhưng không loại bỏ được nó, nên kịch bản này **không** chứng minh rằng trục 1 tồn tại độc lập với các chai đó.
- **Kết luận**: Dim 2 giữ hướng trong mọi kịch bản (|φ| ≥ 0,9). Không vững: Dim 1 (|φ| = 0,61 khi bỏ các chai ảnh hưởng lớn); Dim 3 (|φ| = 0,71 khi bỏ các chai ảnh hưởng lớn). Dim 1 là trục mô tả 6 sản phẩm cá biệt, không phải cấu trúc chung của bia Bỉ. Các chai này là sản phẩm thật chứ không phải lỗi đo, nên phân tích chính vẫn giữ chúng, nhưng không nên diễn giải Dim 1 như một chiều hương vị chung. Dim 3 (độ chua) cũng nên được đọc thận trọng hơn Dim 2.
- Khối cảm quan: bỏ chai đóng góp nhiều nhất cho Dim 1 không làm đổi các trục (|φ| ≥ 0,999 cho Dim 1–3).

**Hệ quả cho MFA.** MFA gán cho mỗi biến của khối hóa học trọng số 1/λ₁ (tương đương chia dữ liệu cho √λ₁), mà λ₁ chính là eigenvalue của Dim 1 hóa học, tức trục bị vài chai chi phối. Do đó trọng số khối hóa học trong MFA cũng phụ thuộc một phần vào các chai đó. Nhóm MFA (Q1) nên nêu điều này khi diễn giải mức đóng góp của khối hóa học.

## 3.10. Bổ sung: liên hệ giữa hai khối, cầu nối sang MFA

Bảng `pca_cross_block_score_correlation.csv` cho tương quan giữa 5 trục hóa học và 5 trục cảm quan, tính trên cùng 250 chai. Dấu của một trục PCA là tùy ý, nên chỉ đọc độ lớn.

- Cặp mạnh nhất: **hóa học Dim 2 [`ethanol..v.v.` (+0,86), `kcalperc` (+0,77), `isopentyl_acetate` (+0,75)] × cảm quan Dim 1 [`alcohol` (+0,81), `F_hops_all` (+0,79), `body` (+0,77)], r = 0,71**. Cường độ lên men đo bằng hóa học trùng với độ mạnh, thân bia và độ đắng mà hội đồng nếm cảm nhận được.
- Cặp thứ hai: **hóa học Dim 3 [`lactic_acid.mg.L.` (+0,73), `acetic_acid.g.L.` (+0,67), `ethyl_isovalerate` (+0,67)] × cảm quan Dim 4 [`acetic` (+0,75), `acidity` (+0,74), `lactic` (+0,68)], r = 0,59**. Độ chua đo được (acid lactic, acid acetic) tương ứng với vị chua mà hội đồng nếm cảm nhận được.
- Cặp thứ ba: hóa học Dim 5 [`octyl_acetate` (-0,63), `ethyl_decanoate` (+0,57), `ethyl_octanoate` (+0,50)] × cảm quan Dim 2 [`F_esters_all` (+0,67), `F_esters_isoaa` (+0,65), `sweetness` (+0,60)], r = -0,50.
- Hóa học Dim 1, trục lớn nhất của khối hóa học, gần như **không tương ứng** với trục cảm quan nào trong 5 trục đầu (|r| lớn nhất = 0,15). Nồng độ cực cao của các hợp chất vết ở vài chai không chuyển thành một hướng cảm nhận chung của hội đồng nếm.

Hai PCA riêng lẻ không được thiết kế để tối đa hóa sự đồng thuận giữa hai khối. Thứ tự các trục ở mỗi khối chỉ phản ánh phương sai nội khối, nên trục mạnh nhất của khối này có thể ghép với trục thứ hai của khối kia. Đây chính là lý do đề tài cần MFA: MFA cân bằng hai khối rồi tìm các trục chung. Kết quả PCA ở đây cho thấy trước phần cấu trúc chung mà MFA (Q1) cần tìm lại: trục cường độ lên men / độ mạnh, và trục độ chua.

## 3.11. Hạn chế

- PCA chuẩn hóa cho mọi biến trọng số như nhau. Các hợp chất vết có phân phối lệch nặng có thể tạo ra trục lớn chỉ từ vài mẫu (mục 3.9). Đề cương cho phép biến đổi log các chỉ tiêu phù hợp; nhóm chỉ dùng log làm kiểm tra độ nhạy để giữ cùng thang dữ liệu với MFA ở Q1, và kết quả cho thấy log không đủ để loại bỏ ảnh hưởng của các chai cực đoan.
- Ô thiếu được điền bằng trung bình toàn mẫu (69 ô hóa học, 0 ô cảm quan). Cách này kéo các mẫu thiếu về gốc tọa độ và làm giảm nhẹ phương sai.
- η² theo kiểu bia mang tính mô tả. Có 22 kiểu bia với cỡ mẫu không đều (3–31 mẫu), nên trọng tâm của các kiểu nhỏ kém chính xác. Giá trị p trong `pca_*_style_eta2.csv` chỉ để tham khảo.
- Tương quan giữa điểm PC của hai khối là thống kê mô tả. Kiểm định chính thức sự đồng thuận giữa hai khối là hệ số RV và kiểm định hoán vị ở phần MFA (Q1) và within-style (Q2).
