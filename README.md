# Đồng thuận giữa hồ sơ hóa học và cảm quan của bia Bỉ

Bài tập lớn môn **Phân tích và xử lý dữ liệu đa chiều (GK5037)** — Nhóm 7, Trường Đại học Bách Khoa TP.HCM.

- Giảng viên hướng dẫn: PGS.TS Nguyễn Hoàng Dũng
- Thành viên: Nguyễn Minh Quang (2470571), Nguyễn Đăng Khoa (2570431), Nguyễn Phi Hào (2570890)

## Giới thiệu

Dự án phân tích mối liên hệ giữa hồ sơ hóa học (70 biến) và hồ sơ cảm quan (50 biến) trên 250 mẫu bia Bỉ thuộc 22 chủng loại, sử dụng bộ dữ liệu từ `data/raw/Supplemental Files and Figure source files.xlsx` (hai sheet `Calibrated chemical dataset` và `Supplementary File S4`).

Nội dung chính gồm tiền xử lý và khám phá dữ liệu, kiểm định khác biệt theo chủng loại bia (ANOVA / Welch ANOVA), phân tích thành phần chính theo từng khối (PCA), phân tích nhân tố đa khối toàn cục (MFA) và phân tích nội nhóm theo chủng loại (within-style MFA) kèm kiểm định hoán vị và độ nhạy.

## Cấu trúc thư mục

- `baocao/`: mã nguồn LaTeX và bản PDF báo cáo cuối kỳ (`baocao/Report/Report_GK5037_Nhom7.pdf`)
- `config/`: file cấu hình chung (`project_config.yml`)
- `data/`: dữ liệu gốc (`raw/`), dữ liệu đã xử lý (`processed/`) và bảng thống kê kiểm tra chất lượng (`metadata/`)
- `docs/`: đề cương và bảng phân công công việc của nhóm
- `results/`: các bảng CSV và biểu đồ (PNG, PDF) xuất ra từ từng bước phân tích
- `scripts/`: các script chạy từng bước và chạy toàn bộ quy trình
- `src/`: mã nguồn các hàm xử lý, phân tích và vẽ biểu đồ bằng R
- `tests/`: kiểm tra lại tính nhất quán của dữ liệu và kết quả đầu ra

## Cài đặt và chạy

Yêu cầu R phiên bản 4.3 trở lên. Mở R tại thư mục gốc dự án và khôi phục các gói từ `renv.lock`:

```r
renv::restore()
```

Chạy toàn bộ quy trình phân tích (tự động đồng bộ biểu đồ vào `baocao/Images/` và cập nhật Phụ lục A):

```bash
Rscript run_all.R
```

Kiểm tra lại các bảng kết quả sau khi chạy:

```bash
Rscript tests/test_data_contracts.R
```

Nếu chỉ muốn chạy riêng từng bước:

```bash
Rscript scripts/00_setup/01_init_project.R
Rscript scripts/01_preprocessing_eda/run_preprocessing_eda.R
Rscript scripts/02_anova_pca/run_anova_pca.R
Rscript scripts/03_mfa/run_mfa.R
Rscript scripts/04_within_style_mfa/run_within_style_mfa.R
Rscript scripts/05_permutation_sensitivity/run_permutation_sensitivity.R
Rscript scripts/99_pipeline/sync_report_figures.R
```

## Báo cáo

Bản báo cáo hoàn chỉnh nằm tại `baocao/Report/Report_GK5037_Nhom7.pdf`. Để biên dịch lại từ mã nguồn LaTeX, chạy `pdflatex` trên file `baocao/main.tex`.
