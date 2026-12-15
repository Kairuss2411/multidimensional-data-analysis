# Belgian Beer MFA Project

Đề tài: Đồng thuận giữa hồ sơ hóa học và cảm quan của bia Bỉ bằng phân tích nhân tố đa khối (MFA).

## 1) Cấu trúc thư mục

- `data/`: dữ liệu `raw/`, `interim/`, `processed/`, `metadata/`
- `src/`: hàm và module tái sử dụng (`common/`, `preprocessing_eda/`, `anova_pca/`, `mfa/`, `within_style_mfa/`, `permutation_sensitivity/`)
- `scripts/`: script chạy từng bước, pipeline tổng và đồng bộ hình báo cáo
- `results/`: bảng CSV và hình PNG/PDF theo từng phương pháp
- `config/`: cấu hình chung (`project_config.yml`)
- `docs/`: đề xuất, phân công, tài liệu phương pháp
- `reports/`: báo cáo thành viên và bảng đối chiếu đầu ra (`reports/final/assignment_output_crosswalk.md`)
- `baocao/`: mã nguồn LaTeX báo cáo cuối kỳ và hình ảnh đồng bộ từ `results/`
- `tests/`: kiểm thử hợp đồng dữ liệu và tính nhất quán số liệu (`test_data_contracts.R`)
- `logs/`: nhật ký thực thi

## 2) Cài đặt môi trường R

1. Cài R >= 4.3
2. Với máy đã có `renv.lock` (khuyến nghị):
   - `renv::restore()`
   - Kiểm tra trạng thái đồng bộ: `renv::status()`
3. Khởi tạo lại môi trường từ đầu (nếu cần):
   - `source("scripts/00_setup/02_init_renv.R")`

## 3) Dữ liệu đầu vào

- File nguồn chính: `data/raw/Supplemental Files and Figure source files.xlsx` (MD5: `52645e38d90aafda272532e19e2fea1c`)
- Sheet chính dùng cho pipeline:
  - `Calibrated chemical dataset` (250 mẫu x 70 biến hóa học chủ động + 3 cột khóa/chủng loại)
  - `Supplementary File S4` (250 mẫu x 50 biến cảm quan chủ động + 3 cột khóa/chủng loại)

## 4) Thứ tự chạy và kiểm định

Chạy toàn bộ chuỗi phân tích (bao gồm đồng bộ tự động 18 hình vào `baocao/Images/`) và kiểm thử hợp đồng dữ liệu từ thư mục gốc dự án:

```bash
Rscript run_all.R
Rscript tests/test_data_contracts.R
```

Hoặc chạy từng bước riêng lẻ theo thứ tự:

1. Khởi tạo thư mục: `Rscript scripts/00_setup/01_init_project.R`
2. Tiền xử lý + EDA: `Rscript scripts/01_preprocessing_eda/run_preprocessing_eda.R`
3. ANOVA/Welch + PCA: `Rscript scripts/02_anova_pca/run_anova_pca.R`
4. MFA toàn cục (Q1): `Rscript scripts/03_mfa/run_mfa.R`
5. Within-style MFA + độ nhạy (Q2): `Rscript scripts/04_within_style_mfa/run_within_style_mfa.R`
6. Tổng hợp hoán vị và độ nhạy: `Rscript scripts/05_permutation_sensitivity/run_permutation_sensitivity.R`
7. Đồng bộ hình sang `baocao/Images/`: `Rscript scripts/99_pipeline/sync_report_figures.R`

## 5) Nguyên tắc tái lập

- Không ghi đè dữ liệu gốc trong `data/raw/`
- Kết quả luôn lưu CSV và PNG/PDF trong `results/`
- Thiết lập hạt giống (`20261203`) và các tham số trong `config/project_config.yml`
- MFA (Q1) và within-style MFA (Q2) dùng cùng tập 250 mẫu, cùng 120 biến hoạt động và cùng thang chuẩn hóa Q1 (`RV = 0.354017` toàn cục, `0.156452` nội nhóm)
