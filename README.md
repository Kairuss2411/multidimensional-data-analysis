# Belgian Beer MFA Project

Đề tài: Đồng thuận giữa hồ sơ hóa học và cảm quan của bia Bỉ bằng phân tích nhân tố đa khối (MFA).

## 1) Cấu trúc thư mục

- data/: dữ liệu raw/interim/processed/metadata
- src/: hàm và module tái sử dụng
- scripts/: script chạy từng bước và pipeline tổng
- results/: bảng CSV và hình PNG/PDF theo từng phương pháp
- config/: cấu hình chung
- docs/: proposal, phân công, tài liệu phương pháp
- reports/: báo cáo thành viên và báo cáo tổng hợp
- tests/: kiểm thử dữ liệu và logic
- logs/: nhật ký thực thi

## 2) Cài đặt môi trường R

1. Cài R >= 4.3
2. Chạy:
   - `source("scripts/00_setup/02_init_renv.R")`
3. Với máy đã có `renv.lock`, chỉ cần:
   - `renv::restore()`

## 3) Dữ liệu đầu vào

- File nguồn chính: `data/raw/Supplemental Files and Figure source files.xlsx`
- Sheet chính dùng cho pipeline:
  - `Calibrated chemical dataset`
  - `Supplementary File S4`

## 4) Thứ tự chạy

- Khởi tạo cấu trúc: `source("scripts/00_setup/01_init_project.R")`
- Tiền xử lý + EDA: `source("scripts/01_preprocessing_eda/run_preprocessing_eda.R")`
- ANOVA/Welch + PCA: `source("scripts/02_anova_pca/run_anova_pca.R")`
- MFA: `source("scripts/03_mfa/run_mfa.R")`
- Within-style MFA: `source("scripts/04_within_style_mfa/run_within_style_mfa.R")`
- Permutation/Sensitivity: `source("scripts/05_permutation_sensitivity/run_permutation_sensitivity.R")`
- Chạy toàn bộ: `source("run_all.R")`

## 5) Quy tắc làm việc nhóm (Git)

- `main`: bản ổn định
- `dev`: tích hợp
- `feature/member1-preprocess-eda`
- `feature/member2-anova-pca`
- `feature/member3-mfa`
- `feature/member4-withinstyle-permutation`

## 6) Nguyên tắc tái lập

- Không ghi đè dữ liệu gốc trong `data/raw`
- Kết quả luôn lưu CSV, PNG/PDF trong `results`
- Thiết lập seed trong `config/project_config.yml`
- MFA và within-style MFA dùng cùng tập mẫu/biến/thang chuẩn hóa nền
