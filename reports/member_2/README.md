# Thành viên 2 — ANOVA, Welch ANOVA, PCA

**Bản nháp báo cáo mục III** (biên tập để đưa vào báo cáo cuối): [section3_anova_pca_report.md](section3_anova_pca_report.md)

Nguồn số liệu là hai bản tóm tắt tiếng Việt, sinh tự động khi chạy `run_all.R`:

- Nhiệm vụ 3.1–3.4 (cơ sở lý thuyết ANOVA và PCA, kiểm tra giả định, ANOVA/Welch, Holm, kích thước hiệu ứng): [results/anova_welch/tables/anova_summary.md](../../results/anova_welch/tables/anova_summary.md)
- Nhiệm vụ 3.5–3.8 (PCA hai khối, eigenvalue, đóng góp biến, scree plot, biplot): [results/pca/tables/pca_summary.md](../../results/pca/tables/pca_summary.md)

## PCA

- [Số trục vượt ngưỡng phân tích song song, Kaiser, broken stick](../../results/pca/tables/pca_retention_summary.csv)
- Eigenvalue: [hóa học](../../results/pca/tables/pca_chemical_eigenvalues.csv), [cảm quan](../../results/pca/tables/pca_sensory_eigenvalues.csv)
- Biến dẫn đầu mỗi trục: [hóa học](../../results/pca/tables/pca_chemical_top_variables.csv), [cảm quan](../../results/pca/tables/pca_sensory_top_variables.csv)
- Mức trục gắn với kiểu bia (η²): [hóa học](../../results/pca/tables/pca_chemical_style_eta2.csv), [cảm quan](../../results/pca/tables/pca_sensory_style_eta2.csv)
- [Các chai có ảnh hưởng lớn tới PCA hóa học](../../results/pca/tables/pca_chemical_influential_individuals.csv)
- [Phân tích độ nhạy](../../results/pca/tables/pca_sensitivity.csv)
- [Tương quan điểm PC giữa hai khối](../../results/pca/tables/pca_cross_block_score_correlation.csv)
- Hình: `results/pca/figures/` (scree, vòng tròn tương quan, đóng góp biến, biplot, trọng tâm kiểu bia, tương quan giữa hai khối)

## ANOVA / Welch

- [Tổng hợp ANOVA, Welch, Kruskal–Wallis, Holm và kích thước hiệu ứng](../../results/anova_welch/tables/anova_welch_summary.csv)
- Giả định: [phần dư chuẩn](../../results/anova_welch/tables/assumption_residual_normality.csv), [Levene và tỉ số SD](../../results/anova_welch/tables/assumption_levene.csv), [Shapiro theo kiểu bia](../../results/anova_welch/tables/assumption_shapiro_by_style.csv)
- [Thống kê mô tả theo kiểu bia](../../results/anova_welch/tables/anova_style_descriptives.csv), [kiểu bia bị loại](../../results/anova_welch/tables/anova_excluded_styles.csv)
- [Độ nhạy khi đưa lại mọi kiểu bia](../../results/anova_welch/tables/anova_sensitivity_all_styles.csv)
- Hình: `results/anova_welch/figures/` (phân phối theo kiểu bia, Q-Q phần dư, kích thước hiệu ứng)
