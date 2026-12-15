# Thành viên 3: MFA toàn cục (Q1)

Code: [`src/mfa/run_mfa.R`](../../src/mfa/run_mfa.R) (chạy bằng `scripts/03_mfa/run_mfa.R`). Hình trục riêng phần và cá thể riêng phần tiếng Việt: [`src/mfa/plot_partial_mfa.R`](../../src/mfa/plot_partial_mfa.R).

Các bước trong `run_mfa.R`:

1. `read_blocks()`: đọc `chemical_block.csv`, `sensory_block.csv`, `style_metadata.csv`; kiểm tra khóa `beer_id`, thứ tự mẫu, 250 mẫu x 70 biến hóa học + 50 biến cảm quan.
2. `impute_mat()` + `standardize_mat()`: điền 69 ô thiếu của khối hóa học bằng trung bình toàn mẫu (dùng helper chung trong `src/common/analysis_utils.R`), chuẩn hóa từng biến.
3. `fit_mfa()`: MFA hai khối (`type = c("s", "s")` trên dữ liệu đã điền thiếu để `MFA$separate.analyses` khớp chính xác trị riêng $\lambda_1$ của PCA từng khối; `ncp` đọc từ `config/project_config.yml`).
4. `export_fit()`: bảng trị riêng, đóng góp, tọa độ (đều kèm cột định danh tường minh `dimension`, `group`, `variable`, `beer_id`), tương quan điểm chiếu theo trục; hình tiếng Việt `mfa_group_contribution`, `mfa_individuals_dim1_dim2`, `mfa_partial_axes_dim1_dim2`, `mfa_partial_individuals_dim1_dim2`.
5. RV toàn cục trên biến chuẩn hóa (`0,3540`, $\mathrm{RV}_2 = 0{,}3521$), Spearman ethanol-alcohol (`0,817`) và bitterness-bitternes (`0,682`).
6. `robustness()`: phát hiện cực trị hai phía (`extreme_values.csv`), độ nhạy (loại mẫu dẫn đầu Dim 2 `#177`, loại riêng 2 mẫu cực trị >99% SS `#151/#156`, loại 4 mẫu cực trị đơn biến, loại top 6 Dim 2, điền trung vị, loại `overall`/`barnyard`, loại 6 biến `*_all`, loại đồng thời 8 biến cảm quan, `log1p`, `winsor`, `rank`), ghép trục bằng hệ số tương đồng Tucker (`q1_sensitivity_axis_congruence.csv`) và RV leave-one-out.
7. HCPC thăm dò (Ward trên 5 chiều đầu MFA, kèm `hcpc_cluster_summary.csv`, `hcpc_stability.csv`, `hcpc_subsample_stability.csv` và chỉ số ARI so với 22 chủng loại) và `q1_summary.md`.

Kết quả chính:

- [Tóm tắt Q1](../../results/mfa/tables/q1_summary.md)
- [RV toàn cục](../../results/mfa/tables/mfa_rv_global.csv) | [Trị riêng](../../results/mfa/tables/mfa_eigenvalues.csv) | [Đóng góp khối](../../results/mfa/tables/mfa_group_contribution.csv) | [Đóng góp biến](../../results/mfa/tables/mfa_variable_contribution.csv)
- [Mức đồng ý hai khối theo trục](../../results/mfa/tables/mfa_axis_agreement.csv)
- [Độ nhạy Q1](../../results/mfa/tables/q1_sensitivity.csv) | [Ghép trục Tucker](../../results/mfa/tables/q1_sensitivity_axis_congruence.csv) | [Cực trị đơn biến](../../results/mfa/tables/extreme_values.csv) | [RV leave-one-out](../../results/mfa/tables/global_rv_leave_one_out.csv)
- [Tóm tắt phân cụm HCPC](../../results/mfa/tables/hcpc_cluster_summary.csv) | [Độ ổn định HCPC](../../results/mfa/tables/hcpc_stability.csv)
- Hình: `results/mfa/figures/mfa_group_contribution`, `mfa_individuals_dim1_dim2`, `mfa_partial_axes_dim1_dim2`, `mfa_partial_individuals_dim1_dim2`, `Fig10_partial_individuals` (PNG + PDF)
