# Assignment ↔ Output Crosswalk

| Assignment item | Status | Code path | Main outputs |
| --- | --- | --- | --- |
| Build unified dataset and QC | Completed | `src/preprocessing_eda/build_master_dataset.R` | `data/processed/master_dataset.csv`, `data/processed/master_dataset_imputed.csv`, `results/preprocessing_eda/tables/eda_numeric_summary.csv` |
| Descriptive EDA by style and blocks | Completed | `src/preprocessing_eda/run_eda.R` | `results/preprocessing_eda/tables/descriptive_by_block.csv`, `results/preprocessing_eda/figures/*.png` |
| ANOVA/Welch for group differences | Completed | `src/anova_pca/run_anova_welch.R` | `results/anova_welch/tables/anova_welch_summary.csv`, `results/anova_welch/tables/assumption_*.csv` |
| PCA for chemical/sensory structure | Completed | `src/anova_pca/run_pca.R` | `results/pca/tables/pca_*_eigenvalues.csv`, `results/pca/figures/pca_*_biplot_dim1_dim2.png` |
| MFA for integrated latent structure (Q1) | Completed | `src/mfa/run_mfa.R` | `results/mfa/tables/mfa_eigenvalues.csv`, `results/mfa/tables/mfa_group_contribution.csv`, `results/mfa/tables/q1_summary.md` |
| Within-style MFA and RV comparison (Q2) | Completed | `src/within_style_mfa/run_within_style_mfa.R`, `src/within_style_mfa/within_style_helpers.R`, `src/within_style_mfa/plot_within_style.R` | `results/within_style_mfa/tables/rv_global_vs_within_style.csv`, `results/within_style_mfa/tables/within_style_block_inertia.csv`, `results/within_style_mfa/tables/within_style_mfa_axis_agreement.csv`, `results/within_style_mfa/figures/ws08_axis_agreement.png` |
| Member 4 report, sections 5.1–5.8 | Completed | `src/within_style_mfa/write_q2_summary.R` | [Vietnamese Q2 report](../../results/within_style_mfa/tables/q2_summary.md), [Member 4 output index](../member_4/README.md) |
| Permutation significance + sensitivity | Completed | `src/within_style_mfa/within_style_helpers.R`, `src/permutation_sensitivity/run_permutation_sensitivity.R` | `results/within_style_mfa/tables/permutation_test_summary.csv`, `results/within_style_mfa/tables/sensitivity_rv_scenarios.csv`, `results/within_style_mfa/figures/ws02_permutation_null.png`, `results/within_style_mfa/figures/ws07_sensitivity.png` |
| End-to-end reproducible execution | Completed | `run_all.R`, `tests/test_data_contracts.R` | Exit code 0 for both runs |

## Notes

- MFA plotting emits ellipse warnings for styles with very small sample counts; this affects only confidence ellipse overlays, not core decomposition outputs.
- No fabricated values were introduced; all files are generated from the workbook under `data/raw/`.
- Q2 RV values are on the Q1 scale (Q1 data divided by Q1 SD, style-centered without re-standardization; within-style MFA `type = "c"`). Q1 `mfa_rv_global.csv` reports RV on unscaled values, so the two files are not on the same basis.
- Q2 inference uses the within-style permutation p-value only; the ratio of the two RV values is not interpreted as a share of concordance.
