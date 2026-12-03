# Assignment ↔ Output Crosswalk

| Assignment item | Status | Code path | Main outputs |
| --- | --- | --- | --- |
| Build unified dataset and QC | Completed | `src/preprocessing_eda/build_master_dataset.R` | `data/processed/master_dataset.csv`, `data/processed/master_dataset_imputed.csv`, `results/preprocessing_eda/tables/eda_numeric_summary.csv` |
| Descriptive EDA by style and blocks | Completed | `src/preprocessing_eda/run_eda.R` | `results/preprocessing_eda/tables/descriptive_by_block.csv`, `results/preprocessing_eda/figures/*.png` |
| ANOVA/Welch for group differences | Completed | `src/anova_pca/run_anova_welch.R` | `results/anova_welch/tables/anova_welch_summary.csv`, `results/anova_welch/tables/assumption_*.csv` |
| PCA for chemical/sensory structure | Completed | `src/anova_pca/run_pca.R` | `results/pca/tables/pca_*_eigenvalues.csv`, `results/pca/figures/pca_*_biplot_dim1_dim2.png` |
| MFA for integrated latent structure (Q1) | Completed | `src/mfa/run_mfa.R` | `results/mfa/tables/mfa_eigenvalues.csv`, `results/mfa/tables/mfa_group_contribution.csv`, `results/mfa/tables/q1_summary.md` |
| Within-style MFA and RV comparison (Q2) | Completed | `src/within_style_mfa/run_within_style_mfa.R` | `results/within_style_mfa/tables/rv_global_vs_within_style.csv`, `results/within_style_mfa/tables/q2_summary.md` |
| Permutation significance + sensitivity | Completed | `src/within_style_mfa/run_within_style_mfa.R`, `src/permutation_sensitivity/run_permutation_sensitivity.R` | `results/within_style_mfa/tables/permutation_test_summary.csv`, `results/permutation_sensitivity/figures/permutation_rv_histogram.png` |
| End-to-end reproducible execution | Completed | `run_all.R`, `tests/test_data_contracts.R` | Exit code 0 for both runs |

## Notes

- MFA plotting emits ellipse warnings for styles with very small sample counts; this affects only confidence ellipse overlays, not core decomposition outputs.
- No fabricated values were introduced; all files are generated from the workbook under `data/raw/`.
