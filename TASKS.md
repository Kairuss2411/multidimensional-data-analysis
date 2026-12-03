# TASKS

## Global execution status

- [x] Install R and initialize `renv`
- [x] Build master dataset from workbook sheets
- [x] Run preprocessing + EDA
- [x] Run ANOVA/Welch + assumptions
- [x] Run PCA (chemical + sensory)
- [x] Run MFA (global)
- [x] Run within-style MFA
- [x] Run permutation + sensitivity summaries
- [x] Run data contract tests

## Member-level checklist

### Member 1 — Data engineering + preprocessing

- [x] Load/merge source sheets and harmonize IDs
- [x] Export processed blocks and metadata
- [x] QC tables: missingness, outliers, style counts
- [x] EDA figures and descriptive summaries

Outputs:

- `data/processed/master_dataset.csv`
- `data/processed/master_dataset_imputed.csv`
- `data/processed/master_dataset_scaled.csv`
- `results/preprocessing_eda/tables/eda_numeric_summary.csv`
- `results/preprocessing_eda/tables/descriptive_by_block.csv`

### Member 2 — ANOVA/Welch + PCA

- [x] Assumption checks (Shapiro by style, Levene)
- [x] One-way ANOVA and Welch comparisons
- [x] Multiple-testing correction (Holm)
- [x] PCA for chemical and sensory blocks

Outputs:

- `results/anova_welch/tables/anova_welch_summary.csv`
- `results/anova_welch/tables/assumption_shapiro_by_style.csv`
- `results/anova_welch/tables/assumption_levene.csv`
- `results/pca/tables/pca_chemical_eigenvalues.csv`
- `results/pca/tables/pca_sensory_eigenvalues.csv`

### Member 3 — MFA (global integration)

- [x] Define MFA groups from config
- [x] Run MFA on proposal variables
- [x] Export eigenvalues, contributions, coordinates
- [x] Compute global RV and optional HCPC status

Outputs:

- `results/mfa/tables/mfa_eigenvalues.csv`
- `results/mfa/tables/mfa_group_contribution.csv`
- `results/mfa/tables/mfa_rv_global.csv`
- `results/mfa/tables/q1_summary.md`

### Member 4 — Within-style MFA + robustness

- [x] Residualize variables by style
- [x] Run within-style MFA on same variable set
- [x] Permutation test for RV significance
- [x] Sensitivity scenarios (complete case, imputation)

Outputs:

- `results/within_style_mfa/tables/within_style_mfa_eigenvalues.csv`
- `results/within_style_mfa/tables/rv_global_vs_within_style.csv`
- `results/within_style_mfa/tables/permutation_test_summary.csv`
- `results/within_style_mfa/tables/sensitivity_rv_scenarios.csv`
- `results/within_style_mfa/tables/q2_summary.md`

## Validation

- Last pipeline execution: success (`EXIT_CODE=0`)
- Last data-contract test execution: success (`EXIT_CODE=0`)
- Note: MFA ellipse warnings appear for styles with too few points; analysis outputs are still generated.
