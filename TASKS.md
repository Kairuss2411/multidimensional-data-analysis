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

- [x] 5.1 Explain why Q2 uses within-style MFA and restricted permutations
- [x] 5.2 Subtract style means and quantify remaining variation using the original Q1 standard deviations
- [x] 5.3 Fit one MFA on all residuals and compare the two blocks' paired partial scores by axis
- [x] 5.4 Compare global and within-style RV using the same Q1 beers, variables, imputation and scale
- [x] 5.5 Run the within-style permutation test and document its exchangeability assumption
- [x] 5.6 Compare Q1 imputation, style-mean imputation, complete cases and complete cases above the minimum style size
- [x] 5.7 Discuss session effects, uneven style sizes and the limits of RV interpretation
- [x] 5.8 Answer Q2 in the Vietnamese report and link its tables and figures

Outputs:

- `results/within_style_mfa/tables/within_style_variable_groups.csv`
- `results/within_style_mfa/tables/within_style_block_inertia.csv`
- `results/within_style_mfa/tables/within_style_mfa_eigenvalues.csv`
- `results/within_style_mfa/tables/within_style_mfa_group_contribution.csv`
- `results/within_style_mfa/tables/within_style_mfa_variable_contribution.csv`
- `results/within_style_mfa/tables/within_style_mfa_partial_individuals.csv`
- `results/within_style_mfa/tables/within_style_mfa_axis_agreement.csv`
- `results/within_style_mfa/tables/rv_global_vs_within_style.csv`
- `results/within_style_mfa/tables/permutation_test_summary.csv`
- `results/within_style_mfa/tables/sensitivity_rv_scenarios.csv`
- `results/within_style_mfa/tables/q2_summary.md`
- `results/within_style_mfa/figures/ws01_rv_global_vs_within` … `ws08_axis_agreement` (PNG + PDF)

## Validation

- Last pipeline execution: success (`EXIT_CODE=0`)
- Last data-contract test execution: success (`EXIT_CODE=0`), including Q1-scale RV and residual inertia, permutation p-value and ties, and partial-score agreement.
- Note: MFA ellipse warnings appear for styles with too few points in the global MFA figure; analysis outputs are still generated.

## Open items

- [ ] Q1 RV (`results/mfa/tables/mfa_rv_global.csv`) is computed on unscaled values (0.268); on the Q1 MFA scale used by Q2 it is 0.354. Decide which value Q1 reports.
- [ ] Module 05 (`src/permutation_sensitivity/`) still draws its own older-style histogram/sensitivity plots from the Q2 tables.
- [ ] `config/variable_groups.yml` regex patterns are no longer used by any module (groups come from the processed block files).
