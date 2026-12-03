# AGENTS

## Purpose

Operating rules for future coding/analysis sessions in this repository.

## Mandatory constraints

1. Do not fabricate values, tables, or conclusions.
2. Always run the full pipeline after significant code edits:
   - `run_all.R`
   - `tests/test_data_contracts.R`
3. Keep `src/` logic modular and `scripts/` as thin runners.
4. Do not edit raw files under `data/raw/`.
5. Keep reproducibility via `renv` and fixed seed from `config/project_config.yml`.

## Execution order

1. `scripts/00_setup/01_init_project.R`
2. `scripts/01_preprocessing_eda/run_preprocessing_eda.R`
3. `scripts/02_anova_pca/run_anova_pca.R`
4. `scripts/03_mfa/run_mfa.R`
5. `scripts/04_within_style_mfa/run_within_style_mfa.R`
6. `scripts/05_permutation_sensitivity/run_permutation_sensitivity.R`

## Quality gate before completion

- Pipeline returns `EXIT_CODE=0`.
- Data contract test returns `EXIT_CODE=0`.
- Required outputs exist in `results/` and `data/processed/`.
- `TASKS.md` reflects real completion state.

## Coding rules

- Reuse shared helpers in `src/common/`.
- Preserve variable names from source workbook where feasible.
- Add new configs to `config/` instead of hard-coding constants.
- Write tables as CSV and figures as both PNG and PDF.

## Reporting rules

- Q1 summary goes to `results/mfa/tables/q1_summary.md`.
- Q2 summary goes to `results/within_style_mfa/tables/q2_summary.md`.
- Assignment crosswalk is maintained in `reports/final/assignment_output_crosswalk.md`.
