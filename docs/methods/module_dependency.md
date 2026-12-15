# Module dependency

1) preprocessing_eda -> produces processed datasets, QC metadata (including missingness, IQR outliers, and chemical negative-value checks), and analysis manifest
2) anova_pca -> consumes processed datasets (`master_dataset.csv`, `chemical_block.csv`, `sensory_block.csv`, `style_metadata.csv`); produces ANOVA/Welch summaries and PCA tables including `results/pca/tables/pca_chemical_influential_individuals.csv`
3) mfa -> consumes processed datasets + manifest; produces global MFA outputs, Q1 scaling reference (`results/mfa/tables/mfa_baseline_scaling_reference.csv`), `data/processed/mfa_analysis_dataset.csv`, Q1 sensitivity, and HCPC stability outputs
4) within_style_mfa -> consumes the same processed datasets + baseline scaling as MFA (Module 03) AND reads `results/pca/tables/pca_chemical_influential_individuals.csv` (Module 02) for the `omit_influential_6` sensitivity check
5) permutation_sensitivity -> consumes MFA and within-style outputs (Modules 03 and 04)

Constraints:

- MFA and within-style MFA must use the same sample set, variable set, and baseline standardization settings.
- `within_style_mfa` fails explicitly if `results/pca/tables/pca_chemical_influential_individuals.csv` is missing instead of silently dropping zero beers.
