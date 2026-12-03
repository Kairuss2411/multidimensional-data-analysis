# Module dependency

1) preprocessing_eda -> produces processed datasets and analysis manifest
2) anova_pca -> consumes processed datasets
3) mfa -> consumes processed datasets + manifest
4) within_style_mfa -> consumes the same processed datasets + baseline scaling as MFA
5) permutation_sensitivity -> consumes MFA and within-style outputs

Constraint:

- MFA and within-style MFA must use the same sample set, variable set, and baseline standardization settings.
