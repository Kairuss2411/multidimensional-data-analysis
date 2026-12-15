# Q1 Global MFA
Beers: 250. Chemical: 70. Sensory: 50. Mean-imputed cells: 69.
Global RV on standardized columns = 0.354017 (modified RV2 = 0.352070)
Inertia: Dim1 12.924%, Dim2 8.350%.
Chemical contribution: Dim1 44.46%, Dim2 89.15%.
Separate PCA first eigenvalues inside MFA$separate.analyses: Chemical = 10.3645, Sensory = 8.6475.
The 6 largest contributors account for 77.81% of Dim2.
After excluding those 6 beers (n = 244), RV = 0.4190 (RV2 = 0.4052) and the new Dim2 chemical share is 37.23%.
After excluding only the >99% single-variable SS extremes (151;156, n = 248), RV = 0.3363 (RV2 = 0.3395).
After dropping sensory *_all + overall + barnyard (n_sens = 42), RV = 0.3630 (RV2 = 0.3590).
Dim2 is sensitive to influential beers. Axes can rotate. See q1_sensitivity.csv and q1_sensitivity_axis_congruence.csv.
Partial plots use short beer codes (#beer). See mfa_partial_individuals_dim1_dim2.png.
Exploratory HCPC (5 MFA dims, 39.97% inertia): 9 clusters, mean silhouette = 0.242, ARI vs 22 styles = 0.160; excluding 6 Dim2 extremes gives 7 clusters (ARI vs baseline = 0.4345); 80% subsampling mean ARI = 0.480 (SD = 0.139) with automatic K in the fixed MFA space, 0.637 with K fixed at 9 in the fixed space, 0.627 with K fixed and MFA re-fitted per subsample. See hcpc_stability.csv.
