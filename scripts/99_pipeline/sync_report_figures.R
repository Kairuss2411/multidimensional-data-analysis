# Copy all pipeline figures used in baocao/ so the LaTeX report stays 100% in sync with R outputs.
sync_report_figures <- function(target_dir = "baocao/Images") {
  if (!dir.exists(target_dir)) return(invisible(FALSE))

  fig_sources <- c(
    "results/preprocessing_eda/figures/hist_ethanol..v.v..png",
    "results/preprocessing_eda/figures/hist_pH.png",
    "results/preprocessing_eda/figures/box_style_ethanol..v.v..png",
    "results/preprocessing_eda/figures/box_style_body.png",
    "results/anova_welch/figures/anova_style_distributions.png",
    "results/anova_welch/figures/anova_residual_qq.png",
    "results/anova_welch/figures/anova_effect_sizes.png",
    "results/pca/figures/pca_chemical_scree.png",
    "results/pca/figures/pca_sensory_scree.png",
    "results/pca/figures/pca_chemical_biplot_dim1_dim2.png",
    "results/pca/figures/pca_sensory_biplot_dim1_dim2.png",
    "results/mfa/figures/mfa_group_contribution.png",
    "results/mfa/figures/mfa_individuals_dim1_dim2.png",
    "results/mfa/figures/mfa_partial_axes_dim1_dim2.png",
    "results/mfa/figures/mfa_partial_individuals_dim1_dim2.png",
    "results/within_style_mfa/figures/ws02_permutation_null.png",
    "results/within_style_mfa/figures/ws03_style_effect_removed.png",
    "results/within_style_mfa/figures/ws08_axis_agreement.png"
  )

  missing <- fig_sources[!file.exists(fig_sources)]
  if (length(missing) > 0) {
    stop("Cannot sync report figures; missing outputs:\n", paste(missing, collapse = "\n"))
  }

  ok <- file.copy(fig_sources, file.path(target_dir, basename(fig_sources)), overwrite = TRUE)
  if (!all(ok)) stop("Failed to copy one or more report figures into ", target_dir)
  message(sprintf("Synced %d figures into %s.", length(fig_sources), target_dir))
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  sync_report_figures()
}
