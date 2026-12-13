suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(FactoMineR)
  library(ggplot2)
})

source("src/common/config_utils.R")
source("src/common/path_utils.R")
source("src/common/seed_utils.R")
source("src/common/analysis_utils.R")
source("src/anova_pca/pca_helpers.R")
source("src/anova_pca/plot_pca.R")
source("src/anova_pca/write_pca_summary.R")

run_pca_blocks <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  cfg_pca <- cfg$analysis$pca
  setup_vi_font(cfg$analysis$figures$font_candidates)
  set_reproducible_seed(cfg$analysis$random_seed)

  tbl_dir <- "results/pca/tables"
  ensure_dir(tbl_dir)
  ensure_dir("results/pca/figures")
  write_tbl <- function(x, name) readr::write_csv(x, file.path(tbl_dir, paste0(name, ".csv")))

  run_one <- function(block) {
    # Seed per block so each block's parallel analysis does not depend on the
    # order in which blocks are run.
    set_reproducible_seed(cfg$analysis$random_seed)
    inp <- load_pca_block(cfg, block)
    pca <- fit_pca(inp$X, cfg_pca$ncp)
    pa <- parallel_analysis(inp$X, cfg_pca$n_parallel, cfg_pca$parallel_quantile)
    eig <- eigen_table(inp$X, pca, pa)
    retention <- retention_row(block, eig, ncol(inp$X), nrow(inp$X), inp$n_missing)
    var_long <- variable_long_table(pca, cfg_pca$ncp)
    ind <- individual_table(pca, inp$id, inp$style)
    eta2 <- style_eta2_table(pca, inp$style, cfg_pca$n_dims_report)
    centroids <- style_centroid_table(pca, inp$style, cfg_pca$n_dims_report, cfg$analysis$anova$min_style_size)
    redundant <- redundant_pairs(inp$X, cfg_pca$redundancy_abs_r)
    influential <- influential_table(pca, inp$id, inp$style, cfg_pca$influential_contrib_pct)
    sensitivity <- sensitivity_scenarios(inp, pca, cfg_pca, influential)

    prefix <- paste0("pca_", block, "_")
    write_tbl(eig, paste0(prefix, "eigenvalues"))
    write_tbl(wide_with_variable(pca$var$coord), paste0(prefix, "variable_loadings"))
    write_tbl(wide_with_variable(pca$var$contrib), paste0(prefix, "variable_contrib"))
    write_tbl(wide_with_variable(pca$var$cos2), paste0(prefix, "variable_cos2"))
    write_tbl(var_long %>% filter(dimension <= cfg_pca$n_dims_report, rank <= cfg_pca$top_n_variables),
              paste0(prefix, "top_variables"))
    write_tbl(ind, paste0(prefix, "individual_coordinates"))
    write_tbl(eta2, paste0(prefix, "style_eta2"))
    write_tbl(centroids, paste0(prefix, "style_centroids"))
    write_tbl(influential, paste0(prefix, "influential_individuals"))
    write_tbl(redundant, paste0(prefix, "redundant_pairs"))

    save_pca_fig(paste0(prefix, "scree"),
                 plot_pca_scree(eig, block, retention, cfg_pca$parallel_quantile, cfg_pca$n_dims_interpret), 10, 6)
    save_pca_fig(paste0(prefix, "variables_dim1_dim2"),
                 plot_pca_variables(var_long, eig, block, cfg_pca$top_n_variables), 9, 9)
    save_pca_fig(paste0(prefix, "top_contrib"),
                 plot_pca_top_contrib(var_long, block, cfg_pca$top_n_variables), 14, 6)
    save_pca_fig(paste0(prefix, "individuals_style"),
                 plot_pca_individuals(ind, centroids, influential, eig, block, eta2, cfg$analysis$anova$min_style_size), 11, 8)
    save_pca_fig(paste0(prefix, "biplot_dim1_dim2"),
                 plot_pca_biplot(pca, eig, block, var_long, cfg_pca$top_n_variables), 11, 8)

    list(inp = inp, pca = pca, eig = eig, retention = retention, var_long = var_long, eta2 = eta2,
         centroids = centroids, influential = influential, sensitivity = sensitivity, redundant = redundant)
  }

  res <- list(chemical = run_one("chemical"), sensory = run_one("sensory"))
  if (!identical(res$chemical$inp$id, res$sensory$inp$id)) {
    stop("Chemical and sensory blocks must list the same beers in the same order")
  }

  retention <- dplyr::bind_rows(res$chemical$retention, res$sensory$retention)
  sensitivity <- dplyr::bind_rows(res$chemical$sensitivity, res$sensory$sensitivity)
  cross <- cross_block_correlation(res$chemical$pca, res$sensory$pca, cfg_pca$n_dims_report)

  write_tbl(retention, "pca_retention_summary")
  write_tbl(sensitivity, "pca_sensitivity")
  write_tbl(cross, "pca_cross_block_score_correlation")
  save_pca_fig("pca_cross_block_score_correlation", plot_pca_cross_block(cross), 8, 6.5)

  write_pca_summary(file.path(tbl_dir, "pca_summary.md"), res, retention, sensitivity, cross,
                    c(cfg_pca, list(min_style_size = cfg$analysis$anova$min_style_size)))
  invisible(res)
}
