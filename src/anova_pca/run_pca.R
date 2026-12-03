suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(FactoMineR)
  library(factoextra)
  library(ggplot2)
})

source("src/common/config_utils.R")
source("src/common/path_utils.R")
source("src/common/analysis_utils.R")

run_pca_blocks <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)

  chemical <- readr::read_csv(file.path(cfg$paths$data_processed, "chemical_block.csv"), show_col_types = FALSE)
  sensory <- readr::read_csv(file.path(cfg$paths$data_processed, "sensory_block.csv"), show_col_types = FALSE)

  run_one <- function(df, label) {
    num_df <- df %>% select(where(is.numeric)) %>% mean_impute_df()
    num_df <- num_df %>% select(where(~ stats::sd(.x, na.rm = TRUE) > 0))
    if (ncol(num_df) < 2) return(NULL)

    ncp_use <- min(20, ncol(num_df), nrow(num_df) - 1)
    pca <- FactoMineR::PCA(num_df, graph = FALSE, scale.unit = TRUE, ncp = ncp_use)
    eig <- as.data.frame(pca$eig)
    eig$component <- seq_len(nrow(eig))

    out_tbl <- file.path("results/pca/tables", paste0("pca_", label, "_eigenvalues.csv"))
    out_var_contrib <- file.path("results/pca/tables", paste0("pca_", label, "_variable_contrib.csv"))
    out_var_cos2 <- file.path("results/pca/tables", paste0("pca_", label, "_variable_cos2.csv"))
    out_ind_coord <- file.path("results/pca/tables", paste0("pca_", label, "_individual_coordinates.csv"))
    out_fig_png <- file.path("results/pca/figures", paste0("pca_", label, "_scree.png"))
    out_fig_pdf <- file.path("results/pca/figures", paste0("pca_", label, "_scree.pdf"))
    out_biplot_png <- file.path("results/pca/figures", paste0("pca_", label, "_biplot_dim1_dim2.png"))
    out_biplot_pdf <- file.path("results/pca/figures", paste0("pca_", label, "_biplot_dim1_dim2.pdf"))

    ensure_dir(dirname(out_tbl)); ensure_dir(dirname(out_fig_png))
    readr::write_csv(eig, out_tbl)
    readr::write_csv(as.data.frame(pca$var$contrib), out_var_contrib)
    readr::write_csv(as.data.frame(pca$var$cos2), out_var_cos2)
    readr::write_csv(as.data.frame(pca$ind$coord), out_ind_coord)

    p <- factoextra::fviz_eig(pca, addlabels = TRUE)
    safe_ggsave(out_fig_png, out_fig_pdf, p, width = 8, height = 5)

    b <- factoextra::fviz_pca_biplot(pca, repel = TRUE, col.var = "#2c7fb8", col.ind = "grey50")
    safe_ggsave(out_biplot_png, out_biplot_pdf, b, width = 10, height = 7)

    invisible(pca)
  }

  run_one(chemical, "chemical")
  run_one(sensory, "sensory")
}
