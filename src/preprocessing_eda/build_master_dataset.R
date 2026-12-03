suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

source("src/common/config_utils.R")
source("src/common/io_utils.R")
source("src/common/path_utils.R")
source("src/common/logging_utils.R")
source("src/common/analysis_utils.R")

build_master_dataset <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)

  raw_dir <- cfg$paths$data_raw
  processed_dir <- cfg$paths$data_processed
  metadata_dir <- cfg$paths$data_metadata

  ensure_dir(processed_dir)
  ensure_dir(metadata_dir)

  workbook <- file.path(raw_dir, cfg$input$workbook)
  chem <- read_sheet(workbook, cfg$input$sheets$chemical)
  sens <- read_sheet(workbook, cfg$input$sheets$sensory)

  id_col <- cfg$input$id_columns[[1]]
  style_col <- cfg$input$style_column

  if (!id_col %in% names(chem) || !id_col %in% names(sens)) {
    stop("ID column not found in one of input sheets.")
  }

  # Data quality checks
  chem_dup <- sum(duplicated(chem[[id_col]]))
  sens_dup <- sum(duplicated(sens[[id_col]]))

  qc_overview <- data.frame(
    dataset = c("chemical", "sensory"),
    rows = c(nrow(chem), nrow(sens)),
    cols = c(ncol(chem), ncol(sens)),
    duplicated_id_n = c(chem_dup, sens_dup),
    stringsAsFactors = FALSE
  )
  readr::write_csv(qc_overview, file.path(metadata_dir, "qc_overview.csv"))

  master <- chem %>%
    inner_join(sens, by = id_col, suffix = c("_chem", "_sens"))

  # Keep a canonical style column if duplicated after join
  if (paste0(style_col, "_chem") %in% names(master)) {
    master <- master %>% mutate(!!style_col := .data[[paste0(style_col, "_chem")]])
  }

  master <- master %>% distinct(.data[[id_col]], .keep_all = TRUE)

  readr::write_csv(master, file.path(processed_dir, "master_dataset.csv"))

  # Active variable blocks
  chem_active <- chem %>% select(where(is.numeric))
  sens_active <- sens %>% select(where(is.numeric))

  chem_active <- chem_active %>% select(-any_of(setdiff(cfg$input$id_columns, id_col)))
  sens_active <- sens_active %>% select(-any_of(setdiff(cfg$input$id_columns, id_col)))

  # Export split blocks for independent workflows
  chem_out <- chem
  sens_out <- sens
  style_out <- master %>% distinct(.data[[id_col]], .data[[style_col]])

  readr::write_csv(chem_out, file.path(processed_dir, "chemical_block.csv"))
  readr::write_csv(sens_out, file.path(processed_dir, "sensory_block.csv"))
  readr::write_csv(style_out, file.path(processed_dir, "style_metadata.csv"))

  # Imputed and standardized analytical dataset
  merged_active <- master %>%
    select(any_of(c(id_col, "beer", style_col)), any_of(setdiff(names(chem_active), id_col)), any_of(setdiff(names(sens_active), id_col)))

  active_num_names <- names(merged_active)[sapply(merged_active, is.numeric)]
  active_num_names <- setdiff(active_num_names, cfg$input$id_columns)

  missing_tbl <- data.frame(
    variable = active_num_names,
    missing_n = sapply(active_num_names, function(v) sum(is.na(merged_active[[v]]))),
    missing_pct = sapply(active_num_names, function(v) mean(is.na(merged_active[[v]])))
  )
  readr::write_csv(missing_tbl, file.path(metadata_dir, "missingness_by_variable.csv"))

  outlier_tbl <- data.frame(
    variable = active_num_names,
    outlier_iqr_n = sapply(active_num_names, function(v) outlier_iqr_count(merged_active[[v]]))
  )
  readr::write_csv(outlier_tbl, file.path(metadata_dir, "outlier_iqr_counts.csv"))

  merged_num <- merged_active %>% select(all_of(active_num_names))
  merged_num_imputed <- mean_impute_df(merged_num)

  merged_imputed <- bind_cols(
    merged_active %>% select(any_of(c(id_col, "beer", style_col))),
    merged_num_imputed
  )

  scale_ref <- data.frame(
    variable = active_num_names,
    mean = sapply(active_num_names, function(v) mean(merged_num_imputed[[v]], na.rm = TRUE)),
    sd = sapply(active_num_names, function(v) stats::sd(merged_num_imputed[[v]], na.rm = TRUE))
  )

  merged_scaled_num <- zscale_with_reference(merged_num_imputed, scale_ref)
  merged_scaled <- bind_cols(
    merged_active %>% select(any_of(c(id_col, "beer", style_col))),
    merged_scaled_num
  )

  readr::write_csv(merged_imputed, file.path(processed_dir, "master_dataset_imputed.csv"))
  readr::write_csv(merged_scaled, file.path(processed_dir, "master_dataset_scaled.csv"))
  readr::write_csv(scale_ref, file.path(processed_dir, "baseline_scaling_reference.csv"))

  variable_dictionary <- bind_rows(
    data.frame(variable = setdiff(names(chem_active), id_col), block = "chemical", stringsAsFactors = FALSE),
    data.frame(variable = setdiff(names(sens_active), id_col), block = "sensory", stringsAsFactors = FALSE)
  ) %>% distinct(variable, .keep_all = TRUE)
  readr::write_csv(variable_dictionary, file.path(metadata_dir, "variable_dictionary_analysis.csv"))

  manifest <- data.frame(
    artifact = c(
      "master_dataset", "chemical_block", "sensory_block", "style_metadata",
      "master_dataset_imputed", "master_dataset_scaled", "baseline_scaling_reference"
    ),
    file = c(
      "master_dataset.csv", "chemical_block.csv", "sensory_block.csv", "style_metadata.csv",
      "master_dataset_imputed.csv", "master_dataset_scaled.csv", "baseline_scaling_reference.csv"
    ),
    stringsAsFactors = FALSE
  )
  readr::write_csv(manifest, file.path(metadata_dir, "analysis_manifest.csv"))

  log_message("Preprocessing completed", file.path(cfg$paths$logs, "preprocessing.log"))
  invisible(master)
}
