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

  id_cols <- unlist(cfg$input$id_columns)
  id_col <- id_cols[[1]]
  style_col <- cfg$input$style_column
  key_cols <- unique(c(id_cols, style_col))

  if (!all(key_cols %in% names(chem)) || !all(key_cols %in% names(sens))) {
    stop("Required key/style columns missing from one of the input sheets.")
  }

  # Strict data quality checks before joining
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

  if (chem_dup > 0 || sens_dup > 0) {
    stop("Duplicate beer_id values detected in input sheets.")
  }
  if (!setequal(chem[[id_col]], sens[[id_col]])) {
    stop("Chemical and sensory sheets do not contain the same set of beer_id keys.")
  }

  # Align sensory rows to chemical order and verify 1-to-1 metadata agreement
  sens_aligned <- sens[match(chem[[id_col]], sens[[id_col]]), , drop = FALSE]
  if (!identical(as.character(chem[[style_col]]), as.character(sens_aligned[[style_col]]))) {
    stop("Style labels disagree between chemical and sensory sheets for at least one beer_id.")
  }
  for (extra_id in setdiff(id_cols, id_col)) {
    if (!identical(as.character(chem[[extra_id]]), as.character(sens_aligned[[extra_id]]))) {
      stop("Identifier column '", extra_id, "' disagrees between chemical and sensory sheets.")
    }
  }

  # Verify every non-key column parsed cleanly as numeric (no string 'NA' left)
  chem_feature_cols <- setdiff(names(chem), key_cols)
  sens_feature_cols <- setdiff(names(sens_aligned), key_cols)
  non_num_chem <- chem_feature_cols[!vapply(chem[chem_feature_cols], is.numeric, logical(1))]
  non_num_sens <- sens_feature_cols[!vapply(sens_aligned[sens_feature_cols], is.numeric, logical(1))]
  if (length(non_num_chem) > 0 || length(non_num_sens) > 0) {
    stop(
      "Non-numeric active columns detected after reading workbook. Chemical: ",
      paste(non_num_chem, collapse = ", "),
      "; Sensory: ",
      paste(non_num_sens, collapse = ", ")
    )
  }
  if (length(intersect(chem_feature_cols, sens_feature_cols)) > 0) {
    stop("Overlapping active variable names between chemical and sensory blocks.")
  }

  # Build clean canonical master dataset (no duplicated _chem/_sens metadata columns)
  master <- dplyr::bind_cols(
    chem[, key_cols, drop = FALSE],
    chem[, chem_feature_cols, drop = FALSE],
    sens_aligned[, sens_feature_cols, drop = FALSE]
  )
  readr::write_csv(master, file.path(processed_dir, "master_dataset.csv"))

  # Export aligned blocks and style metadata
  style_out <- master %>% select(all_of(c(id_col, style_col)))
  readr::write_csv(chem, file.path(processed_dir, "chemical_block.csv"))
  readr::write_csv(sens_aligned, file.path(processed_dir, "sensory_block.csv"))
  readr::write_csv(style_out, file.path(processed_dir, "style_metadata.csv"))

  # QC metadata across all active variables (excluding IDs and style)
  active_num_names <- c(chem_feature_cols, sens_feature_cols)

  missing_tbl <- data.frame(
    variable = active_num_names,
    block = c(rep("chemical", length(chem_feature_cols)), rep("sensory", length(sens_feature_cols))),
    missing_n = vapply(active_num_names, function(v) sum(is.na(master[[v]])), integer(1)),
    missing_pct = vapply(active_num_names, function(v) mean(is.na(master[[v]])), numeric(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  readr::write_csv(missing_tbl, file.path(metadata_dir, "missingness_by_variable.csv"))

  outlier_tbl <- data.frame(
    variable = active_num_names,
    block = c(rep("chemical", length(chem_feature_cols)), rep("sensory", length(sens_feature_cols))),
    outlier_iqr_n = vapply(active_num_names, function(v) outlier_iqr_count(master[[v]]), integer(1)),
    negative_value_n = vapply(active_num_names, function(v) sum(master[[v]] < 0, na.rm = TRUE), integer(1)),
    min_value = vapply(active_num_names, function(v) min(master[[v]], na.rm = TRUE), numeric(1)),
    max_value = vapply(active_num_names, function(v) max(master[[v]], na.rm = TRUE), numeric(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  readr::write_csv(outlier_tbl, file.path(metadata_dir, "outlier_iqr_counts.csv"))

  # Explicit physical-range QC for chemical block (calibrated concentrations/indices < 0)
  chem_neg_rows <- lapply(chem_feature_cols, function(v) {
    idx <- which(!is.na(master[[v]]) & master[[v]] < 0)
    if (length(idx) == 0L) return(NULL)
    data.frame(
      variable = v,
      beer = master$beer[idx],
      beer_id = as.character(master[[id_col]][idx]),
      style = as.character(master[[style_col]][idx]),
      value = master[[v]][idx],
      stringsAsFactors = FALSE
    )
  })
  chem_neg_tbl <- dplyr::bind_rows(chem_neg_rows)
  if (nrow(chem_neg_tbl) == 0L) {
    chem_neg_tbl <- data.frame(
      variable = character(), beer = integer(), beer_id = character(),
      style = character(), value = numeric(), stringsAsFactors = FALSE
    )
  }
  readr::write_csv(chem_neg_tbl, file.path(metadata_dir, "chemical_negative_values.csv"))

  # Global-mean imputation and baseline scaling reference across all 120 active variables
  merged_num <- master %>% select(all_of(active_num_names))
  merged_num_imputed <- mean_impute_df(merged_num)

  merged_imputed <- dplyr::bind_cols(
    master %>% select(all_of(key_cols)),
    merged_num_imputed
  )

  scale_ref <- data.frame(
    variable = active_num_names,
    mean = vapply(active_num_names, function(v) mean(merged_num_imputed[[v]], na.rm = TRUE), numeric(1)),
    sd = vapply(active_num_names, function(v) stats::sd(merged_num_imputed[[v]], na.rm = TRUE), numeric(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  merged_scaled_num <- zscale_with_reference(merged_num_imputed, scale_ref)
  merged_scaled <- dplyr::bind_cols(
    master %>% select(all_of(key_cols)),
    merged_scaled_num
  )

  readr::write_csv(merged_imputed, file.path(processed_dir, "master_dataset_imputed.csv"))
  readr::write_csv(merged_scaled, file.path(processed_dir, "master_dataset_scaled.csv"))
  readr::write_csv(scale_ref, file.path(processed_dir, "baseline_scaling_reference.csv"))

  variable_dictionary <- dplyr::bind_rows(
    data.frame(variable = chem_feature_cols, block = "chemical", stringsAsFactors = FALSE),
    data.frame(variable = sens_feature_cols, block = "sensory", stringsAsFactors = FALSE)
  )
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

  log_message(
    sprintf(
      "Preprocessing completed (%d beers, %d chemical + %d sensory = %d active vars, %d missing cells, %d negative chemical cells)",
      nrow(master), length(chem_feature_cols), length(sens_feature_cols),
      length(active_num_names), sum(missing_tbl$missing_n), nrow(chem_neg_tbl)
    ),
    file.path(cfg$paths$logs, "preprocessing.log")
  )
  invisible(master)
}
