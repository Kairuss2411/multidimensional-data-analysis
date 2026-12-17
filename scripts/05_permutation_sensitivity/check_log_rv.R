# Reproduce the report's exploratory log-transformation comparison.
# Applies log1p to raw (NA-preserving) right-skewed non-negative chemical
# variables FIRST, then mean-imputes on the transformed scale.
# Note: this comparison is also integrated directly into run_all.R via
# results/within_style_mfa/tables/sensitivity_outliers_log.csv.
source("src/common/config_utils.R")
source("src/common/analysis_utils.R")
source("src/within_style_mfa/within_style_helpers.R")

cfg <- read_project_config()
inputs <- load_within_style_inputs(cfg)

tr_chem <- transform_then_impute(
  inputs$raw[, inputs$chem_vars, drop = FALSE],
  method = "log1p",
  log_min_skewness = cfg$analysis$pca$log_min_skewness,
  log_exclude = cfg$analysis$pca$log_exclude
)
data <- cbind(tr_chem$data, mean_impute_df(inputs$raw[, inputs$sens_vars, drop = FALSE]))

sds <- q1_scale_sd(data)
global <- to_q1_scale(data, sds)
within <- to_q1_scale(style_center(data, inputs$style, impute_style_mean = FALSE), sds)
block_rv <- function(z) rv_from_gram(gram(z[, inputs$chem_vars]), gram(z[, inputs$sens_vars]))
block_rv2 <- function(z) rv2_from_gram(gram(z[, inputs$chem_vars]), gram(z[, inputs$sens_vars]))

print(
  data.frame(
    n_log_transformed = length(tr_chem$transformed_vars),
    rv_global = block_rv(global),
    rv2_global = block_rv2(global),
    rv_within = block_rv(within),
    rv2_within = block_rv2(within)
  ),
  row.names = FALSE
)
