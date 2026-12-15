suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(car)
})

source("src/common/config_utils.R")
source("src/common/path_utils.R")
source("src/common/seed_utils.R")
source("src/common/analysis_utils.R")
source("src/anova_pca/anova_helpers.R")
source("src/anova_pca/plot_pca.R")
source("src/anova_pca/plot_anova.R")
source("src/anova_pca/write_anova_summary.R")

run_anova_welch <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  cfg_a <- cfg$analysis$anova
  setup_vi_font(cfg$analysis$figures$font_candidates)
  set_reproducible_seed(cfg$analysis$random_seed)
  labels <- unlist(cfg_a$variables)
  vars <- names(labels)
  method <- cfg$analysis$p_adjust_method

  tbl_dir <- "results/anova_welch/tables"
  ensure_dir(tbl_dir)
  ensure_dir("results/anova_welch/figures")
  write_tbl <- function(x, name) readr::write_csv(x, file.path(tbl_dir, paste0(name, ".csv")))

  d_all <- load_anova_data(cfg)
  d <- filter_min_style(d_all, cfg_a$min_style_size)
  excluded <- as.data.frame(table(style = d_all$style), stringsAsFactors = FALSE) %>%
    filter(Freq < cfg_a$min_style_size) %>%
    rename(n_beers = Freq)

  n_boot_ci <- if (!is.null(cfg_a$n_boot_ci)) as.integer(cfg_a$n_boot_ci) else 2000L
  run_tests <- function(data, run_boot = FALSE) {
    add_holm(dplyr::bind_rows(lapply(seq_along(vars), function(idx) {
      v <- vars[idx]
      b_seed <- if (run_boot) as.integer(cfg$analysis$random_seed) + 100L + idx else NULL
      test_one_variable(data, v, cfg_a$alpha, cfg_a$primary_test,
                        n_boot_ci = if (run_boot) n_boot_ci else 0L,
                        boot_seed = b_seed)
    })), method)
  }
  # Run SD-ratio simulation first with the primary project seed so its null
  # draws stay completely decoupled from bootstrap CIs.
  set_reproducible_seed(cfg$analysis$random_seed)
  ratio_null <- sd_ratio_null(as.integer(table(d$style)), cfg_a$n_sd_ratio_sim)

  tests <- run_tests(d, run_boot = TRUE)
  # Cohen's 0.01/0.06/0.14 benchmarks are defined on the variance-explained
  # scale (classic omega^2 / eta^2), not on Welch's variance-weighted omega^2.
  tests$effect_size_label <- as.character(effect_label(tests$omega2_anova))
  tests$sd_ratio_null_p_exceed <- vapply(tests$sd_ratio, function(x) mean(ratio_null >= x), numeric(1))

  sens <- run_tests(d_all, run_boot = FALSE)
  sens_cmp <- data.frame(
    variable = tests$variable,
    scenario_main_n_styles = tests$n_styles,
    scenario_all_n_styles = sens$n_styles,
    main_n_beers = tests$n_beers,
    all_n_beers = sens$n_beers,
    main_p_primary_holm = tests$p_primary_holm,
    all_p_welch_holm = sens$p_welch_holm,
    all_p_anova_holm = sens$p_anova_holm,
    main_omega2_welch = tests$omega2_welch,
    all_omega2_welch = sens$omega2_welch,
    main_eta2 = tests$eta2_anova,
    all_eta2 = sens$eta2_anova,
    all_levene_p = sens$levene_p,
    all_sd_ratio = sens$sd_ratio
  )

  shapiro_style <- shapiro_by_style(d, vars)
  levene_tbl <- tests %>% select(variable, levene_f, levene_p, sd_min, sd_min_style, sd_max, sd_max_style, sd_ratio,
                                 sd_ratio_null_p_exceed, levene_significant, primary_test)
  normality_tbl <- tests %>% select(variable, n_beers, shapiro_resid_w, shapiro_resid_p, resid_skewness, resid_excess_kurtosis) %>%
    left_join(shapiro_style %>% group_by(variable) %>%
                summarise(n_styles_tested = sum(!is.na(shapiro_p)), n_styles_shapiro_p_below_alpha = sum(shapiro_p < cfg_a$alpha, na.rm = TRUE),
                          .groups = "drop"), by = "variable")
  desc <- style_descriptives(d, vars)
  resid <- residual_table(d, vars)

  write_tbl(tests, "anova_welch_summary")
  write_tbl(levene_tbl, "assumption_levene")
  write_tbl(normality_tbl, "assumption_residual_normality")
  write_tbl(shapiro_style, "assumption_shapiro_by_style")
  write_tbl(desc, "anova_style_descriptives")
  write_tbl(excluded, "anova_excluded_styles")
  write_tbl(sens_cmp, "anova_sensitivity_all_styles")

  save_anova_fig("anova_style_distributions", plot_anova_styles(d, desc, labels, cfg_a$min_style_size), 15, 8)
  save_anova_fig("anova_residual_qq", plot_anova_qq(resid, tests, labels), 14, 4.8)
  save_anova_fig("anova_effect_sizes", plot_anova_effects(tests, labels), 14, 4.5)

  write_anova_summary(file.path(tbl_dir, "anova_summary.md"), tests, sens_cmp, normality_tbl, excluded, desc, labels, cfg_a, method,
                      list(p_ratio_gt2 = mean(ratio_null > 2), median_ratio = stats::median(ratio_null),
                           style_sizes = as.integer(table(d$style))))
  invisible(tests)
}
