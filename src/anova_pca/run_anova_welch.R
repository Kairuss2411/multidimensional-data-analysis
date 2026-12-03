suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(car)
})

source("src/common/config_utils.R")
source("src/common/path_utils.R")

run_anova_welch <- function(config_path = "config/project_config.yml") {
  cfg <- read_project_config(config_path)
  df <- readr::read_csv(file.path(cfg$paths$data_processed, "master_dataset_imputed.csv"), show_col_types = FALSE)
  style_col <- cfg$input$style_column

  target_candidates <- c("ethanol..v.v.", "pH", "bitterness", "body")
  target_candidates <- target_candidates[target_candidates %in% names(df)]

  ensure_dir("results/anova_welch/tables")

  assumptions <- lapply(target_candidates, function(v) {
    sub <- df[, c(style_col, v)]
    sub <- sub[complete.cases(sub), ]
    names(sub) <- c("style", "value")

    # Shapiro by style (n>=3)
    shapiro_tbl <- sub %>%
      group_by(style) %>%
      summarise(
        n = n(),
        shapiro_p = ifelse(n >= 3, stats::shapiro.test(value)$p.value, NA_real_),
        .groups = "drop"
      ) %>%
      mutate(variable = v)

    # Levene homogeneity test
    lev_p <- tryCatch({
      as.numeric(car::leveneTest(value ~ style, data = sub)[1, "Pr(>F)"])
    }, error = function(e) NA_real_)

    list(shapiro = shapiro_tbl, levene = data.frame(variable = v, levene_p = lev_p))
  })

  shapiro_out <- bind_rows(lapply(assumptions, `[[`, "shapiro"))
  levene_out <- bind_rows(lapply(assumptions, `[[`, "levene"))
  readr::write_csv(shapiro_out, "results/anova_welch/tables/assumption_shapiro_by_style.csv")
  readr::write_csv(levene_out, "results/anova_welch/tables/assumption_levene.csv")

  results <- lapply(target_candidates, function(v) {
    sub <- df[, c(style_col, v)]
    sub <- sub[complete.cases(sub), ]
    names(sub) <- c("style", "value")

    fit_anova <- stats::aov(value ~ style, data = sub)
    p_anova <- summary(fit_anova)[[1]]["style", "Pr(>F)"]

    ss_between <- summary(fit_anova)[[1]]["style", "Sum Sq"]
    ss_total <- sum(summary(fit_anova)[[1]][, "Sum Sq"])
    eta2 <- as.numeric(ss_between / ss_total)
    cohen_f <- sqrt(eta2 / (1 - eta2))

    fit_welch <- stats::oneway.test(value ~ style, data = sub, var.equal = FALSE)

    data.frame(
      variable = v,
      p_anova = as.numeric(p_anova),
      p_welch = as.numeric(fit_welch$p.value),
      eta2_anova = eta2,
      cohen_f_anova = cohen_f
    )
  })

  out <- dplyr::bind_rows(results)
  if (nrow(out) > 0) {
    out$p_anova_holm <- p.adjust(out$p_anova, method = cfg$analysis$p_adjust_method)
    out$p_welch_holm <- p.adjust(out$p_welch, method = cfg$analysis$p_adjust_method)
  }

  readr::write_csv(out, "results/anova_welch/tables/anova_welch_summary.csv")
  invisible(out)
}
