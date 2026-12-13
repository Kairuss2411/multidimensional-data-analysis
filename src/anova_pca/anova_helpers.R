# Computation helpers for the style ANOVA / Welch ANOVA (member 2, tasks 3.2-3.4).
#
# Design choices (see results/anova_welch/tables/anova_summary.md):
# - Pre-specified indicators from the proposal (config analysis.anova.variables).
# - Raw values (master_dataset.csv), not imputed values: imputed cells would add
#   artificial observations at the grand mean.
# - Main tests use styles with at least `min_style_size` beers; all styles are
#   re-tested as a sensitivity check.
# - Normality is checked on ANOVA residuals (the model assumption), not on raw
#   values; per-style Shapiro tests are descriptive only.
# - Welch ANOVA is the pre-specified primary test; classic ANOVA and
#   Kruskal-Wallis are reported alongside. Levene and the SD ratio are
#   descriptive. Holm correction is applied within each test type across the
#   pre-specified indicators.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(car)
})

load_anova_data <- function(cfg) {
  style_col <- cfg$input$style_column
  vars <- names(cfg$analysis$anova$variables)
  df <- readr::read_csv(file.path(cfg$paths$data_processed, "master_dataset.csv"), show_col_types = FALSE)
  missing_vars <- setdiff(vars, names(df))
  if (length(missing_vars) > 0) stop("ANOVA variables missing from master_dataset.csv: ", paste(missing_vars, collapse = ", "))
  out <- data.frame(style = as.character(df[[style_col]]), df[, vars], check.names = FALSE)
  out[!is.na(out$style), , drop = FALSE]
}

filter_min_style <- function(d, min_n) {
  n <- table(d$style)
  d[d$style %in% names(n)[n >= min_n], , drop = FALSE]
}

skewness <- function(x) mean((x - mean(x))^3) / stats::sd(x)^3
excess_kurtosis <- function(x) mean((x - mean(x))^4) / stats::sd(x)^4 - 3

# Effect sizes from one fit.
# - eta^2, omega^2 (with 95% CI), Cohen's f and the rank epsilon^2 of
#   Kruskal-Wallis come from the `effectsize` package. Its omega^2 CI is the
#   noncentral-F interval built around the bias-adjusted estimate.
# - `effectsize` has no Welch omega^2: F_to_omega2() would plug the Welch
#   denominator df in place of the sample size and is not comparable with the
#   classic omega^2. The Welch omega^2 is therefore computed here with
#   (k - 1)(F - 1) / ((k - 1)(F - 1) + N) on the Welch F, and its CI with
#   ncp_effect_ci() below.
effect_sizes <- function(fit, welch, y, g) {
  g <- factor(g)
  k <- nlevels(g)
  N <- length(y)
  eta <- effectsize::eta_squared(fit, partial = FALSE, ci = NULL, verbose = FALSE)
  omega <- effectsize::omega_squared(fit, partial = FALSE, ci = 0.95, alternative = "two.sided", verbose = FALSE)
  cf <- effectsize::cohens_f(fit, partial = FALSE, ci = NULL, verbose = FALSE)
  eps <- effectsize::rank_epsilon_squared(y ~ g, ci = NULL, verbose = FALSE)
  welch_f <- as.numeric(welch$statistic)
  ci_welch <- ncp_effect_ci(welch_f, welch$parameter[1], welch$parameter[2], N)
  c(
    eta2 = eta$Eta2[1],
    omega2 = omega$Omega2[1],
    omega2_ci_low = omega$CI_low[1],
    omega2_ci_high = omega$CI_high[1],
    omega2_welch = max(0, (k - 1) * (welch_f - 1) / ((k - 1) * (welch_f - 1) + N)),
    omega2_welch_ci_low = ci_welch[1],
    omega2_welch_ci_high = ci_welch[2],
    cohen_f = cf$Cohens_f[1],
    epsilon2_kw = eps$rank_epsilon_squared[1]
  )
}

# Confidence interval for the Welch omega^2 from the noncentral F
# distribution (Steiger 2004): find the noncentrality parameters whose F
# distributions put the observed F at the upper / lower tail quantile, then
# convert with ncp / (ncp + N). With the Welch fractional denominator df the
# interval is approximate.
ncp_effect_ci <- function(f, df1, df2, n, level = 0.95) {
  a <- (1 - level) / 2
  root <- function(p_target) {
    if (stats::pf(f, df1, df2, ncp = 0) < p_target) return(0)
    hi <- max(10, f * df1 * 2)
    while (stats::pf(f, df1, df2, ncp = hi) > p_target) hi <- hi * 2
    stats::uniroot(function(ncp) stats::pf(f, df1, df2, ncp = ncp) - p_target, c(0, hi), tol = 1e-10)$root
  }
  ncp <- c(low = root(1 - a), high = root(a))
  unname(ncp / (ncp + n))
}

test_one_variable <- function(d, v, alpha, primary_test) {
  y <- d[[v]]
  keep <- !is.na(y)
  y <- y[keep]
  g <- factor(d$style[keep])
  fit <- stats::aov(y ~ g)
  tab <- summary(fit)[[1]]
  welch <- stats::oneway.test(y ~ g, var.equal = FALSE)
  kw <- stats::kruskal.test(y ~ g)
  lev <- car::leveneTest(y ~ g, center = stats::median)
  sds <- tapply(y, g, stats::sd)
  res <- stats::residuals(fit)
  sw <- stats::shapiro.test(res)
  levene_p <- as.numeric(lev[1, "Pr(>F)"])
  sd_ratio <- max(sds) / min(sds)
  es <- effect_sizes(fit, welch, y, g)

  data.frame(
    variable = v,
    n_beers = length(y),
    n_styles = nlevels(g),
    f_anova = tab$`F value`[1],
    df1_anova = tab$Df[1],
    df2_anova = tab$Df[2],
    p_anova = tab$`Pr(>F)`[1],
    f_welch = as.numeric(welch$statistic),
    df1_welch = as.numeric(welch$parameter[1]),
    df2_welch = as.numeric(welch$parameter[2]),
    p_welch = welch$p.value,
    h_kruskal = as.numeric(kw$statistic),
    p_kruskal = kw$p.value,
    levene_f = as.numeric(lev[1, "F value"]),
    levene_p = levene_p,
    sd_min = min(sds),
    sd_min_style = names(sds)[which.min(sds)],
    sd_max = max(sds),
    sd_max_style = names(sds)[which.max(sds)],
    sd_ratio = sd_ratio,
    shapiro_resid_w = as.numeric(sw$statistic),
    shapiro_resid_p = sw$p.value,
    resid_skewness = skewness(res),
    resid_excess_kurtosis = excess_kurtosis(res),
    levene_significant = levene_p < alpha,
    primary_test = primary_test,
    eta2_anova = es[["eta2"]],
    omega2_anova = es[["omega2"]],
    omega2_anova_ci_low = es[["omega2_ci_low"]],
    omega2_anova_ci_high = es[["omega2_ci_high"]],
    omega2_welch = es[["omega2_welch"]],
    omega2_welch_ci_low = es[["omega2_welch_ci_low"]],
    omega2_welch_ci_high = es[["omega2_welch_ci_high"]],
    cohen_f_anova = es[["cohen_f"]],
    epsilon2_kruskal = es[["epsilon2_kw"]]
  )
}

add_holm <- function(out, method) {
  out$p_anova_holm <- stats::p.adjust(out$p_anova, method = method)
  out$p_welch_holm <- stats::p.adjust(out$p_welch, method = method)
  out$p_kruskal_holm <- stats::p.adjust(out$p_kruskal, method = method)
  out$p_primary_holm <- ifelse(out$primary_test == "welch", out$p_welch_holm, out$p_anova_holm)
  out
}

# Distribution of the max/min style SD ratio when all styles share one
# variance (normal data, observed style sizes): how large the ratio gets by
# chance alone.
sd_ratio_null <- function(style_sizes, n_sim) {
  replicate(n_sim, {
    s <- vapply(style_sizes, function(n) stats::sd(stats::rnorm(n)), numeric(1))
    max(s) / min(s)
  })
}

# Cohen's benchmarks for eta^2 / omega^2.
effect_label <- function(x) {
  cut(x, c(-Inf, 0.01, 0.06, 0.14, Inf), labels = c("negligible", "small", "medium", "large"), right = FALSE)
}

shapiro_by_style <- function(d, vars) {
  dplyr::bind_rows(lapply(vars, function(v) {
    d %>%
      filter(!is.na(.data[[v]])) %>%
      group_by(style) %>%
      summarise(
        n = n(),
        shapiro_p = if (n() >= 3 && stats::sd(.data[[v]]) > 0) stats::shapiro.test(.data[[v]])$p.value else NA_real_,
        .groups = "drop"
      ) %>%
      mutate(variable = v)
  }))
}

style_descriptives <- function(d, vars) {
  dplyr::bind_rows(lapply(vars, function(v) {
    d %>%
      filter(!is.na(.data[[v]])) %>%
      group_by(style) %>%
      summarise(n = n(), mean = mean(.data[[v]]), sd = stats::sd(.data[[v]]),
                median = stats::median(.data[[v]]), min = min(.data[[v]]), max = max(.data[[v]]), .groups = "drop") %>%
      mutate(variable = v, .before = 1) %>%
      arrange(desc(mean))
  }))
}

residual_table <- function(d, vars) {
  dplyr::bind_rows(lapply(vars, function(v) {
    keep <- !is.na(d[[v]])
    y <- d[[v]][keep]
    g <- factor(d$style[keep])
    data.frame(variable = v, style = as.character(g), fitted = stats::fitted(stats::aov(y ~ g)),
               residual = stats::residuals(stats::aov(y ~ g)), row.names = NULL)
  }))
}
