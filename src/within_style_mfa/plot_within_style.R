# Figures for the within-style MFA (Q2). Each figure answers one question and
# is saved as PNG + PDF via safe_ggsave().

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

WS_COL <- list(
  chemical = "#257de0",
  sensory = "#f47230",
  global = "#9c9c9c",
  within = "#257de0",
  null = "#cfcfcf",
  other = "#d9d9d9",
  text = "#191919",
  text2 = "#666666",
  styles = c("#257de0", "#f47230", "#00b894")
)

theme_ws <- function(base_size = 13) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", colour = WS_COL$text, size = base_size + 2),
      plot.subtitle = element_text(colour = WS_COL$text2, margin = margin(b = 10)),
      plot.caption = element_text(colour = WS_COL$text2, hjust = 0, size = base_size - 3),
      axis.title = element_text(colour = WS_COL$text2),
      axis.text = element_text(colour = WS_COL$text2),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#ececec", linewidth = 0.4),
      legend.position = "top",
      legend.justification = "left",
      legend.title = element_blank(),
      strip.text = element_text(face = "bold", colour = WS_COL$text, hjust = 0),
      plot.title.position = "plot",
      plot.caption.position = "plot"
    )
}

save_ws <- function(out_dir, name, p, width, height) {
  safe_ggsave(file.path(out_dir, paste0(name, ".png")), file.path(out_dir, paste0(name, ".pdf")), p, width = width, height = height)
}

fmt_p_label <- function(p, n_perm) {
  if (p <= 1 / (n_perm + 1) + 1e-12) sprintf("p = %.3f (smallest possible with %d permutations)", p, n_perm) else sprintf("p = %.3f", p)
}

# 1. RV before vs after removing style -------------------------------------
plot_ws_rv_comparison <- function(rv_cmp, perm_summary) {
  d <- data.frame(
    label = factor(c("Global (all variation)", "After style-mean centering"),
                   levels = c("After style-mean centering", "Global (all variation)")),
    rv = c(rv_cmp$rv_global_q1_scale, rv_cmp$rv_within_style),
    fill = c("global", "within")
  )
  ggplot(d, aes(x = rv, y = label, fill = fill)) +
    geom_col(width = 0.55) +
    geom_vline(xintercept = perm_summary$rv_perm_q95, linetype = "dashed", colour = WS_COL$text2, linewidth = 0.5) +
    annotate("text", x = perm_summary$rv_perm_q95, y = 0.45,
             label = sprintf("  Within-style permutation 95th percentile: %.3f", perm_summary$rv_perm_q95),
             hjust = 0, vjust = 0.5, size = 3.6, colour = WS_COL$text2) +
    geom_text(aes(label = sprintf("%.3f", rv)), hjust = -0.2, size = 4.6, colour = WS_COL$text) +
    scale_fill_manual(values = c(global = WS_COL$global, within = WS_COL$within), guide = "none") +
    scale_x_continuous(limits = c(0, max(d$rv) * 1.25), expand = expansion(mult = c(0, 0.02))) +
    scale_y_discrete(expand = expansion(add = c(0.9, 0.5))) +
    labs(
      title = "Chemical-sensory concordance before and after style-mean centering",
      subtitle = sprintf("RV drops from %.3f to %.3f; within-style permutation %s",
                         rv_cmp$rv_global_q1_scale, rv_cmp$rv_within_style,
                         fmt_p_label(perm_summary$p_value_one_sided, perm_summary$n_perm)),
      x = "RV coefficient", y = NULL,
      caption = "Both RV values use the Q1 scale (Q1 data divided by Q1 SD, not re-standardized after style-centering)."
    ) +
    theme_ws() +
    theme(panel.grid.major.y = element_blank())
}

# 2. Observed RV against the permutation null ------------------------------
plot_ws_permutation <- function(rv_perm, perm_summary) {
  obs <- perm_summary$rv_observed_within
  ggplot(data.frame(rv = rv_perm), aes(x = rv)) +
    geom_histogram(bins = 40, fill = WS_COL$null, colour = "white", linewidth = 0.3) +
    geom_vline(xintercept = obs, colour = WS_COL$within, linewidth = 1.1) +
    annotate("text", x = obs, y = Inf, vjust = 1.5, hjust = 1.08,
             label = sprintf("Observed RV = %.3f", obs), colour = WS_COL$within, fontface = "bold", size = 4.2) +
    annotate("text", x = min(rv_perm), y = Inf, vjust = 2, hjust = 1.08, size = 3.6, colour = WS_COL$text2,
             label = sprintf("Within-style shuffles\n(mean RV %.3f)", perm_summary$rv_perm_mean)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    coord_cartesian(xlim = c(0, max(obs, max(rv_perm)) * 1.08), expand = FALSE) +
    labs(
      title = "Is the within-style concordance larger than chance?",
      subtitle = sprintf("%d of %d permutations reached the observed RV; %s",
                         as.integer(perm_summary$n_perm_ge_observed), as.integer(perm_summary$n_perm),
                         fmt_p_label(perm_summary$p_value_one_sided, perm_summary$n_perm)),
      x = "RV under the null (sensory rows shuffled within each style)", y = "Number of permutations"
    ) +
    theme_ws()
}

# 3. Beer map before vs after style-centering -------------------------------
plot_ws_style_removed <- function(ind_global, ind_within, global_pct, within_pct, n_highlight = 3) {
  top <- names(sort(table(ind_within$style), decreasing = TRUE))[seq_len(n_highlight)]
  lv <- c(top, "Other styles")
  prep <- function(d, panel) {
    data.frame(
      panel = panel,
      x = d$Dim.1, y = d$Dim.2,
      style_hl = factor(ifelse(d$style %in% top, d$style, "Other styles"), levels = lv)
    )
  }
  d <- rbind(
    prep(ind_global, sprintf("A. Global MFA (Dim1 %.1f%%, Dim2 %.1f%%)", global_pct[1], global_pct[2])),
    prep(ind_within, sprintf("B. Within-style MFA (Dim1 %.1f%%, Dim2 %.1f%%)", within_pct[1], within_pct[2]))
  )
  d <- d[order(d$style_hl == "Other styles", decreasing = TRUE), ]
  cent <- d %>%
    filter(style_hl != "Other styles") %>%
    group_by(panel, style_hl) %>%
    summarise(x = mean(x), y = mean(y), .groups = "drop")
  pal <- c(setNames(WS_COL$styles[seq_len(n_highlight)], top), "Other styles" = WS_COL$other)

  ggplot(d, aes(x, y)) +
    geom_hline(yintercept = 0, colour = "#bdbdbd", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "#bdbdbd", linewidth = 0.4) +
    geom_point(aes(colour = style_hl), size = 2.2, alpha = 0.85) +
    geom_point(data = cent, aes(fill = style_hl), shape = 21, size = 6, colour = "white", stroke = 1.5) +
    scale_colour_manual(values = pal, drop = FALSE) +
    scale_fill_manual(values = pal, guide = "none") +
    facet_wrap(~panel, scales = "free") +
    labs(
      title = "Removing style: style groups collapse to the centre",
      subtitle = "Each dot is a beer; large circles are style centroids. After style-centering all centroids sit at (0, 0).",
      x = "Dimension 1", y = "Dimension 2",
      caption = sprintf("Coloured: the %d largest styles; all other styles in grey.", n_highlight)
    ) +
    guides(colour = guide_legend(override.aes = list(size = 4))) +
    theme_ws()
}

# 4. Scree ---------------------------------------------------------------
plot_ws_scree <- function(eig, k = 10) {
  d <- head(eig, k)
  ggplot(d, aes(x = factor(dimension), y = percent_variance)) +
    geom_col(fill = WS_COL$within, width = 0.65) +
    geom_text(aes(label = sprintf("%.1f%%", percent_variance)), vjust = -0.4, size = 3.6, colour = WS_COL$text) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    labs(
      title = "Variance explained by the within-style MFA dimensions",
      subtitle = sprintf("First two dimensions together: %.1f%%", d$cumulative_percent[2]),
      x = "Dimension", y = "% of variance"
    ) +
    theme_ws() +
    theme(panel.grid.major.x = element_blank())
}

# 5. Group contribution per dimension -------------------------------------
plot_ws_group_contribution <- function(grp_contrib, k = 5) {
  dims <- paste0("Dim.", seq_len(k))
  dims <- intersect(dims, names(grp_contrib))
  d <- do.call(rbind, lapply(dims, function(dc) {
    data.frame(dimension = sub("Dim.", "Dim ", dc, fixed = TRUE), group = grp_contrib$group, contrib = grp_contrib[[dc]])
  }))
  d$dimension <- factor(d$dimension, levels = sub("Dim.", "Dim ", dims, fixed = TRUE))
  ggplot(d, aes(x = dimension, y = contrib, fill = group)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    geom_hline(yintercept = 50, linetype = "dashed", colour = WS_COL$text2, linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.0f%%", contrib)), position = position_dodge(width = 0.75),
              vjust = -0.4, size = 3.5, colour = WS_COL$text) +
    scale_fill_manual(values = c(chemical = WS_COL$chemical, sensory = WS_COL$sensory),
                      labels = c(chemical = "Chemical block", sensory = "Sensory block")) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = "Which block drives each within-style dimension?",
      subtitle = "The 50% line marks equal contribution to forming the dimension",
      x = NULL, y = "Contribution to the dimension (%)"
    ) +
    theme_ws() +
    theme(panel.grid.major.x = element_blank())
}

# 6. Top variables on Dim1 and Dim2 ---------------------------------------
plot_ws_top_variables <- function(var_contrib, k = 10) {
  d <- do.call(rbind, lapply(c("Dim.1", "Dim.2"), function(dc) {
    v <- var_contrib[order(-var_contrib[[dc]]), ][seq_len(k), ]
    data.frame(dimension = sub("Dim.", "Dimension ", dc, fixed = TRUE), variable = pretty_var(v$variable),
               group = v$group, contrib = v[[dc]])
  }))
  d$key <- paste(d$dimension, d$variable, sep = "__")
  d$key <- factor(d$key, levels = d$key[order(d$dimension, d$contrib)])
  uniform <- 100 / nrow(var_contrib)
  ggplot(d, aes(x = contrib, y = key, fill = group)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = uniform, linetype = "dashed", colour = WS_COL$text2, linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.1f", contrib)), hjust = -0.2, size = 3.3, colour = WS_COL$text) +
    scale_y_discrete(labels = function(x) sub("^.*__", "", x)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
    scale_fill_manual(values = c(chemical = WS_COL$chemical, sensory = WS_COL$sensory),
                      labels = c(chemical = "Chemical", sensory = "Sensory")) +
    facet_wrap(~dimension, scales = "free") +
    labs(
      title = sprintf("Top %d variables behind the first two within-style dimensions", k),
      subtitle = sprintf("Dashed line = average contribution if all %d variables contributed equally (%.2f%%)", nrow(var_contrib), uniform),
      x = "Contribution (%)", y = NULL
    ) +
    theme_ws() +
    theme(panel.grid.major.y = element_blank())
}

# 7. Sensitivity -----------------------------------------------------------
plot_ws_sensitivity <- function(sensitivity_tbl, rv_cmp) {
  lab <- c(
    q1_imputation = "Q1 data, global-mean imputation (baseline)",
    style_mean_impute = "Style-mean imputation",
    complete_case = "Complete cases only",
    complete_case_min_style = "Complete cases in styles meeting the size threshold"
  )
  d <- sensitivity_tbl
  d$label <- ifelse(d$scenario %in% names(lab), lab[d$scenario], d$scenario)
  d$label <- sprintf("%s\nn = %d beers", d$label, as.integer(d$n_samples))
  d$label <- factor(d$label, levels = rev(d$label))
  d$p_txt <- sprintf("RV %.3f  |  perm. p = %.3f", d$rv, d$p_value_perm)
  ggplot(d, aes(x = rv, y = label)) +
    geom_vline(xintercept = rv_cmp$rv_global_q1_scale, colour = WS_COL$global, linewidth = 0.8) +
    annotate("text", x = rv_cmp$rv_global_q1_scale, y = Inf, vjust = 1.2, hjust = -0.05, size = 3.4,
             colour = WS_COL$text2, label = sprintf("Global RV %.3f", rv_cmp$rv_global_q1_scale)) +
    geom_segment(aes(x = rv_perm_mean, xend = rv, yend = label), colour = "#bdbdbd", linewidth = 0.8) +
    geom_point(aes(x = rv_perm_mean), shape = 21, fill = "white", colour = WS_COL$text2, size = 3) +
    geom_point(colour = WS_COL$within, size = 4.5) +
    geom_text(aes(label = p_txt), vjust = -1.2, size = 3.5, colour = WS_COL$text) +
    scale_x_continuous(limits = c(0, max(c(d$rv, rv_cmp$rv_global_q1_scale)) * 1.2), expand = expansion(mult = c(0, 0.02))) +
    scale_y_discrete(expand = expansion(add = c(0.6, 1))) +
    labs(
      title = "Within-style RV by missing-data and sample-size scenario",
      subtitle = "Blue dot = observed within-style RV; open circle = mean RV under within-style permutation",
      x = "RV coefficient", y = NULL
    ) +
    theme_ws() +
    theme(panel.grid.major.y = element_blank())
}

plot_ws_axis_agreement <- function(axis_agreement) {
  ggplot(axis_agreement, aes(x = factor(dimension), y = pearson_r)) +
    geom_hline(yintercept = 0, colour = WS_COL$text2, linewidth = 0.5) +
    geom_col(width = 0.65, fill = WS_COL$within) +
    geom_text(aes(label = sprintf("%.2f", pearson_r),
                  vjust = ifelse(pearson_r >= 0, -0.4, 1.4)), size = 3.5, colour = WS_COL$text) +
    scale_y_continuous(breaks = seq(-1, 1, 0.25), limits = c(-1, 1),
                       expand = expansion(mult = c(0.05, 0.05))) +
    labs(title = "Agreement of chemical and sensory scores by dimension",
         subtitle = "Scores from the two blocks are paired by beer",
         x = "Within-style MFA dimension", y = "Pearson correlation") +
    theme_ws() +
    theme(panel.grid.major.x = element_blank())
}

plot_within_style_figures <- function(out_dir, rv_cmp, perm_summary, rv_perm, sensitivity_tbl, eig,
                                      grp_contrib, var_contrib, axis_agreement,
                                      ind_within, ind_global, global_pct) {
  save_ws(out_dir, "ws01_rv_global_vs_within", plot_ws_rv_comparison(rv_cmp, perm_summary), 9, 4.2)
  save_ws(out_dir, "ws02_permutation_null", plot_ws_permutation(rv_perm, perm_summary), 9, 5)
  save_ws(out_dir, "ws03_style_effect_removed",
          plot_ws_style_removed(ind_global, ind_within, global_pct, eig$percent_variance[1:2]), 12, 6)
  save_ws(out_dir, "ws04_scree", plot_ws_scree(eig), 8, 4.5)
  save_ws(out_dir, "ws05_group_contribution", plot_ws_group_contribution(grp_contrib), 9, 5)
  save_ws(out_dir, "ws06_top_variables", plot_ws_top_variables(var_contrib), 12, 6)
  save_ws(out_dir, "ws07_sensitivity", plot_ws_sensitivity(sensitivity_tbl, rv_cmp), 10, 5.5)
  save_ws(out_dir, "ws08_axis_agreement", plot_ws_axis_agreement(axis_agreement), 9, 5)
  invisible(TRUE)
}
