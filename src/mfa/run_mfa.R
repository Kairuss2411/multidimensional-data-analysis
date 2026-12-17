# Nhom 7 | Q1: Global MFA.
# From the project root: source("scripts/03_mfa/run_mfa.R")

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
  library(cluster)
})

source("src/common/config_utils.R")
source("src/common/io_utils.R")
source("src/common/path_utils.R")
source("src/common/seed_utils.R")
source("src/common/analysis_utils.R")
source("src/common/plot_utils.R")
source("src/mfa/plot_partial_mfa.R")

run_mfa_main <- local({
  q1 <- "mfa"
  tbl_dir <- file.path("results", q1, "tables")
  fig_dir <- file.path("results", q1, "figures")

  save_table <- function(x, name) {
    ensure_dir(tbl_dir)
    write_csv_safe(x, file.path(tbl_dir, paste0(name, ".csv")))
  }

  vn_fmt <- function(x, digits = 2) formatC(x, digits = digits, format = "f", decimal.mark = ",")
  vn_axis <- scales::label_number(decimal.mark = ",", big.mark = ".", style_negative = "minus")

  rv_coeff <- function(x, y) {
    v <- rv_value(x, y)
    stopifnot(length(v) == 1, is.finite(v), v >= 0, v <= 1 + 1e-10)
    v
  }

  # Use type = c("s", "s") on imputed matrices so FactoMineR standardizes each
  # column internally (1/n variance convention). That yields identical MFA
  # coordinates, eigenvalues, contributions and RV while making
  # f$separate.analyses$*$eig[1, 1] match FactoMineR::PCA(scale.unit = TRUE)
  # exactly (without the (n-1)/n discrepancy from pre-calling base::scale()).
  fit_mfa <- function(x_imp, y_imp, meta, ncp = 5) {
    dat <- data.frame(x_imp, y_imp, check.names = FALSE)
    names(dat) <- c(paste0("chem__", colnames(x_imp)), paste0("sens__", colnames(y_imp)))
    rownames(dat) <- meta$beer_id
    FactoMineR::MFA(
      dat,
      group = c(ncol(x_imp), ncol(y_imp)),
      type = c("s", "s"),
      name.group = c("Chemical", "Sensory"),
      ncp = ncp,
      graph = FALSE
    )
  }

  read_blocks <- function(cfg) {
    folder <- cfg$paths$data_processed
    id <- cfg$input$id_columns[[1]]
    style <- cfg$input$style_column
    keys <- unique(c(unlist(cfg$input$id_columns), "beer", id, style))

    read_block <- function(name) {
      path <- file.path(folder, paste0(name, ".csv"))
      if (!file.exists(path)) stop("Missing ", path, ". Run scripts/01_preprocessing_eda/run_preprocessing_eda.R first.")
      x <- utils::read.csv(path, colClasses = "character", check.names = FALSE, na.strings = c("", "NA"))
      if (!all(c(id, style) %in% names(x)) || anyNA(x[c(id, style)]) ||
          anyDuplicated(names(x)) || anyDuplicated(x[[id]])) {
        stop("Invalid keys in ", path)
      }
      x
    }

    a <- read_block("chemical_block")
    align <- function(x) {
      if (!setequal(a[[id]], x[[id]])) stop("Unmatched beer_id")
      x <- x[match(a[[id]], x[[id]]), , drop = FALSE]
      stopifnot(identical(a[[style]], x[[style]]))
      x
    }
    b <- align(read_block("sensory_block"))
    align(read_block("style_metadata"))
    stopifnot("beer" %in% names(a), identical(a$beer, b$beer), !anyNA(a$beer))

    numeric_block <- function(df) {
      mat <- df[setdiff(names(df), keys)]
      for (nm in names(mat)) {
        raw <- mat[[nm]]
        val <- suppressWarnings(as.numeric(raw))
        if (any(!is.na(raw) & !is.finite(val)) || all(is.na(val))) stop("Invalid values in ", nm)
        mat[[nm]] <- val
      }
      as.matrix(mat)
    }

    x <- numeric_block(a)
    y <- numeric_block(b)
    stopifnot(
      nrow(x) > 0, ncol(x) > 0, ncol(y) > 0, !anyNA(y),
      length(intersect(colnames(x), colnames(y))) == 0
    )
    list(
      x = x,
      y = y,
      m = data.frame(beer = a$beer, beer_id = a[[id]], style = a[[style]], stringsAsFactors = FALSE),
      keys = a[c(id, style)]
    )
  }

  impute_mat <- function(x) {
    as.matrix(mean_impute_df(as.data.frame(x, check.names = FALSE)))
  }

  standardize_mat <- function(x) {
    v <- scale(x)
    if (any(!is.finite(v))) stop("Check missing or constant columns.")
    v
  }

  mean_silhouette <- function(coords, clust) {
    cl_int <- as.integer(as.character(clust))
    if (length(unique(cl_int)) < 2L) return(NA_real_)
    sil <- cluster::silhouette(cl_int, stats::dist(coords))
    mean(sil[, "sil_width"])
  }

  export_fit <- function(f, m, cfg) {
    save_table(
      data.frame(dim = seq_len(nrow(f$eig)), eigen = f$eig[, 1], pct = f$eig[, 2], cum = f$eig[, 3]),
      "eigenvalues_indexed"
    )
    for (item in c("group", "quanti.var", "partial.axes")) {
      what <- switch(item, group = "group", quanti.var = "variable", partial.axes = "partial_axes")
      a <- f[[item]]
      for (field in c("coord", "contrib")) {
        if (!is.null(a[[field]])) {
          v <- a[[field]]
          save_table(
            data.frame(label = rownames(v), v, check.names = FALSE, row.names = NULL),
            paste0("labelled_", what, "_", if (field == "coord") "coordinates" else "contribution")
          )
        }
      }
    }

    F_mat <- f$ind$coord
    stopifnot(identical(rownames(F_mat), m$beer_id))
    save_table(data.frame(m, f$ind$contrib, check.names = FALSE, row.names = NULL), "mfa_individual_contribution")

    P <- f$ind$coord.partiel
    C <- P[paste0(m$beer_id, ".Chemical"), , drop = FALSE]
    S <- P[paste0(m$beer_id, ".Sensory"), , drop = FALSE]
    stopifnot(max(abs((C + S) / 2 - F_mat)) < 1e-6)
    save_table(
      data.frame(dimension = seq_len(ncol(P)), pearson_r = unname(diag(stats::cor(C, S)))),
      "mfa_axis_agreement"
    )

    pts <- data.frame(
      m,
      x = F_mat[, 1], y = F_mat[, 2],
      cx = C[, 1], cy = C[, 2],
      sx = S[, 1], sy = S[, 2],
      gap = sqrt(rowSums((C[, 1:2] - S[, 1:2])^2)),
      stringsAsFactors = FALSE
    )
    save_table(pts, "paired_scores")

    a_pa <- f$partial.axes$coord
    save_table(
      data.frame(axis = rownames(a_pa), r1 = a_pa[, 1], r2 = a_pa[, 2], abs_r1 = abs(a_pa[, 1]), abs_r2 = abs(a_pa[, 2]), row.names = NULL),
      "partial_axis_correlations"
    )

    # Consistent Vietnamese report figures for global MFA
    axes_vi <- sprintf("Chiều %d (%s%%)", 1:2, vn_fmt(f$eig[1:2, 2], 2))
    palette_vi <- c("Hóa học" = "#1C5D99", "Cảm quan" = "#A44718")
    base_theme <- ggplot2::theme_minimal(base_size = 11, base_family = VI_FONT) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", colour = "#143455", size = 13),
        plot.subtitle = ggplot2::element_text(colour = "#555555", margin = ggplot2::margin(b = 8)),
        panel.grid.minor = ggplot2::element_blank()
      )

    # 1. Global MFA individuals plot: highlight the 6 anchor styles spanning
    # Dim 1 (3 low-Dim1 + 3 high-Dim1) and mute the 16 intermediate styles so
    # the color mapping is legible instead of an unreadable 22-hue rainbow.
    top_k_n <- cfg$analysis$mfa$sensitivity_top_dim2_n
    top_dim2 <- head(order(-f$ind$contrib[, 2]), top_k_n)
    hl_styles <- c("Low/No alcohol", "Lambic", "Fruitbeer", "Strong ale", "Tripel", "Christmas")
    other_style_lbl <- "16 chủng loại trung gian khác"
    pts_ind <- pts
    pts_ind$style_grp <- factor(
      ifelse(pts_ind$style %in% hl_styles, pts_ind$style, other_style_lbl),
      levels = c(hl_styles, other_style_lbl)
    )
    pts_ind <- pts_ind[order(pts_ind$style_grp == other_style_lbl, decreasing = TRUE), , drop = FALSE]
    style_pal <- c(
      "Low/No alcohol" = "#0072B2",
      "Lambic"         = "#009E73",
      "Fruitbeer"      = "#56B4E9",
      "Strong ale"     = "#D55E00",
      "Tripel"         = "#CC79A7",
      "Christmas"      = "#E69F00",
      "16 chủng loại trung gian khác" = "#C8C8C8"
    )
    p_ind <- ggplot2::ggplot(pts_ind, ggplot2::aes(x, y)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.4) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
      ggplot2::geom_point(
        data = pts_ind[pts_ind$style_grp == other_style_lbl, , drop = FALSE],
        ggplot2::aes(colour = style_grp), size = 1.9, alpha = 0.72
      ) +
      ggplot2::geom_point(
        data = pts_ind[pts_ind$style_grp != other_style_lbl, , drop = FALSE],
        ggplot2::aes(colour = style_grp), size = 2.3, alpha = 0.92
      ) +
      ggrepel::geom_label_repel(
        data = pts[top_dim2, , drop = FALSE],
        ggplot2::aes(label = paste0("#", beer, " (", style, ")")),
        seed = cfg$analysis$random_seed, family = VI_FONT, size = 3.1,
        colour = "#191919", fill = scales::alpha("white", 0.85),
        label.size = NA, label.padding = grid::unit(0.12, "lines"),
        box.padding = 0.35, max.overlaps = Inf, min.segment.length = 0,
        segment.colour = "#666666", segment.size = 0.35
      ) +
      ggplot2::scale_colour_manual(values = style_pal, drop = FALSE) +
      ggplot2::scale_x_continuous(labels = vn_axis) +
      ggplot2::scale_y_continuous(labels = vn_axis) +
      ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE, override.aes = list(size = 3.0, alpha = 1))) +
      ggplot2::labs(
        title = "Bản đồ 250 sản phẩm bia trên hai chiều đầu MFA toàn cục",
        subtitle = sprintf("Tô màu 6 chủng loại tiêu biểu hai đầu Chiều 1; gắn nhãn #%s cho %d sản phẩm đóng góp lớn nhất vào Chiều 2.", "beer", top_k_n),
        x = axes_vi[1], y = axes_vi[2], colour = NULL,
        caption = "Chấm xám là 16 chủng loại trung gian còn lại (xem đầy đủ theo 22 nhóm trong mfa_individual_coordinates.csv)."
      ) +
      base_theme +
      ggplot2::theme(legend.position = "bottom", plot.caption = ggplot2::element_text(colour = "#666666", hjust = 0, size = 9))
    save_vi_fig(fig_dir, "mfa_individuals_dim1_dim2", p_ind, width = 10.0, height = 6.4)

    # 2. Global MFA group contribution bar chart (Vietnamese)
    g <- f$group$contrib
    n_dim <- ncol(g)
    groups_df <- data.frame(
      block = factor(rep(c("Hóa học", "Cảm quan"), times = n_dim), levels = c("Hóa học", "Cảm quan")),
      dimension = factor(
        rep(paste("Chiều", seq_len(n_dim)), each = 2),
        levels = paste("Chiều", seq_len(n_dim))
      ),
      pct = as.vector(g)
    )
    p_grp <- ggplot2::ggplot(groups_df, ggplot2::aes(dimension, pct, fill = block)) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72), width = 0.66) +
      ggplot2::geom_hline(yintercept = 50, linetype = "dashed", colour = "#666666", linewidth = 0.4) +
      ggplot2::geom_text(
        ggplot2::aes(label = paste0(vn_fmt(pct, 1), "%")),
        position = ggplot2::position_dodge(width = 0.72),
        vjust = -0.45, size = 3.3, family = VI_FONT, colour = "#191919"
      ) +
      ggplot2::scale_fill_manual(values = palette_vi) +
      ggplot2::scale_y_continuous(limits = c(0, 102), labels = vn_axis, expand = ggplot2::expansion(mult = c(0, 0.02))) +
      ggplot2::labs(
        title = "Tỷ trọng đóng góp của hai khối trên 5 chiều đầu MFA toàn cục",
        subtitle = "Đường đứt nét tại 50% biểu thị mức đóng góp cân bằng giữa hai khối.",
        x = NULL, y = "Đóng góp (%)", fill = NULL
      ) +
      base_theme +
      ggplot2::theme(legend.position = "bottom", panel.grid.major.x = ggplot2::element_blank())
    save_vi_fig(fig_dir, "mfa_group_contribution", p_grp, width = 8.5, height = 4.8)

    # 3. Partial axes & partial individuals plots (Vietnamese, short beer codes)
    plot_partial_mfa(
      f, C, S, m$beer,
      cfg$analysis$random_seed,
      cfg$analysis$pca$n_dims_report,
      cfg$analysis$mfa$partial_plot_top_individuals
    )

    # 4. All-250 partial individuals diagnostic figure (Fig10)
    p_all_part <- ggplot2::ggplot(pts, ggplot2::aes(x, y)) +
      ggplot2::geom_segment(ggplot2::aes(x = cx, y = cy, xend = sx, yend = sy), alpha = 0.22, colour = "#465f79") +
      ggplot2::geom_point(ggplot2::aes(cx, cy, colour = "Hóa học"), alpha = 0.7, size = 1.6) +
      ggplot2::geom_point(ggplot2::aes(sx, sy, colour = "Cảm quan"), alpha = 0.7, size = 1.6) +
      ggplot2::geom_point(ggplot2::aes(colour = "Tọa độ chung"), size = 0.9) +
      ggplot2::scale_colour_manual(values = c(palette_vi, "Tọa độ chung" = "#17213a")) +
      ggrepel::geom_text_repel(
        data = pts[head(order(-pts$gap), 5), , drop = FALSE],
        ggplot2::aes(label = paste0("#", beer)),
        seed = cfg$analysis$random_seed, family = VI_FONT, size = 3.2, max.overlaps = Inf
      ) +
      ggplot2::scale_x_continuous(labels = vn_axis) +
      ggplot2::scale_y_continuous(labels = vn_axis) +
      ggplot2::labs(
        title = "Điểm chiếu riêng phần của cả 250 sản phẩm trên MFA toàn cục",
        subtitle = "Gắn nhãn 5 sản phẩm có khoảng cách 2 chiều giữa hai khối lớn nhất.",
        x = axes_vi[1], y = axes_vi[2], colour = NULL
      ) +
      base_theme +
      ggplot2::theme(legend.position = "bottom")
    save_vi_fig(fig_dir, "Fig10_partial_individuals", p_all_part, width = 9.5, height = 6.5)

    list(C = C, S = S)
  }

  # Sensitivity checks: apply transform BEFORE imputation on raw data, and
  # recompute imputation and standardization inside every subset.
  robustness <- function(d, f, cfg) {
    top_k_n <- cfg$analysis$mfa$sensitivity_top_dim2_n
    ext_n <- cfg$analysis$mfa$sensitivity_extreme_single_var_n
    pct_ss_thr <- if (!is.null(cfg$analysis$mfa$sensitivity_extreme_pct_ss_threshold)) {
      as.numeric(cfg$analysis$mfa$sensitivity_extreme_pct_ss_threshold)
    } else {
      99
    }
    ncp <- cfg$analysis$mfa$ncp
    drop_sens <- unlist(cfg$analysis$sensitivity$drop_sensory_vars)
    all_suffix <- if (!is.null(cfg$analysis$sensitivity$drop_sensory_all_suffix)) {
      cfg$analysis$sensitivity$drop_sensory_all_suffix
    } else {
      "_all"
    }
    drop_sens_all <- colnames(d$y)[endsWith(colnames(d$y), all_suffix)]

    k <- head(order(-f$ind$contrib[, 2]), top_k_n)
    save_table(data.frame(d$m[k, , drop = FALSE], pct = f$ind$contrib[k, 2], row.names = NULL), "top_dim2")

    # Two-sided single-variable extreme detection via squared deviation from mean
    # so both upper-tail and lower-tail extremes (e.g., ethanol, kcalperc) are caught.
    ext <- do.call(rbind, lapply(seq_len(ncol(d$x)), function(j) {
      v <- d$x[, j]
      mu <- mean(v, na.rm = TRUE)
      ss <- (v - mu)^2
      ord_ss <- order(ss, decreasing = TRUE, na.last = NA)
      i <- ord_ss[1]
      i2 <- ord_ss[2]
      data.frame(
        variable = colnames(d$x)[j],
        beer = d$m$beer[i],
        beer_id = d$m$beer_id[i],
        style = d$m$style[i],
        extreme_value = v[i],
        tail = if (v[i] >= mu) "upper" else "lower",
        second_most_extreme = v[i2],
        pct_ss = 100 * ss[i] / sum(ss, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }))
    ext <- ext[order(-ext$pct_ss), , drop = FALSE]
    save_table(ext, "extreme_values")

    # Dynamically identify:
    # - top1_beer: #1 Dim2 contributor (#177)
    # - extreme_99_beers: isolated >99% single-variable SS extremes (#156, #151)
    # - extreme_beers: top-4 single-variable extremes (#156, #151, #177, #9)
    top1_beer <- d$m$beer[k[1]]
    extreme_99_beers <- unique(ext$beer[ext$pct_ss >= pct_ss_thr])
    extreme_beers <- unique(ext$beer)[seq_len(min(ext_n, length(unique(ext$beer))))]
    top_k_name <- paste0("omit_top", top_k_n, "_dim2")

    ids <- seq_len(nrow(d$x))
    case_specs <- list(
      baseline = list(rows = ids, method = "mean", drop_y = character()),
      omit_top1_dim2 = list(rows = ids[d$m$beer != top1_beer], method = "mean", drop_y = character()),
      omit_extreme_99pct_ss = list(rows = ids[!d$m$beer %in% extreme_99_beers], method = "mean", drop_y = character()),
      omit_single_var_extremes = list(rows = ids[!d$m$beer %in% extreme_beers], method = "mean", drop_y = character()),
      median_impute = list(rows = ids, method = "median", drop_y = character()),
      drop_overall_barnyard = list(rows = ids, method = "mean", drop_y = drop_sens),
      drop_sensory_all = list(rows = ids, method = "mean", drop_y = drop_sens_all),
      drop_all_overall_barnyard = list(rows = ids, method = "mean", drop_y = unique(c(drop_sens, drop_sens_all))),
      log1p = list(rows = ids, method = "log1p", drop_y = character()),
      winsor = list(rows = ids, method = "winsor", drop_y = character()),
      rank = list(rows = ids, method = "rank", drop_y = character())
    )
    # Insert top-k Dim2 scenario right after single-var extremes for clean ordering
    case_specs <- append(
      case_specs[1:4],
      c(setNames(list(list(rows = ids[-k], method = "mean", drop_y = character())), top_k_name),
        case_specs[5:length(case_specs)])
    )

    # Axis matching uses Tucker's congruence |phi| between variable loadings
    # (quanti.var$coord, shared variables only): axes can disappear or swap rank
    # when beers are removed, and correlating 244 beer scores with the baseline
    # Dim 2 cannot reveal that. The full baseline x scenario |phi| matrix is
    # exported to q1_sensitivity_axis_congruence.csv.
    congruence_rows <- list()
    out <- do.call(rbind, lapply(names(case_specs), function(nm) {
      sp <- case_specs[[nm]]
      i <- sp$rows
      tr <- transform_then_impute(
        d$x[i, , drop = FALSE],
        method = sp$method,
        log_min_skewness = cfg$analysis$pca$log_min_skewness,
        log_exclude = cfg$analysis$pca$log_exclude
      )
      x_imp <- as.matrix(tr$data)
      keep_y <- setdiff(colnames(d$y), sp$drop_y)
      y_sub <- d$y[i, keep_y, drop = FALSE]
      X <- standardize_mat(x_imp)
      Y <- standardize_mat(y_sub)
      z <- if (nm == "baseline") f else fit_mfa(x_imp, y_sub, d$m[i, , drop = FALSE], ncp = ncp)
      phi <- abs(tucker_congruence(f$quanti.var$coord, z$quanti.var$coord))
      zid <- rownames(z$ind$coord)
      zP <- z$ind$coord.partiel
      partial_r <- unname(diag(stats::cor(zP[paste0(zid, ".Chemical"), , drop = FALSE],
                                          zP[paste0(zid, ".Sensory"), , drop = FALSE])))
      congruence_rows[[length(congruence_rows) + 1L]] <<- data.frame(
        scenario = nm,
        baseline_dim = rep(seq_len(nrow(phi)), times = ncol(phi)),
        scenario_dim = rep(seq_len(ncol(phi)), each = nrow(phi)),
        abs_tucker_phi = as.vector(phi),
        scenario_chem_contrib_pct = rep(z$group$contrib[1, seq_len(ncol(phi))], each = nrow(phi)),
        scenario_partial_r = rep(partial_r, each = nrow(phi)),
        stringsAsFactors = FALSE
      )
      data.frame(
        scenario = nm,
        excluded_beers = if (length(i) == nrow(d$x)) "" else paste(d$m$beer[-i], collapse = ";"),
        n = length(i),
        n_chem = ncol(x_imp),
        n_sens = ncol(y_sub),
        rv_global = rv_coeff(X, Y),
        rv2_global = rv2_value(X, Y),
        dim1_pct = z$eig[1, 2],
        dim2_pct = z$eig[2, 2],
        chem1_pct = z$group$contrib[1, 1],
        chem2_pct = z$group$contrib[1, 2],
        dim2_phi_same_dim = phi[2, 2],
        dim2_best_match_dim = which.max(phi[2, ]),
        dim2_best_match_phi = max(phi[2, ]),
        dim2_chem_contrib_best_match = z$group$contrib[1, which.max(phi[2, ])],
        stringsAsFactors = FALSE
      )
    }))
    save_table(out, "q1_sensitivity")
    save_table(dplyr::bind_rows(congruence_rows), "q1_sensitivity_axis_congruence")

    loo <- vapply(ids, function(i) {
      rv_coeff(standardize_mat(impute_mat(d$x[-i, , drop = FALSE])), standardize_mat(d$y[-i, , drop = FALSE]))
    }, numeric(1))
    save_table(
      data.frame(d$m, rv_without_beer = loo, change = loo - out$rv_global[1], stringsAsFactors = FALSE),
      "global_rv_leave_one_out"
    )
    list(table = out, top_k_idx = k, top_k_name = top_k_name)
  }

  evaluate_hcpc <- function(d, f, x_imp, top_k_idx, cfg) {
    ncp <- cfg$analysis$mfa$ncp
    hcfg <- cfg$analysis$mfa$hcpc
    n_sub <- if (!is.null(hcfg$stability_n_subsamples)) as.integer(hcfg$stability_n_subsamples) else 200L
    sub_frac <- if (!is.null(hcfg$stability_subsample_frac)) as.numeric(hcfg$stability_subsample_frac) else 0.8
    sens_ncps <- if (!is.null(hcfg$sensitivity_ncp)) as.integer(unlist(hcfg$sensitivity_ncp)) else c(5L, 8L, 10L)

    set_reproducible_seed(cfg$analysis$random_seed)
    h <- FactoMineR::HCPC(f, graph = FALSE, nb.clust = -1)
    j <- match(rownames(h$data.clust), d$m$beer_id)
    stopifnot(!anyNA(j))
    cl_df <- data.frame(d$m[j, , drop = FALSE], h$data.clust, check.names = FALSE, row.names = NULL)
    save_table(cl_df, "hcpc_clusters")

    # Align baseline cluster assignments to d$m row order
    ord_m <- match(d$m$beer_id, cl_df$beer_id)
    base_clust <- as.integer(as.character(cl_df$clust[ord_m]))
    base_coords <- f$ind$coord[, seq_len(ncp), drop = FALSE]
    base_sil_mat <- cluster::silhouette(base_clust, stats::dist(base_coords))
    base_sil_mean <- mean(base_sil_mat[, "sil_width"])
    ari_styles <- adjusted_rand_index(base_clust, d$m$style)

    # Summarize cluster sizes, dominant styles (never truncate <= 5 styles), and silhouette
    cl_levels <- sort(unique(base_clust))
    cl_summary <- do.call(rbind, lapply(cl_levels, function(cl) {
      idx_cl <- which(base_clust == cl)
      sub_m <- d$m[idx_cl, , drop = FALSE]
      st_tab <- sort(table(sub_m$style), decreasing = TRUE)
      top_st <- if (length(st_tab) <= 5L) {
        paste(sprintf("%s (%d)", names(st_tab), as.integer(st_tab)), collapse = "; ")
      } else {
        paste0(
          paste(sprintf("%s (%d)", names(head(st_tab, 3)), as.integer(head(st_tab, 3))), collapse = "; "),
          sprintf("; ... (+%d khác)", length(st_tab) - 3L)
        )
      }
      dim_means <- colMeans(f$ind$coord[idx_cl, 1:2, drop = FALSE])
      data.frame(
        cluster = cl,
        n_beers = length(idx_cl),
        mean_dim1 = dim_means[1],
        mean_dim2 = dim_means[2],
        mean_silhouette = mean(base_sil_mat[idx_cl, "sil_width"]),
        overall_mean_silhouette = base_sil_mean,
        top_styles = top_st,
        ari_vs_22_styles = ari_styles,
        stringsAsFactors = FALSE
      )
    }))
    save_table(cl_summary, "hcpc_cluster_summary")

    # Stability evaluation (proposal section 5):
    # (1) Baseline (n = 250, ncp = 5)
    stab_rows <- list(
      data.frame(
        scenario = sprintf("baseline_n%d_ncp%d", nrow(d$m), ncp),
        description = sprintf("Baseline HCPC (n = %d, %d MFA dims)", nrow(d$m), ncp),
        n_beers = nrow(d$m),
        ncp = ncp,
        cum_inertia_pct = f$eig[ncp, 3],
        n_clusters = length(cl_levels),
        mean_silhouette = base_sil_mean,
        ari_vs_baseline = 1.0,
        ari_sd = NA_real_,
        ari_q25 = NA_real_,
        ari_q75 = NA_real_,
        ari_vs_22_styles = ari_styles,
        stringsAsFactors = FALSE
      )
    )

    # (2) Excluding top-k influential Dim2 beers (n = 244, re-imputed & re-fit)
    keep_idx <- setdiff(seq_len(nrow(d$m)), top_k_idx)
    x_sub <- impute_mat(d$x[keep_idx, , drop = FALSE])
    y_sub <- d$y[keep_idx, , drop = FALSE]
    m_sub <- d$m[keep_idx, , drop = FALSE]
    f_sub <- fit_mfa(x_sub, y_sub, m_sub, ncp = ncp)
    set_reproducible_seed(cfg$analysis$random_seed + 201L)
    h_sub <- FactoMineR::HCPC(f_sub, graph = FALSE, nb.clust = -1)
    cl_sub <- as.integer(as.character(h_sub$data.clust$clust[match(m_sub$beer_id, rownames(h_sub$data.clust))]))
    stab_rows[[length(stab_rows) + 1L]] <- data.frame(
      scenario = sprintf("omit_top%d_n%d_ncp%d", length(top_k_idx), length(keep_idx), ncp),
      description = sprintf("Exclude %d Dim2 extreme beers (re-fit MFA + HCPC)", length(top_k_idx)),
      n_beers = length(keep_idx),
      ncp = ncp,
      cum_inertia_pct = f_sub$eig[ncp, 3],
      n_clusters = length(unique(cl_sub)),
      mean_silhouette = mean_silhouette(f_sub$ind$coord[, seq_len(ncp), drop = FALSE], cl_sub),
      ari_vs_baseline = adjusted_rand_index(base_clust[keep_idx], cl_sub),
      ari_sd = NA_real_,
      ari_q25 = NA_real_,
      ari_q75 = NA_real_,
      ari_vs_22_styles = adjusted_rand_index(cl_sub, m_sub$style),
      stringsAsFactors = FALSE
    )

    # (3) Varying number of retained MFA dimensions (ncp = 8, 10)
    extra_ncps <- setdiff(sens_ncps, ncp)
    for (idx_k in seq_along(extra_ncps)) {
      k_ncp <- extra_ncps[idx_k]
      f_k <- fit_mfa(x_imp, d$y, d$m, ncp = k_ncp)
      set_reproducible_seed(cfg$analysis$random_seed + 210L + idx_k)
      h_k <- FactoMineR::HCPC(f_k, graph = FALSE, nb.clust = -1)
      cl_k <- as.integer(as.character(h_k$data.clust$clust[match(d$m$beer_id, rownames(h_k$data.clust))]))
      stab_rows[[length(stab_rows) + 1L]] <- data.frame(
        scenario = sprintf("ncp_%d", k_ncp),
        description = sprintf("HCPC on first %d MFA dims (n = %d)", k_ncp, nrow(d$m)),
        n_beers = nrow(d$m),
        ncp = k_ncp,
        cum_inertia_pct = f_k$eig[k_ncp, 3],
        n_clusters = length(unique(cl_k)),
        mean_silhouette = mean_silhouette(f_k$ind$coord[, seq_len(k_ncp), drop = FALSE], cl_k),
        ari_vs_baseline = adjusted_rand_index(base_clust, cl_k),
        ari_sd = NA_real_,
        ari_q25 = NA_real_,
        ari_q75 = NA_real_,
        ari_vs_22_styles = adjusted_rand_index(cl_k, d$m$style),
        stringsAsFactors = FALSE
      )
    }

    # (4) Subsampling stability: B random 80% subsamples. Two designs are kept
    # apart so that the cut-tree rule and the cluster boundaries are not mixed:
    #  - fixed_space: clustering step only, on the baseline MFA coordinates
    #    (axes built from all 250 beers), with automatic K and with K fixed
    #    to the baseline number of clusters;
    #  - refit: MFA re-imputed and re-fitted on each subsample, K fixed.
    set_reproducible_seed(cfg$analysis$random_seed + 300L)
    m_size <- as.integer(round(sub_frac * nrow(d$m)))
    k_base <- length(cl_levels)
    hcpc_labels <- function(coords, ids, nb) {
      sub_df <- as.data.frame(coords)
      rownames(sub_df) <- ids
      hb <- FactoMineR::HCPC(sub_df, nb.clust = nb, graph = FALSE)
      as.integer(as.character(hb$data.clust$clust[match(ids, rownames(hb$data.clust))]))
    }
    sub_draws <- lapply(seq_len(n_sub), function(b) {
      idx_b <- sort(sample.int(nrow(d$m), m_size, replace = FALSE))
      ids_b <- d$m$beer_id[idx_b]
      xy <- base_coords[idx_b, , drop = FALSE]
      cl_auto <- hcpc_labels(xy, ids_b, -1)
      cl_fix <- hcpc_labels(xy, ids_b, k_base)
      f_b <- fit_mfa(impute_mat(d$x[idx_b, , drop = FALSE]), d$y[idx_b, , drop = FALSE],
                     d$m[idx_b, , drop = FALSE], ncp = ncp)
      xy_r <- f_b$ind$coord[, seq_len(ncp), drop = FALSE]
      cl_refit <- hcpc_labels(xy_r, ids_b, k_base)
      data.frame(
        draw = b,
        n_clusters = length(unique(cl_auto)),
        mean_silhouette = mean_silhouette(xy, cl_auto),
        ari_vs_baseline = adjusted_rand_index(base_clust[idx_b], cl_auto),
        mean_silhouette_fixed_k = mean_silhouette(xy, cl_fix),
        ari_vs_baseline_fixed_k = adjusted_rand_index(base_clust[idx_b], cl_fix),
        refit_cum_inertia_pct = f_b$eig[ncp, 3],
        mean_silhouette_refit_fixed_k = mean_silhouette(xy_r, cl_refit),
        ari_vs_baseline_refit_fixed_k = adjusted_rand_index(base_clust[idx_b], cl_refit)
      )
    })
    sub_tbl <- dplyr::bind_rows(sub_draws)
    save_table(sub_tbl, "hcpc_subsample_stability")

    sub_row <- function(scenario, description, inertia, n_cl, sil, ari) {
      data.frame(
        scenario = scenario,
        description = description,
        n_beers = m_size,
        ncp = ncp,
        cum_inertia_pct = inertia,
        n_clusters = n_cl,
        mean_silhouette = mean(sil, na.rm = TRUE),
        ari_vs_baseline = mean(ari, na.rm = TRUE),
        ari_sd = stats::sd(ari, na.rm = TRUE),
        ari_q25 = as.numeric(stats::quantile(ari, 0.25, na.rm = TRUE)),
        ari_q75 = as.numeric(stats::quantile(ari, 0.75, na.rm = TRUE)),
        ari_vs_22_styles = NA_real_,
        stringsAsFactors = FALSE
      )
    }
    pct_lab <- round(100 * sub_frac)
    stab_rows[[length(stab_rows) + 1L]] <- sub_row(
      sprintf("subsample_%dpct_%dx", pct_lab, n_sub),
      sprintf("Subsampling, clustering step only: %d%% of beers, %d draws, baseline %dD MFA space (axes from all %d beers), automatic K",
              pct_lab, n_sub, ncp, nrow(d$m)),
      f$eig[ncp, 3], stats::median(sub_tbl$n_clusters), sub_tbl$mean_silhouette, sub_tbl$ari_vs_baseline
    )
    stab_rows[[length(stab_rows) + 1L]] <- sub_row(
      sprintf("subsample_%dpct_%dx_fixed_k%d", pct_lab, n_sub, k_base),
      sprintf("Subsampling, clustering step only: baseline %dD MFA space, K fixed at %d", ncp, k_base),
      f$eig[ncp, 3], k_base, sub_tbl$mean_silhouette_fixed_k, sub_tbl$ari_vs_baseline_fixed_k
    )
    stab_rows[[length(stab_rows) + 1L]] <- sub_row(
      sprintf("subsample_%dpct_%dx_refit_mfa_k%d", pct_lab, n_sub, k_base),
      sprintf("Subsampling with MFA re-imputed and re-fitted on each subsample (%dD), K fixed at %d; inertia = median over draws",
              ncp, k_base),
      stats::median(sub_tbl$refit_cum_inertia_pct), k_base,
      sub_tbl$mean_silhouette_refit_fixed_k, sub_tbl$ari_vs_baseline_refit_fixed_k
    )

    stab_df <- dplyr::bind_rows(stab_rows)
    save_table(stab_df, "hcpc_stability")
    list(status = "HCPC computed", summary = cl_summary, stability = stab_df)
  }

  function(config_path = "config/project_config.yml") {
    cfg <- read_project_config(config_path)
    set_reproducible_seed(cfg$analysis$random_seed)
    setup_vi_font(cfg$analysis$figures$font_candidates)
    ncp <- cfg$analysis$mfa$ncp

    d <- read_blocks(cfg)
    x <- impute_mat(d$x)
    y <- d$y
    X <- standardize_mat(x)
    Y <- standardize_mat(y)
    f <- fit_mfa(x, y, d$m, ncp = ncp)

    parts <- export_fit(f, d$m, cfg)

    # Canonical baseline scaling reference and analysis dataset for Q2
    raw <- cbind(x, y)
    save_table(
      data.frame(variable = colnames(raw), mean = colMeans(raw), sd = apply(raw, 2, stats::sd), row.names = NULL),
      "mfa_baseline_scaling_reference"
    )
    write_csv_safe(
      data.frame(d$keys, raw, check.names = FALSE),
      file.path(cfg$paths$data_processed, "mfa_analysis_dataset.csv")
    )
    save_table(
      data.frame(variable = colnames(raw), block = rep(c("Chemical", "Sensory"), c(ncol(x), ncol(y)))),
      "mfa_block_map"
    )

    global <- rv_coeff(X, Y)
    global_rv2 <- rv2_value(X, Y)
    if (abs(global - f$group$RV["Chemical", "Sensory"]) > 1e-8) {
      stop("Standardized RV disagrees with FactoMineR::MFA group RV.")
    }
    save_table(data.frame(rv_global = global, rv2_global = global_rv2), "mfa_rv_global")

    # Export canonical MFA tables WITH explicit identifier columns
    eig_df <- data.frame(dimension = seq_len(nrow(f$eig)), f$eig, check.names = FALSE, row.names = NULL)
    save_table(eig_df, "mfa_eigenvalues")

    grp_df <- data.frame(group = rownames(f$group$contrib), f$group$contrib, check.names = FALSE, row.names = NULL)
    save_table(grp_df, "mfa_group_contribution")

    clean_var <- sub("^(chem|sens)__", "", rownames(f$quanti.var$contrib))
    var_block <- ifelse(startsWith(rownames(f$quanti.var$contrib), "chem__"), "Chemical", "Sensory")
    var_df <- data.frame(variable = clean_var, block = var_block, f$quanti.var$contrib, check.names = FALSE, row.names = NULL)
    save_table(var_df, "mfa_variable_contribution")

    pa_df <- data.frame(axis = rownames(f$partial.axes$coord), f$partial.axes$coord, check.names = FALSE, row.names = NULL)
    save_table(pa_df, "mfa_partial_axes_coordinates")

    ind_df <- data.frame(d$m, f$ind$coord, check.names = FALSE, row.names = NULL)
    save_table(ind_df, "mfa_individual_coordinates")

    part_df <- data.frame(
      d$m,
      block = rep(c("Chemical", "Sensory"), each = nrow(d$m)),
      rbind(parts$C, parts$S),
      check.names = FALSE,
      row.names = NULL
    )
    save_table(part_df, "mfa_partial_individuals_coordinates")

    saveRDS(f, file.path("results", q1, "fit.rds"))

    save_table(
      data.frame(
        pair = c("ethanol-alcohol", "bitterness-bitternes"),
        rho = c(
          stats::cor(X[, "ethanol..v.v."], Y[, "alcohol"], method = "spearman"),
          stats::cor(X[, "bitterness"], Y[, "bitternes"], method = "spearman")
        )
      ),
      "spearman"
    )

    rob <- robustness(d, f, cfg)
    check <- rob$table
    top_k_row <- check[check$scenario == rob$top_k_name, , drop = FALSE]
    ext99_row <- check[check$scenario == "omit_extreme_99pct_ss", , drop = FALSE]
    drop_all_row <- check[check$scenario == "drop_all_overall_barnyard", , drop = FALSE]

    # Exploratory HCPC + quantitative stability evaluation
    # No tryCatch: an HCPC failure must stop the pipeline instead of writing
    # an empty hcpc_clusters.csv and exiting with status 0.
    hcpc_res <- evaluate_hcpc(d, f, x, rob$top_k_idx, cfg)
    cluster <- hcpc_res$status
    save_table(data.frame(hcpc_done = cluster == "HCPC computed", note = cluster), "hcpc_status")

    hcpc_line <- if (!is.null(hcpc_res$stability)) {
      st <- hcpc_res$stability
      base_st <- st[1, ]
      omit_st <- st[2, ]
      sub_rows <- st[grepl("^subsample_", st$scenario), , drop = FALSE]
      sub_auto <- sub_rows[1, ]
      sub_fix <- sub_rows[grepl("_fixed_k", sub_rows$scenario), , drop = FALSE][1, ]
      sub_refit <- sub_rows[grepl("_refit_mfa_", sub_rows$scenario), , drop = FALSE][1, ]
      sprintf(
        "Exploratory HCPC (%d MFA dims, %.2f%% inertia): %d clusters, mean silhouette = %.3f, ARI vs 22 styles = %.3f; excluding %d Dim2 extremes gives %d clusters (ARI vs baseline = %.4f); 80%% subsampling mean ARI = %.3f (SD = %.3f) with automatic K in the fixed MFA space, %.3f with K fixed at %d in the fixed space, %.3f with K fixed and MFA re-fitted per subsample. See hcpc_stability.csv.",
        ncp, base_st$cum_inertia_pct, as.integer(base_st$n_clusters), base_st$mean_silhouette,
        base_st$ari_vs_22_styles, length(rob$top_k_idx), as.integer(omit_st$n_clusters),
        omit_st$ari_vs_baseline, sub_auto$ari_vs_baseline, sub_auto$ari_sd,
        sub_fix$ari_vs_baseline, as.integer(base_st$n_clusters), sub_refit$ari_vs_baseline
      )
    } else {
      paste("Exploratory clustering (Ward HCPC on first", ncp, "MFA dimensions):", cluster)
    }

    note <- c(
      "# Q1 Global MFA",
      sprintf("Beers: %d. Chemical: %d. Sensory: %d. Mean-imputed cells: %d.",
              nrow(x), ncol(x), ncol(y), sum(is.na(d$x))),
      sprintf("Global RV on standardized columns = %.6f (modified RV2 = %.6f)", global, global_rv2),
      sprintf("Inertia: Dim1 %.3f%%, Dim2 %.3f%%.", f$eig[1, 2], f$eig[2, 2]),
      sprintf("Chemical contribution: Dim1 %.2f%%, Dim2 %.2f%%.", f$group$contrib[1, 1], f$group$contrib[1, 2]),
      sprintf("Separate PCA first eigenvalues inside MFA$separate.analyses: Chemical = %.4f, Sensory = %.4f.",
              f$separate.analyses$Chemical$eig[1, 1], f$separate.analyses$Sensory$eig[1, 1]),
      sprintf("The %d largest contributors account for %.2f%% of Dim2.",
              cfg$analysis$mfa$sensitivity_top_dim2_n,
              sum(head(sort(f$ind$contrib[, 2], decreasing = TRUE), cfg$analysis$mfa$sensitivity_top_dim2_n))),
      sprintf("After excluding those %d beers (n = %d), RV = %.4f (RV2 = %.4f) and the new Dim2 chemical share is %.2f%%.",
              cfg$analysis$mfa$sensitivity_top_dim2_n,
              top_k_row$n, top_k_row$rv_global, top_k_row$rv2_global, top_k_row$chem2_pct),
      sprintf("After excluding only the >99%% single-variable SS extremes (%s, n = %d), RV = %.4f (RV2 = %.4f).",
              ext99_row$excluded_beers, ext99_row$n, ext99_row$rv_global, ext99_row$rv2_global),
      sprintf("After dropping sensory *_all + overall + barnyard (n_sens = %d), RV = %.4f (RV2 = %.4f).",
              drop_all_row$n_sens, drop_all_row$rv_global, drop_all_row$rv2_global),
      "Dim2 is sensitive to influential beers. Axes can rotate. See q1_sensitivity.csv and q1_sensitivity_axis_congruence.csv.",
      "Partial plots use short beer codes (#beer). See mfa_partial_individuals_dim1_dim2.png.",
      hcpc_line
    )
    writeLines(note, file.path(tbl_dir, "q1_summary.md"))
    message(paste(note[2:4], collapse = "\n"))
    message("Q1 complete. See results/mfa.")
    invisible(f)
  }
})
