# Generate baocao/Outro/phu-luc-a.tex directly from descriptive_by_block.csv
# including Min and Max columns so calibrated negative values and extreme maxima
# are fully transparent and guaranteed to match the pipeline CSV.

suppressPackageStartupMessages({
  library(readr)
})

generate_appendix_a <- function(
    in_csv = "results/preprocessing_eda/tables/descriptive_by_block.csv",
    out_tex = "baocao/Outro/phu-luc-a.tex") {
  df <- readr::read_csv(in_csv, show_col_types = FALSE)

  fmt_num <- function(x) {
    vapply(x, function(val) {
      if (is.na(val)) return("--")
      if (abs(val) >= 1000) {
        s <- formatC(val, digits = 1, format = "f", decimal.mark = ",", big.mark = ".")
      } else if (abs(val) >= 100) {
        s <- formatC(val, digits = 2, format = "f", decimal.mark = ",")
      } else {
        s <- formatC(val, digits = 3, format = "f", decimal.mark = ",")
      }
      sub("^-", "$-$", s)
    }, character(1))
  }

  esc_var <- function(v) {
    v <- gsub("_", "\\_", v, fixed = TRUE)
    v <- gsub("X2\\.methyltetrahydrofuran\\.", "X2.\\\\allowbreak methyltetrahydrofuran.\\\\allowbreak ", v)
    v <- gsub("X2\\.ethyl\\.3\\.methylpyrazine", "X2.ethyl.3.\\\\allowbreak methylpyrazine", v)
    v
  }

  emit_block <- function(sub_df, sec_prefix, block_vi, chunks, is_chemical = FALSE) {
    lines <- c(
      sprintf("\\subsection*{%s %s (%d biến)}", sec_prefix, block_vi, nrow(sub_df)),
      ""
    )
    note_txt <- if (is_chemical) {
      "{\\small\\itshape\\raggedright NA: số ô thiếu; Q1, Q2 và Q3 là phân vị 25\\%, 50\\% và 75\\%. Hai biến \\nolinkurl{betaglucan.mg.L.} (Min $= -2{,}000$) và \\nolinkurl{unfermentables} (Min $= -16{,}755$) chứa giá trị hiệu chuẩn âm từ tệp nguồn (xem Mục~3.4 và \\nolinkurl{data/metadata/chemical_negative_values.csv}).\\par}"
    } else {
      "{\\small\\itshape\\raggedright NA: số ô thiếu; Q1, Q2 và Q3 lần lượt là phân vị 25\\%, 50\\% và 75\\%. Điểm cảm quan được chuẩn hóa từ hội đồng nếm nên giá trị âm là bình thường.\\par}"
    }
    for (ci in seq_along(chunks)) {
      ch <- chunks[[ci]]
      i1 <- ch[1]
      i2 <- min(ch[2], nrow(sub_df))
      part <- sub_df[i1:i2, , drop = FALSE]
      lines <- c(
        lines,
        sprintf("\\subsubsection*{%s.%d %s, biến %d--%d}", sec_prefix, ci, block_vi, i1, i2),
        "",
        sprintf("Thống kê từ bảng %s trước khi điền thiếu (gồm cả giá trị Min và Max). Trung bình, độ lệch chuẩn mẫu và phân vị được tính trên các giá trị hiện diện ở mỗi cột. Tên trường giữ theo CSV để tra cứu.", tolower(block_vi)),
        "",
        "\\begingroup\\scriptsize\\setlength{\\tabcolsep}{2.0pt}\\renewcommand{\\arraystretch}{1.15}",
        "\\begin{longtable}{@{}>{\\raggedleft\\arraybackslash}p{0.044\\linewidth}>{\\raggedright\\arraybackslash}p{0.218\\linewidth}>{\\raggedleft\\arraybackslash}p{0.036\\linewidth}>{\\raggedleft\\arraybackslash}p{0.085\\linewidth}>{\\raggedleft\\arraybackslash}p{0.085\\linewidth}>{\\raggedleft\\arraybackslash}p{0.088\\linewidth}>{\\raggedleft\\arraybackslash}p{0.085\\linewidth}>{\\raggedleft\\arraybackslash}p{0.085\\linewidth}>{\\raggedleft\\arraybackslash}p{0.085\\linewidth}>{\\raggedleft\\arraybackslash}p{0.090\\linewidth}@{}}",
        "\\rowcolor{ReportBlue} \\color{white}\\bfseries STT & \\color{white}\\bfseries Tên trường & \\color{white}\\bfseries NA & \\color{white}\\bfseries TB & \\color{white}\\bfseries SD & \\color{white}\\bfseries Min & \\color{white}\\bfseries Q1 & \\color{white}\\bfseries Q2 & \\color{white}\\bfseries Q3 & \\color{white}\\bfseries Max \\\\",
        "\\endfirsthead",
        "\\rowcolor{ReportBlue} \\color{white}\\bfseries STT & \\color{white}\\bfseries Tên trường & \\color{white}\\bfseries NA & \\color{white}\\bfseries TB & \\color{white}\\bfseries SD & \\color{white}\\bfseries Min & \\color{white}\\bfseries Q1 & \\color{white}\\bfseries Q2 & \\color{white}\\bfseries Q3 & \\color{white}\\bfseries Max \\\\",
        "\\endhead"
      )
      for (k in seq_len(nrow(part))) {
        idx <- i1 + k - 1L
        r <- part[k, , drop = FALSE]
        lines <- c(
          lines,
          sprintf(
            "%d & %s & %d & %s & %s & %s & %s & %s & %s & %s \\\\",
            idx, esc_var(r$variable), as.integer(r$missing_n),
            fmt_num(r$mean), fmt_num(r$sd), fmt_num(r$min),
            fmt_num(r$p25), fmt_num(r$median), fmt_num(r$p75), fmt_num(r$max)
          )
        )
      }
      lines <- c(
        lines,
        "\\end{longtable}",
        "\\par\\endgroup",
        "",
        note_txt,
        ""
      )
    }
    lines
  }

  chem <- df[df$block == "chemical", , drop = FALSE]
  sens <- df[df$block == "sensory", , drop = FALSE]

  out <- c(
    "\\section*{Phụ lục A. Thống kê toàn bộ biến}\\addcontentsline{toc}{section}{Phụ lục A. Thống kê toàn bộ biến}",
    "",
    "% Tệp này được sinh tự động từ results/preprocessing_eda/tables/descriptive_by_block.csv qua scripts/99_pipeline/generate_appendix_a.R.",
    "",
    emit_block(chem, "A.1", "Khối hóa học", list(c(1, 24), c(25, 48), c(49, 70)), is_chemical = TRUE),
    emit_block(sens, "A.2", "Khối cảm quan", list(c(1, 25), c(26, 50)), is_chemical = FALSE)
  )

  writeLines(enc2utf8(out), out_tex, useBytes = TRUE)
  message(sprintf("Generated %s (%d chemical + %d sensory variables).", out_tex, nrow(chem), nrow(sens)))
  invisible(out_tex)
}

if (sys.nframe() == 0L) {
  generate_appendix_a()
}
