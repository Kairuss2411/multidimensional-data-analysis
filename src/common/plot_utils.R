VI_FONT <- "vi_font"

# Nạp font hệ thống qua showtext để xuất PNG/PDF không bị lỗi dấu tiếng Việt
setup_vi_font <- function(candidates) {
  files <- sysfonts::font_files()
  for (fam in candidates) {
    f <- files[files$family == fam, , drop = FALSE]
    regular <- f[f$face == "Regular", , drop = FALSE]
    if (nrow(regular) == 0) next
    bold <- f[f$face == "Bold", , drop = FALSE]
    path <- function(r) file.path(r$path[1], r$file[1])
    sysfonts::font_add(VI_FONT, regular = path(regular), bold = if (nrow(bold) > 0) path(bold) else path(regular))
    return(invisible(fam))
  }
  stop("None of the fonts in analysis.figures.font_candidates is installed: ", paste(candidates, collapse = ", "))
}

save_vi_fig <- function(out_dir, name, p, width, height, dpi = 300) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  showtext::showtext_auto(TRUE)
  on.exit({
    showtext::showtext_opts(dpi = 96)
    showtext::showtext_auto(FALSE)
  }, add = TRUE)
  showtext::showtext_opts(dpi = dpi)
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".png")), p, width = width, height = height, dpi = dpi)
  # Reset dpi về 72 khi xuất PDF để cỡ chữ khớp với bản PNG
  showtext::showtext_opts(dpi = 72)
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = width, height = height)
}
