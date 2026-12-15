# Font family registered with showtext by setup_vi_font().
VI_FONT <- "vi_font"

# Register the first installed family from config analysis.figures.font_candidates.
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

# Save PNG + PDF with showtext active only for these two devices, so other
# members' figures in the same R session are not affected.
save_vi_fig <- function(out_dir, name, p, width, height, dpi = 300) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  showtext::showtext_auto(TRUE)
  on.exit({
    showtext::showtext_opts(dpi = 96)
    showtext::showtext_auto(FALSE)
  }, add = TRUE)
  showtext::showtext_opts(dpi = dpi)
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".png")), p, width = width, height = height, dpi = dpi)
  showtext::showtext_opts(dpi = 72)
  ggplot2::ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = width, height = height)
}
