suppressPackageStartupMessages({
  library(readxl)
})

read_sheet <- function(workbook_path, sheet_name) {
  readxl::read_excel(workbook_path, sheet = sheet_name, na = c("", "NA"))
}

write_csv_safe <- function(df, out_path) {
  out_dir <- dirname(out_path)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(df, out_path, row.names = FALSE, na = "")
}
