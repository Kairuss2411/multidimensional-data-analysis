if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::init(bare = TRUE)
renv::install(c(
  "FactoMineR",
  "car",
  "cluster",
  "dplyr",
  "effectsize",
  "ggplot2",
  "ggrepel",
  "readr",
  "readxl",
  "scales",
  "showtext",
  "sysfonts",
  "tibble",
  "tidyr",
  "yaml"
))
renv::snapshot()
