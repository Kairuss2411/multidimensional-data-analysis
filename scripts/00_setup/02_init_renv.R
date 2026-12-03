if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
renv::init(bare = TRUE)
renv::install(c("FactoMineR", "factoextra", "readxl", "stats", "dplyr", "readr", "ggplot2", "yaml"))
renv::snapshot()
