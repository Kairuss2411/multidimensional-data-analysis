suppressPackageStartupMessages({
  library(yaml)
})

read_project_config <- function(config_path = "config/project_config.yml") {
  yaml::read_yaml(config_path)
}
