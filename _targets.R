# Load packages required to define the pipeline:
library(targets)

# Set target options:
tar_option_set(
  packages = c(
    
  ),
  workspace_on_error = TRUE,
  # this is the default, set to "none" if you don't want anything saved
  storage = 'worker',
  format = 'qs' # This format is more compressed than the default `rds`
)

# Phase target makefiles:
source("01_basin_match.R")
source("02_data_match.R")
source("03_metric.R")
source("04_trends.R")
source("05_joint_metrics.R")
source("06_te.R")
source("07_summarize.R")
