# Targets workflow for Snow & Climate to Streamflow Analysis

- 01_basin_match: integrate and evaluate hydrobasins, gages II and canadian national hydrometric network 
- 02_data_ingest: gather data from Snotel, Daymet, and streamflow, QA/QC and validation of daymet // snotel data 
- 03_metrics:     calculate snow, climate and streamflow metrics, validation of daymet to snotel metrics 
- 04_trends:      trend analysis through time (annual scale)   
- 05_joint_metrics: calculate trends and metrics across snow-flow etc 
- 06_te transfer: entropy analysis 
- 07_summarize:   summary visuals and tables for evaluation of workflow & analysis 

## Building the pipeline

Before building you will need to:

1. Install `targets` with `install.packages('targets')`.
1. Go to `_targets.R` and make sure you have all of the packages listed at the top that are used by the pipeline steps.
1. Authenticate to Google drive with `googledrive::drive_auth()` so that the pipeline targets can download any pre-processed data used as inputs.

To build, run the following:

```r
library(targets)
tar_make()
```
