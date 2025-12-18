
# Source the function files used by targets in this recipe file
source('03_metrics/src/process_signatures_from_parquet.R')

p3 <- list(
  
  ##### Extract streamflow signatures #####
  
  ###### Download preprocessed data from Google Drive ######
  
  tar_target(p3_streamflow_data_parquet, {
    out_file <- '03_metrics/tmp/streamflow_data.parquet'
    drive_download('20_Preprocessed/combined_streamflow_data.parquet',
                   path = out_file)
    return(out_file)
  }, format = 'file'),
  
  tar_target(p3_watershed_metadata_csv, {
    out_file <- '03_metrics/tmp/watershed_metadata.csv'
    drive_download('20_Preprocessed/combined_watershed_metadata.csv',
                   path = out_file)
    return(out_file)
  }, format = 'file'),
  
  ###### Process streamflow signatures ######
  
  # TODO: Enhancement ideas below!
  #   This one target took about 21 hours to build on Lindsay's machine.
  #   1. This currently saves a file AND returns an object. Should only do one thing
  #   2. This function is a wrapper for everything - and is doing a little too 
  #   much for a single target. Should split apart.
  tar_target(p3_streamflow_signatures_csv,
             process_signatures_from_parquet(
               parquet_file_path = p3_streamflow_data_parquet,
               metadata_file_path = p3_watershed_metadata_csv,
               output_file = '03_metrics/out/streamflowSignature_summaryData.csv',
               min_Q_value_and_days = c(0.0001, 30), # what is the minimum number of day that must exceed some minimum q (in mm) per WY in order to include a WY for analysis?
               min_num_years = 20, # what is the minimum number of "good" WYs in order to include a watershed for analysis?
               min_frac_good_data = 0.95), # what % of days in a WY must non-NA in order to include a WY for analysis?
             format = 'file')
  
  ##### Snotel metrics #####
  
  ##### Climate metrics #####

  ##### Validation - across snow metrics from daymet/snotel #####
  
)
