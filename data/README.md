# Data Summary
## Data Handling

XLSX files from Jean are cloned into the MTP_CoreSites git repo and converted to CSV files. The following modifications were made to the CSVs prior to building the dataframes in R.

## Data Anomalies

### Vegetation data (`veg_ptCov_2017-2021.csv`)

#### Alex Fraser (AF) pre-logging measurements
All pre-log measurements at AF in 2016 were done in 3.99m plots before NFI was standardized. In 2018 crew went back to resample the trees in full radius NFI plots. Where updated data exists, it is taken to replace the 2016 measurements. For the herbs/shrubs/bryoids, the 2016 is used.

#### Redfish (RF) canopy
Canopy = A layer in the `EC_id`.

Some of the years were entered incorrectly, and some measurement sequence numbers are entered as 0 (pre log) where they should be 1 (post log). Dates are not used in the analysis so they remain unchanged but measurement sequence numbers were updated in the assembly script. See `duplicate_measurements_data_JR.xlsx` for more information regarding the year mixups.