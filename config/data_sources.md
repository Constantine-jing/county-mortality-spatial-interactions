# Data sources

Download each file by hand, keep its name and put it in the folder shown. Git ignores `data/`. `Rscript --vanilla run.R preflight` checks the names and the required columns.

```
data/raw/
  wonder/Multiple Cause of Death_2018-2024_Single Race.xls
  cdc_dispensing/2023County Opioid Dispensing Rates.csv
  acs/ACSST5Y2023.S1701-Data.csv
  acs/ACSST5Y2023.S2701-Data.csv
  acs/ACSST5Y2023.S0101-Data.csv
  census_centroids/CenPop2020_Mean_CO.txt
  boundaries/cb_2023_us_county_500k.shp      (with its .dbf, .prj and .shx files; maps only)
```

Keep county codes as text. They start with a zero in several states.

## Mortality: CDC WONDER

Multiple Cause of Death, 2018-2024, Single Race, 2026 release: <https://wonder.cdc.gov/mcd-icd10-expanded.html>. We queried it on 6 July 2026. You must accept the data use restrictions first. They forbid, among other things, publishing counts below 10 and trying to identify individuals.

| Setting | Value |
|---|---|
| Group results by | County (of residence) |
| Year | 2019, 2020, 2021, 2022, 2023, pooled |
| Multiple cause of death (MCD - ICD-10 codes) | X40-X44, X60-X64, X85, Y10-Y14 |
| Underlying cause of death | all (no restriction) |
| Age, sex, race, Hispanic origin, place of death | all |
| Measures | deaths, population, crude rate per 100,000 with 95% confidence interval and standard error |
| Show totals / zero values / suppressed values | yes / no / yes |
| Export results | yes; a tab-delimited file with the extension `.xls` |

The export has 3,032 county rows. A count of 1 to 9 appears as "Suppressed". The 8 former counties of Connecticut have no rate, because population estimates moved to planning regions in 2022. Counties without any death do not appear at all. The scripts never treat a suppressed or absent county as a zero.

## Opioid dispensing: CDC

U.S. Opioid Dispensing Rate Maps, county data, the file offered for 2023: <https://www.cdc.gov/overdose-prevention/data-research/facts-stats/opioid-dispensing-rate-maps.html>. Downloaded on 6 July 2026. It holds prescriptions per 100 persons for 2019 to 2023. Used columns: `YEAR`, `STATE_COUNTY_FIP_U`, `opioid_dispensing_rate`. The covariate is the log of the mean over the available years.

## Poverty, uninsurance, age: American Community Survey

2019-2023 five-year estimates, all counties: <https://data.census.gov>. Downloaded on 7 July 2026 as CSV files with the codes in the first row and the labels in the second.

| Table | Column | Covariate |
|---|---|---|
| S1701 | `S1701_C03_001E` | percentage below the poverty level |
| S2701 | `S2701_C05_001E` | percentage without health insurance |
| S0101 | `S0101_C02_030E` | percentage aged 65 or older |

The matching columns ending in `M` hold the 90% margins of error.

## Locations: 2020 census

Population-weighted county centroids, national file `CenPop2020_Mean_CO.txt`: <https://www.census.gov/geographies/reference-files/time-series/geo/centers-population.html>. Used columns: `STATEFP`, `COUNTYFP`, `LATITUDE`, `LONGITUDE`.

## Boundaries, for maps only

2023 cartographic boundary file, counties, 1:500,000, from the [US Census Bureau](https://www.census.gov/geographies/mapping-files/time-series/geo/cartographic-boundary.html): `cb_2023_us_county_500k.zip`. Unzip it into `data/raw/boundaries/`.

## Resulting samples

| Sample | Counties | Supported grid points |
|---|---|---|
| Pilot: KY, OH, TN, VA, WV | 468 | 245 |
| Expansion: the pilot and AL, FL, GA, MS, NC, OK, SC, TX | 1,124 | 299 |
| National: conterminous United States | 2,332 | 224 for poverty and uninsurance, 207 for dispensing and poverty |

`scripts/01_county_samples.R` stops if a sample has another size, and prints every exclusion. From the 3,032 national rows it removes 678 without a published rate, 3 without a matching code, 16 in Alaska and Hawaii, and 3 without a positive dispensing rate.
