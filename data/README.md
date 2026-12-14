# Input data

The analysis combines two kinds of input:

1. **Derived data distributed with this repository** (`data/core/`): the BRI location list and the composite estimates constructed for this study, which are not available from GBD.
2. **GBD 2023 estimates** (`data/gbd/`, not distributed): these must be downloaded by the user from the [GBD Results Tool](https://vizhub.healthdata.org/gbd-results/) and, for SDI, from the [Global Health Data Exchange (GHDx)](https://ghdx.healthdata.org/). They are subject to the IHME Free-of-Charge Non-commercial User Agreement.

`python run.py` reads both, checks them, and writes the prepared analysis files to `<output-dir>/prepared/`.

## Distributed files (`data/core/`)

| File | Content | Key |
|---|---|---|
| `bri_locations.csv` | The 151 GBD locations analysed as BRI participants: GBD `location_id` and name, region used for regional aggregation (Africa, Asia, Europe, North America, South America, Oceania), and, where listed, the country name, MoU year and note in the Green Finance & Development Center (GFDC) tracker. Taiwan (province of China) is estimated separately by GBD and is counted as part of China. | `location_id` |
| `gfdc_bri_list.csv` | Countries listed by GFDC as having signed a BRI memorandum of understanding, with MoU year where given (source: https://greenfdc.org/countries-of-the-belt-and-road-initiative-bri/, data as of May 2025). Used for the country-set sensitivity analyses. | `gfdc_country` |
| `cause_hierarchy.csv` | Composite (Level 1, `cause_id` 9999) = sum of five GBD Level 2 communicable disease groups (344, 955, 956, 957, 961) and their 40 Level 3 causes, with parent IDs. COVID-19 (1048) is a child of respiratory infections and tuberculosis (956), as in GBD 2023. | `cause_id` |
| `composite_regional_aggregates.parquet` | Derived estimates for the BRI aggregate (`location_id` 9999) and six BRI regions (9991-9996) for Level 1, 2 and 3 causes, and the Level 1 composite for Global (1). Both sexes; 18 age groups (<5, 5-9, ..., 80-84, 85+), all ages and age-standardised; deaths, DALYs, prevalence, incidence; number and rate per 100 000; 1990-2023; columns `val`, `lower`, `upper` (95% uncertainty interval). | location, cause, measure, metric, age, year |
| `composite_country_L1.parquet` | Level 1 composite for 204 countries and territories and Global: both sexes, all ages and age-standardised, same measures, metrics and years. | location, measure, metric, age, year |

Composite construction: counts of deaths, DALYs and incident episodes are the sum of the five Level 2 estimates; composite prevalence combines the five Level 2 prevalences as 1 − ∏(1 − P) within each age group, assuming independent co-occurrence. Regional and BRI counts are sums over countries, with populations summed once per age group. Age-standardised rates use the GBD world standard population collapsed to 18 age groups. Uncertainty intervals were obtained by Monte Carlo propagation of the published GBD intervals assuming independence across causes, countries and years (no GBD posterior draws were used); see the paper for details and limitations.

## GBD downloads (`data/gbd/`)

Download from https://vizhub.healthdata.org/gbd-results/ (GBD 2023) with **both ID and name columns** included (the default CSV export). Place the CSV or ZIP files, in any number of parts and with any file names, in `data/gbd/`.

| Download | GBD Estimate / Measure | Metric | Cause | Location | Age | Sex | Year |
|---|---|---|---|---|---|---|---|
| A. Global, age-specific | Cause of death or injury; Deaths, DALYs, Prevalence, Incidence | Number, Rate | The 45 Level 2 and Level 3 causes in `core/cause_hierarchy.csv` | Global | <5 years, 5-9, ..., 80-84, 85+ years, All ages, Age-standardized | Both | 1990-2023 (every year) |
| B. Countries | as above | Number, Rate | as above | All 204 countries and territories (and Global) | All ages, Age-standardized | Both | 1990-2023 |
| C. SDI | GBD 2023 Socio-demographic Index (SDI) 1950-2023 from GHDx | - | - | All | - | - | - |

Required columns for A and B: `measure_id, measure_name, location_id, location_name, sex_id, sex_name, age_id, age_name, cause_id, cause_name, metric_id, metric_name, year, val, upper, lower`. Download B is large; split it by location or cause as the Results Tool requires. Rows for other sexes, measures, metrics, causes or years are ignored, and duplicate rows across files are dropped if their values agree.

The SDI file must contain `location_id`, a year column (`year` or `year_id`) and an SDI column (`sdi` or `mean_value`). If the GHDx release does not include `location_id`, add it from the GBD location hierarchy before use.

## Additional R1 inputs

All paths below are relative to the data directory supplied to run.py. Use the same GBD 2023 release, location IDs and calendar years throughout. Keep additional exports in the indicated subdirectories to avoid mixing them with the original A and B exports.

### Included in the repository

- `core/nonbri_locations.csv` identifies the 53 locations outside the fixed 151-location set.
- `core/bri_age_sex_2023.csv` holds the derived sex-specific BRI composite for Figure 3, with 18 age groups, four outcomes and both male and female series.
- `core/mfa_bri_documents.csv` is the curated source list used in Appendix 18b. A missing record does not establish that an agreement was never signed.
- `core/gather.csv` lists the reporting checklist. Identifier 9999 in the cause hierarchy is study-defined.
- `derived/` contains archived results for Tables 20k, 22a–b, 24b, 26d–e and 28a. The full analysis computes these results independently. The example and verification commands use the archives.
- For annual location-level composite estimates, filter `core/composite_country_L1.parquet` by location_id, year, measure_id and metric_id. Age ID 22 denotes all ages and 27 denotes age-standardised. Exclude Global (1) when analysing the 204 locations.

### Direct comparison inputs

Place uncompressed CSV files in `gbd/nonbri/`. Files may be split into arbitrary batches. Include exactly one record per combination below. Required fields are measure_id, year, location_id, age_id, cause_id, metric_id, sex_id, val, lower and upper.

| Dimension | IDs |
|---|---|
| Locations | All IDs in core/nonbri_locations.csv |
| Years | 1990–2023 inclusive |
| Sex | 3 (both sexes) |
| Measures | 6 incidence, 5 prevalence, 1 deaths, 2 DALYs |
| Causes | 344, 955, 956, 957, 961 |
| Ages | 1, 6–20 inclusive, 30 and 160 (85+) |
| Metrics | 1 number and 3 rate per 100,000 |

The expected grid contains 1,297,440 records. Population is inferred from paired counts and positive rates, with agreement checked across diseases and measures. The age validation compares sums with 36,040 all-age records from download B. Country totals and regional sums use the same ordering of age groups and the same standard weights.

### External validation inputs

Use cause 344, both sexes, all years 1990–2023, all four measures and the same numeric result columns as above. Retain full precision.

| File | Contents |
|---|---|
| gbd/locations.csv | GBD location hierarchy with location_id and location_name for 204 locations. Names must match the African Union membership mapping in analysis_06_validation.py. |
| gbd/validation/countries.csv | All 204 locations, age IDs 1, 6–20, 30, 31, 32, 235 and 22, with metrics 1 and 3. The oldest three groups are combined into 85+. |
| gbd/validation/African Union.csv | African Union and its five regions (44587, 254, 94365, 261, 248, 263). Include all-age counts (22, 1) and age-standardised rates (27, 3). |

For the country file only, a parquet alternative is accepted as `gbd/validation/344_Neglected_tropical_diseases_and_malaria.parquet` with columns measure, location, sex, age, metric, year, val, lower and upper. The CSV takes precedence. Keep the regional file in CSV format.

### Optional maps

Supply `gbd/map_polygons.csv.gz` with location_id, region, group, order, long and lat. Each group identifies a polygon. Order specifies vertex sequence and coordinates are in degrees. Use GBD location IDs with one distinct group per polygon. The plotting code includes adjustments for the original layer's Trinidad and Tobago and Taiwan polygons. Without a polygon file the analysis skips Figure 2 and supplementary figures 2–4. Table S1 still supplies the underlying country rates.

The preparation scripts assume derived core files are available. The initial simulations that produced the archived BRI composite inputs are outside this workflow. Source exports and third-party map geometry are excluded from version control.
