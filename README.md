# Infectious disease burden in Belt and Road countries, 1990–2023

Analysis code and selected derived data for *Infectious Disease Burden and Uneven Progress Towards SDG 3.3 Across Belt and Road Countries, 1990–2023*.

## How we defined the 157 countries

The [Belt and Road Portal country directory](https://www.yidaiyilu.gov.cn/country) listed **156 countries** across six regions on 25 December 2026. We included all 156 and added **China** as the initiating country. This gives **157 countries** in the study.

[View the full 157-country list](data/core/bri_locations.csv) · [Download CSV](https://raw.githubusercontent.com/jamesjin63/BRI_GBD2023/main/data/core/bri_locations.csv) · [View the 46 comparison locations](data/core/nonbri_locations.csv)

| Region | Portal listings | Study countries |
|---|---:|---:|
| Asia | 41 | 42 |
| Africa | 52 | 52 |
| Europe | 27 | 27 |
| North America | 13 | 13 |
| South America | 11 | 11 |
| Oceania | 12 | 12 |
| **Total** | **156** | **157** |

To reproduce the count, select each region in the directory and match the Chinese names to `name_cn` in the CSV. Each country has one GBD location ID. The `role` column distinguishes portal listings from the initiator. The directory can change over time, so the archived CSV defines the sample for every year from 1990 through 2023.

This grouping describes historical disease burden. It does not indicate participation in a particular year or estimate the effect of joining. We use the [GFDC tracker](https://greenfdc.org/countries-of-the-belt-and-road-initiative-bri/) for cross-checks and [sensitivity analyses](data/derived/SuppTable28a_Country_set_sensitivity.csv). We estimate rates for the 46 comparison locations directly from age-specific observations. The combined rates use counts and populations from both groups across 18 age groups.

## Check the archived results

From the repository root, Python 3.10 can check the location sets, annual totals, interval ordering, endpoint changes, rate ratios, reversals and projected changes without installing packages or downloading data.

```bash
python verify.py
```

The archived series in [Supplementary Table 22b](data/derived/SuppTable22b_BRI_nonBRI_series.csv) contains four outcomes for every year from 1990 to 2023. These are the expected results.

| Age-standardised rate | Change in BRI locations | BRI / non-BRI in 2023 |
|---|---:|---:|
| Incidence | +25.26% | 1.01 |
| Prevalence | −23.32% | 1.26 |
| Mortality | −51.57% | 1.53 |
| DALYs | −56.00% | 1.83 |

## Refit trends and draw Figure 1

Use Python 3.10 and a virtual environment. This example uses only the archived data. It refits 12 joinpoint models, checks their AAPCs and conditional 95% confidence intervals against Table 22a, and draws the four panels of Figure 1.

```bash
python -m pip install -r requirements.txt
python run.py --example --output-dir example_results
```

The example writes trend estimates under `tables/`, PDF and PNG plots under `figures/` and source data under `source_data/`. It does not reconstruct the annual estimates from individual countries.

## Run the analysis with GBD inputs

Follow the [input specifications](data/README.md) before running this workflow. Use a fresh output directory. Keep the source files separate from generated results.

```bash
python run.py --data-dir data --output-dir results
python verify.py --results results
```

Use `--skip-prepare` only when the same output directory already contains the three prepared files for the same input release. The non-BRI inputs and regional validation files are still required. The final check compares seven tables with their archived values. Different releases of the source estimates can change the results.

| Stage | Scripts in src | Principal outputs |
|---|---|---|
| Preparation | prepare_data.py | Regional and country parquet files and SDI series |
| Trends, countries, projections | analysis_01 through analysis_03 | Joinpoints, period APCs, exclusions, SDI, ASIR scenarios and back-tests |
| Intervals and rankings | analysis_04 and analysis_05 | Cause-level interval checks, separate L2 and L3 rankings and three-period heatmap data |
| Direct comparison | nonbri46.py, simulate46.py, check46.py, location46.py, update46.py | Direct annual estimates, simulation, age holdout, country table, final Table 1 estimates |
| Additional analyses | analysis_06_validation.py | Global and regional validation, interval calibration, six alternative location sets, COVID-19 checks, alternative incidence measures |
| Tables and figures | tables.py, figures.py | Table 1a–d, 52 supplementary tables and workbook, up to seven figures and 19 supplementary figures with source data |

Read the final tables from `results/tables/Table1[a-d]*.csv` and `results/supplementary_tables/SupplementaryTables_All.xlsx`. The workbook has an index and sheets named S1 through S31 with subletters where needed. `Table1_base.csv` is an intermediate file. `tables/validation46/direct_vs_prior.csv` retains the earlier subtraction approach only for comparison. The QC report is `results/qc/qc_analysis.csv`.

## Interpretation and limits

- Incidence counts episodes. Multiple episodes per person-year can produce rates above 100,000. The additive outcomes sum five Level 2 groups. Composite prevalence combines probabilities within each age stratum under an independence assumption. DALYs are summed directly.
- Joinpoints are chosen by BIC on a grid of integer years with at most three breaks. The historical 2013 boundary is used separately for period summaries. SDI quintiles use all 203 locations in 2023, excluding the Global row.
- The primary non-BRI simulation uses 1,000 draws. Endpoint analyses include 5,000 draws and correlated errors. Marginal uncertainty intervals do not identify the joint posterior. Calibration and holdout tests assess assumptions about dependence. African Union reconstruction covers only neglected tropical diseases and malaria.
- The 1990–2023 and 2014–2023 extrapolations are conditional scenarios. Figure 7 applies relative reductions to age-standardised rates. Table 26d distinguishes HIV counts from rates per uninfected population. Tuberculosis excludes HIV-associated cases and the malaria denominator is total population. The comparisons cannot establish formal SDG attainment. See Table 26e for undercoverage in the recent HIV models.
- The workflow starts with the derived composite inputs in `data/core/`. It does not regenerate the original upstream BRI simulations or obtain GBD posterior draws. Published summaries are provided separately from user-supplied GBD extracts. Map figures require an additional polygon file.

## Attribution

Please cite the study and the Institute for Health Metrics and Evaluation, GBD 2023, [GBD Results Tool](https://vizhub.healthdata.org/gbd-results/). The [MIT License](LICENSE) covers the analysis code. Source data and derived estimates remain subject to the applicable provider terms.
