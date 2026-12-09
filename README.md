# Infectious disease burden in Belt and Road Initiative countries, 1990-2023 (GBD 2023)

Analysis code and derived data for *Infectious Disease Burden and Uneven Progress Towards SDG 3.3 Across Belt and Road Countries, 1990-2023*.

## Purpose

This research describes the burden of communicable diseases in the countries participating in the Belt and Road Initiative from 1990 to 2023, compares it with non-BRI locations, examines regional, national and sociodemographic differences, and assesses how far incidence of HIV/AIDS, tuberculosis and malaria is from the 2030 targets related to SDG 3.3 if past trends continue.

## Study

The study aggregates Global Burden of Disease (GBD) 2023 estimates for five Level 2 communicable disease groups across 151 GBD locations participating in the Belt and Road Initiative (BRI), six BRI regions and non-BRI locations, and analyses:

- joinpoint average annual percentage changes (AAPCs) of age-standardised incidence, prevalence, mortality and DALY rates, and comparison of BRI with non-BRI and global estimates on a common age standard;
- country-level period-specific APCs, country-by-country changes in trend direction and empirically identified joinpoints, including analyses excluding COVID-19 and upper respiratory infections;
- associations with the Socio-demographic Index (SDI);
- illustrative 2030 incidence trajectories for HIV/AIDS, tuberculosis and malaria against disease-specific targets, with back-testing;
- uncertainty-interval checks, separate Level 2 / Level 3 rankings, Table 1 and Figures 4, 5 and 7.

## Data

Derived data constructed for this study (BRI location list, cause hierarchy and composite estimates for the BRI aggregate, BRI regions and countries) are provided in `data/core/`.

GBD 2023 estimates that can be downloaded directly are **not** included. Download them from the GBD Results Tool, https://vizhub.healthdata.org/gbd-results/, and the SDI from GHDx, and place the files in `data/gbd/`. The exact download settings are listed in [`data/README.md`](data/README.md).

## Requirements

Python 3.10 with the packages in `requirements.txt`:

```bash
pip install -r requirements.txt
```

## Usage

```bash
python run.py
```

Options: `--data-dir` (default `data/`), `--output-dir` (default `results/`) and `--skip-prepare` to reuse previously prepared data. A full run takes a few minutes.

| Step | Script | Main outputs (`results/tables`, `results/figures`) |
|---|---|---|
| Data preparation | `src/prepare_data.py` | `results/prepared/` |
| Trends and comparators | `src/analysis_01_trends.py` | `01_joinpoint_AAPC_L1L2_8regions.csv`, `01_BRI_vs_nonBRI_*.csv`, `01_validation_*.csv`, `01_prevalence_combination_bounds.csv`, `01_ASIR_excl_URI_COVID_*.csv` |
| Country-level analyses | `src/analysis_02_country.py` | `02_country_period_APC_ASIR.csv`, `02_reversal_crosstab.csv`, `02_BRI_joinpoints_ASIR_L2.csv`, `02_country_joinpoints_RespTB_ASIR.csv`, `02_SDI_*.csv`, `02_country_ASIR_excl_URI_COVID_2023.csv`, `02_country_list_with_GFDC_status.csv`, `02_country_set_sensitivity.csv` |
| Projections | `src/analysis_03_projections.py` | `03_projection_*.csv`; `Fig7_Projection_HIV_TB_Malaria`, `SuppFig_Projection_Measles_AcuteHepatitis` |
| Uncertainty, rankings, Table 1 | `src/analysis_04_uncertainty_rankings_table1.py` | `04_UI_*.csv`, `04_rankings_*.csv`, `Table1.csv/.xlsx`; `Fig4_RankFlow_L2_L3_ASIR`, `SuppFig_RankFlow_L2_L3_{ASPR,ASMR,ASDR}` |
| Period-specific APC heatmap | `src/analysis_05_heatmap.py` | `05_heatmap_data_3periods.csv`; `Fig5_Heatmap_APC_3periods_L2_ASIR` |

Steps 01, 02 and 04 also write `0N_summary.json` files with the key numbers reported in the paper.

## Methods notes

- **Joinpoint regression.** Continuous piecewise log-linear model of ln(ASR) on calendar year, implemented in `src/common.py`: grid search over integer joinpoints (at least 3 years from either end and between joinpoints), at most 3 joinpoints, number selected by BIC. The AAPC is the length-weighted mean of segment slopes, with a t-based 95% CI conditional on the selected joinpoints; it does not include GBD uncertainty.
- **Age standardisation.** GBD world standard population collapsed to 18 age groups (85+ = 85-89 + 90-94 + 95+).
- **Non-BRI estimates.** Global minus BRI age-specific counts and populations, standardised in the same way. Non-BRI prevalence is approximate because the global composite prevalence is combined at the global level.
- **Projections.** Log-linear regression of ln(ASIR) on year over 1990-2023 and 2014-2023. Residual variance is inflated by (1+ρ)/(1−ρ) for lag-1 autocorrelation. GBD input uncertainty is propagated with 2000 simulated series (year-to-year correlation 0.9; 0 and 1 in sensitivity analyses). These are conditional extrapolations, not forecasts.
- **Country-set sensitivity analyses.** Subset ASRs are approximated by scaling the BRI ASR by the ratio of population-weighted mean country ASRs, because country-level age-specific counts are not part of the analytical dataset.
- **Reproducibility.** Random seeds are fixed in the scripts. Monte Carlo results may differ in the last digit across library versions.

## License

The code is released under the MIT License (see `LICENSE`). The derived estimates in `data/core/` are based on GBD 2023 results and are provided for non-commercial use in line with the IHME Free-of-Charge Non-commercial User Agreement; GBD data downloaded by users remain subject to that agreement.

## Citation

Please cite the paper and the GBD 2023 data source (Institute for Health Metrics and Evaluation, GBD Results Tool).
