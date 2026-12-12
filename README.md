# Vancomycin and 30-day mortality in septic ICU patients (MIMIC-IV)

An observational causal-inference analysis in R. It asks whether **adding IV vancomycin to other antibiotics** in the first 24 hours of ICU care changes **30-day mortality** among patients with sepsis. Data come from [MIMIC-IV v3.1](https://physionet.org/content/mimiciv/3.1/).

The pipeline is written as R Markdown files. The first part builds an ICU dataset and a sepsis cohort with DuckDB. The second part estimates the average treatment effect (ATE) with several estimators and checks how sensitive the result is to unmeasured confounding. The estimation layout follows the course vignettes *Causal Effect Estimation* (vignette 04) and *Sensitivity to Unobserved Confounding* (vignette 10) from <https://dplecko.com/ci420/>.

> **Status:** work in progress. The DAG in `modeling.Rmd` (section 5) is still a TODO, and `modeling_A.Rmd` currently stops after the propensity-score and overlap diagnostics (section 6.1).

## Research question

| Element | Definition |
|---|---|
| **Population** | First sepsis ICU stay per patient. Sepsis is defined by ICD codes: ICD-9 995.91, 995.92, 785.52; ICD-10 A40.x, A41.x, R65.20, R65.21. |
| **Time zero** | ICU admission |
| **Treatment `X_vanco`** | `1` if the first IV vancomycin dose is within 24 h of ICU admission; `0` otherwise |
| **Comparison** | Vancomycin **plus** other antibiotics (`1`) vs other antibiotics **without** vancomycin (`0`) |
| **Outcome `Y_death`** | Death within 30 days of ICU admission (in or out of hospital, from `dod`) |
| **Estimand** | ATE (risk difference in 30-day mortality) |
| **Adjustment set `Z`** | Age, sex, grouped race, insurance, admission group (emergency / urgent / elective), grouped first care unit (medical / surgical-trauma / cardiac / neuro), six ICD-coded comorbidities, and 17 baseline severity variables (`bl_*`) |

### Cohort restrictions

- **New-user design:** patients given IV vancomycin before ICU admission in the same hospital stay are dropped.
- **Minimum ICU stay:** stays shorter than 24 h are dropped, so everyone had the full treatment window.
- **Active comparator:** patients must have received at least one other systemic antibacterial in the first 24 h. This drops patients on no antibiotic and patients on vancomycin alone.
- **Baseline window:** baseline labs and vitals are the first reading before the first vancomycin dose, or before 24 h for untreated patients.

The reasoning behind these choices is documented in `modeling.Rmd`.

## Repository structure

```
.
├── Code/
│   ├── run_all.Rmd               # Runs 01-03 in order, then closes the database
│   ├── 00_download_mimic.Rmd     # One-time ricu download/import of MIMIC-IV
│   ├── 01_setup_duckdb.Rmd       # DuckDB connection, CSV views, helper functions
│   ├── 02_build_icu_dataset.Rmd  # ICU-stay dataset: demographics, vitals, labs, drugs, comorbidities
│   ├── 03_sepsis_cohort.Rmd      # Sepsis cohort, demographics, treatments, sepsis-only data files
│   ├── modeling.Rmd              # Treatment, outcome, adjustment set, data versions A and B
│   ├── modeling_A.Rmd            # Estimation on version A (missing values kept)
│   └── modeling_B.Rmd            # Estimation on version B (complete cases)
└── Data/                         # Not included; see "Data access" below
    ├── miiv/mimiciv-3.1/         # Raw MIMIC-IV (hosp/ and icu/ CSVs)
    ├── Project-specific data/
    ├── cache/                    # Parquet extracts and stay_data.rds (auto-generated)
    └── Sepsis/                   # Sepsis outputs (auto-generated)
        └── tables/
```

## Pipeline overview

| Step | File | What it does | Main outputs |
|---|---|---|---|
| 0 | `00_download_mimic.Rmd` | One-time download and import of MIMIC-IV with [`ricu`](https://github.com/eth-mds/ricu). The download chunk is `eval=FALSE`. | ricu data (e.g. for the `sofa` and `sep3` concepts) |
| 1 | `01_setup_duckdb.Rmd` | Opens a DuckDB connection and registers the raw gzipped CSVs as views, without loading them into memory. All columns are read as text and cast where used. Defines `q()` (query), `cached()` (query once, cache as Parquet) and `summarise_long()`. | DuckDB views |
| 2 | `02_build_icu_dataset.Rmd` | Builds one row per ICU stay (demographics, 30-day-adjacent outcomes, vitals, labs, 24 h urine output, vasopressors, hospital medications, ICD comorbidities). | `Data/cache/*.parquet`, `Data/cache/stay_data.rds` |
| 3 | `03_sepsis_cohort.Rmd` | Identifies sepsis admissions by ICD code, builds the sepsis stay table, summarises cohort demographics and treatments, and exports each raw table filtered to sepsis patients. | `Data/Sepsis/sepsis_stays.{csv,rds}`, `Data/Sepsis/*.parquet`, `Data/Sepsis/sepsis_treatments.csv`, `Data/Sepsis/tables/*.csv` |
| 4 | `modeling.Rmd` | Defines the analysis cohort, `X`, `Y`, `Z`, helper functions (`cv_xgb`, `pred_xgb`, `clip01`) and the crude association (TV). Builds **version A** (`dat`, `z`, `x`, `y`) and **version B** (`dat_cc`, `z_cc`, `x_cc`, `y_cc`). | In-memory objects used by A and B |
| 4A | `modeling_A.Rmd` | Runs `modeling.Rmd`, then fits the propensity model on version A and shows overlap and weight diagnostics. Kept for comparison. | Plots and tables |
| 4B | `modeling_B.Rmd` | Runs `modeling.Rmd`, then runs the full estimation, sensitivity analysis and ETT on version B. | Plots and tables |

### Two data versions

- **Version A (missing values kept):** all patients. XGBoost handles `NA` natively, but treated patients' baseline windows end at their first dose, so early-treated patients often lack labs. The propensity model can then learn "labs missing ⇒ treated", which pushes some propensity scores close to 1. That is why `modeling_A.Rmd` is kept for comparison only.
- **Version B (complete cases):** only patients with every `Z` variable observed. It works with every model, including the logistic GLM, but drops roughly a quarter of patients and not at random. Overlap is better: no patient has a propensity score below 0.05 or above 0.95.

## Methods in `modeling_B.Rmd`

| Section | Method |
|---|---|
| 6 | **IPW:** XGBoost propensity model, Horvitz-Thompson estimator (Hájek as a check), overlap diagnostics, covariate balance (Love plot) |
| 7 | **Outcome regression (g-computation):** XGBoost and logistic GLM |
| 8 | **AIPW:** doubly robust estimator |
| 9 | **Cross-fitted AIPW (DML):** 5-fold cross-fitting |
| 10 | Side-by-side comparison of all estimates with confidence intervals |
| 11 | **Sensitivity analysis:** total risk ratio, E-value, and benchmarking against observed covariates |
| 12 | **ETT:** effect of treatment on the treated, with cross-fitted nuisance models |

Confidence intervals use a 200-resample nonparametric bootstrap (seed 69) with reverse-percentile intervals. Propensity scores are clipped to [0.001, 0.999].

## Getting started

### 1. Requirements

- R (≥ 4.1, because the code uses the native pipe `|>` and raw strings) and RStudio or `rmarkdown`
- About 16 GB RAM is recommended. DuckDB is set to `memory_limit = '8GB'` in `01_setup_duckdb.Rmd`, so lower it on smaller machines.
- Enough disk space for MIMIC-IV and the Parquet cache

R packages:

```r
install.packages(c("duckdb", "DBI", "dplyr", "tidyr", "knitr",
                   "data.table", "xgboost", "ggplot2", "rmarkdown"))
install.packages("ricu")   # only needed for 00_download_mimic.Rmd
```

### 2. Data access

This repository **does not contain any MIMIC-IV data**. MIMIC-IV is credentialed: you need a [PhysioNet](https://physionet.org/) account, completed CITI training and a signed data use agreement. Do not commit or share the data.

Place MIMIC-IV 3.1 so that the following exist:

```
Data/miiv/mimiciv-3.1/hosp/*.csv.gz
Data/miiv/mimiciv-3.1/icu/*.csv.gz
```

Tables used: `admissions`, `patients`, `diagnoses_icd`, `labevents`, `emar`, `emar_detail`, `prescriptions`, `pharmacy`, `microbiologyevents`, `chartevents`, `inputevents`, `outputevents`, `icustays`, `d_items`, `d_labitems`, `d_icd_diagnoses`.

You can download the files manually from PhysioNet. Alternatively, `00_download_mimic.Rmd` can download and import them with `ricu`. For that, add your credentials to `~/.Renviron`:

```
RICU_PHYSIONET_USER=your_username
RICU_PHYSIONET_PASS=your_password
RICU_DATA_PATH=/path/to/ricu/data
```

The `ricu` import is only needed for ricu concepts such as `sofa` and `sep3`. The core pipeline reads the raw CSVs directly.

### 3. Run the pipeline

Open the project folder (or `Code/`) as the working directory. The scripts find the `Data/` folder from either location.

```r
# Data pipeline: steps 01-03 (run once; later runs reuse the Parquet cache)
rmarkdown::render("Code/run_all.Rmd")

# Analysis: knit separately after the pipeline has finished
rmarkdown::render("Code/modeling_B.Rmd")   # full estimation on complete cases
rmarkdown::render("Code/modeling_A.Rmd")   # version A comparison
```

`run_all.Rmd` runs steps 01-03 only. `00_download_mimic.Rmd` is one-time and `modeling*.Rmd` are knitted separately. The modeling files do not rebuild the data; they read the outputs of steps 01-03.

Because the `.Rmd` files call each other with a small `run_rmd()` helper instead of `source()`, each script can also be run on its own once its inputs exist. Each script starts the DuckDB connection itself if it is not already open.

## Caching

Expensive queries over the raw files are run once and saved as Parquet in `Data/cache/`. To rebuild a table, delete its `.parquet` file and re-run. A fresh R session re-registers every cached file as a view automatically.

## Outputs

- `Data/cache/stay_data.rds`: stay-level dataset for all ICU stays (first-available vitals and labs, comorbidities, vasopressor and antibiotic flags)
- `Data/Sepsis/sepsis_stays.{csv,rds}`: sepsis ICU stays
- `Data/Sepsis/<table>.parquet`: each raw MIMIC table filtered to sepsis patients
- `Data/Sepsis/sepsis_treatments.csv`: drugs and fluids received by sepsis stays (overall and in the first 24 h)
- `Data/Sepsis/tables/`: demographic and treatment summary tables as CSVs

## Notes and limitations

- Sepsis is defined from ICD codes covering the whole admission, with no time stamp. ricu's `sep3` is a time-stamped alternative.
- Doses given in the emergency department are not in the MIMIC-IV tables used here, so treatment timing is measured from ICU admission.
- Vasopressor and antibiotic flags in `stay_data` cover the whole ICU stay or admission. They are post-treatment and should not be adjusted for.
- Race grouping is an analytic choice (e.g. Portuguese counted as White, South American as Hispanic/Latino).
- Results apply to septic ICU patients who were not already on vancomycin at ICU admission and who received other antibiotics in the first 24 h.
- The DAG justifying the adjustment set is not yet written.

## Data use and ethics

MIMIC-IV is a de-identified dataset released under the PhysioNet Credentialed Health Data License. Follow the terms of your data use agreement. This repository contains code only.

## Citation

If you use MIMIC-IV, please cite:

> Johnson, A., Bulgarelli, L., Pollard, T., Horng, S., Celi, L. A., & Mark, R. *MIMIC-IV* (version 3.1). PhysioNet. <https://doi.org/10.13026/kpb9-mt58>

## License

_Add a license for the code (e.g. MIT) here._
