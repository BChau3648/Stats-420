# Vancomycin Treatment on ICU Sepsis Patients: A Causal Effect Analysis

**STATS 420 Final Project, UCLA (December 2026)**
Brian Chau, Jeremy Shiu, Rachel Nguyen

A causal inference analysis in R of whether giving **IV vancomycin within 24 hours of ICU admission** changes **30-day mortality** among patients with sepsis, using [MIMIC-IV v3.1](https://physionet.org/content/mimiciv/3.1/). The code is written as R Markdown files: a DuckDB-based data pipeline, followed by propensity-score, outcome-regression and doubly robust estimators, plus a sensitivity analysis for unmeasured confounding.

The estimation layout follows the course vignettes *Causal Effect Estimation* (vignette 04) and *Sensitivity to Unobserved Confounding* (vignette 10) from <https://dplecko.com/ci420/>.

## Summary

Sepsis is one of the leading causes of death worldwide, and vancomycin (an antibiotic used against MRSA) is a common part of empiric sepsis treatment. It can also cause kidney damage, particularly together with piperacillin/tazobactam. Because sepsis acts within hours and withholding standard treatment is ethically difficult, randomized trials are hard to run, so we use observational data and causal inference methods.

**Main finding:** among 6,779 ICU sepsis patients, adjusted estimates of the effect of vancomycin on 30-day mortality are small and positive (0.7 to 3.2 percentage points). The intervals for the doubly robust estimators (AIPW, DML) and for outcome regression include zero, so the data do not provide strong evidence that vancomycin changes 30-day mortality. The sensitivity analysis shows that even weak unmeasured confounding could erase the estimate (E-value 1.13), so the results are hypothesis-generating rather than evidence of harm.

## Research design

| Element | Definition |
|---|---|
| **Population** | Each patient's first ICU stay with sepsis (identified by ICD codes: ICD-9 995.91, 995.92, 785.52; ICD-10 A40.x, A41.x, R65.20, R65.21) |
| **Time zero** | ICU admission |
| **Treatment `X`** | `1` = IV vancomycin within 24 h of ICU admission (plus other antibiotics); `0` = other antibiotics only |
| **Outcome `Y`** | Death within 30 days of ICU admission (in or out of hospital, from `dod`) |
| **Estimand** | Average treatment effect (ATE): `P(Y=1 \| do(X=1)) − P(Y=1 \| do(X=0))` |
| **Also estimated** | Effect of treatment on the treated (ETT) |

### Cohort construction

From 12,052 patients flagged with sepsis, the analysis cohort keeps each patient's first ICU stay that:

- lasted at least 24 hours, so everyone had the full treatment window;
- had **no vancomycin before ICU admission** (new-user design);
- included at least one **other systemic antibiotic** within the first 24 hours (active comparator);
- has complete information on all adjustment variables (complete cases).

This gives **n = 6,779** (4,111 treated, 2,668 untreated). Complete cases were used because, in the full cohort, missing laboratory values almost perfectly predict treatment, which would violate positivity and distort the propensity model.

### Adjustment set `Z` (all measured at or before treatment)

- **Demographics:** age, gender, race, insurance
- **Admission type:** emergency, urgent, elective
- **First care unit:** medical, surgical/trauma, cardiac, neuro
- **Comorbidities (ICD-coded):** diabetes, chronic kidney disease, heart failure, hypertension, COPD, cancer
- **Baseline severity:** nine vital-sign measurements: heart rate, respiratory rate, oxygen saturation, temperature, non-invasive mean arterial and systolic blood pressure, and Glasgow Coma Scale eye, verbal and motor scores

Laboratory values were excluded because they were often missing and missingness nearly determined treatment. This is a possible source of residual confounding, since lactate and creatinine are markers of acute severity.

### Assumptions

- **Consistency:** dose, timing and co-administered drugs are assumed not to matter beyond the treatment definition.
- **No unobserved confounding:** `Z` is assumed to satisfy the back-door criterion. Infection source and clinician judgment are examples of unmeasured confounders.
- **Positivity:** estimated propensity scores ranged from 0.21 to 0.86, with none below 0.05 or above 0.95, and the largest inverse-probability weight was 5.2.

## Methods

| Method | Notes |
|---|---|
| **IPW** | XGBoost propensity model; Horvitz-Thompson and Hajek estimators |
| **Outcome regression (g-computation)** | XGBoost and logistic regression |
| **AIPW** | Doubly robust estimator combining the two models |
| **DML** | AIPW with 5-fold cross-fitting |
| **ETT** | Cross-fitted effect of treatment on the treated |
| **Sensitivity analysis** | Total risk ratio, E-value, and leave-one-confounder-out benchmarking |

XGBoost settings were chosen by 5-fold cross-validation (learning rate 0.3, tree depth 6, early-stopping patience 10), giving 5 rounds for the propensity model and 10 for the outcome model. Propensity scores are clipped to [0.001, 0.999]. Confidence intervals for IPW, outcome regression and AIPW come from 200 bootstrap resamples (seed 69) with reverse-percentile intervals. DML uses the standard error `sd(ψ)/√n` instead of a bootstrap, because of the cross-fitting.

## Results

30-day mortality was 30.8% in the vancomycin group and 28.7% in the comparison group (crude difference 2.1 points).

| Estimator | Estimate (pp) | 95% CI |
|---|---|---|
| Crude difference (TV) | 2.1 | – |
| IPW (Horvitz-Thompson) | 3.2 | [0.8, 4.3] |
| IPW (Hajek) | 2.2 | [0.2, 4.0] |
| Outcome regression (XGBoost) | 0.7 | [−1.0, 1.7] |
| Outcome regression (logistic) | 1.2 | [−1.3, 2.9] |
| AIPW | 1.9 | [−0.2, 3.5] |
| DML (5-fold cross-fit) | 1.5 | [−0.6, 3.7] |
| ETT (cross-fit) | 1.1 | [−1.2, 3.4] |

Risk difference in percentage points. After weighting, all covariates had a standardized mean difference below 0.1.

**Sensitivity analysis.** The cross-fitted standardized risks are 30.1% under `do(X=1)` and 29.7% under `do(X=0)` (TRR = 1.01, **E-value = 1.13**). A confounder associated with both vancomycin and death by a risk ratio of only 1.13 could fully explain the point estimate. Hiding a covariate as strong as GCS, age, insurance or race would move the adjusted risk ratio only to about 1.00 to 1.01, but a confounder as strong as cancer would push it to 0.96 and reverse the direction of the estimate.

## Limitations

- **Timing:** the time of sepsis onset or diagnosis is unknown, and patients transferred from other hospitals may have received vancomycin before records begin. Emergency department doses are not in the tables used.
- **Patient condition:** infection site and type, comorbidity severity (e.g. cancer type, heart failure severity) and goals of care (DNR, comfort measures only) are not captured.
- **Confounding:** unmeasured and unknown confounders may remain, and the sensitivity analysis shows the estimates are fragile to them.
- **Complete cases:** restricting to complete cases may select a different population than the full sepsis cohort.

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
| 0 | `00_download_mimic.Rmd` | One-time download and import of MIMIC-IV with [`ricu`](https://github.com/eth-mds/ricu) (download chunk is `eval=FALSE`) | ricu data |
| 1 | `01_setup_duckdb.Rmd` | Opens DuckDB and registers the raw gzipped CSVs as views without loading them into memory. Defines `q()`, `cached()` and `summarise_long()` | DuckDB views |
| 2 | `02_build_icu_dataset.Rmd` | One row per ICU stay: demographics, outcomes, vitals, labs, 24 h urine output, vasopressors, hospital medications, ICD comorbidities | `Data/cache/*.parquet`, `Data/cache/stay_data.rds` |
| 3 | `03_sepsis_cohort.Rmd` | Identifies sepsis admissions by ICD code, summarises demographics and treatments, exports each raw table filtered to sepsis patients | `Data/Sepsis/sepsis_stays.{csv,rds}`, `Data/Sepsis/*.parquet`, `Data/Sepsis/sepsis_treatments.csv`, `Data/Sepsis/tables/*.csv` |
| 4 | `modeling.Rmd` | Defines the analysis cohort, `X`, `Y`, `Z` and helpers (`cv_xgb`, `pred_xgb`, `clip01`); crude association (TV); builds version A (missing values kept) and version B (complete cases) | In-memory objects |
| 4A | `modeling_A.Rmd` | Propensity model and overlap diagnostics on version A, kept for comparison | Plots and tables |
| 4B | `modeling_B.Rmd` | IPW, outcome regression, AIPW, DML, comparison table, sensitivity analysis and ETT on version B (complete cases) | Plots and tables |

The reported results come from the complete-case data (version B). In version A, treated patients' baseline windows end at their first dose, so early-treated patients often lack labs and the propensity model can learn "labs missing ⇒ treated", pushing some propensity scores near 1.

## Getting started

### 1. Requirements

- R (≥ 4.1; the code uses the native pipe `|>` and raw strings) and RStudio or `rmarkdown`
- About 16 GB RAM is recommended. DuckDB is set to `memory_limit = '8GB'` in `01_setup_duckdb.Rmd`, so lower it on smaller machines.
- Enough disk space for MIMIC-IV and the Parquet cache

```r
install.packages(c("duckdb", "DBI", "dplyr", "tidyr", "knitr",
                   "data.table", "xgboost", "ggplot2", "rmarkdown"))
install.packages("ricu")   # only needed for 00_download_mimic.Rmd
```

### 2. Data access

This repository **does not contain any MIMIC-IV data**. MIMIC-IV is credentialed: you need a [PhysioNet](https://physionet.org/) account, completed CITI training and a signed data use agreement. Do not commit or share the data.

Place MIMIC-IV 3.1 so that these exist:

```
Data/miiv/mimiciv-3.1/hosp/*.csv.gz
Data/miiv/mimiciv-3.1/icu/*.csv.gz
```

Tables used: `admissions`, `patients`, `diagnoses_icd`, `labevents`, `emar`, `emar_detail`, `prescriptions`, `pharmacy`, `microbiologyevents`, `chartevents`, `inputevents`, `outputevents`, `icustays`, `d_items`, `d_labitems`, `d_icd_diagnoses`.

You can download the files manually from PhysioNet, or use `00_download_mimic.Rmd` with `ricu` by adding your credentials to `~/.Renviron`:

```
RICU_PHYSIONET_USER=your_username
RICU_PHYSIONET_PASS=your_password
RICU_DATA_PATH=/path/to/ricu/data
```

The `ricu` import is only needed for ricu concepts such as `sofa` and `sep3`; the core pipeline reads the raw CSVs directly.

### 3. Run the pipeline

Use the project folder (or `Code/`) as the working directory.

```r
# Data pipeline: steps 01-03 (run once; later runs reuse the Parquet cache)
rmarkdown::render("Code/run_all.Rmd")

# Analysis: knit separately after the pipeline has finished
rmarkdown::render("Code/modeling_B.Rmd")   # full estimation on complete cases
rmarkdown::render("Code/modeling_A.Rmd")   # version A comparison
```

`run_all.Rmd` runs steps 01-03 only. The modeling files read the outputs of steps 01-03 and do not rebuild them. The `.Rmd` files call each other through a small `run_rmd()` helper (instead of `source()`), so each script can also be run on its own once its inputs exist.

### Caching

Expensive queries over the raw files are saved as Parquet in `Data/cache/`. To rebuild a table, delete its `.parquet` file and re-run.

## Data use and ethics

MIMIC-IV is a de-identified dataset released under the PhysioNet Credentialed Health Data License. Follow the terms of your data use agreement. This repository contains code only.

## References

1. Rudd, K. E., et al. Global, regional, and national sepsis incidence and mortality, 1990–2017. *The Lancet*, 395(10219), 200–211, 2020. <https://doi.org/10.1016/S0140-6736(19)32989-7>
2. Bookstaver, P. B., et al. Systematic review and meta-analysis of acute kidney injury associated with concomitant vancomycin and piperacillin/tazobactam. *Clinical Infectious Diseases*, 64(5), 666–674, 2017. <https://doi.org/10.1093/cid/ciw811>
3. PhysioNet. MIMIC-IV (version 3.1). <https://physionet.org/content/mimiciv/3.1/>

## License

_Add a license for the code (e.g. MIT) here._
