# N400 and theta oscillations in pediatric cochlear implant users: analysis code

R code for the statistical analyses in "Preserved Semantic Integration and Preliminary Theta Alterations in Pediatric Cochlear Implant Users". The participant-level data (`study_data.csv`) are deposited on OSF: https://osf.io/t3ev2/

## How to run

1. Put `study_data.csv` in the same folder as the scripts.
2. In R, set that folder as the working directory and run:

```r
setwd("path/to/folder")
source("run_all.R")
```

Results are written to a subfolder named `output`. The last script prints how many reported values were reproduced.

To rebuild the HTML report (`docs/index.html`, published at the GitHub Pages address of this repository), install Quarto and run, in the same folder:

```
quarto render report.qmd
```

Required R packages: dplyr, tidyr, lme4, lmerTest, emmeans, BayesFactor.

## Scripts

| Script | Content |
|---|---|
| `00_config.R` | Loads the packages and the data, and defines the ±2 SD outlier rule (within group, and within ROI for the N400 models) |
| `01_n400.R` | Linear mixed-effects models `N400 ~ Group * ROI + (1 \| Subject)` for N400 amplitude and latency, omnibus tests, model comparison, Bayes factors and equivalence tests (Tables 1–2, S3–S6) |
| `02_oscillations_and_behaviour.R` | Linear models `Power ~ Group` for each band and ROI (Table S7) and `Behaviour ~ EEG` (Tables S8–S9) |
| `03_supplementary.R` | Group comparisons of demographic and behavioural measures (Table S2), normality and outlier checks, N400 effect against zero, residual checks, and Spearman correlations with implant variables (Tables S10–S11) |
| `04_verify_against_manuscript.R` | Compares 202 values reported in the manuscript and supplementary material with the values produced by the code |
| `run_all.R` | Runs all scripts in order |
| `report.qmd` | Quarto source of the HTML report: runs the scripts above and shows every table and the verification result on one page |

## Data columns (`study_data.csv`)

The file has one row per participant and ROI (36 participants × 3 ROIs).

| Column | Description |
|---|---|
| `Subject` | Participant number (1–18 NH, 19–36 CI) |
| `Group` | NH (normal hearing) or CI (cochlear implant) |
| `ROI` | FC (fronto-central), C (central) or CP (centro-parietal) |
| `age` | Age at testing (years) |
| `gender` | M or F |
| `iq` | Estimated Full-Scale IQ |
| `imp_age` | Age at implantation (years; CI only) |
| `imp_use` | Duration of implant use (years; CI only) |
| `digitforward` | Forward digit span |
| `sentence_in_noise` | Speech-in-noise recognition (% correct) |
| `accuracy_congruent`, `accuracy_incongruent` | Accuracy in the semantic congruency task: % correct among trials with a recorded response, pooled across both blocks; missing when fewer than five responses were recorded in that condition |
| `ERP_N400` | N400 effect amplitude (incongruent − congruent, µV) |
| `ERP_N400_LATENCY` | N400 effect peak latency (ms) |
| `Theta_N400`, `Alpha_N400`, `Beta_N400` | Oscillatory power in the theta, alpha and beta bands in the N400 time window (dB) |
| `CONG_amp`, `INCONG_amp` | Mean amplitude for congruent and incongruent trials (µV); `ERP_N400` = `INCONG_amp` − `CONG_amp` |
| `CONG_Lat`, `INCONG_Lat` | Peak latency for congruent and incongruent trials (ms) |

Participant-level values are repeated across the three ROI rows. Empty cells are missing values.
