# Hurdle-Bell

R code for the paper:

**Hurdle or Zero-Inflated Bell Regression? Likelihood Theory and a Diagnostic for the Zero Mechanism**
Rajeeva B. S. and Hemlata Joshi, CHRIST (Deemed to be University), Bengaluru.

The code reproduces every number, table and figure in the paper.

## Requirements
R (version 4.0 or later) with the packages `pscl`, `MASS` and `AER`:

```r
install.packages(c("pscl", "MASS", "AER"))
```

## Files

| File | Purpose | Paper section |
| --- | --- | --- |
| `lib.R` | Bell, zero-truncated Bell, hurdle Bell and zero-inflated Bell fitting, densities, distribution functions and random generation | Sections 2-3 |
| `compare.R`, `cv.R`, `envelope.R`, `envplot.R` | Biochemists application: model comparison, 10-fold cross-validation, simulated envelopes | Section 6.1 |
| `dv_compare.R`, `dv_cv.R`, `dv_envelope.R` | Doctor visits application | Section 6.2 |
| `zib_starts.R` | Zero-inflated Bell refitted from 50 random starting values | Section 6.2 |
| `sim_recovery.R` | Parameter recovery, 16 designs, 16,000 samples | Sections 5.1-5.2 |
| `sim_compare.R` | Model selection under misspecification | Section 5.3 |
| `sim_diag.R` | Zero-mechanism diagnostic | Section 5.4 |
| `make_tables.R` | Writes the LaTeX tables | - |
| `*.log` | Outputs of the simulation runs reported in the paper | - |

## How to run
**Important:** R's working directory must be this folder, because every script starts with `source("lib.R")`.
If it is not, the first error is `cannot open file 'lib.R'` and later lines fail with errors such as `object 'obs' not found`.

**In RStudio (Windows, Mac or Linux):**
1. Download the repository (green **Code** button, then **Download ZIP**) and unzip it.
2. In RStudio, choose **Session → Set Working Directory → Choose Directory…** and select the unzipped `Hurdle-Bell` folder.
   Alternatively, run `setwd("C:/path/to/Hurdle-Bell")`, using forward slashes.
3. Check with `file.exists("lib.R")`, which must return `TRUE`.
4. Open a script and click **Source** (not Run line by line), so that each script runs from start to finish.

**From a terminal:**

```
Rscript compare.R
Rscript sim_recovery.R
Rscript sim_compare.R 500
Rscript sim_compare.R 500 HNBheavy sim_heavy.rds
```

`cv.R` and `dv_cv.R` take about 3 and 12 minutes on two cores.
On Windows the scripts run on one core (`mc.cores > 1` is not supported there), so they take roughly twice as long.
The results are identical, because every replicate sets its own random seed.
The envelope scripts (`envelope.R`, `dv_envelope.R`) and the simulations (`sim_*.R`) are the slowest: from several minutes up to a few hours for `sim_recovery.R`.

## Data
- Biochemists data: `bioChemists` in the R package `pscl`.
- Doctor visits data: `DoctorVisits` in the R package `AER`.

## Licence
MIT licence (see `LICENSE`).
