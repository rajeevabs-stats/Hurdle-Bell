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
| `sim_recovery.R` | Parameter recovery, 16 designs, 16,000 samples | Sections 5.1-5.2 |
| `sim_compare.R` | Model selection under misspecification | Section 5.3 |
| `sim_diag.R` | Zero-mechanism diagnostic | Section 5.4 |
| `make_tables.R` | Writes the LaTeX tables | - |
| `*.log` | Outputs of the simulation runs reported in the paper | - |

## How to run
Run the scripts from this folder. `lib.R` is loaded by each script.

```
Rscript compare.R
Rscript sim_recovery.R
Rscript sim_compare.R 500
Rscript sim_compare.R 500 HNBheavy sim_heavy.rds
```

`cv.R` and `dv_cv.R` take about 3 and 12 minutes on two cores.

## Data
- Biochemists data: `bioChemists` in the R package `pscl`.
- Doctor visits data: `DoctorVisits` in the R package `AER`.

## Licence
MIT licence (see `LICENSE`).
