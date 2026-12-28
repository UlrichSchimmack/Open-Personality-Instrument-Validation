# ESCS BFI / Mini-Markers MTMM: lavaan replication

This package translates the final Mplus model for the BFI-10, BFI-S and BFI-44
validation report into explicit lavaan syntax. It uses 168 indicators and 102
latent variables, with 745 unique free parameters (168 means and 577
covariance-model parameters). MODEL=NOCOV is reproduced by disabling automatic
covariances and specifying all permitted covariances explicitly.

## Files

- `BFI_MTMM.lavaan`: all factor loadings, equality labels, fixed loadings,
  variances, covariances, intercepts, and 531 derived MODEL CONSTRAINT quantities.
- `run_BFI_MTMM_lavaan.R`: fits the translated model and compares fit,
  parameter estimates, derived quantities, and intended variance with Mplus.
- `data_columns.txt`, `analysis_columns.txt`, `reverse_key.txt`: exact
  final Mplus NAMES, USEVARIABLES and DEFINE recoding lists.
- `mplus_parameter_reference.csv`: printed Mplus estimates and standard errors,
  fixed values, labels, starting values and TECH1 parameter IDs.
- `mplus_derived_reference.csv`: derived parameter estimates and SEs.
- `mplus_reference_validity.csv`: variance decomposition from the report.
- `mplus_sample_covariance.csv`, `mplus_sample_means.csv`: direction-keyed
  sample moments extracted from the final Mplus output (rounded to 3 decimals).
- `convert.py`: reproducible conversion and TECH1 verification (Python 3,
  NumPy and pandas).
- `check_ml.py`: independent Gaussian ML estimation from the printed sample
  moments (Python 3, NumPy, pandas and SciPy).
- `python_refit_*.csv` and `python_refit_summary.json`: independent Python
  re-estimation results; `python_refit.log` documents convergence.

## Fit the actual raw data in lavaan

Use a recent lavaan version (0.6-19 or later). In R:

    install.packages("lavaan")

Unzip the package into a folder alongside the original raw Mplus data file
(`ESCS_self_avgP_N542.dat`). In the terminal:

    Rscript run_BFI_MTMM_lavaan.R

Alternatively:

    Rscript run_BFI_MTMM_lavaan.R /path/to/ESCS_self_peer.dat

The input must be the exact original, un-keyed 178-column file that produces
542 complete cases on the 168 analysis variables. The final Mplus input
calls it `ESCS_self_avgP_N542.dat`; a differently named copy is fine
only if its moments match. The runner verifies N, column order indirectly
via the keyed means and covariances, and listwise deletion before fitting.

Mplus estimates from TECH1-verified parameters are used as **starting**
values, not fixed estimates. This is intended to compare the two optimizers
at the same solution, not to establish that other initializations cannot
produce a different solution. Estimation is normal-theory ML using the
observed information matrix, as in Mplus. Default execution requests
standard errors. For a faster first pass, append `--no-se`:

    Rscript run_BFI_MTMM_lavaan.R --no-se

The results are written to `lavaan_results/`, including fit, parameter,
derived-parameter and validity comparisons. A covariance-only alternative
using the rounded, already keyed Mplus moments is:

    Rscript run_BFI_MTMM_lavaan.R --moments --no-se

That mode is approximate and must not be reported as an exact raw-data
replication.

## Verification already completed

The conversion was checked against every parameter in the printed Mplus
model and the TECH1 matrices: 1,586 explicit parameters in total, 846
free entries, grouped into precisely 745 **unique** free parameters.
Fixed loads and the equality-constraint partition match, including the
explicitly freed covariance groups. The 531 derived expressions were also
evaluated using the Mplus printed estimates; the maximum difference for
the reported latent correlations was approximately 0.00165, attributable
to rounding of input estimates.

The translated parameterization was independently fitted using SciPy
L-BFGS-B on the rounded 168-by-168 sample covariance matrix. It converged
in 39 iterations from the printed Mplus parameter estimates.

| Metric | Mplus (raw data) | Independent Python (rounded moments) |
|---|---:|---:|
| Free parameters | 745 | 745 |
| df | 13,619 | 13,619 |
| Chi-square | 20,298.072 | 20,310.148 |
| CFI | .881 | .881039 |
| RMSEA | .030 | .030108 |

The independent estimates agree to a maximum absolute difference of
0.00391 (RMSE 0.000739) among the 577 covariance-model free parameters.
The mean difference in the intended broad-trait variance proportions
for every instrument/rater combination is below 0.05 percentage points;
the largest difference for an individual domain is approximately
0.114 percentage points. The slight differences in fit are expected
because 14,196 unique observed covariances were printed to only three
decimals.

**Status:** the translation and independent Python verification succeeded.
The R/lavaan executable was unavailable in the preparation environment;
the lavaan runner itself has not yet been executed. Exact cross-software
replication, including standard errors, needs to be confirmed on a
computer with R/lavaan and the original data file.

## Regenerate the conversion and independent numerical check

    python -m pip install numpy pandas scipy
    python convert.py ESCS_BFI_MM_MTMM_EVAL_revised_with_CI.inp escs_bfi_mm_mtmm_eval_revised_with_ci.out
    python check_ml.py

The original Mplus input/output files are part of the main validation
materials and are not duplicated here. The raw data file is also not
duplicated.
