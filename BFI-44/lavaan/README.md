# BFI Validation: Open-Source Replication with lavaan

## Overview

This folder contains an open-source replication of the
multitrait-multimethod (MTMM) measurement model used to validate
the BFI-10, BFI-S, and BFI-44.

The original analysis was conducted in Mplus. The model was
translated into lavaan syntax and independently estimated using
the same data.

## Measurement Model

The model uses self-ratings and aggregate informant ratings
from the Eugene-Springfield Community Sample (ESCS).

- 542 participants
- 168 observed indicators
- 102 latent variables
- 745 unique free parameters
- 101 equality constraints

The model distinguishes intended personality trait variance
from evaluative bias, rater-specific domain variance, facet
variance, item-specific variance, acquiescence, and residual
measurement error.

## Replication Results

The lavaan analysis successfully reproduced the Mplus results.

| Statistic | Mplus | lavaan |
|---|---:|---:|
| Chi-square | 20298.072 | 20298.072 |
| Degrees of freedom | 13619 | 13619 |
| CFI | .881 | .881 |
| TLI | .878 | .878 |
| RMSEA | .030 | .030 |
| Log-likelihood | -99859.197 | -99859.197 |
| AIC | 201208.395 | 201208.395 |
| BIC | 204408.368 | 204408.368 |

The lavaan version used for this analysis reported 644 rather
than 745 free parameters in fitMeasures(). This appears to
reflect double-counting of equality constraints. The identical
degrees of freedom and information criteria confirm the
correct effective parameter count of 745.

## Replication of Validity Estimates

Percentage of variance in scale scores attributable to the
intended broad cross-rater personality factor:

| Instrument | Rater | Mplus | lavaan |
|---|---|---:|---:|
| BFI-10 | Self | 24.20 | 24.20 |
| BFI-S | Self | 29.55 | 29.53 |
| BFI-44 | Self | 39.12 | 39.10 |
| BFI-10 | Informant | 26.24 | 26.27 |
| BFI-S | Informant | 33.11 | 33.13 |
| BFI-44 | Informant | 42.01 | 42.06 |

The largest difference in mean validity estimates across
all ten instrument-rater combinations, including the
Mini-Markers and combined 84-item instrument, was less than
0.06 percentage points.

## Reproducing the Analysis

Install R and the lavaan package:

    install.packages("lavaan")

Run the analysis script with the original ESCS data file:

    Rscript run_BFI_MTMM_lavaan.R path/to/data.dat

The script generates comparisons of model fit, parameter
estimates, derived parameters, and variance decompositions.

Mplus estimates are used as starting values to facilitate
convergence, but parameters are freely re-estimated subject
to the specified model constraints.

## Open Science

This replication demonstrates that complex item-level MTMM
measurement models and quantitative estimates of construct
validity can be reproduced using freely available statistical
software.

The aim is to facilitate independent validation, critical
evaluation, and improvement of personality instruments.

## The Psychometric Revolution

Open data + Open-source software + AI-assisted modeling
= Independent, quantitative, reproducible validation.

## Author

Ulrich Schimmack
University of Toronto Mississauga

Open Personality Instrument Validation Project (OPIVP)

https://replicationindex.com/
