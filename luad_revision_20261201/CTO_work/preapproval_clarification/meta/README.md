# Tables S5E and S6C

The primary comparison reported here is the frozen joint ridge model minus the age, sex and stage model. The secondary comparison uses the unpenalised model fitted to the same 50 genes. The original US, Japanese and Canadian series are the three inputs to each meta-analysis. Sweden contributes only to the calibration comparison. Negative Brier differences and positive AUC differences favour ridge.

## Reproduce the tables

From this folder run:

```text
python check_three_cohorts.py --out recovered
Rscript --vanilla verify_metafor.R recovered
```

The Python calculation requires Python 3.11+, pandas, NumPy and SciPy. It reads the archived `ablation/results/contrasts.csv` directly, checks the 12 paired cohort intervals against their standard errors and independently reproduces all four previously published-in-package pooled means, modified Knapp–Hartung intervals and heterogeneity variances. The separate R comparison uses metafor (verified with version 5.2.1). It checks the means, confidence limits, heterogeneity variances, I-squared values and prediction limits within an absolute tolerance of 1e-9.

- `cohort_contrasts.csv` contains all 12 original-cohort estimates, their paired standard errors and 95% intervals.
- `pooled_intervals.csv` contains four pooled contrasts and both kinds of interval, with the degrees of freedom for each and the heterogeneity estimates.
- `external_slopes.csv` gives the four external slopes before and after shrinkage, with Wald 95% intervals.

## Pooled means and prediction intervals

The DerSimonian–Laird estimate of the between-cohort variance supplies inverse-variance random-effects weights. For the mean difference, the modified Knapp–Hartung interval uses the residual mean square (bounded below by one) and a t critical value with two degrees of freedom. For the true difference in an additional comparable cohort, Equation 12 of Higgins, Thompson and Spiegelhalter (2009) gives the plug-in prediction interval. Its centre is the random-effects mean and its half-width is the t critical value on one degree of freedom multiplied by the square root of the between-cohort variance plus the reciprocal sum of the random-effects weights. The approximate limits are reported on the original difference scale. With three cohorts the interval for a new cohort is sensitive to the estimate of heterogeneity. [Original formula](https://doi.org/10.1111/j.1467-985X.2008.00552.x)

## Calibration slopes

The slopes come from `ablation/results/core_performance.csv`. The original US, Japanese and Canadian unpenalised slopes also match `replay/aggregate_results/performance_main.csv`, and the ridge slopes match `CTO_work/revision_stats/calibration.csv`. For a patient-level check of the Swedish unpenalised slope, restore the public probe annotations and GSE37745 expression matrix using the archive's main README, install statsmodels and run:

```text
python check_three_cohorts.py --sweden "<GSE37745_series_matrix.txt.gz>" --public "<restored public inputs containing platforms>" --out recovered
```

This optional check verifies the Swedish matrix digest, scores eligible patients using the original TCGA coefficients and fits a 36-month Cox model with Efron ties in statsmodels. The 89 patients include 33 three-year deaths. The Swedish slope (−0.02720691) and its two Wald limits (−0.22657805, +0.17216423) agree with the archived R survival fit to within 1e-8.
