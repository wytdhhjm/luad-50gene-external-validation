# Pathology-adjusted external comparison

This post hoc sensitivity analysis was specified after the five-cohort transport study and before computing these pathology-adjusted external estimates. The outcome is all-cause death by 36 months in the original resected stage I–II LUAD populations.

## Comparisons

1. Fit an age, sex, pT and pN Cox model in TCGA cases with paired pathology. Use age in years, male sex, pT2 versus pT1, pT3/4 versus pT1, and pN-positive versus pN0. Fit a second model with the same terms and add the original 50-gene ridge linear predictor as an offset with coefficient one.
2. On exactly those TCGA cases, fit age, sex and original stage II versus I, with and without the same molecular offset. Compare each within-pair gain and compute the paired difference between those gains, detailed minus coarse. Report signed changes for both metrics (higher AUC and lower Brier indicate improvement).
3. Apply the archived clinical and ridge models, including their original baselines, to the identical external cases to connect the new comparisons to the preceding work.

## Data and estimation

Use deposited TCGA pathological T and N or GEO pathological TN fields. Keep original stage groupings for the coarse comparison. Report missingness among all five external cohorts. Patients without paired T/N contribute to the field audit. Fit all four sensitivity models on TCGA cases with both variables available. Within the original eligible batch for each dataset, standardise gene expression with the mean and sample standard deviation and retain the archived gene ordering and ridge weights. In TCGA this reference includes the original 383 patients. Fit clinical coefficients with Efron ties, administratively censor at 36 months, and estimate a separate 36-month Breslow baseline for each fit. Freeze all coefficients and baselines before external scoring.

## Uncertainty and checks

For each external cohort with recorded T/N, calculate cumulative/dynamic AUC and Brier score using marginal inverse-probability-of-censoring weights. Tied deaths precede censorings in the censoring distribution. Draw 2,000 patient-level bootstrap samples per cohort with numpy PCG64 seed 20261201, traversing GSE68465, GSE50081 and GSE30219 in that order. Re-estimate the censoring distribution and apply the same draws to all models and contrasts. Report pointwise percentile 95% intervals conditional on the fitted models and the expression batch reference. Report all cohorts and all planned contrasts. Cohort-specific comparisons are exploratory. External models receive no outcome-based recalibration or tuning.

Compare all point estimates with riskRegression and a second implementation using single-patient weights. Check the original frozen model estimates against the archived U.S., Canadian and French results. Recalculate training baseline hazards from the fit coefficients. Public outputs contain coefficients, baseline hazards, counts and aggregate metrics. The optional --export-private directory holds individual probabilities outside the public analysis tree.
