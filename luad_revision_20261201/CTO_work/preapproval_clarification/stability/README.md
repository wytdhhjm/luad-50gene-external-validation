# Stability of the Moffitt and TRACERx contrasts

These post hoc checks use the frozen TCGA coefficients and the same 321 Moffitt and 129 TRACERx patients as the original comparisons. Each comparison pairs risks from the clinical and molecular models for the same patients. A negative difference in Brier score and a positive difference in cumulative/dynamic AUC favour the molecular model.

## Reproduction

Use Python 3.11 or later with NumPy and pandas. Obtain the full GSE72094 matrix and GPL15048 platform annotation as described in `challenge_20261202/moffitt/README.md`. Prepare `selected.csv` using the public data and extraction script in `challenge_20261202/tracerx/README.md`. From this directory run

```sh
python check_stability.py --moffitt GSE72094_series_matrix.txt.gz --platform GPL15048_full.soft --tracerx selected.csv --out recovered
```

The script verifies the GEO matrix and annotation checksums and reconstructs risks from the archived coefficients and baseline hazards. All ten full-sample AUC and Brier contrasts agree with the original 24- and 36-month calculations to within 1e-10. Only aggregate results are written.

## Incomplete follow-up

`brier_bounds.csv` gives the sharp limits of the empirical completed-cohort Brier difference at each horizon with predictions held fixed. For a patient censored before the horizon, calculate the difference in squared errors with death coded first as 0 and then as 1. Summing the smaller differences for all such patients gives the minimum, and summing the larger differences gives the maximum. The observed outcomes of all other patients enter both sums unchanged. Divide each sum by the full cohort size. Every point estimate at the extrema is attainable under the corresponding assignment of missing outcomes. For TRACERx the script also enumerates all assignments and directly calculates their Brier differences. These ranges describe incomplete follow-up in the observed patients. Sampling uncertainty is reported separately using paired bootstrap intervals.

At Moffitt the 36-month Brier difference ranged from −0.04296 to +0.02347 across possible outcomes for 190 early-censored patients. At 24 months the range was −0.01700 to −0.00018 for 62 early-censored patients. For comparison, Table S18 gives 36-month estimates under covariate-dependent censoring of −0.01365 (95% bootstrap CI −0.02644 to −0.00032) for Brier score and +0.06967 (+0.00271 to +0.13854) for AUC. This model uses age, sex, stage and the molecular score. Differences under censoring associated with unobserved prognostic factors remain undetermined at three years.

## Influence of each three-year death

`event_deletion.csv` reports leave-one-death-out estimates for 26 runs per model pair in TRACERx. Each run omits a different patient who died by three years and recalculates the reverse Kaplan–Meier censoring weights and paired performance metrics on the remaining 128 patients. Expression scaling, selected tumour regions, fitted coefficients and patient risks are fixed across runs. For age, sex and stage the range of differences was +0.0765 to +0.1095 for AUC and −0.01717 to −0.01354 for Brier score. For age, sex and pathological T and N the differences were +0.1087 to +0.1466 and −0.01263 to −0.00908. Each range describes the influence of a single observed death. The paired bootstrap interval for the T/N Brier difference was −0.02382 to +0.00082. These analyses condition on availability of tumour RNA and leave the 47 clinically eligible patients without RNA outside the comparison.
