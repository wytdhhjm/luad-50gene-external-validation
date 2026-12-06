# Smoking-adjusted clinical comparator

This post hoc sensitivity analysis asks whether the frozen 50-gene score adds to age, sex, pathological T, pathological N and recorded smoking history. It uses the original US and Canadian external cohorts with paired T and N. The outcome is all-cause mortality by 36 months.

## Data and timing

The GDC cases endpoint supplies `submitter_id` and `exposures.tobacco_smoking_status` for project `TCGA-LUAD`. The GDC dictionary defines this field as self-reported current smoking status and smoking history. The surgical cohorts report `smoking_history` (GSE68465) and `smoking` (GSE50081). We used the recorded history as a proxy for a history available at assessment after resection. The exact interview date relative to surgery was unavailable. We used no subsequent treatment, recurrence, disease-status update or follow-up exposure as a predictor. The source variables and all applied label mappings are listed in the script. Unknown statuses were excluded. Former smoking combined all reported cessation durations. A record with a discordant history would terminate the analysis.

- [GDC cases API](https://api.gdc.cancer.gov/cases)
- [GDC exposure dictionary](https://api.gdc.cancer.gov/v0/submission/_dictionary/exposure)
- [US series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68465)
- [Canadian series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50081)

## Comparison

The TCGA training set contained 367 of 383 original participants, with 79 deaths by 36 months. Six lacked paired T/N. Another ten lacked smoking status. The US evaluation included 160/165 (35 deaths) and the Canadian evaluation 115/127 (25 deaths). The 17 external exclusions all had unknown smoking status. Expression standardisation used each original eligible expression cohort before restricting the comparison to complete cases. The same external patients and censoring estimates contributed to every model pair.

Both models estimate clinical coefficients from TCGA with Efron Cox partial likelihood and a separate 36-month Breslow baseline hazard. Covariates are age in years, male sex, T2 and T3/4 relative to T1, node-positive versus N0, and two smoking indicators (former and current relative to never). The augmented model uses the original 50 TCGA coefficients with the resulting molecular score entered as an offset of one. No external outcomes were used to fit, tune or recalibrate the coefficients or baseline. The analysis design and choice of comparison followed the original external assessments.

`TN_matched` and `TN_matched_genes` omit the two smoking terms while using the same 367 TCGA patients. `TN_original` and `TN_original_genes` replay the 377-patient fits in the manuscript on the 275 matched external patients. The script independently checks the original clinical coefficients and baseline hazards against the archived R estimates (absolute tolerance 1e−8).

| Evaluation | Patients | Change in AUC (95% interval) | Change in Brier score (95% interval) |
| --- | ---: | ---: | ---: |
| US | 160 | +0.073 (−0.008 to +0.158) | −0.0083 (−0.0178 to +0.0013) |
| Canada | 115 | +0.021 (−0.052 to +0.102) | −0.0040 (−0.0158 to +0.0082) |
| Sample-size-weighted within-cohort changes | 275 | +0.051 (−0.007 to +0.112) | −0.0065 (−0.0140 to +0.0010) |

Each difference compares the smoking-adjusted model plus genes with its matched clinical comparator. Confidence intervals are 2.5th and 97.5th percentiles of 2,000 paired patient bootstrap replicates per cohort. Each replicate estimates a new marginal censoring distribution. Aggregation uses the original sample sizes of 160 and 115 and independent resamples in the two cohorts, conditional on the TCGA fits. Positive AUC differences and negative Brier differences favour adding the genes. The intervals included zero for both outcomes. On the same patients, the matched models omitting smoking gave weighted differences of +0.055 in AUC and −0.0077 in Brier. Comparing the 275-patient analysis with the main 292-patient result also changes who is evaluated. The matched 275-patient contrasts isolate the change in model specification from the change in the evaluated population.

The TCGA sample table contains no observed grade among its 566 rows. Grade is recorded for 161/165 eligible US cases and is absent from the Canadian series matrix. The US eligible cases all had negative margins. A clinical benchmark incorporating grade, functional status, comorbidity, lymphovascular invasion, pleural invasion and treatment decision-making remains untested.

## Replay

Use Python 3.11 with NumPy 2.2.6, pandas 2.3.0, SciPy 1.15.3, statsmodels 0.14.4 and requests. Prepare the corrected raw replay and model outputs following the project reproduction instructions. Pass its root with `--raw-run`. The script requires the release directory structure and existing score and metadata utilities. It retains participant data in memory and writes aggregate CSVs, fitted parameters and a source checksum record alongside the script.

```text
python luad_revision_20261201/CTO_work/preapproval_clarification/clinical/smoking_benchmark.py --raw-run PATH_TO_CORRECTED_REPLAY
```

`sources.json` fingerprints the input files and the canonical GDC case-to-smoking-category map checked on 2 December 2026. The script stops if this mapping has changed. To retain that exact public-source mapping outside the release directory, pass `--gdc-cache PATH_TO_LOCAL_JSON` on the first online run. An existing snapshot is read and verified without an HTTP request. Adding `--offline` requires a pre-existing valid snapshot. SHA-256 for the canonical, UTF-8 JSON mapping is `1d6223d3b908d57c40d396a478bdd010942c3ae40d729b237075f143f2af76b8`. The submitted files provide the query and hashes; the patient-level snapshot and the corrected raw-run inputs must be obtained separately. Running from the saved snapshot with Python network connections disabled reproduced all five result CSVs and the source checksum record byte for byte.

`flow.csv` gives the eligibility counts, `parameters.csv` gives the fitted coefficients and hazards, `performance.csv` gives the external absolute AUC and Brier scores, and `contrasts.csv` gives every paired difference.

For an independent implementation of the extended clinical fits, add `--rscript PATH_TO_RSCRIPT` with the R survival package installed. `check_smoking_fit.R` re-estimates both models from the TCGA training rows received on standard input. `reference_checks.csv` records all 14 free clinical coefficients and both baseline hazards from R and Python. The largest absolute difference in this run was 1.1e-12.
