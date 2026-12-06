# Decision curves for the frozen models

Four external cohorts contributed 585 stage I–II lung adenocarcinoma patients. A positive decision denotes selection for additional assessment when predicted three-year all-cause mortality is at or above a given threshold. This is a hypothetical decision. The datasets record survival, and do not measure the effect of the assessment.

For each threshold from 0.05 to 0.50 in steps of 0.01, the script evaluates the frozen clinical model, the frozen clinical-plus-ridge model, selecting everyone and selecting nobody. With threshold $p$, fraction selected $f$, and Kaplan–Meier survival $S$ at 36 months among the selected patients, net benefit is $f[(1-S)-Sp/(1-p)]$. The value is zero when nobody is selected. A value of 0.01 represents one net true-positive equivalent per 100 patients under the specified decision trade-off.

The focused comparison uses a threshold of 0.20, carried forward from the original manuscript. Within each cohort, 2,000 patient-level bootstrap samples reproduce the sampling variation of the observed cohort while retaining the frozen predictions. All strategies use the same resampled patients, and each sample re-estimates survival in its selected group. The confidence limits are the 2.5th and 97.5th percentiles. Each cohort has a deterministic NumPy random stream from seed 20261201 and its numeric GEO accession. Each stream samples patients in lexicographic sample-identifier order. For these data all 2,000 replicates in each cohort yield an estimate for every strategy and contrast. Confidence intervals are pointwise and conditional on the fitted models.

The survival estimate is defined if the selected group has follow-up to 36 months or its Kaplan–Meier survival has reached zero earlier. Each zero-selection replicate contributes zero net benefit. Any unsupported replicate is marked missing in that strategy and in contrasts that use it. The interval table records the jointly estimable count. All 736 observed curve points were estimable. For the original three cohorts, all 414 existing dcurves points for clinical, all and none were reproduced to within 7 × 10⁻¹⁶. In the Swedish cohort, with complete outcome status at 36 months, all 184 points were also verified against direct counting of true and false positives.

| Output | Contents |
| --- | --- |
| [Decision curves](results/decision_curves.csv) | Cohort, threshold, strategy, patients, number selected and net benefit |
| [Fixed-threshold estimates](results/decision_20.csv) | Absolute net benefits and paired differences for ridge minus clinical, all or none, with 95% intervals and bootstrap counts |
| [Movement across the decision threshold](results/decision_reclassification.csv) | Number moving up, moving down, staying below or staying at/above the threshold. Counts distinguish recorded deaths by 36 months, censoring at or before 36 months and follow-up beyond 36 months |
| [Comparison with the original decision curves](results/decision_reference_checks.csv) | Threshold-level checks for the clinical model and both default strategies in the original external cohorts |

## Reproduction

Use Python 3.11 with NumPy, pandas and SciPy. Run the corrected data and model replay, the separate GSE37745 validation and the fixed-panel ablation first. The raw-run root must contain the regenerated clinical and expression matrices and model predictions under `分析数据`, and the public annotations under `公共数据`. Keep the revision's existing Python source directories in their relative locations. The four output tables contain cohort aggregates.

~~~text
python clinical_utility/decision.py --raw-run CORRECTED_REPLAY_ROOT --matrix GSE37745_series_matrix.txt.gz --fit-dir ablation/results --out clinical_utility/results
~~~
