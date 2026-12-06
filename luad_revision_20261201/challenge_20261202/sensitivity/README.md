# Does the French cohort account for the incremental performance beyond pathological T and N?

In the US and Canadian series, adding the fixed 50-gene score increased the sample-size-weighted mean within-cohort AUC by 0.068 (pointwise 95% percentile interval 0.008 to 0.131). The Brier score difference was −0.0091 (−0.0167 to −0.0013). These estimates cover 292 patients and 64 deaths at three years. Each cohort's individual interval included zero. With Grenoble included, the mean differences were +0.102 (0.045 to 0.160) and −0.0118 (−0.0185 to −0.0049), respectively, in 376 patients with 89 deaths.

The French series increased the estimated average improvement. A smaller improvement in both metrics remained across the US–Canadian case mix. That comparison is post hoc and conditional on two specified cohorts, with weights 165/292 and 127/292; it estimates neither performance in a randomly selected new hospital nor the effect of changing patient care. The clinical comparator here uses pathological T and N fitted in 377 TCGA patients. The original three-cohort comparison used age, sex and stage I/II and a random-effects synthesis.

After inspecting these results, we also combined the existing fixed-capacity outcome. Each model selected the highest-risk fifth within each cohort, rounding up. Selection yielded an estimated change of −0.40 three-year deaths identified per 100 US–Canadian patients (−1.76 to +2.23, 59 places). With France included, the change was +0.22 per 100 (−1.18 to +2.70, 76 places). At these capacities, neither interval established a gain in case yield. Follow-up in France was complete at three years; estimation in the US and Canada used selected patients' Kaplan–Meier mortality. The computation repeated selection and estimation in every bootstrap draw. These results describe a simulation. Survival under score-guided care was not measured.

## Reproduction

Use the released instructions to run `pathology/compare.py --export-private` and create `predictions.csv`. That file contains the six locked model predictions, event status and follow-up times. From the directory containing `luad_revision_20261201`, run

```powershell
python luad_revision_20261201/challenge_20261202/sensitivity/sensitivity.py --predictions path/to/private/predictions.csv
```

The script reuses the same time-to-event scoring code as the original pathology analysis, with independent bootstrap streams for the three cohorts and 10,000 patient resamples per cohort. The first row of each computational draw vector is the observed point estimate. Only the remaining draws contribute to the percentile intervals. The code verifies every cohort and model point against both a separate direct calculation and the previously released performance table. It also checks a patient-multiplicity bootstrap draw by explicitly expanding the duplicated rows. The two available local copies of the regenerated predictions had the same SHA-256 identifier recorded in `checks.json`. The archive distributes aggregate results only. Exact results and participant counts are in `results.csv`.

The individual intervals in this sensitivity analysis use 10,000 draws and can differ slightly from the original 2,000-draw manuscript intervals. Inference is conditional on the fitted models and cohort identities. Intervals are pointwise across the reported accuracy and selection metrics and cohort mixtures.
