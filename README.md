# Incremental value of a 50-gene expression score for three-year mortality in patients with resected stage I–II lung adenocarcinoma: a multicohort study

Yitao Wu · School of Basic Medical Sciences, Xinjiang Medical University · [ORCID](https://orcid.org/0009-0003-5875-3961)

This repository contains the analysis code, model coefficients, 36-month baseline hazards and aggregate results for a multicohort evaluation of postoperative lung adenocarcinoma prognosis. The clinical comparator uses age, sex and stage. A second analysis uses pathological T and N. The expression model was fitted in TCGA. The U.S., Japanese and Canadian cohorts prompted the ridge refit and were then reassessed. The Moffitt and UK TRACERx cohorts were scored with the frozen model.

## Run a synthetic example

With Python 3.11 and its packages available, run these commands from the repository root.

```console
python -m pip install -r requirements.txt
python luad_revision_20261201/CTO_work/revision_stats/predict_ridge.py
```

The example calculates one hypothetical patient's 36-month risk from a synthetic profile set to the published Canadian reference means. It checks that an equivalent input on the untransformed scale gives the same risk. The example prints `0.21381577`. Platform annotation, assay preprocessing and the choice of an appropriate reference are inputs to this calculation.

## Missing three-year outcomes

The [follow-up analysis](followup/README.md) gives the complete-outcome ranges for the paired Brier score, AUC and deaths captured in two equal-sized lists. It includes [seven cohort summaries](followup/aggregate.csv), a synthetic example and exhaustive checks on small samples. Run `python followup/bounds.py --example` or `python followup/test_bounds.py -v` from the repository root. Both commands use only the Python standard library.

## Results and model parameters

| Material | Location |
| --- | --- |
| 50 gene coefficients, three clinical coefficients and baseline hazard for the jointly fitted model | [Coefficients](luad_revision_20261201/ablation/results/coefficients.csv) and [baselines](luad_revision_20261201/ablation/results/baselines.csv), model identifier `ranked50_ridge` |
| Pathological T/N models with and without the frozen expression-score offset | [Clinical coefficients](luad_revision_20261201/pathology/results/coefficients.csv) and [baseline hazards](luad_revision_20261201/pathology/results/baseline.csv) |
| Original three cohorts, paired contrasts and uncertainty | [Cohort estimates](luad_revision_20261201/CTO_work/preapproval_clarification/meta/cohort_contrasts.csv) and [pooled intervals](luad_revision_20261201/CTO_work/preapproval_clarification/meta/pooled_intervals.csv) |
| Moffitt and UK TRACERx evaluation | [Moffitt estimates](luad_revision_20261201/challenge_20261202/moffitt/metrics.csv) and [UK estimates](luad_revision_20261201/challenge_20261202/tracerx/contrasts.csv) |
| Exploratory comparison including predominant histological pattern in TRACERx | [Analysis and aggregate results](luad_revision_20261201/CTO_work/pathology_revision/analysis/) |
| Full instructions, source accessions, software versions, checksums and execution order | [Reproduction guide](REPRODUCING.md) |

The working analyses use R and Python. The restoration commands in the guide obtain cohort data from their original repositories. Use each source under its applicable access and reuse conditions. Individual patient records, expression matrices and individual predictions are generated locally. The bundled NCBI human Gene catalogue provides frozen identifier mappings. Plans retain the timing of the original analyses. The repository creation date records public packaging and does not establish prospective registration.

The alignment check compares the full processed TCGA matrix with the source. The release reports aggregate errors. The French eligibility check verifies the clinical stage and number of exclusions using locally restored data. Folder names preserve the relative imports and file locations used by the analysis scripts.
