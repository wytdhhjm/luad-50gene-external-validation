# Reproducing the lung adenocarcinoma prediction analysis

## Contents

Table S21 reports the post hoc TRACERx comparison with whole-tumour predominant histology. Its analysis plan, source and linkage checks, frozen-coefficient offsets, cross-fitting and paired bootstrap code, independent point-estimate check and aggregate results are in `luad_revision_20261201/CTO_work/pathology_revision/analysis/`. See that folder's README for the reproduction commands.

For a minimal 36-month prediction example, run `python luad_revision_20261201/CTO_work/revision_stats/predict_ridge.py` from the repository root. The function accepts age, sex, stage, 50 named expression measurements on their stated assay scale, and matching reference means and sample standard deviations. Its demonstration uses synthetic inputs.

The `revision_stats` directory contains the calibration, ascertainment, baseline and 24-month analyses. The `revision_biology` directory contains the Hallmark enrichment, program-score comparisons, gene-selection stability and EGFR subgroup results. Their READMEs describe how to regenerate the inputs and aggregate outputs. Start with the corrected replay of the TCGA expression matrix.

The archive was packaged on 2 December 2026. The local plans and Table S20A describe when the analyses were specified.

The corrected analysis uses TCGA-LUAD for model development, three external cohorts (US, Japan and Canada) for the original pooled comparison, and separate Swedish and French cohorts. Later checks examined the fixed cohort mixture beyond pathological T and N and the frozen models in Moffitt GSE72094 and UK TRACERx. Aichi GSE13213 was screened for eligibility and assay coverage. Public study identifiers, software versions, data-recovery commands and model-fitting commands appear below. The archive includes model parameters and aggregate results. The scripts regenerate patient-level working files locally from the public releases. Four legacy command-line defaults use Rscript on the executable search path for portability.

| Manuscript result | Files inside `luad_revision_20261201/` |
| --- | --- |
| Cohort flow and original clinical model | `replay/aggregate_results/cohort_flow.csv`, `replay/aggregate_results/performance_main.csv`, `external/results/performance.csv`, `clinical_utility/recalibrated/fresh/results/performance.csv` |
| Shrinking the coefficients of the same 50 genes | `ablation/results/contrasts.csv`, `ablation/results/pooled_contrasts.csv`, `ablation/results/component_scores.csv` |
| Locked model for scoring | `ablation/results/coefficients.csv`, `ablation/results/baselines.csv` (model identifier `ranked50_ridge`) |
| Increment beyond separate T and N categories | `pathology/results/contrasts.csv`, `pathology/results/interaction.csv`, `pathology/results/capacity.csv` |
| French ranking and simulated fixed-capacity assessment | `clinical_utility/skill_followup/results/rank_france_paired.csv`, `clinical_utility/skill_followup/results/capacity_summary.csv` |
| French fixed-risk threshold and baseline update | `clinical_utility/recalibrated/fresh/results/classified.csv`, `clinical_utility/recalibrated/fresh/results/movement.csv`, `clinical_utility/recalibrated/fresh/results/update_effects.csv` |
| Additional cohorts, calibration and sensitivity to selection, sampling region and molecular score | `CTO_work/open_source_review/numeric/calibration.csv`, `CTO_work/open_source_review/methods/patient_selection.csv`, `region_stability.csv`, `region_performance.csv` and `component_review.csv` in the methods directory |

## Verify the contents and prepare the software

Start PowerShell in the repository root, which contains this guide and MANIFEST.sha256. Verify every listed file before running any analysis.

~~~powershell
Get-Content -LiteralPath MANIFEST.sha256 -Encoding utf8 | ForEach-Object {
    $expected, $member = $_ -split '  ', 2
    if ((Get-FileHash -LiteralPath $member -Algorithm SHA256 -ErrorAction Stop).Hash -ne $expected) {
        throw "Checksum mismatch for $member"
    }
}
~~~

The frozen analysis used Python 3.11.9 and R 4.6.1. Use an isolated Python environment. Make `python` and `Rscript` available to PowerShell. The commands below reproduce the recorded environment.

~~~powershell
python -m pip install -r requirements.txt
~~~

To regenerate the two main figures and supplementary Figure S3, run the following command in the repository root. It reads the released aggregate results and writes `Fig1.eps` and `Fig2.eps` to `luad_revision_20261201/CTO_submission/`, the corresponding PNGs to `luad_revision_20261201/CTO_work/`, and `FigS3.png` to `luad_revision_20261201/CTO_work/revision_stats/`. The EPS files carry the rendering date in their metadata.

~~~powershell
python luad_revision_20261201/CTO_work/make_figures.py
~~~

## Recover the public data and refit the models

Use an empty `raw-run` directory alongside the extracted revision. The Python preparation scripts locate the project from their own `scripts` directory. The R analysis uses its current working directory. The following layout satisfies both conventions.

```powershell
$revision = (Resolve-Path ./luad_revision_20261201).Path
$rawRun = Join-Path (Get-Location) "raw-run"
New-Item -Path "$rawRun/scripts" -ItemType Directory -Force | Out-Null
Copy-Item "$revision/replay/scripts/prepare_clinical.py","$revision/replay/scripts/prepare_expression.py","$revision/replay/scripts/main_analysis_v2.R" -Destination "$rawRun/scripts"
python "$revision/replay/scripts/restore_inputs.py" "$rawRun"
```

The restoration script checks all 13 original input files against `replay/audit/raw_sources_sha256.csv` and reuses locally available files that pass verification. It retrieves the three TCGA tables from cBioPortal Datahub commit `86690e1ed9752b1dcd50b5657f5f05eafa4b6b78`, downloads the three GEO series matrices, extracts two Bioconductor 3.13.0 chip annotation databases and downloads the four Shedden GMT files from MSigDB. For the date-dependent NCBI human gene catalogue it copies the frozen `replay/resources/Homo_sapiens.gene_info.gz`. A changed source triggers a checksum error naming the specific file. The input links and hashes also support manual restoration. [cBioPortal study](https://github.com/cBioPortal/datahub/tree/86690e1ed9752b1dcd50b5657f5f05eafa4b6b78/public/luad_tcga_pan_can_atlas_2018) · [GEO](https://www.ncbi.nlm.nih.gov/geo/) · [MSigDB human collection](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp) · [NCBI Gene](https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/)

The model run used R 4.6.1, survival 3.8-6, glmnet 5.1, riskRegression 2026.03.11 and dcurves 0.5.1. Full version information is in `replay/aggregate_results/session_info.txt`. Install these packages and dependencies in an R library visible to `Rscript`, or place the library in `raw-run/Rlibs`. To refit the models and repeat the 200 bootstrap resamples, run the following commands in the same PowerShell session.

```powershell
Push-Location "$rawRun"
python scripts/prepare_clinical.py
python scripts/prepare_expression.py
python "$revision/replay/scripts/check_alignment.py" "$rawRun" "$rawRun/checks"
$env:LC_ALL = 'Chinese_China.utf8'
$env:LANG = 'Chinese_China.utf8'
Rscript --vanilla --encoding=UTF-8 scripts/main_analysis_v2.R 200
Pop-Location
$processed = Join-Path "$rawRun" "分析数据"
$models = Join-Path "$processed" "modeling_v2"
python "$revision/replay/scripts/check_performance.py" "$models" "$rawRun/checks"
```

The fit produces `分析数据/modeling_v2/predictions_36m.csv`, model coefficients, cumulative baseline hazards and aggregate scores. The independent Python check calculates the paired model groups’ three-year AUCs and Brier scores from those predictions and checks them against the R output. The corrected data contain 383 stage I–II TCGA development patients, and the original three external cohorts together contain 496 patients and 80 deaths by three years.

## Apply the frozen models in Sweden

```powershell
$externalResults = Join-Path "$rawRun" "GSE37745_results"
python "$revision/external/validate.py" --project-root "$rawRun" --analysis-data "$processed" --model-dir "$models" --matrix "$rawRun/公共数据/GSE37745/GSE37745_series_matrix.txt.gz" --download --out "$externalResults"
```

The command verifies the fourth GEO matrix against its published release hash in this package, applies the fitted models and writes aggregate scores. Expected checks are 89 eligible patients, 33 deaths by three years, seven evaluated models, and recovery of individual predictions for the GSE50081 reference cohort. [GSE37745](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37745)

## Refit and evaluate the 50-gene model comparison

The model comparison uses the corrected TCGA expression, outcomes and rankings, the original clinical and top-50 reference outputs, and the same four external cohorts. Run the fit first and point the external scorer at its coefficients and baseline hazards. The fit, scoring output and patient-level working files go into separate directories.

```powershell
$ablationFit = Join-Path "$rawRun" "ablation-fit"
$ablationScores = Join-Path "$rawRun" "ablation-scores"
$componentResults = Join-Path "$rawRun" "ablation-components"
$ablationPrivate = Join-Path "$rawRun" "ablation-private"
Rscript --vanilla --encoding=UTF-8 "$revision/ablation/fit.R" "$rawRun" "$ablationFit" "$ablationPrivate"
python "$revision/ablation/score.py" --analysis-data "$processed" --model-dir "$models" --project-root "$rawRun" --matrix "$rawRun/公共数据/GSE37745/GSE37745_series_matrix.txt.gz" --fit-dir "$ablationFit" --reference-sweden "$externalResults/performance.csv" --out "$ablationScores"
python "$revision/ablation/component_check.py" --raw-run "$rawRun" --swedish-matrix "$rawRun/公共数据/GSE37745/GSE37745_series_matrix.txt.gz" --out "$componentResults"
```

The training code uses the 36-month Brier score in TCGA to select the ridge penalty and repeats ranking and tuning in a five-outer-fold, four-inner-fold evaluation of the ranked panel. The scoring code applies 153 frozen models and compares their predictions in the same patients. The original three external cohorts contribute to the pooled contrast. Sweden is reported separately. The component check exchanges the original model's clinical and gene coefficients and recomputes its baseline hazard in TCGA. The analysis plan is in `ablation/plan.md` and the frozen estimates are in `ablation/results/`.

In a separate scratch directory, the three commands above regenerated all 13 training CSVs, six external validation CSVs and two component-check CSVs byte for byte using the recorded software and corrected source data. The external scorer also passed 80 numerical checks. The random-panel summaries count panels evaluated in shared patients. The patient-level working files remain in the raw-run workspace.

## Prepare a working copy with the newly fitted results

Make a separate copy of the analysis folder in the raw analysis workspace. The following commands replace only the aggregate input files used in that copy. Retain the extracted release as the numerical reference.

```powershell
$rebuilt = Join-Path "$rawRun" "luad_revision_20261201"
Copy-Item -Recurse "$revision" -Destination "$rebuilt"
Get-ChildItem -File "$rebuilt/replay/aggregate_results" | ForEach-Object {
    Copy-Item (Join-Path "$models" $_.Name) -Destination $_.FullName -ErrorAction Stop
}
Get-ChildItem -File "$rebuilt/external/results" | ForEach-Object {
    Copy-Item (Join-Path "$externalResults" $_.Name) -Destination $_.FullName -ErrorAction Stop
}
Get-ChildItem -File "$rebuilt/ablation/results" | ForEach-Object {
    $sources = @((Join-Path "$ablationFit" $_.Name), (Join-Path "$ablationScores" $_.Name), (Join-Path "$componentResults" $_.Name)) |
        Where-Object { Test-Path -LiteralPath $_ -PathType Leaf }
    if (@($sources).Count -ne 1) { throw "Expected one regenerated copy of $($_.Name)" }
    Copy-Item -LiteralPath $sources -Destination $_.FullName -ErrorAction Stop
}
```

## Replay recalibration, risk ranking and assessment decisions

Continue in the same PowerShell session. Retrieve the French matrix and check its SHA-256 against the frozen reference in `clinical_utility/recalibrated/fresh/results/source_checks.json`. The clinical predictors and characteristics, three-year survival outcomes and RMA expression matrix are in the same file. [GSE30219](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30219) · [Official series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30219/matrix/GSE30219_series_matrix.txt.gz)

```powershell
$swedishMatrix = Join-Path $rawRun "公共数据/GSE37745/GSE37745_series_matrix.txt.gz"
$frenchFolder = Join-Path $rawRun "公共数据/GSE30219"
New-Item -ItemType Directory -Force -Path $frenchFolder | Out-Null
$frenchMatrix = Join-Path $frenchFolder "GSE30219_series_matrix.txt.gz"
$frenchSource = Get-Content -Raw -Encoding utf8 "$revision/clinical_utility/recalibrated/fresh/results/source_checks.json" | ConvertFrom-Json
if (-not (Test-Path -LiteralPath $frenchMatrix)) {
    Invoke-WebRequest -Uri $frenchSource.matrix_url -OutFile $frenchMatrix
}
if ((Get-FileHash -LiteralPath $frenchMatrix -Algorithm SHA256).Hash -ne $frenchSource.matrix_sha256) {
    throw "GSE30219 file differs from the deposited series matrix used for this release."
}
$rscriptExe = (Get-Command Rscript -ErrorAction Stop).Source
$utility = Join-Path $rebuilt "clinical_utility"
$localUpdate = Join-Path $utility "recalibrated"
$rankAnalysis = Join-Path $utility "skill_followup"
$privateOof = Join-Path $rawRun "local_calibration_oof.csv"
python "$utility/decision.py" --raw-run "$rawRun" --matrix "$swedishMatrix"
python "$utility/targeted.py" --raw-run "$rawRun" --matrix "$swedishMatrix" --rscript "$rscriptExe"
python "$localUpdate/local_analysis.py" --raw-run "$rawRun" --matrix "$swedishMatrix" --verification-input "$privateOof"
& $rscriptExe --vanilla "$localUpdate/verify_local.R" "$privateOof" "$localUpdate/results" "$rawRun/Rlibs"
python "$localUpdate/fresh/grenoble.py" --raw-run "$rawRun" --sweden "$swedishMatrix" --matrix "$frenchMatrix" --rscript "$rscriptExe"
python "$localUpdate/historical_reference.py" --raw-run "$rawRun" --sweden "$swedishMatrix" --france "$frenchMatrix"
python "$rankAnalysis/rank_france.py" --raw-run "$rawRun" --matrix "$frenchMatrix"
python "$rankAnalysis/capacity.py" --raw-run "$rawRun" --sweden "$swedishMatrix" --france "$frenchMatrix"
python "$rankAnalysis/test_burden.py" --raw-run "$rawRun" --sweden "$swedishMatrix" --france "$frenchMatrix"
```

The four historical cohorts contribute 585 patients to the baseline update transported to France. The French cohort contributes 84 eligible patients, 25 deaths and complete outcome status at three years. Its clinical and clinical-plus-ridge AUCs (0.566 and 0.772) reproduce under the original and transported baselines. With the same 17 assessment places, the models identify six and nine patients who died by three years. At a fixed 20% predicted-risk threshold, the ridge model flags 50 patients before the baseline change and 20 afterwards. Among the 30 who fell below the threshold, 12 died and 18 survived by three years. The corresponding change in net benefit was −8.93 per 100 patients (paired 95% CI −18.46 to −0.60). The capacity analysis ranks patients for a fixed number of places. The risk-threshold analysis allows the number of referrals to vary. The underlying counts and contrasts are in `clinical_utility/skill_followup/results/` and `clinical_utility/recalibrated/fresh/results/`.

During validation of the frozen release, the nine decision-analysis and independent-check commands above ran in a separate working copy using the corrected raw-run data, the two downloaded matrices and the recorded R packages. All 33 files in the four `clinical_utility/**/results` directories (cohort aggregates and source checks) matched the distributed files byte for byte.

## Compare clinical and molecular prediction after pathological T and N staging

Use the same corrected TCGA and GEO inputs and the refitted 50-gene model from the preceding steps. The field audit reads the cBioPortal clinical patient table and deposited GEO sample characteristics. Separate pathological T and N categories were available for 377 of 383 TCGA patients (81 deaths by three years) and for all 376 eligible US, Canadian and French patients (89 deaths). Japan and Sweden supplied grouped stage without separate T and N. No source table in the audit supplied tumour diameter in millimetres.

On the same 377 TCGA patients, fit the coarse stage I/II and separate T/N clinical models, each with and without the archived gene score as a fixed offset. Freeze the four sets of fitted clinical coefficients and baseline hazards and score the external patients. The paired contrasts in the release retain every cohort with the required pathology.

```powershell
$pathology = Join-Path $rebuilt "pathology"
$pathologyPrivate = Join-Path $rawRun "pathology-private"
python "$pathology/compare.py" --raw-run "$rawRun" --sweden "$swedishMatrix" --france "$frenchMatrix" --rscript "$rscriptExe" --export-private "$pathologyPrivate"
python "$pathology/capacity_check.py" --predictions "$pathologyPrivate/predictions.csv"
```

The first command produces the field audit, coefficients, baseline hazards, sample flow, performance, contrasts, change in increments and numerical checks in `pathology/results/`. The temporary patient-level predictions support the second command, which reproduces the fixed assessment-capacity comparison. The 50 genes increased AUC over the clinical T/N model by 0.060 in the US, 0.078 in Canada and 0.220 in France. In France the models identified seven and nine three-year deaths using the same 17 assessment places.

Re-running the model fits, scoring, bootstrap and capacity analysis into an empty results directory reproduced all nine pathology CSV files byte for byte. The 64 numerical checks include comparisons with R riskRegression, direct re-scoring of expanded bootstrap samples and recovery of the original models' archived performance.

Compare `performance_main.csv` and `pooled_external.csv` to the released aggregates for the original three cohorts, `external/results/performance.csv` for Sweden, `ablation/results/contrasts.csv` for the 50-gene comparison, and `clinical_utility/skill_followup/results/` for the ranking and capacity outputs. Floating-point output can vary with platform and package versions.

## Sensitivity to cohort composition and assay reference (S14)

The fixed Canadian expression-reference check is generated by `clinical_utility/recalibrated/historical_reference.py` above. Review `clinical_utility/recalibrated/results/historical_expression_only.csv` for contrasts of fixed versus target-adaptive scaling at the same Canadian baseline and 20% threshold. Review `canadian_probe_reference.csv` in the same directory for the Canadian probe and scale assigned to each gene.

Run the fixed-cohort-mixture analysis after the pathology step above has exported its local patient predictions. Use the scripts distributed in this archive, the same six original predictions in each patient and the archived point estimates. The two mixtures include the US and Canada, or the US, Canada and France. Three-year AUC and Brier differences and yield at equal assessment capacity are estimated by independent paired patient bootstraps within cohorts. The supplement includes the input checksum and aggregate numerical checks.

~~~powershell
$revision = (Resolve-Path ./luad_revision_20261201).Path
$later = Join-Path $revision "challenge_20261202"
python "$later/sensitivity/sensitivity.py" --predictions "$pathologyPrivate/predictions.csv" --output "$rawRun/sensitivity-results"
~~~

## Later frozen-model tests and coverage screen (S15)

All three candidates in the earlier public-data screen with at least 80 eligible patients and at least 10 deaths by 36 months entered the molecular evaluation or coverage check. GSE26939 had 72 eligible patients, and matching the two screened cBioPortal CPTAC releases yielded nine patients with both early-stage disease and recorded overall survival time and status. The screening counts and source files are listed in `public_cohort_screen_20261130/eligibility.csv` and `public_cohort_screen_20261130/sources.csv`.

Work from the directory containing this README. Keep public downloaded inputs and any local patient extracts in a separate cache. Moffitt and TRACERx include modeled results. Both aggregated comparisons use fixed TCGA model parameters, target-batch standardisation and 2,000 paired bootstrap samples. Aichi provides a complete-panel eligibility audit.

| Population | Study data and eligibility | Replication instructions and results |
| --- | --- | --- |
| Moffitt GSE72094, GPL15048 | [GEO series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE72nnn/GSE72094/matrix/GSE72094_series_matrix.txt.gz) and [GEO platform table](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL15048&targ=self&form=text&view=full) | `challenge_20261202/moffitt/README.md`, `metrics.csv`, `stage_censoring.csv` and `audit.json` |
| UK TRACERx | [Transcriptomics archive with linked clinical tables](https://zenodo.org/records/7819449) and [companion clinical release](https://zenodo.org/records/7683605) | `challenge_20261202/tracerx/README.md`, `contrasts.csv` and `support.json` |
| Aichi GSE13213, GPL6480 | [GEO series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE13nnn/GSE13213/matrix/GSE13213_series_matrix.txt.gz) and [GEO platform annotation](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz) | `challenge_20261202/aichi/report.md`, `coverage.csv` and `coverage.json` |

For Aichi, use `python luad_revision_20261201/challenge_20261202/aichi/check.py aichi-cache --download`. The script reads clinical and survival fields from the GEO matrix header and checks both downloads. For Moffitt supply paths to the downloaded matrix and annotation to `validate.py`. For TRACERx use `fetch.py`, `extract.R` and `evaluate.py` in order as specified in the cohort README. Its download requires Python requests and its expression extraction uses the R package fst. Moffitt and TRACERx include independent R score checks using riskRegression and survival. See each directory's analysis plan for timing, inclusion and exclusions.

## Additional analyses of calibration, selection and sampling (S16)

The following post hoc analyses used the same frozen models and the same patients as S15. The 36-month calibration difference in `numeric/calibration.csv` is mean predicted mortality minus Kaplan–Meier mortality, expressed as a proportion. Each of 2,000 paired patient bootstrap samples retains the fixed expression reference and model predictions and re-estimates Kaplan–Meier mortality. Positive differences indicate overprediction. The code also checks the primary paired Brier and AUC contrasts with an alternative interval calculation and reproduces the original three-cohort pooled estimates.

The selection comparison links the full public TRACERx patient table to the scored subset by patient identifier. It reports clinical group sizes, age, sex, stage and follow-up through 36 months. For the regional comparison, the 129 scored patients supplied 297 surgical primary tumour regions. Each alternative region was scored using the mean and standard deviation from the original one-region-per-patient batch. Cohort performance uses one region per patient. The count crossing the 20% illustrative threshold compares all available regions within each patient. For the molecular-component analysis, the ridge clinical coefficients and baseline hazard stay fixed while the patient's molecular score is restored from zero, the mean on the standardised batch scale. The results describe this order of substitution.

Start in the archive root. Follow the Moffitt and TRACERx instructions in S15 to obtain the public source files. Set the cache paths below to the corresponding directories. The TRACERx cache must contain the linked public patient table, the other files fetched by `fetch.py`, and `selected.csv` generated by `extract.R` in that directory. Python 3.11 requires pandas and NumPy. The R commands use fst, survival, riskRegression and metafor. The analysis used fst 0.9.8 and the R and analysis-package versions in `numeric/versions.csv`.

~~~powershell
$revision = (Resolve-Path './luad_revision_20261201').Path
$checks = Join-Path $revision 'CTO_work/open_source_review'
$ukCache = (Resolve-Path './tracerx-inputs').Path
$usCache = (Resolve-Path './moffitt-inputs').Path
$usMatrix = Join-Path $usCache 'GSE72094_series_matrix.txt.gz'
$usAnnotation = Join-Path $usCache 'GPL15048_full.soft'
$ukSelected = Join-Path $ukCache 'selected.csv'
$ukPatients = Join-Path $ukCache '20221109_TRACERx421_all_patient_df.rds'
$usWorking = Join-Path $usCache 's16_moffitt_input.csv'
$results = (New-Item -ItemType Directory -Force -Path './s16-results').FullName

python "$checks/numeric/prepare_moffitt.py" $revision $usMatrix $usAnnotation $usWorking
Rscript --vanilla "$checks/numeric/review.R" $revision $usWorking $ukSelected $results
python "$revision/RR_work/clinical_calibration/frozen_calibration.py" --revision $revision --matrix $usMatrix --annotation $usAnnotation --tracerx $ukSelected --out "$results/frozen_calibration.csv"  # Table S5c
Rscript --vanilla "$checks/methods/patient_selection.R" $ukPatients $ukSelected "$results/patient_selection.csv"
Rscript --vanilla "$checks/methods/region_review.R" $ukCache $revision $results
python "$checks/methods/component_review.py" $revision $ukSelected $usMatrix $usAnnotation "$results/component_review.csv"
~~~

Compare `calibration.csv`, `paired_metrics.csv` and `pooled.csv` with their counterparts in `CTO_work/open_source_review/numeric/`. Compare `patient_selection.csv`, `region_stability.csv`, `region_performance.csv` and `component_review.csv` with the copies in `CTO_work/open_source_review/methods/`. The Moffitt and TRACERx patient-level working inputs stay in the local caches.

## Correction trail

The original TCGA extraction counted one annotation column in a two-annotation-column header. The corrected extractor maps each eligible sample to its named raw column. The public-data alignment command above checks the reconstructed 510-column expression matrix against the raw TCGA table. In `replay/audit/`, `alignment_check.json` records this correction, `performance_check.csv` records independent checks of the corrected scores, and `archived_replay.csv` contains only file hashes from replaying the pre-correction analysis. To also compare the original pre-correction processed files, the historical form accepts the author's original project directory between the raw-run path and the checks output directory.

## Additional analyses and reproduction checks

The code and aggregate outputs for Table S20 are in `luad_revision_20261201/CTO_work/preapproval_clarification/`. The `clinical` folder contains the pathology and smoking comparison. The `single_patient` folder checks individual scoring with the Canadian expression reference. The `stability` folder contains the event-deletion and incomplete-follow-up analyses. The `audit` folder includes the replay commands, fixed-panel refit and numerical checks. The `meta` folder reproduces the four external calibration slopes and the three-cohort pooled comparisons and approximate prediction intervals in Tables S5E and S6C. Each folder contains its own instructions. The root manifest covers all original and added files.
