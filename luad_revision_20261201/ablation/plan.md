# Why did the 50-gene model fail outside TCGA?

This is a post hoc diagnostic study of the revised paper. The clinical and unpenalised top-50 results in the four external cohorts were already known. The comparisons below were specified before the new fits were evaluated. The question is which changes to this modelling procedure alter its prediction error in the same patients.

## Comparisons

1. Keep the same 50 TCGA-ranked genes and the same three clinical covariates. Compare a Cox model with an unpenalised coefficient for every gene to a Cox model with an L2 penalty only on the gene coefficients. Clinical coefficients are re-estimated in both fits. The primary contrast is the paired 36-month Brier difference (ridge minus unpenalised). Negative values mean lower error after shrinkage.
2. Compare the tuned ranked panel with the original clinical benchmark. A reduction relative to an overfitted model can coexist with negligible incremental value over clinical information. Report paired AUC as a secondary measure and calibration slopes as diagnostics.
3. Draw 50 panels of 50 genes each uniformly without replacement within each panel from the same 12,414 measurable genes, using seed 20261201. Use the same patients, clinical terms and two fitting methods for these panels. Compare ranked versus random at zero penalty and at the ranked panel's selected penalty. In addition, tune a common penalty for the random-panel procedure using its mean validation loss across panels. Summarise the distribution over panels in each population. The panels share patients and do not supply independent clinical replications.
4. As a separate diagnostic, the unpenalised top-50 fit also re-estimates age, sex and stage coefficients. Cross those three coefficients (from the clinical fit or the top-50 fit) with inclusion or removal of the frozen top-50 molecular contribution. Estimate a Breslow baseline in TCGA for each of the four combinations. Compare external Brier scores while changing one coefficient block at a time. Keep these contrasts descriptive.

## Development and testing

Use the original 383 TCGA stage I–II patients. Use five folds stratified on death by 36 months. At each split, redo all 12,414 single-gene Cox Wald rankings within the training fold, select 50 genes, and score its held-out patients using the training fold's gene means and standard deviations. Select penalties on held-out 36-month IPCW Brier loss using training-fold censoring estimates, then refit on the full development cohort. Fix the grid at 0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100 and the clinical-only limit. Resolve exact ties in favour of stronger shrinkage. The tuning estimates describe model selection. The external comparisons provide the performance evidence.

Use the original molecular preprocessing convention in each target batch. Evaluate on GSE68465 (MSKCC/DFCI), GSE31210 and GSE50081, then separately on the previously studied post hoc Swedish cohort GSE37745. Keep paired 95% intervals at the cohort level. Summarise original-cohort differences using the original random-effects estimator and modified Knapp–Hartung intervals for three studies. Use one primary metric and contrast. Remaining contrasts, ranking overlaps, random-panel distributions and calibration slopes are descriptive or secondary. External outcomes must not enter panel selection or penalty tuning.

## Interpretation

If shrinkage lowers Brier error for the same ranked panel, fitting large unpenalised gene coefficients contributes to its failure in these data. The residual difference from clinical and the comparisons against random panels show how much prediction the selected genes contribute after that change. The study can distinguish modelling choices within this procedure. It cannot identify the biological reason for a failure to transport or establish a useful clinical assay without further evidence.
