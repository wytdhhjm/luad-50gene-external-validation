# Reproduce the principal results in Table S20E

Start in the extracted Online Resource 2 directory containing `MANIFEST.sha256`. The root README gives the commands to verify this manifest, restore the 13 original inputs, prepare the aligned expression and clinical files, run the corrected development analysis, and retrieve the public GSE72094 and TRACERx data. Keep the public record filenames and the five TRACERx inputs, including `sampleOverview.txt` for specimen selection. Use separate directories for the corrected development run, Moffitt matrix and annotation, and TRACERx. The Moffitt directory should contain `GSE72094_series_matrix.txt.gz` and `GPL15048_full.soft`. If the original compressed series matrix has a different local name, pass its path with `--moffitt-matrix`. The program verifies its digest before any scoring.

The recorded environment used Python 3.11.9 with NumPy, pandas and SciPy, and R 4.6.1 with glmnet, survival, riskRegression and fst plus their dependencies. Install these in the libraries visible to the chosen Python and R executables. The root README and the TRACERx instructions give versions and preparation details. On Windows, R needs a UTF-8 locale that can read the original Chinese path names. The verification run used the locale `Chinese (Simplified)_China.utf8` for `LANG`, `LC_ALL` and `LC_CTYPE`.

From the archive root, run the following after substituting your cache directories. The command writes an aggregate JSON report on success. Intermediate patient predictions and outcomes are processed in a temporary working directory.

```powershell
$auditScript = "luad_revision_20261201/CTO_work/preapproval_clarification/audit/replay_key_results.py"
python $auditScript --corrected-run "<corrected-development-run>" --moffitt "<Moffitt-cache>" --tracerx "<TRACERx-cache>" --rscript Rscript --report "./replay_local.json"
```

Compare the result with `replay_results.json` in this directory. The checks below use paths relative to `luad_revision_20261201`.

| Check | Input and independent comparison | Recorded result |
| --- | --- | --- |
| Original inputs and alignment | Compare restored bytes with `replay/audit/raw_sources_sha256.csv`. Match raw TCGA records to the corrected extract by patient and gene via `replay/scripts/check_alignment.py`. | 13 source digests matched. All 10,439,700 expression entries agreed at export precision. This catches the one-column shift corrected during preparation. |
| Performance of the original models | Calculate AUC and Brier from the corrected run's patient predictions and compare with its R estimates and `replay/audit/performance_check.csv`. | 40 cohort–model pairs reproduced. |
| Fixed 50-gene refit | `refit_fixed.R` refits the released panel at the reported penalty and reconstructs its uncentred Breslow baseline from the TCGA risk sets. It compares both with `ablation/results/`. | 383 patients, 82 three-year deaths, 53 coefficients. Maximum coefficient discrepancy was below 0.000000000001. The 36-month cumulative baseline hazard was 0.0698021440795084. |
| Three-cohort pooled Brier contrasts | Recalculate the random-effects means and modified Knapp–Hartung intervals from the cohort estimates and standard errors in `ablation/results/contrasts.csv`. | Ridge minus clinical −0.00325 (95% CI −0.02678 to +0.02028). Ridge minus unpenalised −0.10815 (−0.17221 to −0.04410). |
| Moffitt | `challenge_20261202/moffitt/validate.py` reconstructs the frozen scores from the matrix and probe annotation, repeats 2,000 paired resamples, and runs the R check. | 321 patients. Maximum absolute R–Python risk discrepancy below 0.000000000001. The metrics and intervals matched the distributed tables. |
| TRACERx | `challenge_20261202/tracerx/extract.R` selects the surgical specimens and `evaluate.py` scores them. `verify.R` checks the eight model-specific point estimates independently. | 129 patients. Four contrasts and their 2,000-resample intervals reproduced. All eight R point estimates agreed within 0.00000001. The report records the five input hashes. |

The neighbouring `clinical`, `single_patient` and `stability` READMEs provide the commands for the smoking-adjusted comparator, fixed-reference individual scoring, and outcome bounds and event-deletion analyses. Each lists its own inputs and aggregate checks.
