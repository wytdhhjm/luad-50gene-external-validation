# Reproduce the pathology-adjusted TRACERx sensitivity analysis

The analysis uses the original frozen gene and clinical slopes with local cross-fitting of the baseline hazard and, when indicated, the single coefficient for high-grade predominant morphology. The **primary** Brier difference (genes minus clinical model, both including pathology) was −0.00547, with a paired 95% percentile interval from −0.01735 to +0.00551. The comparison using the same patients, training folds and baseline update without pathology gave −0.00935 (−0.02150 to +0.00125). The difference between those point estimates is descriptive. This cohort was reused and the comparison does not establish performance among new patients.

## Inputs

- Restore the original archive layout, including the `luad_revision_20261201/ablation/results/coefficients.csv` and `luad_revision_20261201/pathology/results/coefficients.csv` files. The script checks their SHA-256 digests.
- Reproduce the TRACERx cache using the `challenge_20261202/tracerx/README.md` instructions in the revision tree. The source is the public [transcriptomic and clinical archive](https://zenodo.org/records/7819449). Keep `selected.csv` (the original 129 patients and index regions) and `2022-10-18all_metadata.fst` in this local cache. The pre-existing expression transformation uses the 129 RNA profiles and is held fixed when restricting to the 115 non-mucinous patients.
- Download both files from the [Karasaki data deposit](https://zenodo.org/records/7683605) to the local cache. The sample-level [clinicohistopathology data](https://zenodo.org/records/7683605/files/2022-10-14_clinicohistopathological_data.fst?download=1) must have MD5 `9a4bef2fc2542a5433090a1b1c28b351`. The [whole-tumour annotation table](https://zenodo.org/records/7683605/files/20221109_LUAD_input_plot_df_all.248.RDS?download=1) must have MD5 `fd11bed3cc875fc20fe16ed139c150ce`.

Exact RNA-region linkage uses `sample_name_cruk` and verifies concordant patient and tumour identifiers. The model uses `LUAD_pred_subtype_with.IMA_per_tumour`, the predominant pattern of the whole tumour on diagnostic sections. This reproduces `predominant_pattern` in the independent file from the same deposit for all 129 patients. The regional variable `LUAD_regional_pattern_with.IMA` is available for 96 patients and is not used to define the pathology covariate. The full-tumour and regional assessments are described in [Karasaki et al., Nature Medicine, 2023](https://doi.org/10.1038/s41591-023-02230-w).

## Run and verify

Use Python 3.11 with NumPy and pandas, and R with fst. The independent R check also uses survival and digest. Put Rscript on the system path or supply its full path. From the directory containing the revision tree, use the following PowerShell commands, replacing the cache path with your local input directory.

```powershell
if ($env:OS -eq 'Windows_NT') { $env:LC_ALL = 'en_US.UTF-8' }
$rev = 'luad_revision_20261201'
$test = "$rev/CTO_work/pathology_revision/analysis"
$cache = 'tracerx-inputs'
$rawPathology = "$cache/2022-10-14_clinicohistopathological_data.fst"
$wholeTumour = "$cache/20221109_LUAD_input_plot_df_all.248.RDS"
python "$test/evaluate.py" --cache "$cache" --pathology "$rawPathology" --whole-tumour "$wholeTumour" --revision "$rev" --rscript Rscript --out "$cache/pathology_results"
Rscript --vanilla "$test/verify_points.R" "$cache" "$rawPathology" "$rev" "$cache/pathology_results/contrasts.csv"
```

Only aggregate scores, uncertainty, input checks and support counts are written. `contrasts.csv` contains one row per comparison and `support.json` gives eligibility and outcome counts, numerical support for censoring, fold sizes and numbers of successful bootstrap draws. The analysis fails if a required source check or model fit fails. `verify_points.R` independently fits the ten original-sample pathology terms using `survival::coxph`, then computes the four arm scores. Agreement is required to within 0.00000001. This additional R implementation checks the point estimates; the paired bootstrap intervals are calculated by the Python implementation.
