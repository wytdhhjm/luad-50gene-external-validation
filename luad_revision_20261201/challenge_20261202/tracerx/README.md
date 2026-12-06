# TRACERx frozen-model evaluation

The 421-patient clinical deposit contained 176 eligible patients with early-stage lung adenocarcinoma. Of these, 129 had a matched primary surgical tumour TPM profile. Each contributed one region, selected by its identifier before scoring. Their 36-month outcomes included 26 deaths, eight patients censored by 36 months and 95 patients followed beyond 36 months. All 50 scored genes matched directly to unique symbols.

For the frozen age, sex and stage models the Brier score fell from 0.1619 to 0.1465 with the genes and AUC increased from 0.6905 to 0.7863. With separate pathological T and N the Brier difference was −0.0109 (95% interval −0.0238 to +0.0008) and the AUC difference was +0.1323 (+0.0321 to +0.2481). Cohort Kaplan–Meier mortality was 20.50%. Mean mortality predictions from the stage models were 31.90% for clinical predictors and 32.00% with genes. These results describe retrospective, target-batch-standardised scoring of deposited resection samples. The paired intervals condition on the fitted models, expression batch and selected regions.

## Reproduction

Use Python 3.11 with requests, numpy and pandas, and R with fst, survival and riskRegression. Run the commands from the parent of the extracted luad_revision_20261201 folder. Use an empty local directory for the public source files and derived patient-level working data. Only the aggregate outputs accompany this paper.

~~~powershell
$rev = 'luad_revision_20261201'
$test = Join-Path $rev 'challenge_20261202/tracerx'
$cache = Join-Path (Get-Location) 'tracerx-inputs'
python "$test/fetch.py" "$cache"
Rscript --vanilla "$test/extract.R" "$cache" "$rev/ablation/results/coefficients.csv" "$cache/selected.csv"
python "$test/evaluate.py" "$cache/selected.csv" --out "$cache/results"
Rscript --vanilla "$test/verify.R" "$cache/selected.csv" "$rev" "$cache/results/contrasts.csv"
~~~

The source is the public Zenodo 7819449 archive (MD5 0248aa6fba010cdd8fd45dcbf7b57dfe). The download script checks the CRC of each extracted ZIP member. The TPM matrix SHA-256 is 45d9212f0fa62c3486574e30275dc6d767cdd01a0976d0224ef448fb4f3bee75. The patient and tumour tables are identical to those in the earlier clinical screen of Zenodo 7683605 (SHA-256 4e23d98eca8c5946c95aaec00f854a36419a17fb2a4984b8424b752e3c60f860 and 674ef21b52cb565eb6bad47d8e5f42784c67db9d02248ab509e360877d1da472). Region metadata, surgical timing and the tumour ID were linked before choosing a sample. The patient table codes death as cens_os=1 and follow-up in days.

The Python calculation checked paired bootstrap scoring against expanded patient samples. A separate R implementation reconstructed predictions directly from the 50 genes and reproduced all eight Brier and AUC point estimates to within 0.00000001.
