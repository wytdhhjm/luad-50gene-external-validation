# Frozen-panel coverage in the Aichi lung adenocarcinoma series

All 50 genes in the frozen TCGA ridge model had an annotated probe on GPL6480. Only 3 of 92 eligible patients (3.3%) had a deposited expression value for every selected probe. The full cohort contributed 14 deaths by 36 months, with no censoring before that horizon. One of the three complete cases died. This series cannot estimate the planned full-cohort paired Brier or AUC differences without altering the scoring rule. The same missing measurements prevent evaluation of the molecular offset in the T/N model. We report assay completeness as the result of this test.

| Aichi recruitment period | Eligible | Deaths by 36 months | Patients with all 50 measurements | Deaths among complete cases |
| --- | ---: | ---: | ---: | ---: |
| Dataset I, 1995–1999 | 62 | 11 | 3 | 1 |
| Dataset II, 2002–2004 | 30 | 3 | 0 | 0 |
| Both periods | 92 | 14 | 3 | 1 |

We matched each uniquely annotated Gene ID on GPL6480 to the frozen NCBI gene-symbol dictionary. For each gene, the original maximum-variance rule selected the probe with the highest sample variance over its observed values across the 117 lung adenocarcinomas. For 46 selected probes all 92 eligible patients had a value. The IMPG1 probe A_23_P42032 had a value in four patients. The FKBP6 probe A_23_P250874 had a value in 84. These genes each had one uniquely mapped probe. The selected ZNF44 and ZNF493 probes had values in 74 and 80 patients. Even choosing a different probe for either zinc-finger gene would leave at most four patients with a value for IMPG1. The deposited series-level matrix reports LOWESS-normalised red/green expression ratios on a two-colour Agilent assay. A deposited null indicates a missing value, without specifying its biological cause.

Tomida and colleagues collected 87 surgical adenocarcinomas in one period and 30 additional stage I adenocarcinomas in a later period. No patient received adjuvant chemotherapy. The original signature discovery selected 28 favourable and 21 fatal cases from its 60-patient training subset. Our eligibility screen used all 117 deposited cases and imposed no relapse- or outcome-based selection. The report does not establish consecutive enrolment. The Aichi institution differs from the National Cancer Center Hospital, Tokyo, which supplied the original Japanese GSE31210 series. The earlier public-data screen had already reported Aichi eligibility and survival counts. The frozen 50-gene score had not previously been evaluated here in the project.

The input matrices are verified against their SHA-256 digests in check.py. From the extracted archive root, run:

~~~powershell
python luad_revision_20261201/challenge_20261202/aichi/check.py aichi-inputs --download
~~~

For offline reproduction place GSE13213_series_matrix.txt.gz and GPL6480.annot.gz in aichi-inputs, then omit the download flag. The script reads the public expression values and clinical metadata directly from the series matrix. It reads the gene list from ablation/results/coefficients.csv and gene identifiers from replay/resources/Homo_sapiens.gene_info.gz. Outputs are coverage.csv (one record per gene) and coverage.json (aggregate counts). The archive contains no patient-level clinical or expression data.

- [GSE13213 study record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE13213)
- [GSE13213 expression matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE13nnn/GSE13213/matrix/GSE13213_series_matrix.txt.gz)
- [GPL6480 probe annotation](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6480/annot/GPL6480.annot.gz)
- [Original report by Tomida and colleagues](https://pubmed.ncbi.nlm.nih.gov/19414676/)
- [Original report, accessible full text](https://mhlw-grants.niph.go.jp/system/files/2009/093041/200924049A/200924049A0014.pdf)
