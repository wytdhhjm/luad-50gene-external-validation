# Fixed Hallmark scores and panel over-representation

This post hoc analysis uses the 50-gene ridge panel and all 12,414 eligible genes from the corrected TCGA/GEO replay. The authoritative MSigDB 2026.1.Hs Hallmark symbol file is retrieved from the Broad Institute release server by `library.py`. The file has SHA-256 `eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596`. Its use is subject to the [MSigDB licence](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp). The original annotations and unique aliases use the frozen NCBI catalogue in the analysis supplement. [MSigDB release](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/) · [Hallmark collection paper](https://doi.org/10.1016/j.cels.2015.12.004)

## Reproduction

Use Python 3.11 or later with NumPy, pandas and SciPy, and R with survival, riskRegression and fst. Run from the parent of the extracted revision. First restore the raw-run workspace and regenerate the corrected clinical, expression and primary model outputs using the replay scripts. Prepare the Swedish and French series matrices and the additional Moffitt, TRACERx and Aichi deposits as described in their accompanying analyses. Supply the full Moffitt matrix, the GPL15048 family SOFT file as plain text, the TRACERx RNA/clinical cache and the two verified Aichi gzip files. Use a separate local scratch directory for expression and patient-level intermediates.

~~~powershell
$bio = 'luad_revision_20261201/CTO_work/revision_biology'
$scratch = 'hallmark-work'
python "$bio/prepare.py" --raw-run raw-run --scratch $scratch --sweden raw-run/公共数据/GSE37745/GSE37745_series_matrix.txt.gz --france raw-run/公共数据/GSE30219/GSE30219_series_matrix.txt.gz --moffitt moffitt-inputs/GSE72094_series_matrix.txt.gz --moffitt-annotation moffitt-inputs/GPL15048_full.soft --tracerx tracerx-inputs --aichi aichi-inputs
python "$bio/score.py" $scratch
Rscript --vanilla "$bio/compare.R" $scratch $bio
python "$bio/verify.py" $scratch
python "$bio/table.py"
~~~

The loader checks individual nonpenalised predictions in TCGA and all three original external series against the corrected raw replay, in addition to matching frozen model coefficients. The reference checks detect historical expression alignment errors. GEO series GSE31210 provides the genotype group. Its string `EGFR/KRAS/ALK -` denotes the three-driver-negative category. [GEO sample annotations](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210)

## Aggregate outputs

- `enrichment.csv` contains all 50 tests, the background intersection, expected hits, exact one-sided P values, BH-adjusted q values and intersecting genes. `selection_frequency.csv` records fold-level recurrence, and `alias_changes.csv` records renamed genes.
- `score_parameters.csv` gives the TCGA score coefficients and cumulative baseline hazards at 36 months for six separately fitted one-coefficient Cox models. Age, sex and stage keep the original clinical-only coefficients in `ablation/results/coefficients.csv`. Within a cohort, each gene is centred and divided by its sample SD. A program is the arithmetic mean of its gene z scores. The combined score is half the sum of the two program means. All required genes must have a finite measurement for the individual. For a given linear predictor, individual mortality risk equals `1 − exp[−H0 × exp(clinical LP + program coefficient × program score)]`.
- The outcome-independent common-platform analysis uses 193 Hypoxia and 199 G2/M program genes with fixed membership across the TCGA and seven externally scorable expression batches. `common_omissions.csv` lists each gene omitted from the full release and the platform on which it lacked measurements. `coverage.csv` reports strict and common counts, including Aichi.
- `performance.csv` and `paired_contrasts.csv` contain all absolute metrics and paired differences, including the single-program fits. TCGA estimates are apparent. Confidence intervals use the influence-function calculations in riskRegression conditional on the fixed model and expression batch. `pooled_original.csv` gives three-cohort estimates with the modified Knapp–Hartung intervals used in the main analysis. `egfr.csv` provides the descriptive Japanese genotype comparisons, and `numerical_checks.csv` independently verifies the absolute estimates in Python.
- `biology_additions.tex` is the rendered table source for Online Resource 1. No individual predictions, patient identifiers or expression profiles are included in this supplement.
