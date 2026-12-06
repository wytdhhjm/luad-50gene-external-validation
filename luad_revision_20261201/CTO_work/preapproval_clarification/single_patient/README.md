# Scoring an individual processed GPL570 profile

The 50 TCGA weights and the Canadian expression reference are separate inputs. The published scoring function also takes age in years, sex and stage II status. It computes 36-month risk with the original TCGA baseline cumulative hazard of 0.0698021440795084. For the comparison in Table S14, both the target-adaptive and fixed-reference arms apply the same Canadian baseline multiplier of 0.7417525053004452 to the ridge cumulative hazard.

## Source and use of the reference

The 127 eligible Canadian surgical patients in GSE50081 supplied the reference. Within the Canadian arrays, the analysis selected the highest-variance uniquely mapped probe for each gene and recorded its mean and sample standard deviation. The table of 50 symbols, probe IDs, means and standard deviations is in `clinical_utility/recalibrated/results/canadian_probe_reference.csv`. The TCGA coefficients and baseline hazards are in `ablation/results` and the executable score is in `CTO_work/revision_stats/predict_ridge.py`. All three components are distributed in Online Resource 2.

The audit first reconstructs the reference from the Canadian matrix and checks all 50 rows. It then scores each of the 89 Swedish GSE37745 and 84 French GSE30219 patients in isolation with the released function. A separate matrix calculation uses all patients together. Both use identical Canadian probes and reference values. The source matrices are checksum-verified and the Canadian and target GEO sample identifiers are disjoint.

## Observed results

The greatest absolute difference between individual and joint calculation was 3.33 × 10⁻¹⁶ across 173 patients. This equality refers to two ways of scoring the same stored profiles with the same parameters. Replacing target-derived probes and scaling with the fixed Canadian reference changed individual risks. The table below uses the same Canadian-updated baseline hazard in both arms.

| GPL570 cohort | Median absolute change in 36-month risk | 90th percentile | Crossed 20% threshold | Brier, target → fixed | AUC, target → fixed |
|---|---:|---:|---:|---:|---:|
| Sweden | 0.64 percentage points | 1.70 points | 4/89 | 0.2447 → 0.2471 | 0.6542 → 0.6521 |
| France | 0.54 percentage points | 1.40 points | 2/84 | 0.2014 → 0.2019 | 0.7715 → 0.7790 |

The code exports only cohort-level summaries. The second output also shows the intermediate result when Canadian probes are fixed and each target cohort still supplies its scaling constants. The estimated performance measures describe these two series. Both have fully observed three-year vital status.

## Reproduction

Run after restoring the original Canadian files and the annotation resources as described in the Online Resource 2 README. Adjust the three paths for the local project. From this script's directory run:

```text
python check_fixed_reference.py --raw-root /path/to/restored-inputs --sweden /path/to/GSE37745_series_matrix.txt.gz --france /path/to/GSE30219_series_matrix.txt.gz
```

Required Python packages are NumPy, pandas and SciPy. The Canadian reference matrix and eligible clinical and expression files use the directory layout expected by the released `historical_reference.py` script.

## Assay scope

The deposited Swedish and French arrays had already undergone multi-array RMA preprocessing. This experiment demonstrates single-profile scoring from those processed inputs. A single-specimen assay would require a frozen raw-data normalisation procedure linked to the chosen reference scale, fixed probes and quality-control rules, and bridge testing on the same specimens across batches or laboratories. A frozen RMA implementation is a candidate upstream method for this Affymetrix platform. Adopting it would require deriving or bridging the 50 reference measurements on that exact scale and testing performance in independent patients. The Canadian GPL570 reference cannot be directly substituted into RNA sequencing, MAS5 or a clinical PCR assay. [Frozen robust multiarray analysis (fRMA)](https://doi.org/10.1093/biostatistics/kxp059) · [Bioconductor frma](https://bioconductor.org/packages/release/bioc/html/frma.html)
