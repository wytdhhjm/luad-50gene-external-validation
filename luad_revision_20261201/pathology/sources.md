# Pathology data used for the sensitivity analysis

The original prognostic-model population contained 383 development patients and 669 external patients. We matched the recorded pathological T and N categories to the original specimens. All 376 external patients in the three cohorts with both fields were evaluable. Together they experienced 89 deaths by 36 months. The table below gives unweighted, observed event counts.

| Cohort | Eligible | Recorded pT and pN | Deaths by 36 months among those with pT and pN | Source and mapping |
| --- | ---: | ---: | ---: | --- |
| TCGA-LUAD | 383 | 377 | 81 | `data_clinical_patient.txt` in the PanCancer Atlas study. Match the first 12 characters of the specimen barcode to `PATIENT_ID`. Read `PATH_T_STAGE`, `PATH_N_STAGE`, `AJCC_PATHOLOGIC_TUMOR_STAGE` and `AJCC_STAGING_EDITION`. Six NX records account for the six exclusions and one death. [cBioPortal study](https://www.cbioportal.org/study/summary?id=luad_tcga_pan_can_atlas_2018) |
| GSE68465, United States | 165 | 165 | 35 | The two external centres in the original replay. Split `disease_stage` into pN and pT, retaining their recorded order, e.g. `pN0pT1`. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68465) |
| GSE31210, Japan | 204 | 0 | — | `pathological stage` records 109 IA, 53 IB and 42 II. The series matrix has no separate pT and pN fields. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210) |
| GSE50081, Canada | 127 | 127 | 29 | Read `t-stage`, `n-stage` and `Stage` from the series matrix. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50081) |
| GSE37745, Sweden | 89 | 0 | — | `tumor stage` records 28 IA, 42 IB, 5 IIA and 14 IIB. The series matrix has no separate pT and pN fields. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37745) |
| GSE30219, France | 84 | 84 | 25 | Read `pt stage` and `pn stage` after the original eligibility filter, which also uses `pm stage`. Of 84 patients, 71 were T1, 12 T2 and 1 T3. Two were N1. [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE30219) |

The GEO sample accession identifies each expression specimen. Subclasses of T were collapsed into the recorded parent category. The code retains recorded stage groups and never derives a missing T or N from a stage group. TCGA records 3 patients staged under AJCC edition 3, 3 under edition 4, 23 under edition 5, 117 under edition 6 and 227 under edition 7. Edition was missing for 10 patients. Historical categories were retained as recorded. The clinical comparator uses age, sex, T and N. The patient tables and series matrices listed above do not supply a consistently measured maximum tumour diameter in millimetres.

## Original publication supplements

- **Japan.** Okayama and colleagues' Supplementary Tables 1 and 2 list genes and probes. Table 3 gives group-level hazard ratios. In the linked Yamauchi study, the Tokyo patient-level Supplementary Table S6 contains case and array identifiers, inclusion status, tissue ID, pathological stage, risk score and risk group. These tables do not provide a separate pT/pN pair. [Okayama supplement](https://aacr.figshare.com/articles/journal_contribution/22392132) · [Yamauchi Table S6](https://doi.org/10.1371/journal.pone.0043923.s012)
- **Sweden.** Botling and colleagues' Supplementary Table 1 gives aggregate characteristics for 355 tissue-microarray patients. The denominators are for a separate analysis population and cannot be assigned to individual expression profiles. The profiled Swedish patients retain their GEO stage groups. [Botling supplement](https://aacr.figshare.com/articles/journal_contribution/22447047) · [Original article](https://doi.org/10.1158/1078-0432.CCR-12-1139)
- **France.** Rousseaux and colleagues identify Table S7 as the source of clinical and biological data for the full 293-patient series. We used the original GEO pT/pN fields for the 84 eligible adenocarcinomas. No independently verified patient-level measurement of maximum tumour diameter from Table S7 was used. [Rousseaux article and supplement index](https://pmc.ncbi.nlm.nih.gov/articles/PMC4818008/)

## Reproduction

Run the field audit from the revision directory, with the original raw replay and the two additional GEO series matrices available locally.

```text
python pathology/inputs.py --raw-run <raw-replay-directory> --sweden <GSE37745_series_matrix.txt.gz> --france <GSE30219_series_matrix.txt.gz>
```

The command writes `pathology/results/pathology_fields.csv`. It checks that the model identifiers are unique, maps TCGA identifiers one-to-one and reuses the existing clinical eligibility and outcome definitions. The output contains cohort-level counts only.
