"""Exchange the clinical and molecular blocks of the original unpenalised fit."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd

REV = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REV))
from analysis.independent_scores import score_group
from external.validate import digest, load_series, MATRIX_SHA

CLINICAL = ["age", "male", "stage_ii"]
DEVELOPMENT = "TCGA-LUAD"
COHORTS = [DEVELOPMENT, "GSE68465 external", "GSE31210", "GSE50081", "GSE37745"]


def original_inputs(data, predictions, genes, cohort):
    saved = predictions.loc[predictions.cohort.eq(cohort)].set_index("sample_id", verify_integrity=True)
    source = cohort.split(" ")[0]
    clinical = pd.read_csv(data / "clinical" / (source + ".csv")).set_index("sample_id").loc[saved.index]
    clinical["male"] = clinical.sex.eq("male").astype(int)
    clinical["stage_ii"] = saved.stage_num.eq(2).astype(int)
    # Predictions carry the survival times used by the original R script,
    # including its handling of public zero-day event records.
    clinical[["os_time_months", "os_event"]] = saved[["os_time_months", "os_event"]]
    path = data / "expression" / (source + ".tsv.gz")
    expression = pd.read_csv(path, sep="\t", index_col=0).loc[genes, saved.index]
    return clinical, expression, saved


def breslow36(clinical, eta):
    time = clinical.os_time_months.to_numpy()
    event = clinical.os_event.to_numpy().astype(bool) & (time <= 36)
    event_times, counts = np.unique(time[event], return_counts=True)
    ex = np.exp(eta)
    return sum(count / ex[time >= t].sum() for t, count in zip(event_times, counts))


def run(raw, swedish_matrix, out):
    data = raw / "分析数据"
    fits = data / "modeling_v2"
    coefs = pd.read_csv(fits / "model_coefficients_complete.csv")
    base = pd.read_csv(fits / "model_baselines.csv").set_index("model").cumulative_baseline_hazard
    clinical_beta = coefs.loc[coefs.model.eq("clinical")].set_index("term").coefficient
    full_beta = coefs.loc[coefs.model.eq("top50")].set_index("term").coefficient
    gene_beta = full_beta.drop(CLINICAL)
    assert len(gene_beta) == 50 and gene_beta.index.is_unique
    assert digest(swedish_matrix) == MATRIX_SHA
    swedish_scores = pd.read_csv(REV / "external/results/performance.csv").set_index("model")
    predictions = pd.read_csv(fits / "predictions_36m.csv")
    baselines, scores, checks = {}, [], []
    for cohort in COHORTS:
        if cohort == "GSE37745":
            clinical, expression, _ = load_series(swedish_matrix, raw / "公共数据")
            expression = expression.loc[gene_beta.index, clinical.index]
            saved = None
        else:
            clinical, expression, saved = original_inputs(data, predictions, gene_beta.index, cohort)
        x = expression.T
        z = (x - x.mean()) / x.std(ddof=1).replace(0, 1)
        gene_score = z @ gene_beta
        for origin, coefficients in [("clinical", clinical_beta), ("top50", full_beta)]:
            clin_score = clinical[CLINICAL] @ coefficients.loc[CLINICAL]
            for use_genes in [False, True]:
                key = (origin, use_genes)
                eta = (clin_score + gene_score if use_genes else clin_score).to_numpy()
                if cohort == DEVELOPMENT:
                    baselines[key] = breslow36(clinical, eta)
                h0 = baselines[key]
                risk = -np.expm1(-h0 * np.exp(eta))
                assert np.isfinite(risk).all()
                auc, brier = score_group(clinical, risk)
                scores.append(dict(cohort=cohort, clinical_coefficients=origin,
                                   include_top50_genes=use_genes, n=len(risk),
                                   baseline36=h0, auc=auc, brier=brier))
                if key not in [("clinical", False), ("top50", True)]:
                    continue
                model = origin
                if saved is None:
                    err = max(abs(auc - swedish_scores.loc[model, "auc"]),
                              abs(brier - swedish_scores.loc[model, "brier"]))
                    quantity = "max_abs_error_auc_brier"
                else:
                    err = np.max(np.abs(risk - saved[model]))
                    quantity = "max_abs_error_individual_risk"
                if abs(h0 - base[model]) > 1e-10 or err > 1e-10:
                    raise ValueError(f"{cohort} {model} did not reproduce the reference")
                checks.append(dict(cohort=cohort, reference_model=model, quantity=quantity,
                                   absolute_error=err, baseline_absolute_error=abs(h0 - base[model])))
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(scores).to_csv(out / "component_scores.csv", index=False)
    pd.DataFrame(checks).to_csv(out / "component_checks.csv", index=False)
    print(f"Verified {len(checks)} reference scores and wrote {len(scores)} combinations.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-run", type=Path, required=True)
    parser.add_argument("--swedish-matrix", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    run(args.raw_run, args.swedish_matrix, args.out)
