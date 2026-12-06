"""Descriptive score-block ablation in the two added cohorts, at the original zero-centred expression reference."""
import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd


def main(revision, uk_data, us_matrix, us_annotation, out):
    sys.path.insert(0, str(revision / "challenge_20261202" / "moffitt"))
    from validate import read_annotation, extract
    from independent_scores import score_group

    co = pd.read_csv(revision / "ablation/results/coefficients.csv")
    h = pd.read_csv(revision / "ablation/results/baselines.csv").set_index("model")
    stage = ["age", "male", "stage_ii"]
    clinical = co.query("model=='clinical'").set_index("term").coefficient
    ridge = co.query("model=='ranked50_ridge'").set_index("term").coefficient
    genes = ridge.drop(stage)
    uk = pd.read_csv(uk_data)
    targets = read_annotation(us_annotation, revision / "replay/resources/Homo_sapiens.gene_info.gz", set(genes.index))
    us, ex, _, _ = extract(us_matrix, targets, set(genes.index))
    rows = []
    for cohort, d, x in [("TRACERx", uk, uk[genes.index]), ("Moffitt", us, ex.T[genes.index])]:
        molecular = (x - x.mean()).div(x.std(ddof=1)) @ genes
        base, fitted = (h.loc[model, "cumulative_baseline_hazard"] for model in ("clinical", "ranked50_ridge"))
        models = [
            ("clinical", d[stage] @ clinical.loc[stage], base),
            ("ridge_neutral_molecular", d[stage] @ ridge.loc[stage], fitted),
            ("ridge", d[stage] @ ridge.loc[stage] + molecular, fitted),
        ]
        scores = {}
        for label, lp, hazard in models:
            scores[label] = score_group(d, -np.expm1(-hazard * np.exp(lp.to_numpy())))
        for k, metric in enumerate(["auc", "brier"]):
            ref, neutral, full = (scores[label][k] for label in ["clinical", "ridge_neutral_molecular", "ridge"])
            rows.append(dict(cohort=cohort, metric=metric, clinical=ref, ridge_with_gene_score_zero=neutral,
                ridge=full, total_difference=full-ref, reestimated_clinical_and_baseline=neutral-ref,
                restoring_molecular_score=full-neutral))
    table = pd.DataFrame(rows)
    ukcheck = pd.read_csv(revision / "challenge_20261202/tracerx/contrasts.csv").query("base=='frozen_clinical'")
    uscheck = pd.read_csv(revision / "challenge_20261202/moffitt/metrics.csv").query("target=='ridge_minus_clinical'")
    for name, check, field in [("TRACERx", ukcheck, "difference"), ("Moffitt", uscheck, "estimate")]:
        d = table.loc[table.cohort.eq(name)].merge(check[["metric", field]], on="metric", validate="one_to_one")
        np.testing.assert_allclose(d.total_difference, d[field], rtol=0, atol=1e-10)
    table.to_csv(out, index=False)
    print(table.to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ["revision", "uk_data", "us_matrix", "us_annotation", "out"]:
        p.add_argument(arg, type=Path)
    args = p.parse_args()
    main(**vars(args))
