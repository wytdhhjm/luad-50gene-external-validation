"""Influence of single TRACERx deaths and finite-cohort Brier bounds under censoring."""
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
REV = HERE.parents[2]
sys.path.insert(0, str(REV))
from analysis.independent_scores import score_group
from challenge_20261202.moffitt.validate import CLINICAL, extract, read_annotation, read_table_bytes


def risk(design, coefficients, baseline):
    linear = design.loc[:, coefficients.index].to_numpy() @ coefficients.to_numpy()
    return -np.expm1(-baseline * np.exp(linear))


def scores_for_models(clinic, expression, coefficients, hazards):
    z = (expression - expression.mean()) / expression.std(ddof=1)
    design = clinic[CLINICAL].join(z, validate="one_to_one")
    assert np.isfinite(design.to_numpy()).all()
    predictions = {}
    for horizon in (24, 36):
        predictions[horizon, "stage"] = tuple(
            risk(design, coefficients[model], hazards.loc[(model, horizon)])
            for model in ("clinical", "ridge")
        )
    if {"pT", "pN"}.issubset(clinic):
        tn = pd.read_csv(REV / "pathology/results/coefficients.csv")
        th = pd.read_csv(REV / "pathology/results/baseline.csv").set_index("model").baseline_h36
        design["molecular"] = z @ coefficients["ridge"].loc[z.columns]
        design["t2"] = clinic.pT.astype(str).str.startswith("2").astype(int)
        design["t3plus"] = clinic.pT.astype(str).str.match(r"^[34]").astype(int)
        design["npos"] = clinic.pN.gt(0).astype(int)
        predictions[36, "T/N"] = tuple(
            risk(design, tn[tn.model.eq(m)].set_index("term").coefficient, th[m])
            for m in ("tn", "tn_genes")
        )
    return predictions


def paired_contrast(clinic, clinical, molecular, horizon):
    return np.subtract(score_group(clinic, molecular, horizon), score_group(clinic, clinical, horizon))


def brier_bounds(clinic, clinical, molecular, horizon):
    time = clinic.os_time_months.to_numpy()
    event = clinic.os_event.to_numpy(dtype=bool)
    cases = event & (time <= horizon)
    unknown = ~event & (time < horizon)
    # If censored exactly at the horizon, the patient is known to be alive then.
    if np.any((time == horizon) & ~event):
        raise ValueError("Check the study's IPCW control convention for an exact-horizon censoring")
    controls = ~(cases | unknown)
    differences_alive = molecular**2 - clinical**2
    differences_dead = (1 - molecular)**2 - (1 - clinical)**2
    known_loss = differences_dead[cases].sum() + differences_alive[controls].sum()
    lower = (known_loss + np.minimum(differences_alive[unknown], differences_dead[unknown]).sum()) / len(clinic)
    upper = (known_loss + np.maximum(differences_alive[unknown], differences_dead[unknown]).sum()) / len(clinic)
    if unknown.sum() <= 8:
        # Cross-check both limits by enumerating every possible outcome allocation.
        values = []
        y = cases.astype(int)
        for assignment in product((0, 1), repeat=int(unknown.sum())):
            y[unknown] = assignment
            values.append(np.mean((molecular - y)**2 - (clinical - y)**2))
        np.testing.assert_allclose([lower, upper], [min(values), max(values)], rtol=0, atol=1e-12)
    return dict(deaths=int(cases.sum()), known_survivors=int(controls.sum()),
                unknown=int(unknown.sum()), brier_lower=lower, brier_upper=upper)


def delete_events(clinic, clinical, molecular, full, comparison, interval):
    deaths = np.flatnonzero((clinic.os_event.eq(1) & clinic.os_time_months.le(36)).to_numpy())
    subset = np.ones(len(clinic), dtype=bool)
    estimates = []
    for patient in deaths:
        subset[patient] = False
        estimates.append(paired_contrast(clinic[subset], clinical[subset], molecular[subset], 36))
        subset[patient] = True
    estimates = np.array(estimates)
    records = []
    for j, metric in enumerate(("auc", "brier")):
        lo, hi = interval.loc[metric, ["lower", "upper"]]
        records.append(dict(cohort="TRACERx", comparator=comparison, horizon=36, metric=metric,
                            n=len(clinic), event_omissions=len(estimates), point=full[j],
                            bootstrap_lower=lo, bootstrap_upper=hi, deletion_min=estimates[:, j].min(),
                            deletion_max=estimates[:, j].max(),
                            max_absolute_change=np.abs(estimates[:, j]-full[j]).max()))
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tracerx", type=Path, required=True, help="selected.csv from TRACERx extract.R")
    parser.add_argument("--moffitt", type=Path, required=True, help="GSE72094 deposited series matrix (.gz)")
    parser.add_argument("--platform", type=Path, required=True, help="GPL15048 table or full SOFT")
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    audit = json.loads((REV / "challenge_20261202/moffitt/audit.json").read_text())
    with args.moffitt.open("rb") as fh:
        assert hashlib.file_digest(fh, "sha256").hexdigest() == audit["sha256"]["GSE72094_series_matrix.txt.gz"]
    assert hashlib.sha256(read_table_bytes(args.platform)).hexdigest() == audit["platform_table_sha256"]
    params = pd.read_csv(REV / "ablation/results/coefficients.csv")
    coefs = {k: params[params.model.eq(m)].set_index("term").coefficient
             for k, m in (("clinical", "clinical"), ("ridge", "ranked50_ridge"))}
    genes = coefs["ridge"].drop(CLINICAL).index
    assert len(genes) == 50
    annotation = read_annotation(args.platform, REV / "replay/resources/Homo_sapiens.gene_info.gz", set(genes))
    moffitt, expr, _, _ = extract(args.moffitt, annotation, set(genes))
    uk = pd.read_csv(args.tracerx).set_index("patient", verify_integrity=True)
    assert uk.region.is_unique and len(uk) == 129 and len(moffitt) == 321
    stats = REV / "CTO_work/revision_stats"
    h = pd.read_csv(stats / "baseline_horizons.csv").set_index(["model", "horizon"]).H0
    early = pd.read_csv(stats / "horizon24.csv").query("reference == 'clinical'").set_index(["cohort", "metric"])
    us = pd.read_csv(stats / "moffitt_ipcw.csv").query("method == 'marginal' and cap == 'full'").set_index("metric")
    later = pd.read_csv(REV / "challenge_20261202/tracerx/contrasts.csv").set_index(["base", "metric"])
    bounds = []
    deletions = []
    for label, frame, expression in (("TRACERx", uk, uk[genes]), ("Moffitt", moffitt, expr.loc[genes, moffitt.index].T)):
        for (horizon, model), (clinical, molecular) in scores_for_models(frame, expression, coefs, h).items():
            full = paired_contrast(frame, clinical, molecular, horizon)
            if horizon == 24:
                reference = early.loc[label, "estimate"]
            elif label == "Moffitt":
                reference = us.estimate
            else:
                uk_stats = later.loc["tn" if model == "T/N" else "frozen_clinical"]
                reference = uk_stats.difference
                deletions.extend(delete_events(frame, clinical, molecular, full, model, uk_stats))
            np.testing.assert_allclose(full, reference.loc[["auc", "brier"]], rtol=0, atol=1e-10)
            bounds.append(dict(cohort=label, comparator=model, horizon=horizon, n=len(frame),
                               marginal_ipcw_difference=full[1], **brier_bounds(frame, clinical, molecular, horizon)))
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(deletions).to_csv(args.out / "event_deletion.csv", index=False)
    pd.DataFrame(bounds).to_csv(args.out / "brier_bounds.csv", index=False)


if __name__ == "__main__":
    main()
