"""Reproduce Table S5c from public inputs and fixed TCGA model parameters.

Requires Python 3.11, numpy, pandas and statsmodels. Set --revision to the
extracted luad_revision_20261201 directory in Additional file 2. Follow
challenge_20261202/moffitt/README.md for the GEO series matrix and GPL15048
annotation. For the TRACERx Zenodo deposit, run tracerx/fetch.py and then
tracerx/extract.R as specified in challenge_20261202/tracerx/README.md.
The latter produces the local selected.csv input. For example:

python frozen_calibration.py --revision luad_revision_20261201 --matrix GSE72094_series_matrix.txt.gz --annotation GPL15048_full.soft --tracerx tracerx-inputs/selected.csv --out frozen_calibration.csv

Only aggregate results are written. O/E limits condition on the fixed risks.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.duration.survfunc import SurvfuncRight


HORIZON = 36
CLINICAL = ["age", "male", "stage_ii"]


def estimate(clinical, risk):
    time = clinical.os_time_months.to_numpy()
    event = clinical.os_event.to_numpy()
    if not (np.isfinite(time).all() and (time > 0).all() and np.isin(event, [0, 1]).all()
            and np.isfinite(risk).all() and ((risk > 0) & (risk < 1)).all()):
        raise ValueError("Nonfinite or out-of-range survival or risk data")
    deaths = (time <= HORIZON) & (event == 1)
    km = SurvfuncRight(time, event)
    step = np.searchsorted(km.surv_times, HORIZON, side="right") - 1
    if step < 0 or not (time >= HORIZON).any():
        raise ValueError("The cohort does not support 36-month calibration")
    observed = 1 - km.surv_prob[step]
    predicted = risk.mean()
    oe = observed / predicted
    log_oe_se = km.surv_prob_se[step] / observed
    fit = PHReg(np.minimum(time, HORIZON), np.log(-np.log1p(-risk))[:, None],
                status=deaths.astype(int), ties="efron").fit()
    slope, se = fit.params[0], fit.bse[0]
    return dict(n=len(time), deaths_by_36=int(deaths.sum()),
                censored_by_36=int(((time <= HORIZON) & (event == 0)).sum()),
                observed_km=observed, mean_predicted=predicted, oe=oe,
                oe_low=oe * np.exp(-1.96 * log_oe_se), oe_high=oe * np.exp(1.96 * log_oe_se),
                slope=slope, slope_low=slope - 1.96 * se, slope_high=slope + 1.96 * se)


def run(args):
    rev = args.revision.resolve()
    sys.path.insert(0, str(rev / "challenge_20261202/moffitt"))
    from validate import extract, read_annotation

    coeff = pd.read_csv(rev / "ablation/results/coefficients.csv")
    h0 = pd.read_csv(rev / "ablation/results/baselines.csv").set_index("model")
    tn_coeff = pd.read_csv(rev / "pathology/results/coefficients.csv")
    tn_baseline = pd.read_csv(rev / "pathology/results/baseline.csv").set_index("model")
    panel = coeff.loc[coeff.model.eq("ranked50_ridge")].set_index("term").coefficient.drop(CLINICAL)
    assert len(panel) == 50 and panel.index.is_unique
    genes = set(panel.index)
    probes = read_annotation(args.annotation, rev / "replay/resources/Homo_sapiens.gene_info.gz", genes)
    moffitt, expression, _, _ = extract(args.matrix, probes, genes)
    uk = pd.read_csv(args.tracerx).set_index("patient", verify_integrity=True)
    assert uk.region.is_unique and len(uk) == 129
    assert uk.pT.astype(str).str.fullmatch(r"[1-4][abc]?").all() and uk.pN.isin([0, 1, 2, 3]).all()
    uk["t2"] = uk.pT.astype(str).str.startswith("2").astype(int)
    uk["t3plus"] = uk.pT.astype(str).str.match(r"^[34]").astype(int)
    uk["npos"] = (uk.pN > 0).astype(int)

    rows = []
    for cohort, origin, data in [("Moffitt", "surgery", moffitt.join(expression.T)),
                                 ("TRACERx", "study registration", uk)]:
        values = data[panel.index]
        sd = values.std(ddof=1)
        assert np.isfinite(values.to_numpy()).all() and sd.gt(0).all()
        data[panel.index] = (values - values.mean()) / sd
        data["molecular"] = data[panel.index] @ panel
        models = ["clinical", "ranked50_ridge"]
        if cohort == "TRACERx":
            models.extend(["tn", "tn_genes"])
        for model in models:
            secondary = model in ("tn", "tn_genes")
            if secondary:
                params = tn_coeff[tn_coeff.model.eq(model)]
                baseline = tn_baseline.loc[model, "baseline_h36"]
            else:
                params = coeff[coeff.model.eq(model)]
                assert h0.loc[model, "horizon_months"] == HORIZON
                baseline = h0.loc[model, "cumulative_baseline_hazard"]
            assert len(params) == {"clinical": 3, "ranked50_ridge": 53, "tn": 5, "tn_genes": 6}[model]
            lp = data[params.term].to_numpy() @ params.coefficient.to_numpy()
            risk = -np.expm1(-baseline * np.exp(lp))
            rows.append(dict(cohort=cohort, model=model, comparison="secondary T/N" if secondary else "stage I/II",
                             time_origin=origin, **estimate(data, risk)))
    table = pd.DataFrame(rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, index=False)
    return table


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ["revision", "matrix", "annotation", "tracerx", "out"]:
        parser.add_argument("--" + name, type=Path, required=True)
    print(run(parser.parse_args()).to_string(index=False))
