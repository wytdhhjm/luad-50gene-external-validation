"""Independently rescore corrected individual predictions with marginal censoring weights.
Run from the project root. First argument is the corrected modelling output directory.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def paired_scores(z, model):
    time = z.os_time_months.to_numpy()
    died = z.os_event.eq(1).to_numpy()
    pred = z[model].to_numpy()
    before = (time <= 36) & died
    after = time > 36
    times = np.unique(time)
    factors = []
    for t in times:
        # Under reverse Kaplan-Meier, deaths at t leave before censorings at t.
        risk = (time >= t).sum() - ((time == t) & died).sum()
        censor = ((time == t) & ~died).sum()
        factors.append(1 - censor/risk if risk else 1)
    G = np.r_[1.0, np.cumprod(factors)]
    case_weights = 1/G[np.searchsorted(times, time[before], side="left")]
    control_weight = 1/G[np.searchsorted(times, 36, side="right")]
    dif = pred[before, None] - pred[after][None, :]
    auc = np.sum(case_weights[:, None] * ((dif > 0) + 0.5*(dif == 0))) / (case_weights.sum()*after.sum())
    brier = (np.sum(case_weights*(1-pred[before])**2)+control_weight*np.sum(pred[after]**2)) / len(z)
    return auc, brier


def run(data, output):
    predictions = pd.read_csv(data / "predictions_36m.csv")
    assert not predictions.duplicated(["cohort","sample_id"]).any()
    scores = pd.read_csv(data / "performance_main.csv")
    rows=[]
    for row in scores.itertuples():
        co = row.cohort.replace(" (apparent)", "")
        group = predictions.loc[predictions.cohort.eq(co)]
        assert len(group) == row.n
        auc,brier = paired_scores(group, row.model)
        np.testing.assert_allclose([auc,brier], [row.auc,row.brier], rtol=0, atol=1e-12)
        rows.append(dict(cohort=co,model=row.model,n=len(group),auc=auc,brier=brier,
                         auc_diff_vs_R=auc-row.auc,brier_diff_vs_R=brier-row.brier))
    out = pd.DataFrame(rows)
    output.mkdir(parents=True,exist_ok=True)
    out.to_csv(output / "performance_check.csv", index=False)
    print(len(out),out.auc_diff_vs_R.abs().max(),out.brier_diff_vs_R.abs().max())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    run(args.input,args.output)
