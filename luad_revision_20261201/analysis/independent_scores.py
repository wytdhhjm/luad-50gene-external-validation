"""Recompute 36-month IPCW scores from predictions, independently of riskRegression."""
import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd


def score_group(group, prediction, horizon=36):
    time = group.os_time_months.to_numpy()
    event = group.os_event.to_numpy(dtype=bool)
    times = np.unique(time)
    censorings = np.array([np.sum((time == t) & ~event) for t in times])
    at_risk = np.array([np.sum(time >= t) for t in times])
    # Reverse KM with deaths preceding withdrawals at tied observed times.
    deaths = np.array([np.sum((time == t) & event) for t in times])
    remaining = at_risk - deaths
    jump = np.divide(censorings, remaining, out=np.zeros(len(times)), where=remaining > 0)
    g = np.r_[1., np.cumprod(1. - jump)]
    case = event & (time <= horizon)
    control = time > horizon
    wcase = 1. / g[np.searchsorted(times, time[case], side="left")]
    wcontrol = 1. / g[np.searchsorted(times, horizon, side="right")]
    p1, p0 = prediction[case], prediction[control]
    correct = (p1[:, None] > p0[None, :]) + 0.5 * (p1[:, None] == p0[None, :])
    auc = np.average(correct.mean(axis=1), weights=wcase)
    brier = (np.sum(wcase * (1.-p1)**2) + wcontrol * np.sum(p0**2)) / len(group)
    return auc, brier


def verify(folder, output):
    perf = pd.read_csv(folder / "performance_main.csv")
    predictions = pd.read_csv(folder / "predictions_36m.csv")
    assert not predictions.duplicated(["cohort", "sample_id"]).any()
    records = []
    for row in perf.itertuples():
        group = predictions[predictions.cohort.eq(row.cohort.replace(" (apparent)", ""))]
        assert len(group) == row.n
        risk = group[row.model].to_numpy()
        assert np.isfinite(risk).all() and ((risk >= 0) & (risk <= 1)).all()
        a, b = score_group(group, risk)
        records.append(dict(cohort=row.cohort, model=row.model, auc=a, brier=b,
                            auc_difference=a-row.auc, brier_difference=b-row.brier))
    result = pd.DataFrame(records)
    result.to_csv(output, index=False, quoting=csv.QUOTE_MINIMAL)
    print(result[["auc_difference","brier_difference"]].abs().max())
    assert result[["auc_difference","brier_difference"]].abs().max().max() < 1e-8


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    verify(args.folder, args.output)
